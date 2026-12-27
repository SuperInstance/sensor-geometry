//! Snap sampler: level-crossing sampling on a lattice.
//!
//! Uniform-in-time sampling spends its budget whether or not anything
//! happened. A snap sampler instead watches a signal against lattice
//! thresholds spaced `spacing` apart and reports only when the signal
//! *snaps* to a new level — finding the snap is sampling at the right
//! time. Hysteresis (a deadband around each threshold) makes the level
//! immune to chatter: noise smaller than the hysteresis band around a
//! boundary cannot flip the level back and forth.
//!
//! Every observation costs one sample from a finite budget, accounted
//! exactly. [`SnapSampler::next_sample_hint`] turns the signal's current
//! proximity to the next boundary, and an estimated rate of change, into
//! a suggested delay before spending the next sample — sample late when
//! far from a boundary, sample soon when close.

use crate::math;
use crate::{Error, Result};

/// A level transition emitted by [`SnapSampler::observe`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SnapEvent {
    /// Previous level, or `None` for the initial acquisition.
    pub from_level: Option<i64>,
    /// New level. The reconstructed value is `to_level * spacing`.
    pub to_level: i64,
    /// The observed value that caused the snap.
    pub value: f64,
    /// Total samples spent so far (including this observation).
    pub samples_spent: u64,
    /// Samples remaining in the budget after this observation.
    pub samples_remaining: u64,
}

/// Outcome of one [`SnapSampler::observe`] call.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SampleOutcome {
    /// The signal snapped to a new level (or was first acquired).
    Snapped(SnapEvent),
    /// Sample spent; the level did not change.
    NoCrossing,
    /// Budget exhausted; the observation was not taken and no state
    /// changed. Replenish with [`SnapSampler::replenish`].
    BudgetExhausted,
    /// Non-finite input rejected; no budget spent, no state changed.
    Rejected,
}

/// Level-crossing sampler with hysteresis and a sample budget.
///
/// Level `k` is held while the value stays in
/// `((k - ½)·Δ - h, (k + ½)·Δ + h)` where `Δ` is the spacing and `h` the
/// hysteresis: crossing up requires `value >= (k + ½)·Δ + h`, crossing
/// down requires `value <= (k - ½)·Δ - h`. The bands overlap, which is
/// exactly what kills chatter — inside the overlap the level depends on
/// history, not on noise.
///
/// ```
/// use sensor_geometry::{SampleOutcome, SnapSampler};
/// let mut s = SnapSampler::new(1.0, 0.1, 100).unwrap();
/// assert!(matches!(s.observe(0.2), SampleOutcome::Snapped(_))); // acquire level 0
/// assert_eq!(s.observe(0.55), SampleOutcome::NoCrossing); // past 0.5, inside hysteresis
/// assert_eq!(s.observe(0.45), SampleOutcome::NoCrossing); // chatter absorbed
/// match s.observe(0.61) {
///     SampleOutcome::Snapped(e) => assert_eq!(e.to_level, 1),
///     other => panic!("expected snap, got {other:?}"),
/// }
/// assert_eq!(s.samples_spent(), 4);
/// assert_eq!(s.samples_remaining(), 96);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SnapSampler {
    spacing: f64,
    hysteresis: f64,
    budget: u64,
    spent: u64,
    level: Option<i64>,
    events: u64,
}

impl SnapSampler {
    /// `spacing > 0`, `0 <= hysteresis < spacing / 2`, both finite.
    /// `budget` is the total number of observations allowed.
    pub fn new(spacing: f64, hysteresis: f64, budget: u64) -> Result<Self> {
        if !spacing.is_finite() || spacing <= 0.0 {
            return Err(Error::InvalidParameter(
                "spacing must be positive and finite",
            ));
        }
        if !hysteresis.is_finite() || hysteresis < 0.0 || hysteresis >= spacing / 2.0 {
            return Err(Error::InvalidParameter(
                "hysteresis must satisfy 0 <= h < spacing/2",
            ));
        }
        Ok(SnapSampler {
            spacing,
            hysteresis,
            budget,
            spent: 0,
            level: None,
            events: 0,
        })
    }

    pub fn spacing(&self) -> f64 {
        self.spacing
    }
    pub fn hysteresis(&self) -> f64 {
        self.hysteresis
    }
    pub fn budget(&self) -> u64 {
        self.budget
    }
    pub fn samples_spent(&self) -> u64 {
        self.spent
    }
    pub fn samples_remaining(&self) -> u64 {
        self.budget.saturating_sub(self.spent)
    }
    /// Number of snap events emitted (including initial acquisition).
    pub fn events(&self) -> u64 {
        self.events
    }
    /// Current level, if acquired.
    pub fn level(&self) -> Option<i64> {
        self.level
    }
    /// Reconstructed value `level * spacing`, if acquired. Within
    /// `spacing/2 + hysteresis` of every accepted observation.
    pub fn reconstructed(&self) -> Option<f64> {
        self.level.map(|k| k as f64 * self.spacing)
    }

    /// Add samples to the budget (saturating).
    pub fn replenish(&mut self, samples: u64) {
        self.budget = self.budget.saturating_add(samples);
    }

    /// Observe one sample of the signal. Spends one unit of budget
    /// (except for [`SampleOutcome::Rejected`] and
    /// [`SampleOutcome::BudgetExhausted`], which spend nothing).
    pub fn observe(&mut self, value: f64) -> SampleOutcome {
        if !value.is_finite() {
            return SampleOutcome::Rejected;
        }
        if self.level.is_none() && self.nearest_level(value).is_none() {
            return SampleOutcome::Rejected;
        }
        if self.spent >= self.budget {
            return SampleOutcome::BudgetExhausted;
        }
        self.spent += 1;
        let new_level = match self.level {
            None => self.nearest_level(value).unwrap_or(0),
            Some(k) => self.level_after(k, value),
        };
        if self.level == Some(new_level) {
            return SampleOutcome::NoCrossing;
        }
        let event = SnapEvent {
            from_level: self.level,
            to_level: new_level,
            value,
            samples_spent: self.spent,
            samples_remaining: self.samples_remaining(),
        };
        self.level = Some(new_level);
        self.events += 1;
        SampleOutcome::Snapped(event)
    }

    fn nearest_level(&self, value: f64) -> Option<i64> {
        let k = math::round(value / self.spacing);
        if (-9.223372036854776e18..=9.223372036854776e18).contains(&k) {
            Some(k as i64)
        } else {
            None
        }
    }

    /// Level after observing `value` while holding level `k`, applying
    /// hysteresis thresholds. Direct formula, so multi-level jumps land
    /// in one step: upward, the new level is the largest `m` with
    /// `value >= (m - ½)Δ + h`; downward, the smallest `m` with
    /// `value <= (m + ½)Δ - h`.
    fn level_after(&self, k: i64, value: f64) -> i64 {
        let up = math::floor((value - self.hysteresis) / self.spacing + 0.5);
        if up > k as f64 {
            return clamp_i64(up);
        }
        let down = math::ceil((value + self.hysteresis) / self.spacing - 0.5);
        if down < k as f64 {
            return clamp_i64(down);
        }
        k
    }

    /// Distance from `value` to the nearest threshold that would change
    /// the current level. `None` before acquisition or for non-finite
    /// input. Zero means the next observation at this value snaps.
    pub fn distance_to_boundary(&self, value: f64) -> Option<f64> {
        let k = self.level?;
        if !value.is_finite() {
            return None;
        }
        let upper = (k as f64 + 0.5) * self.spacing + self.hysteresis;
        let lower = (k as f64 - 0.5) * self.spacing - self.hysteresis;
        if value >= upper || value <= lower {
            Some(0.0)
        } else {
            Some((upper - value).min(value - lower))
        }
    }

    /// Suggested delay (seconds) before the next sample, assuming the
    /// signal moves linearly at `rate_per_second` from `value`: the time
    /// until it reaches the boundary it is heading for. `None` before
    /// acquisition, for non-finite input, or when `rate` is zero (no
    /// boundary is being approached — wait for an external trigger).
    /// `Some(0.0)` means a boundary is already crossed: sample now.
    ///
    /// This is a hint under a linear-motion assumption, not a guarantee;
    /// callers typically clamp it to `[min_interval, max_interval]`.
    pub fn next_sample_hint(&self, value: f64, rate_per_second: f64) -> Option<f64> {
        let k = self.level?;
        if !value.is_finite() || !rate_per_second.is_finite() || rate_per_second == 0.0 {
            return None;
        }
        let upper = (k as f64 + 0.5) * self.spacing + self.hysteresis;
        let lower = (k as f64 - 0.5) * self.spacing - self.hysteresis;
        if value >= upper || value <= lower {
            return Some(0.0);
        }
        let distance = if rate_per_second > 0.0 {
            upper - value
        } else {
            value - lower
        };
        Some(distance / rate_per_second.abs())
    }
}

fn clamp_i64(x: f64) -> i64 {
    if x >= 9.223372036854776e18 {
        i64::MAX
    } else if x <= -9.223372036854776e18 {
        i64::MIN
    } else {
        x as i64
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn snapped(outcome: SampleOutcome) -> SnapEvent {
        match outcome {
            SampleOutcome::Snapped(e) => e,
            other => panic!("expected snap, got {other:?}"),
        }
    }

    #[test]
    fn acquisition_and_crossings() {
        let mut s = SnapSampler::new(0.5, 0.05, 10).unwrap();
        let e = snapped(s.observe(1.1));
        assert_eq!(e.from_level, None);
        assert_eq!(e.to_level, 2); // nearest lattice point 1.0
        assert_eq!(s.reconstructed(), Some(1.0));
        // Upper threshold: (2.5)(0.5)+0.05 = 1.30. Below it, no snap.
        assert_eq!(s.observe(1.29), SampleOutcome::NoCrossing);
        let e = snapped(s.observe(1.30));
        assert_eq!((e.from_level, e.to_level), (Some(2), 3));
        // Lower threshold from 3: (2.5)(0.5)-0.05 = 1.20.
        assert_eq!(s.observe(1.21), SampleOutcome::NoCrossing);
        let e = snapped(s.observe(1.20));
        assert_eq!(e.to_level, 2);
    }

    #[test]
    fn hysteresis_kills_chatter() {
        let mut s = SnapSampler::new(1.0, 0.1, 10_000).unwrap();
        snapped(s.observe(0.0));
        // Oscillate across the naive 0.5 boundary, inside the hysteresis
        // band [0.4, 0.6]: zero events, however long it chatters.
        for i in 0..1000 {
            let v = if i % 2 == 0 { 0.59 } else { 0.41 };
            assert_eq!(s.observe(v), SampleOutcome::NoCrossing);
        }
        assert_eq!(s.events(), 1);
        // Cross for real, then chatter around the same boundary from above.
        snapped(s.observe(0.61));
        for i in 0..1000 {
            let v = if i % 2 == 0 { 0.41 } else { 0.59 };
            assert_eq!(s.observe(v), SampleOutcome::NoCrossing);
        }
        assert_eq!(s.events(), 2);
        assert_eq!(s.level(), Some(1));
    }

    #[test]
    fn zero_hysteresis_is_plain_rounding() {
        let mut s = SnapSampler::new(2.0, 0.0, 10).unwrap();
        assert_eq!(snapped(s.observe(0.9)).to_level, 0);
        assert_eq!(snapped(s.observe(1.0)).to_level, 1); // tie goes up
        assert_eq!(snapped(s.observe(0.99)).to_level, 0);
    }

    #[test]
    fn multi_level_jump_lands_in_one_event() {
        let mut s = SnapSampler::new(1.0, 0.1, 10).unwrap();
        snapped(s.observe(0.0));
        let e = snapped(s.observe(10.4));
        assert_eq!(e.to_level, 10);
        let e = snapped(s.observe(-7.4));
        assert_eq!(e.to_level, -7);
        assert_eq!(s.events(), 3);
    }

    #[test]
    fn budget_accounting_is_exact() {
        let mut s = SnapSampler::new(1.0, 0.1, 3).unwrap();
        snapped(s.observe(0.0));
        assert_eq!(s.observe(0.1), SampleOutcome::NoCrossing);
        snapped(s.observe(5.0));
        assert_eq!(s.samples_spent(), 3);
        assert_eq!(s.samples_remaining(), 0);
        // Exhausted: no state change, no spend, even for a huge jump.
        assert_eq!(s.observe(-100.0), SampleOutcome::BudgetExhausted);
        assert_eq!(s.level(), Some(5));
        assert_eq!(s.samples_spent(), 3);
        s.replenish(2);
        assert_eq!(s.samples_remaining(), 2);
        assert_eq!(snapped(s.observe(-100.0)).to_level, -100);
    }

    #[test]
    fn rejected_input_spends_nothing() {
        let mut s = SnapSampler::new(1.0, 0.1, 3).unwrap();
        assert_eq!(s.observe(f64::NAN), SampleOutcome::Rejected);
        assert_eq!(s.observe(f64::INFINITY), SampleOutcome::Rejected);
        assert_eq!(s.samples_spent(), 0);
        assert_eq!(s.level(), None);
    }

    #[test]
    fn reconstruction_error_bound_holds() {
        // Every accepted observation is within spacing/2 + hysteresis of
        // the reconstructed level value.
        let (spacing, h) = (0.3, 0.04);
        let mut s = SnapSampler::new(spacing, h, 100_000).unwrap();
        let mut state = 0x853c_49e6_748f_ea9bu64;
        let mut value = 0.0;
        for _ in 0..10_000 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            let step = ((state % 2000) as f64 / 1000.0 - 1.0) * 0.2;
            value += step;
            s.observe(value);
            let err = (value - s.reconstructed().unwrap()).abs();
            assert!(err <= spacing / 2.0 + h + 1e-12, "err {err}");
        }
    }

    #[test]
    fn hint_points_at_the_boundary() {
        let mut s = SnapSampler::new(1.0, 0.1, 10).unwrap();
        assert_eq!(s.next_sample_hint(0.0, 1.0), None); // not acquired
        snapped(s.observe(0.0));
        // Upper boundary 0.6, value 0.2, rate +0.4/s -> 1.0 s.
        let hint = s.next_sample_hint(0.2, 0.4).unwrap();
        assert!((hint - 1.0).abs() < 1e-12);
        // Value at hint time sits exactly on the boundary.
        assert!((0.2 + 0.4 * hint - 0.6).abs() < 1e-12);
        // Heading down: lower boundary -0.6, value 0.2, rate -0.4 -> 2 s.
        let hint = s.next_sample_hint(0.2, -0.4).unwrap();
        assert!((hint - 2.0).abs() < 1e-12);
        assert_eq!(s.next_sample_hint(0.2, 0.0), None);
        assert_eq!(s.next_sample_hint(0.7, 0.4), Some(0.0)); // already crossed
        assert!((s.distance_to_boundary(0.2).unwrap() - 0.4).abs() < 1e-12);
    }

    #[test]
    fn invalid_parameters() {
        assert!(SnapSampler::new(0.0, 0.0, 1).is_err());
        assert!(SnapSampler::new(-1.0, 0.0, 1).is_err());
        assert!(SnapSampler::new(1.0, 0.5, 1).is_err()); // h must be < spacing/2
        assert!(SnapSampler::new(1.0, -0.1, 1).is_err());
        assert!(SnapSampler::new(f64::NAN, 0.0, 1).is_err());
    }
}
