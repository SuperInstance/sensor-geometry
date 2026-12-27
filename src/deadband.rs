//! Deadband filter: no-chatter send-on-delta.
//!
//! A sensor that transmits every reading spends bandwidth (and energy)
//! reporting that nothing changed. A deadband filter transmits only when
//! the value has moved enough from the last *transmitted* value — the
//! comparison is always against what the receiver holds, never against
//! the previous reading, so slow drift accumulates until it crosses the
//! threshold and is reported, while noise inside the band is suppressed
//! forever. The receiver's copy is therefore always within one threshold
//! of the true value at every accepted reading.

use crate::{Error, Result};

/// Send-on-delta filter with absolute and/or relative threshold.
///
/// **Exact threshold semantics:** a value `v` is sent iff it is the first
/// finite value, or `|v - last_sent| >= abs + rel · |last_sent|`.
/// Equality sends. A value strictly inside the band is suppressed and
/// does not move `last_sent`. Non-finite values are rejected (counted,
/// never sent, `last_sent` unchanged).
///
/// ```
/// use sensor_geometry::DeadbandFilter;
/// let mut f = DeadbandFilter::absolute(0.5).unwrap();
/// assert_eq!(f.push(10.0), Some(10.0)); // first value always sent
/// assert_eq!(f.push(10.4), None);       // inside the band
/// assert_eq!(f.push(9.7), None);        // still inside, vs last *sent*
/// assert_eq!(f.push(10.5), Some(10.5)); // exactly at threshold: sends
/// assert_eq!(f.sent(), 2);
/// assert_eq!(f.suppressed(), 2);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DeadbandFilter {
    abs: f64,
    rel: f64,
    last_sent: Option<f64>,
    sent: u64,
    suppressed: u64,
    rejected: u64,
}

impl DeadbandFilter {
    /// Absolute threshold only: send iff `|v - last_sent| >= abs`.
    /// `abs = 0` sends every finite value (including repeats).
    pub fn absolute(abs: f64) -> Result<Self> {
        Self::combined(abs, 0.0)
    }

    /// Relative threshold only: send iff
    /// `|v - last_sent| >= rel · |last_sent|`. Note the band collapses
    /// to zero when `last_sent` is 0; combine with an absolute floor for
    /// signals that cross zero.
    pub fn relative(rel: f64) -> Result<Self> {
        Self::combined(0.0, rel)
    }

    /// Combined threshold `abs + rel · |last_sent|`; both must be
    /// finite and non-negative.
    pub fn combined(abs: f64, rel: f64) -> Result<Self> {
        if !abs.is_finite() || abs < 0.0 || !rel.is_finite() || rel < 0.0 {
            return Err(Error::InvalidParameter(
                "deadband thresholds must be finite and non-negative",
            ));
        }
        Ok(DeadbandFilter {
            abs,
            rel,
            last_sent: None,
            sent: 0,
            suppressed: 0,
            rejected: 0,
        })
    }

    /// The current threshold width given `last_sent`
    /// (`abs` before the first send).
    pub fn threshold(&self) -> f64 {
        match self.last_sent {
            Some(v) => self.abs + self.rel * v.abs(),
            None => self.abs,
        }
    }

    pub fn last_sent(&self) -> Option<f64> {
        self.last_sent
    }
    pub fn sent(&self) -> u64 {
        self.sent
    }
    pub fn suppressed(&self) -> u64 {
        self.suppressed
    }
    pub fn rejected(&self) -> u64 {
        self.rejected
    }

    /// Forget `last_sent`; the next finite value is sent unconditionally.
    /// Counters are kept.
    pub fn reset(&mut self) {
        self.last_sent = None;
    }

    /// Offer a reading. Returns `Some(v)` if it should be transmitted.
    pub fn push(&mut self, value: f64) -> Option<f64> {
        if !value.is_finite() {
            self.rejected += 1;
            return None;
        }
        let send = match self.last_sent {
            None => true,
            Some(last) => (value - last).abs() >= self.abs + self.rel * last.abs(),
        };
        if send {
            self.last_sent = Some(value);
            self.sent += 1;
            Some(value)
        } else {
            self.suppressed += 1;
            None
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_threshold_semantics() {
        let mut f = DeadbandFilter::absolute(0.5).unwrap();
        assert_eq!(f.push(0.0), Some(0.0));
        assert_eq!(f.push(0.49999999999999994), None); // just inside
        assert_eq!(f.push(0.5), Some(0.5)); // equality sends
        assert_eq!(f.push(0.0), Some(0.0)); // |0 - 0.5| = 0.5 sends back
        assert_eq!(f.push(-0.5), Some(-0.5));
    }

    #[test]
    fn oscillation_inside_band_never_chatters() {
        let mut f = DeadbandFilter::absolute(1.0).unwrap();
        assert_eq!(f.push(100.0), Some(100.0));
        // Alternate near both edges of the band, forever: no sends, and
        // last_sent never creeps toward the noise.
        for i in 0..10_000 {
            let v = if i % 2 == 0 { 100.999 } else { 99.001 };
            assert_eq!(f.push(v), None);
        }
        assert_eq!(f.sent(), 1);
        assert_eq!(f.suppressed(), 10_000);
        assert_eq!(f.last_sent(), Some(100.0));
    }

    #[test]
    fn slow_drift_accumulates_against_last_sent() {
        // Steps of 0.1 with threshold 0.5: comparing against the previous
        // reading would never send; against last_sent it sends every
        // fifth step. This is the defining property of send-on-delta.
        let mut f = DeadbandFilter::absolute(0.5).unwrap();
        let mut sends = 0;
        for i in 0..=100 {
            if f.push(i as f64 * 0.1).is_some() {
                sends += 1;
            }
        }
        // Values 0.0, then ~0.5, 1.0, ..., 10.0 (f64 accumulation of the
        // test's own i*0.1 may shift one boundary; allow +-1).
        assert!((20..=22).contains(&sends), "sends {sends}");
    }

    #[test]
    fn send_count_bounded_by_range_over_threshold() {
        // Property: over any signal, consecutive sends differ by at least
        // the threshold, so a monotone signal spanning range R sends at
        // most R/threshold + 1 times.
        let threshold = 0.25;
        let mut f = DeadbandFilter::absolute(threshold).unwrap();
        let mut last: Option<f64> = None;
        let mut sends = 0u64;
        let mut state = 0x1234_5678_9abc_def0u64;
        let mut value = 0.0;
        for _ in 0..50_000 {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            value += (state % 1000) as f64 / 1000.0 * 0.01; // monotone up
            if let Some(v) = f.push(value) {
                if let Some(prev) = last {
                    assert!(v - prev >= threshold);
                }
                last = Some(v);
                sends += 1;
            }
            // Receiver error bound at every reading.
            let held = f.last_sent().unwrap();
            assert!((value - held).abs() < threshold + 1e-12);
        }
        assert!(sends as f64 <= value / threshold + 1.0);
    }

    #[test]
    fn relative_and_combined_thresholds() {
        let mut f = DeadbandFilter::combined(0.1, 0.01).unwrap();
        assert_eq!(f.push(1000.0), Some(1000.0));
        assert_eq!(f.threshold(), 0.1 + 10.0);
        assert_eq!(f.push(1005.0), None);
        assert_eq!(f.push(1010.1), Some(1010.1));
        // Near zero the absolute floor dominates.
        let mut g = DeadbandFilter::combined(0.1, 0.5).unwrap();
        assert_eq!(g.push(0.0), Some(0.0));
        assert_eq!(g.push(0.05), None);
        assert_eq!(g.push(0.1), Some(0.1));
    }

    #[test]
    fn non_finite_rejected_and_zero_threshold_sends_all() {
        let mut f = DeadbandFilter::absolute(1.0).unwrap();
        assert_eq!(f.push(f64::NAN), None);
        assert_eq!(f.push(f64::INFINITY), None);
        assert_eq!(f.rejected(), 2);
        assert_eq!(f.last_sent(), None);
        assert_eq!(f.push(3.0), Some(3.0));

        let mut z = DeadbandFilter::absolute(0.0).unwrap();
        assert_eq!(z.push(1.0), Some(1.0));
        assert_eq!(z.push(1.0), Some(1.0)); // |0| >= 0
    }

    #[test]
    fn invalid_parameters() {
        assert!(DeadbandFilter::absolute(-1.0).is_err());
        assert!(DeadbandFilter::relative(f64::NAN).is_err());
        assert!(DeadbandFilter::combined(0.1, -0.1).is_err());
    }
}
