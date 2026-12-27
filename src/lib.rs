//! # sensor-geometry
//!
//! Geometry for sensor drivers: exact orientation, snap sampling, and
//! lattice quantization. Time is a dimension; finding the snap is
//! sampling at the right time.
//!
//! Four modules, one idea — replace approximate, drift-prone, chatter-
//! prone float bookkeeping with structures whose errors are exact,
//! bounded, or explicitly accounted:
//!
//! * [`orientation`] — Pythagorean rational rotors `(a + bi)/c`,
//!   `a² + b² = c²`, composed in exact `i128` arithmetic. Tilt
//!   integration with zero drift and an honest exactness horizon.
//! * [`snap`] — level-crossing sampler over lattice thresholds with
//!   hysteresis, exact sample-budget accounting, and a
//!   proximity-to-boundary hint for when to spend the next sample.
//! * [`deadband`] — no-chatter send-on-delta filter with exact threshold
//!   semantics (`>=` sends).
//! * [`lattice`] — 1D range-return quantization and 2D Eisenstein/A2
//!   lattice quantization for planar returns, with max-error and MSE
//!   bounds stated and tested.
//!
//! The crate is `no_std`, has zero dependencies, and implements the few
//! `f64` helpers it needs (`sqrt`, `atan2`, rounding) internally.
//!
//! ```
//! use sensor_geometry::{A2Quantizer, DeadbandFilter, Rotor, SnapSampler, SampleOutcome};
//!
//! // Exact tilt step: cos = 3/5, sin = 4/5, angle ~53.13 degrees.
//! let step = Rotor::new(3, 4, 5).unwrap();
//! assert_eq!(step.compose(step.inverse()).unwrap(), Rotor::identity());
//!
//! // Snap sampling: report level changes, absorb boundary chatter.
//! let mut sampler = SnapSampler::new(0.1, 0.02, 1_000).unwrap();
//! assert!(matches!(sampler.observe(1.0), SampleOutcome::Snapped(_)));
//! assert_eq!(sampler.observe(1.04), SampleOutcome::NoCrossing);
//!
//! // Deadband: transmit only real movement.
//! let mut filter = DeadbandFilter::absolute(0.05).unwrap();
//! assert_eq!(filter.push(2.0), Some(2.0));
//! assert_eq!(filter.push(2.03), None);
//!
//! // Planar return onto the hexagonal lattice: error <= a/sqrt(3).
//! let q = A2Quantizer::new(0.1).unwrap();
//! let (_, _, err) = q.quantize_with_error(0.32, 0.11).unwrap();
//! assert!(err <= q.max_error());
//! ```

#![no_std]
#![forbid(unsafe_code)]

#[cfg(test)]
extern crate std;

pub mod deadband;
pub mod lattice;
pub mod orientation;
pub mod snap;

mod math;

pub use deadband::DeadbandFilter;
pub use lattice::{A2Quantized, A2Quantizer, Quantizer1D, RangeQuantizer};
pub use orientation::{Rotor, TiltIntegrator};
pub use snap::{SampleOutcome, SnapEvent, SnapSampler};

/// Errors returned by constructors and exact arithmetic.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Error {
    /// Exact arithmetic exceeded `i128`. The operation did not happen;
    /// state is unchanged. For tilt integration, rebase and retry.
    Overflow,
    /// Not a Pythagorean triple / degenerate half-angle ratio.
    InvalidRotor,
    /// A parameter was out of its valid range (message says which).
    InvalidParameter(&'static str),
}

impl core::fmt::Display for Error {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Error::Overflow => write!(f, "exact arithmetic overflowed i128"),
            Error::InvalidRotor => write!(f, "not a valid Pythagorean rational rotor"),
            Error::InvalidParameter(msg) => write!(f, "invalid parameter: {msg}"),
        }
    }
}

/// Convenience result type.
pub type Result<T> = core::result::Result<T, Error>;

impl A2Quantizer {
    /// Lego stud: alias of `max_error` under the shared stud name.
    pub fn max_constraint_error(&self) -> f64 {
        self.max_error()
    }
}
