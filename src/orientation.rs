//! Exact orientation: Pythagorean rational rotors.
//!
//! A [`Rotor`] is a unit complex number `(a + bi) / c` with integers
//! `a, b, c`, `c > 0`, `a² + b² = c²`, and `gcd(|a|, |b|, c) = 1`. It is a
//! rotation whose cosine `a/c` and sine `b/c` are exact rationals, so
//! composition is exact integer arithmetic: the norm is 1 by construction
//! and can never drift, no matter how many steps are integrated. The price
//! is denominator growth — composing rotors multiplies denominators (before
//! reduction) — so exact integration has a finite horizon in `i128`.
//! [`TiltIntegrator::rebase`] crosses that horizon with a single,
//! quantified approximation instead of silent float drift.

use crate::math;
use crate::{Error, Result};

fn gcd(mut a: u128, mut b: u128) -> u128 {
    while b != 0 {
        let r = a % b;
        a = b;
        b = r;
    }
    a
}

/// An exact rational rotation. See the module documentation.
///
/// ```
/// use sensor_geometry::Rotor;
/// let step = Rotor::new(3, 4, 5).unwrap(); // cos = 3/5, sin = 4/5
/// let twice = step.compose(step).unwrap();
/// assert_eq!((twice.a(), twice.b(), twice.c()), (-7, 24, 25));
/// // Exact inverse: no drift, ever.
/// assert_eq!(twice.compose(twice.inverse()).unwrap(), Rotor::identity());
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct Rotor {
    a: i128,
    b: i128,
    c: i128,
}

impl Rotor {
    /// The identity rotation (angle 0).
    pub const fn identity() -> Self {
        Rotor { a: 1, b: 0, c: 1 }
    }

    /// Quarter turn counterclockwise (+90°).
    pub const fn quarter_turn() -> Self {
        Rotor { a: 0, b: 1, c: 1 }
    }

    /// Half turn (180°).
    pub const fn half_turn() -> Self {
        Rotor { a: -1, b: 0, c: 1 }
    }

    /// Three-quarter turn counterclockwise (-90°).
    pub const fn three_quarter_turn() -> Self {
        Rotor { a: 0, b: -1, c: 1 }
    }

    /// Build from a Pythagorean triple: requires `a² + b² = c²`, `c != 0`.
    /// The triple is sign-normalized (`c > 0`) and reduced by the gcd, so
    /// `Rotor::new(6, 8, 10) == Rotor::new(3, 4, 5)`.
    pub fn new(a: i128, b: i128, c: i128) -> Result<Self> {
        if c == 0 {
            return Err(Error::InvalidRotor);
        }
        let lhs = a
            .checked_mul(a)
            .and_then(|aa| b.checked_mul(b).and_then(|bb| aa.checked_add(bb)))
            .ok_or(Error::Overflow)?;
        let rhs = c.checked_mul(c).ok_or(Error::Overflow)?;
        if lhs != rhs {
            return Err(Error::InvalidRotor);
        }
        let (a, b, c) = if c < 0 {
            (
                a.checked_neg().ok_or(Error::Overflow)?,
                b.checked_neg().ok_or(Error::Overflow)?,
                c.checked_neg().ok_or(Error::Overflow)?,
            )
        } else {
            (a, b, c)
        };
        Ok(Self::reduce(a, b, c))
    }

    /// Build from the half-angle ratio `t = tan(θ/2) = p/q`:
    /// `cos θ = (q² - p²)/(q² + p²)`, `sin θ = 2pq/(q² + p²)`.
    /// Every rational rotor arises this way (Weierstrass substitution);
    /// `q = 0` gives the half turn. `p = q = 0` is invalid.
    pub fn from_half_angle_ratio(p: i128, q: i128) -> Result<Self> {
        if p == 0 && q == 0 {
            return Err(Error::InvalidRotor);
        }
        let pp = p.checked_mul(p).ok_or(Error::Overflow)?;
        let qq = q.checked_mul(q).ok_or(Error::Overflow)?;
        let a = qq.checked_sub(pp).ok_or(Error::Overflow)?;
        let b = 2i128
            .checked_mul(p)
            .and_then(|v| v.checked_mul(q))
            .ok_or(Error::Overflow)?;
        let c = qq.checked_add(pp).ok_or(Error::Overflow)?;
        Ok(Self::reduce(a, b, c))
    }

    /// Approximate an `f64` angle (radians) by the rational rotor whose
    /// half-angle ratio `tan(θ/2)` is a continued-fraction convergent with
    /// denominator at most `max_denominator`. Larger bounds give smaller
    /// angular error; the result is exact thereafter.
    ///
    /// Continued-fraction convergents are best rational approximations:
    /// no fraction with a smaller denominator is closer to `tan(θ/2)`.
    pub fn from_angle_approx(theta: f64, max_denominator: u64) -> Result<Self> {
        if !theta.is_finite() || max_denominator == 0 {
            return Err(Error::InvalidParameter(
                "angle must be finite and max_denominator >= 1",
            ));
        }
        let theta = math::reduce_angle(theta);
        if theta == math::PI || theta == -math::PI {
            return Ok(Self::half_turn());
        }
        if theta == 0.0 {
            return Ok(Self::identity());
        }
        let (s, c) = math::sin_cos(theta / 2.0);
        let t = s / c; // tan(theta/2), finite for theta in (-pi, pi)
        let (p, q) = best_rational(t, max_denominator);
        Self::from_half_angle_ratio(p, q)
    }

    fn reduce(a: i128, b: i128, c: i128) -> Self {
        debug_assert!(c > 0);
        let g = gcd(gcd(a.unsigned_abs(), b.unsigned_abs()), c as u128);
        if g <= 1 {
            Rotor { a, b, c }
        } else {
            let g = g as i128;
            Rotor {
                a: a / g,
                b: b / g,
                c: c / g,
            }
        }
    }

    /// Cosine numerator: `cos θ = a / c`.
    pub fn a(&self) -> i128 {
        self.a
    }
    /// Sine numerator: `sin θ = b / c`.
    pub fn b(&self) -> i128 {
        self.b
    }
    /// Common denominator, always positive.
    pub fn c(&self) -> i128 {
        self.c
    }

    /// `cos θ` as `f64` (one rounding).
    pub fn cos_f64(&self) -> f64 {
        self.a as f64 / self.c as f64
    }
    /// `sin θ` as `f64` (one rounding).
    pub fn sin_f64(&self) -> f64 {
        self.b as f64 / self.c as f64
    }
    /// Angle in radians, in (-π, π].
    pub fn angle_f64(&self) -> f64 {
        math::atan2(self.b as f64, self.a as f64)
    }

    pub fn is_identity(&self) -> bool {
        *self == Self::identity()
    }

    /// The inverse rotation (conjugate): angle negated, exact.
    pub fn inverse(&self) -> Self {
        Rotor {
            a: self.a,
            b: -self.b,
            c: self.c,
        }
    }

    /// Compose rotations: `self` after `other` (angles add). Exact;
    /// returns [`Error::Overflow`] when the reduced denominator would
    /// exceed `i128` — see the module docs on the exactness horizon.
    pub fn compose(&self, other: Rotor) -> Result<Self> {
        let a = self
            .a
            .checked_mul(other.a)
            .and_then(|x| self.b.checked_mul(other.b).and_then(|y| x.checked_sub(y)))
            .ok_or(Error::Overflow)?;
        let b = self
            .a
            .checked_mul(other.b)
            .and_then(|x| self.b.checked_mul(other.a).and_then(|y| x.checked_add(y)))
            .ok_or(Error::Overflow)?;
        let c = self.c.checked_mul(other.c).ok_or(Error::Overflow)?;
        Ok(Self::reduce(a, b, c))
    }

    /// Raise to an integer power by binary exponentiation. Negative
    /// exponents use the inverse. Exact, overflow-checked.
    pub fn pow(&self, mut n: i32) -> Result<Self> {
        let mut base = if n < 0 { self.inverse() } else { *self };
        if n < 0 {
            n = n.checked_neg().ok_or(Error::Overflow)?;
        }
        let mut result = Self::identity();
        let mut e = n as u32;
        while e > 0 {
            if e & 1 == 1 {
                result = result.compose(base)?;
            }
            e >>= 1;
            if e > 0 {
                base = base.compose(base)?;
            }
        }
        Ok(result)
    }

    /// Apply to an exact integer vector, returning
    /// `(x_num, y_num, denominator)` in lowest terms: the rotated vector
    /// is `(x_num/den, y_num/den)`. Length is preserved exactly:
    /// `x_num² + y_num² = den² · (x² + y²)`.
    pub fn apply_exact(&self, x: i128, y: i128) -> Result<(i128, i128, i128)> {
        let xn = self
            .a
            .checked_mul(x)
            .and_then(|u| self.b.checked_mul(y).and_then(|v| u.checked_sub(v)))
            .ok_or(Error::Overflow)?;
        let yn = self
            .b
            .checked_mul(x)
            .and_then(|u| self.a.checked_mul(y).and_then(|v| u.checked_add(v)))
            .ok_or(Error::Overflow)?;
        let g = gcd(gcd(xn.unsigned_abs(), yn.unsigned_abs()), self.c as u128);
        if g <= 1 {
            Ok((xn, yn, self.c))
        } else {
            let g = g as i128;
            Ok((xn / g, yn / g, self.c / g))
        }
    }

    /// Apply to an `f64` vector.
    pub fn apply_f64(&self, x: f64, y: f64) -> (f64, f64) {
        let (c, s) = (self.cos_f64(), self.sin_f64());
        (c * x - s * y, s * x + c * y)
    }
}

/// Best rational approximation `p/q` to `t` with `1 <= q <= max_den`,
/// via continued-fraction convergents. Returns signed `p`, positive `q`.
fn best_rational(t: f64, max_den: u64) -> (i128, i128) {
    let sign: i128 = if t < 0.0 { -1 } else { 1 };
    let mut x = t.abs();
    // Convergents p_n/q_n with p_{-2}=0,p_{-1}=1, q_{-2}=1,q_{-1}=0.
    let (mut p_prev, mut p_cur): (i128, i128) = (0, 1);
    let (mut q_prev, mut q_cur): (i128, i128) = (1, 0);
    for _ in 0..128 {
        let a_f = math::floor(x);
        if a_f > 1.0e36 {
            break;
        }
        let a = a_f as i128;
        let p_next = match a.checked_mul(p_cur).and_then(|v| v.checked_add(p_prev)) {
            Some(v) => v,
            None => break,
        };
        let q_next = match a.checked_mul(q_cur).and_then(|v| v.checked_add(q_prev)) {
            Some(v) => v,
            None => break,
        };
        if q_next > max_den as i128 {
            break;
        }
        p_prev = p_cur;
        p_cur = p_next;
        q_prev = q_cur;
        q_cur = q_next;
        let frac = x - a_f;
        if frac < 1e-15 {
            break;
        }
        x = 1.0 / frac;
        if !x.is_finite() {
            break;
        }
    }
    if q_cur == 0 {
        // max_den >= 1 guarantees the first convergent (a/1) fits, unless
        // t itself overflowed the guard above; fall back to nearest int.
        let p = math::round(t.abs()) as i128;
        return (sign * p, 1);
    }
    (sign * p_cur, q_cur)
}

/// Drift-free tilt integration: accumulate exact rotor steps.
///
/// The accumulated orientation is exact at every step — its norm is 1 by
/// construction, unlike a renormalized float quaternion whose error is
/// merely kept small. When the denominator approaches the `i128` horizon,
/// [`TiltIntegrator::rebase`] replaces the orientation by a bounded-
/// denominator approximation and reports the angular error it introduced,
/// so total error is an auditable sum of rebase errors, not drift.
///
/// ```
/// use sensor_geometry::{Rotor, TiltIntegrator};
/// let step = Rotor::new(3, 4, 5).unwrap();
/// let mut tilt = TiltIntegrator::new();
/// for _ in 0..4 {
///     tilt.integrate(step).unwrap();
/// }
/// assert_eq!(tilt.steps(), 4);
/// assert_eq!(tilt.orientation(), step.pow(4).unwrap());
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct TiltIntegrator {
    orientation: Rotor,
    steps: u64,
    rebases: u64,
}

impl Default for TiltIntegrator {
    fn default() -> Self {
        Self::new()
    }
}

impl TiltIntegrator {
    pub fn new() -> Self {
        TiltIntegrator {
            orientation: Rotor::identity(),
            steps: 0,
            rebases: 0,
        }
    }

    pub fn from_orientation(orientation: Rotor) -> Self {
        TiltIntegrator {
            orientation,
            steps: 0,
            rebases: 0,
        }
    }

    pub fn orientation(&self) -> Rotor {
        self.orientation
    }

    /// Number of exact steps integrated since construction.
    pub fn steps(&self) -> u64 {
        self.steps
    }

    /// Number of rebases performed.
    pub fn rebases(&self) -> u64 {
        self.rebases
    }

    /// Integrate one exact step. On [`Error::Overflow`] the orientation is
    /// unchanged; call [`TiltIntegrator::rebase`] and retry.
    pub fn integrate(&mut self, step: Rotor) -> Result<()> {
        let next = step.compose(self.orientation)?;
        self.orientation = next;
        self.steps = self.steps.saturating_add(1);
        Ok(())
    }

    /// Replace the orientation by a bounded-denominator approximation of
    /// its current angle, returning the absolute angular error introduced
    /// (radians, measured in `f64`). This is the only inexact operation in
    /// the integrator, and it reports its own cost.
    pub fn rebase(&mut self, max_denominator: u64) -> Result<f64> {
        let before = self.orientation.angle_f64();
        let approx = Rotor::from_angle_approx(before, max_denominator)?;
        let after = approx.angle_f64();
        self.orientation = approx;
        self.rebases = self.rebases.saturating_add(1);
        Ok(math::reduce_angle(after - before).abs())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Deterministic pseudo-random generator (SplitMix64) for property tests.
    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        fn small(&mut self, bound: i128) -> i128 {
            (self.next() % (2 * bound as u64 + 1)) as i128 - bound
        }
    }

    fn assert_invariant(r: Rotor) {
        assert!(r.c() > 0);
        // Exact check when squares fit; near the i128 horizon they do
        // not, so fall back to the f64 norm there.
        match (
            r.a().checked_mul(r.a()),
            r.b().checked_mul(r.b()),
            r.c().checked_mul(r.c()),
        ) {
            (Some(aa), Some(bb), Some(cc)) => assert_eq!(aa + bb, cc),
            _ => {
                let n = r.cos_f64() * r.cos_f64() + r.sin_f64() * r.sin_f64();
                assert!((n - 1.0).abs() < 1e-12);
            }
        }
        assert_eq!(
            gcd(
                gcd(r.a().unsigned_abs(), r.b().unsigned_abs()),
                r.c() as u128
            ),
            1
        );
    }

    #[test]
    fn construction_and_reduction() {
        assert_eq!(Rotor::new(6, 8, 10).unwrap(), Rotor::new(3, 4, 5).unwrap());
        assert_eq!(
            Rotor::new(-3, -4, -5).unwrap(),
            Rotor::new(3, 4, 5).unwrap()
        );
        assert_eq!(Rotor::new(1, 1, 1), Err(Error::InvalidRotor));
        assert_eq!(Rotor::new(3, 4, 0), Err(Error::InvalidRotor));
        // Half-angle ratio: p/q = 1/2 -> (3,4,5); p/q = 1 -> quarter turn.
        assert_eq!(
            Rotor::from_half_angle_ratio(1, 2).unwrap(),
            Rotor::new(3, 4, 5).unwrap()
        );
        assert_eq!(
            Rotor::from_half_angle_ratio(1, 1).unwrap(),
            Rotor::quarter_turn()
        );
        assert_eq!(
            Rotor::from_half_angle_ratio(1, 0).unwrap(),
            Rotor::half_turn()
        );
        assert_eq!(Rotor::from_half_angle_ratio(0, 0), Err(Error::InvalidRotor));
    }

    #[test]
    fn known_angles() {
        let r = Rotor::new(3, 4, 5).unwrap();
        assert!((r.angle_f64() - 0.9272952180016122).abs() < 1e-15);
        assert!((r.cos_f64() - 0.6).abs() < 1e-16);
        assert!((r.sin_f64() - 0.8).abs() < 1e-16);
        assert!((Rotor::quarter_turn().angle_f64() - core::f64::consts::FRAC_PI_2).abs() < 1e-15);
    }

    #[test]
    fn composition_is_exact_and_associative() {
        let mut rng = Rng(0x1234_5678);
        for _ in 0..200 {
            let mk = |rng: &mut Rng| loop {
                let p = rng.small(6);
                let q = rng.small(6);
                if p != 0 || q != 0 {
                    return Rotor::from_half_angle_ratio(p, q).unwrap();
                }
            };
            let (x, y, z) = (mk(&mut rng), mk(&mut rng), mk(&mut rng));
            let left = x.compose(y).unwrap().compose(z).unwrap();
            let right = x.compose(y.compose(z).unwrap()).unwrap();
            assert_eq!(left, right);
            assert_invariant(left);
            // Angle additivity (mod 2pi) as a cross-check against f64.
            let sum = x.angle_f64() + y.angle_f64() + z.angle_f64();
            let diff = math::reduce_angle(left.angle_f64() - sum);
            assert!(diff.abs() < 1e-12, "angle mismatch {diff}");
            // Inverse is exact.
            assert_eq!(x.compose(x.inverse()).unwrap(), Rotor::identity());
        }
    }

    #[test]
    fn pow_matches_repeated_composition() {
        let step = Rotor::new(3, 4, 5).unwrap();
        let mut acc = Rotor::identity();
        for n in 0..=20 {
            assert_eq!(step.pow(n).unwrap(), acc);
            acc = step.compose(acc).unwrap();
        }
        assert_eq!(step.pow(-3).unwrap(), step.inverse().pow(3).unwrap());
        assert_eq!(step.pow(0).unwrap(), Rotor::identity());
    }

    #[test]
    fn exactness_horizon_is_reported_not_silent() {
        // (3+4i)/5 has denominator 5^n after n steps, irreducible; 5^54
        // fits in i128, 5^55 does not. The integrator must say so.
        let step = Rotor::new(3, 4, 5).unwrap();
        let mut tilt = TiltIntegrator::new();
        let mut integrated = 0;
        loop {
            match tilt.integrate(step) {
                Ok(()) => integrated += 1,
                Err(Error::Overflow) => break,
                Err(e) => panic!("unexpected error {e:?}"),
            }
            assert!(integrated < 1000, "overflow never reported");
        }
        assert_eq!(integrated, 54);
        assert_eq!(tilt.steps(), 54);
        assert_invariant(tilt.orientation());
        // Rebase crosses the horizon with a small, reported error.
        let err = tilt.rebase(10_000).unwrap();
        assert!(err < 1e-3, "rebase error {err}");
        assert_eq!(tilt.rebases(), 1);
        tilt.integrate(step).unwrap();
        assert_invariant(tilt.orientation());
    }

    #[test]
    fn apply_exact_preserves_length() {
        let r = Rotor::new(5, 12, 13).unwrap();
        let (xn, yn, den) = r.apply_exact(7, -3).unwrap();
        assert_eq!(xn * xn + yn * yn, den * den * (49 + 9));
        let (xf, yf) = r.apply_f64(7.0, -3.0);
        assert!((xf - xn as f64 / den as f64).abs() < 1e-15);
        assert!((yf - yn as f64 / den as f64).abs() < 1e-15);
    }

    #[test]
    fn from_angle_approx_accuracy() {
        let mut i = -314;
        while i <= 314 {
            let theta = i as f64 * 0.01;
            let r = Rotor::from_angle_approx(theta, 10_000).unwrap();
            assert_invariant(r);
            let err = math::reduce_angle(r.angle_f64() - theta).abs();
            assert!(err < 1e-3, "theta {theta} err {err}");
            i += 1;
        }
        // Exact special cases.
        assert_eq!(
            Rotor::from_angle_approx(core::f64::consts::PI, 100).unwrap(),
            Rotor::half_turn()
        );
        assert_eq!(
            Rotor::from_angle_approx(0.0, 100).unwrap(),
            Rotor::identity()
        );
        assert!(Rotor::from_angle_approx(f64::NAN, 100).is_err());
        assert!(Rotor::from_angle_approx(1.0, 0).is_err());
        // A recognizable angle recovers its triple.
        let theta = Rotor::new(3, 4, 5).unwrap().angle_f64();
        assert_eq!(
            Rotor::from_angle_approx(theta, 1000).unwrap(),
            Rotor::new(3, 4, 5).unwrap()
        );
    }
}
