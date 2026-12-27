//! Minimal `f64` helpers so the crate needs neither `std` nor a `libm`
//! dependency. Accuracy targets ~1 ulp for the ranges the public API uses;
//! the test suite checks these against `std` implementations.

pub(crate) const PI: f64 = core::f64::consts::PI;
pub(crate) const TAU: f64 = core::f64::consts::TAU;
pub(crate) const SQRT_3: f64 = 1.7320508075688772;

/// Square root by Newton iteration from an exponent-derived seed.
pub(crate) fn sqrt(x: f64) -> f64 {
    if x.is_nan() || x < 0.0 {
        return f64::NAN;
    }
    if x == 0.0 || x.is_infinite() {
        return x;
    }
    // Seed: 2^(e/2) where e is the binary exponent of x. Within a factor of
    // ~2 of the answer, so Newton converges quadratically to machine
    // precision in well under 10 steps.
    let bits = x.to_bits();
    let exp = ((bits >> 52) & 0x7ff) as i64 - 1023;
    let seed_exp = exp.div_euclid(2) + 1023;
    let mut y = f64::from_bits((seed_exp as u64) << 52);
    for _ in 0..12 {
        let next = 0.5 * (y + x / y);
        if next == y {
            break;
        }
        y = next;
    }
    y
}

/// Truncation toward zero for |x| < 2^63; larger magnitudes are already
/// integral in f64.
pub(crate) fn trunc(x: f64) -> f64 {
    if !x.is_finite() || x.abs() >= 9.223372036854776e18 {
        return x;
    }
    (x as i64) as f64
}

pub(crate) fn floor(x: f64) -> f64 {
    let t = trunc(x);
    if x < t {
        t - 1.0
    } else {
        t
    }
}

pub(crate) fn ceil(x: f64) -> f64 {
    let t = trunc(x);
    if x > t {
        t + 1.0
    } else {
        t
    }
}

/// Round to nearest integer, ties away from zero (matching `f64::round`).
pub(crate) fn round(x: f64) -> f64 {
    if !x.is_finite() || x.abs() >= 4.503599627370496e15 {
        return x;
    }
    let t = trunc(x);
    let frac = x - t;
    if frac >= 0.5 {
        t + 1.0
    } else if frac <= -0.5 {
        t - 1.0
    } else {
        t
    }
}

/// atan for finite x, via reciprocal + repeated half-angle reduction
/// atan(x) = 2·atan(x / (1 + sqrt(1 + x²))) then a Taylor series.
pub(crate) fn atan(x: f64) -> f64 {
    if x.is_nan() {
        return f64::NAN;
    }
    if x.is_infinite() {
        return if x > 0.0 { PI / 2.0 } else { -PI / 2.0 };
    }
    let sign = if x < 0.0 { -1.0 } else { 1.0 };
    let mut t = x.abs();
    let mut offset = 0.0;
    if t > 1.0 {
        t = 1.0 / t;
        offset = PI / 2.0;
    }
    // Four halvings take t <= 1 down to t <= tan(pi/64) ~ 0.049, where the
    // Taylor series converges to machine precision by the x^13 term.
    for _ in 0..4 {
        t = t / (1.0 + sqrt(1.0 + t * t));
    }
    let t2 = t * t;
    let mut term = t;
    let mut sum = t;
    let mut n = 1.0;
    for _ in 0..8 {
        term *= -t2;
        n += 2.0;
        sum += term / n;
    }
    let magnitude = if offset > 0.0 {
        offset - 16.0 * sum
    } else {
        16.0 * sum
    };
    sign * magnitude
}

/// Two-argument arctangent, result in (-pi, pi].
pub(crate) fn atan2(y: f64, x: f64) -> f64 {
    if y.is_nan() || x.is_nan() {
        return f64::NAN;
    }
    if x > 0.0 {
        atan(y / x)
    } else if x < 0.0 {
        if y >= 0.0 {
            atan(y / x) + PI
        } else {
            atan(y / x) - PI
        }
    } else if y > 0.0 {
        PI / 2.0
    } else if y < 0.0 {
        -PI / 2.0
    } else {
        0.0
    }
}

/// Reduce an angle to (-pi, pi]. Accurate for moderate magnitudes; very
/// large inputs lose precision in the reduction, as with any f64 method.
pub(crate) fn reduce_angle(theta: f64) -> f64 {
    let k = round(theta / TAU);
    let mut r = theta - k * TAU;
    if r <= -PI {
        r += TAU;
    } else if r > PI {
        r -= TAU;
    }
    r
}

/// (sin, cos) by Taylor series after reduction to (-pi, pi].
pub(crate) fn sin_cos(theta: f64) -> (f64, f64) {
    let r = reduce_angle(theta);
    let r2 = r * r;
    // sin
    let mut term = r;
    let mut sin = r;
    let mut n = 1.0;
    for _ in 0..16 {
        term *= -r2 / ((n + 1.0) * (n + 2.0));
        n += 2.0;
        sin += term;
    }
    // cos
    let mut term = 1.0;
    let mut cos = 1.0;
    let mut n = 0.0;
    for _ in 0..16 {
        term *= -r2 / ((n + 1.0) * (n + 2.0));
        n += 2.0;
        cos += term;
    }
    (sin, cos)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sqrt_matches_std() {
        let mut x = 0.001;
        while x < 1.0e6 {
            assert!((sqrt(x) - x.sqrt()).abs() <= 1e-12 * x.sqrt().max(1.0));
            x *= 1.7;
        }
        assert_eq!(sqrt(0.0), 0.0);
        assert_eq!(sqrt(4.0), 2.0);
    }

    #[test]
    fn rounding_matches_std() {
        let cases = [
            -2.5, -2.4, -1.5, -0.5, -0.4, 0.0, 0.4, 0.5, 1.5, 2.5, 123.75, -123.75,
        ];
        for x in cases {
            assert_eq!(floor(x), x.floor(), "floor {x}");
            assert_eq!(ceil(x), x.ceil(), "ceil {x}");
            assert_eq!(round(x), x.round(), "round {x}");
        }
    }

    #[test]
    fn atan2_matches_std() {
        let mut i = -20;
        while i <= 20 {
            let mut j = -20;
            while j <= 20 {
                if i != 0 || j != 0 {
                    let (y, x) = (i as f64 * 0.37, j as f64 * 0.53);
                    assert!(
                        (atan2(y, x) - y.atan2(x)).abs() < 1e-14,
                        "atan2({y},{x}): {} vs {}",
                        atan2(y, x),
                        y.atan2(x)
                    );
                }
                j += 1;
            }
            i += 1;
        }
    }

    #[test]
    fn sin_cos_matches_std() {
        let mut i = -100;
        while i <= 100 {
            let t = i as f64 * 0.061;
            let (s, c) = sin_cos(t);
            assert!((s - t.sin()).abs() < 1e-14, "sin {t}");
            assert!((c - t.cos()).abs() < 1e-14, "cos {t}");
            i += 1;
        }
    }
}
