//! Lattice quantization for range returns.
//!
//! A range return is a point; storing or transmitting it means rounding
//! it to a lattice. The choice of lattice is a choice of error geometry:
//!
//! * **1D** ([`Quantizer1D`], [`RangeQuantizer`]): round a scalar range
//!   to a multiple of `step`. Max error `step/2`; mean squared error
//!   `step²/12` for a uniformly distributed input.
//! * **2D** ([`A2Quantizer`]): round a planar return to the Eisenstein
//!   (hexagonal, A2) lattice — the optimal 2D lattice quantizer. For
//!   nearest-neighbour distance `a`, the Voronoi cell is a regular
//!   hexagon with covering radius (max error) `a/√3 ≈ 0.577a`, versus
//!   `a/√2 ≈ 0.707a` for a square lattice of the same spacing, and mean
//!   squared error `5a²/36 ≈ 0.139a²`. At equal point density the A2
//!   lattice's MSE is a factor `≈0.962` (≈0.17 dB) below the square
//!   lattice's — small, real, and free: same number of points, less error.

use crate::math;
use crate::{Error, Result};

fn check_step(step: f64) -> Result<()> {
    if !step.is_finite() || step <= 0.0 {
        Err(Error::InvalidParameter(
            "step/spacing must be positive and finite",
        ))
    } else {
        Ok(())
    }
}

/// 1D uniform quantizer: `index = round((x - offset) / step)`, ties away
/// from zero; reconstruction `offset + index · step`.
///
/// ```
/// use sensor_geometry::Quantizer1D;
/// let q = Quantizer1D::new(0.01, 0.0).unwrap(); // 1 cm steps
/// let k = q.quantize(1.234).unwrap();
/// assert_eq!(k, 123);
/// assert!((q.dequantize(k) - 1.23).abs() < 1e-12);
/// assert_eq!(q.max_error(), 0.005); // never worse than 5 mm
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Quantizer1D {
    step: f64,
    offset: f64,
}

impl Quantizer1D {
    pub fn new(step: f64, offset: f64) -> Result<Self> {
        check_step(step)?;
        if !offset.is_finite() {
            return Err(Error::InvalidParameter("offset must be finite"));
        }
        Ok(Quantizer1D { step, offset })
    }

    pub fn step(&self) -> f64 {
        self.step
    }
    pub fn offset(&self) -> f64 {
        self.offset
    }

    /// Worst-case absolute error: `step / 2`.
    pub fn max_error(&self) -> f64 {
        self.step / 2.0
    }

    /// Mean squared error for a uniformly distributed input: `step² / 12`.
    pub fn mean_squared_error(&self) -> f64 {
        self.step * self.step / 12.0
    }

    /// Quantize to a lattice index. `None` for non-finite input or an
    /// index outside `i64`.
    pub fn quantize(&self, x: f64) -> Option<i64> {
        if !x.is_finite() {
            return None;
        }
        let k = math::round((x - self.offset) / self.step);
        if (-9.223372036854776e18..=9.223372036854776e18).contains(&k) {
            Some(k as i64)
        } else {
            None
        }
    }

    /// Reconstruct the lattice point for an index.
    pub fn dequantize(&self, index: i64) -> f64 {
        self.offset + index as f64 * self.step
    }
}

/// Range-gated 1D quantizer for sensor returns: values below `min`
/// (blind zone) or above `max` (no return / beyond rated range) are
/// rejected rather than clamped, because a clamped value is a lie about
/// where the surface is. Indices count steps from `min`.
///
/// Reconstruction of an accepted value may overshoot `max` by less than
/// `step/2` when `max - min` is not a multiple of `step`; the error bound
/// `step/2` holds regardless.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct RangeQuantizer {
    min: f64,
    max: f64,
    step: f64,
}

impl RangeQuantizer {
    pub fn new(min: f64, max: f64, step: f64) -> Result<Self> {
        check_step(step)?;
        if !min.is_finite() || !max.is_finite() || max <= min {
            return Err(Error::InvalidParameter("require finite min < max"));
        }
        Ok(RangeQuantizer { min, max, step })
    }

    pub fn min(&self) -> f64 {
        self.min
    }
    pub fn max(&self) -> f64 {
        self.max
    }
    pub fn step(&self) -> f64 {
        self.step
    }
    pub fn max_error(&self) -> f64 {
        self.step / 2.0
    }

    /// Quantize a range return. `None` if outside `[min, max]` or
    /// non-finite.
    pub fn quantize(&self, x: f64) -> Option<i64> {
        if !x.is_finite() || x < self.min || x > self.max {
            return None;
        }
        let k = math::round((x - self.min) / self.step);
        if (0.0..=9.223372036854776e18).contains(&k) {
            Some(k as i64)
        } else {
            None
        }
    }

    pub fn dequantize(&self, index: i64) -> f64 {
        self.min + index as f64 * self.step
    }
}

/// Result of [`A2Quantizer::quantize_with_error`]:
/// `((i, j), (reconstructed_x, reconstructed_y), euclidean_error)`.
pub type A2Quantized = ((i64, i64), (f64, f64), f64);

/// 2D Eisenstein / A2 (hexagonal) lattice quantizer.
///
/// Lattice points are `a · (i + j/2, j·√3/2)` for integers `i, j` — the
/// Eisenstein integers scaled by `a`, with basis vectors at 60°. Each
/// point has six nearest neighbours at distance `a`; the Voronoi cell is
/// a regular hexagon.
///
/// Quantization finds the *true* nearest lattice point (checking the
/// four candidate cells around the point), not naive rounding in basis
/// coordinates, which would round to a parallelogram cell with a larger
/// worst-case error.
///
/// ```
/// use sensor_geometry::A2Quantizer;
/// let q = A2Quantizer::new(0.1).unwrap(); // 10 cm neighbour spacing
/// let (i, j) = q.quantize(0.32, 0.11).unwrap();
/// let (x, y) = q.dequantize(i, j);
/// let err = ((x - 0.32) * (x - 0.32) + (y - 0.11) * (y - 0.11)).sqrt();
/// assert!(err <= q.max_error());
/// assert!((q.max_error() - 0.05773502691896258).abs() < 1e-15);
/// ```
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct A2Quantizer {
    spacing: f64,
}

impl A2Quantizer {
    /// `spacing` is the nearest-neighbour distance `a > 0`.
    pub fn new(spacing: f64) -> Result<Self> {
        check_step(spacing)?;
        Ok(A2Quantizer { spacing })
    }

    pub fn spacing(&self) -> f64 {
        self.spacing
    }

    /// Covering radius: worst-case Euclidean error, `a / √3`.
    pub fn max_error(&self) -> f64 {
        self.spacing / math::SQRT_3
    }

    /// Packing radius: half the nearest-neighbour distance, `a / 2`.
    /// Balls of this radius around lattice points do not overlap.
    pub fn packing_radius(&self) -> f64 {
        self.spacing / 2.0
    }

    /// Voronoi cell area: `(√3 / 2) · a²`.
    pub fn cell_area(&self) -> f64 {
        math::SQRT_3 / 2.0 * self.spacing * self.spacing
    }

    /// Mean squared error for a uniformly distributed input:
    /// `5a² / 36` (normalized second moment `5/(36√3)`, the 2D optimum
    /// among lattices).
    pub fn mean_squared_error(&self) -> f64 {
        5.0 * self.spacing * self.spacing / 36.0
    }

    /// Reconstruct the lattice point `(i, j)`.
    pub fn dequantize(&self, i: i64, j: i64) -> (f64, f64) {
        let a = self.spacing;
        (
            a * (i as f64 + j as f64 / 2.0),
            a * (j as f64 * math::SQRT_3 / 2.0),
        )
    }

    /// Quantize a planar point to the nearest lattice indices `(i, j)`.
    /// Ties resolve deterministically to the lexicographically smallest
    /// `(i, j)` among equidistant candidates. `None` for non-finite
    /// input or indices outside `i64`.
    pub fn quantize(&self, x: f64, y: f64) -> Option<(i64, i64)> {
        if !x.is_finite() || !y.is_finite() {
            return None;
        }
        let a = self.spacing;
        // Basis coordinates: point = a*(u + v/2, v*sqrt(3)/2).
        let v = 2.0 * y / (a * math::SQRT_3);
        let u = x / a - v / 2.0;
        if u.abs() > 4.0e18 || v.abs() > 4.0e18 {
            return None;
        }
        let u0 = math::floor(u);
        let v0 = math::floor(v);
        let mut best: Option<(i64, i64)> = None;
        let mut best_d2 = f64::INFINITY;
        // Candidates in lexicographic order; strict improvement keeps the
        // first (lexicographically smallest) on ties.
        for du in 0..=1i64 {
            for dv in 0..=1i64 {
                let i = u0 as i64 + du;
                let j = v0 as i64 + dv;
                let (rx, ry) = self.dequantize(i, j);
                let d2 = (x - rx) * (x - rx) + (y - ry) * (y - ry);
                if d2 < best_d2 {
                    best_d2 = d2;
                    best = Some((i, j));
                }
            }
        }
        best
    }

    /// Quantize and also return the reconstruction and its Euclidean
    /// error, which is at most [`A2Quantizer::max_error`].
    pub fn quantize_with_error(&self, x: f64, y: f64) -> Option<A2Quantized> {
        let (i, j) = self.quantize(x, y)?;
        let (rx, ry) = self.dequantize(i, j);
        let err = math::sqrt((x - rx) * (x - rx) + (y - ry) * (y - ry));
        Some(((i, j), (rx, ry), err))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn unit(&mut self) -> f64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            (self.0 % 1_000_000) as f64 / 1_000_000.0
        }
    }

    #[test]
    fn quantizer_1d_error_bound_and_ties() {
        let q = Quantizer1D::new(0.3, 0.1).unwrap();
        let mut rng = Rng(42);
        for _ in 0..20_000 {
            let x = (rng.unit() - 0.5) * 100.0;
            let k = q.quantize(x).unwrap();
            let err = (x - q.dequantize(k)).abs();
            assert!(err <= q.max_error() + 1e-12, "x {x} err {err}");
        }
        // Ties away from zero, exactly.
        let q = Quantizer1D::new(1.0, 0.0).unwrap();
        assert_eq!(q.quantize(0.5), Some(1));
        assert_eq!(q.quantize(-0.5), Some(-1));
        assert_eq!(q.quantize(2.5), Some(3));
        assert_eq!(q.quantize(f64::NAN), None);
        assert_eq!(q.quantize(1.0e30), None);
    }

    #[test]
    fn range_quantizer_gates_instead_of_clamping() {
        let q = RangeQuantizer::new(0.2, 12.0, 0.01).unwrap();
        assert_eq!(q.quantize(0.19), None); // blind zone
        assert_eq!(q.quantize(12.01), None); // beyond rated range
        assert_eq!(q.quantize(f64::NAN), None);
        let k = q.quantize(3.456).unwrap();
        assert!((q.dequantize(k) - 3.46).abs() < 1e-12);
        assert!(RangeQuantizer::new(1.0, 1.0, 0.1).is_err());
        assert!(RangeQuantizer::new(0.0, 1.0, 0.0).is_err());
    }

    #[test]
    fn a2_known_points() {
        let q = A2Quantizer::new(1.0).unwrap();
        assert_eq!(q.quantize(0.0, 0.0), Some((0, 0)));
        assert_eq!(q.quantize(1.0, 0.0), Some((1, 0)));
        // The (0,1) lattice point is (0.5, sqrt(3)/2).
        let (x, y) = q.dequantize(0, 1);
        assert!((x - 0.5).abs() < 1e-15 && (y - 0.8660254037844386).abs() < 1e-15);
        assert_eq!(q.quantize(0.5, 0.8660254037844386), Some((0, 1)));
        // Worked example from the README (a = 1): (3.2, 1.1) -> (3, 1).
        assert_eq!(q.quantize(3.2, 1.1), Some((3, 1)));
        let (_, (rx, ry), err) = q.quantize_with_error(3.2, 1.1).unwrap();
        assert!((rx - 3.5).abs() < 1e-12 && (ry - 0.8660254037844386).abs() < 1e-12);
        assert!((err - 0.38045250909178524).abs() < 1e-12);
    }

    #[test]
    fn a2_max_error_bound_holds_everywhere() {
        let q = A2Quantizer::new(0.7).unwrap();
        let bound = q.max_error();
        // Dense grid over several cells, including cell corners where the
        // covering radius is attained (centroid of a lattice triangle).
        let mut i = 0;
        while i <= 400 {
            let mut j = 0;
            while j <= 400 {
                let x = i as f64 * 0.011 - 2.2;
                let y = j as f64 * 0.011 - 2.2;
                let (_, _, err) = q.quantize_with_error(x, y).unwrap();
                assert!(err <= bound + 1e-12, "({x},{y}) err {err} > {bound}");
                j += 1;
            }
            i += 1;
        }
        // Triangle centroid attains the bound: distance a/sqrt(3).
        let q1 = A2Quantizer::new(1.0).unwrap();
        let (_, _, err) = q1
            .quantize_with_error(0.5, 0.2886751345948129) // centroid of (0,0),(1,0),(0.5,sqrt3/2)
            .unwrap();
        assert!((err - 0.5773502691896258).abs() < 1e-12);
    }

    #[test]
    fn a2_is_true_nearest_not_basis_rounding() {
        // Brute-force check against a wide neighbourhood of indices.
        let q = A2Quantizer::new(1.3).unwrap();
        let mut rng = Rng(0xdead_beef);
        for _ in 0..2_000 {
            let x = (rng.unit() - 0.5) * 20.0;
            let y = (rng.unit() - 0.5) * 20.0;
            let (bi, bj) = q.quantize(x, y).unwrap();
            let (rx, ry) = q.dequantize(bi, bj);
            let best = (x - rx) * (x - rx) + (y - ry) * (y - ry);
            for i in (bi - 3)..=(bi + 3) {
                for j in (bj - 3)..=(bj + 3) {
                    let (px, py) = q.dequantize(i, j);
                    let d2 = (x - px) * (x - px) + (y - py) * (y - py);
                    assert!(
                        best <= d2 + 1e-12,
                        "({x},{y}): ({bi},{bj}) beaten by ({i},{j})"
                    );
                }
            }
        }
    }

    #[test]
    fn a2_mse_matches_theory() {
        // Monte Carlo over a large region; empirical MSE should sit near
        // 5a^2/36. Deterministic seed, generous tolerance.
        let a = 2.0;
        let q = A2Quantizer::new(a).unwrap();
        let mut rng = Rng(0x0bad_c0de);
        let n = 60_000;
        let mut total = 0.0;
        for _ in 0..n {
            let x = rng.unit() * 50.0;
            let y = rng.unit() * 50.0;
            let (_, _, err) = q.quantize_with_error(x, y).unwrap();
            total += err * err;
        }
        let empirical = total / n as f64;
        let theory = q.mean_squared_error();
        assert!(
            (empirical - theory).abs() / theory < 0.03,
            "empirical {empirical} theory {theory}"
        );
        // And it beats a square lattice of equal density (cell area equal):
        // square MSE = area/6.
        let square_mse = q.cell_area() / 6.0;
        assert!(theory < square_mse);
        assert!((theory / square_mse - 0.96225).abs() < 0.001);
    }

    #[test]
    fn invalid_parameters() {
        assert!(Quantizer1D::new(0.0, 0.0).is_err());
        assert!(Quantizer1D::new(1.0, f64::INFINITY).is_err());
        assert!(A2Quantizer::new(-1.0).is_err());
        let q = A2Quantizer::new(1.0).unwrap();
        assert_eq!(q.quantize(f64::NAN, 0.0), None);
        assert_eq!(q.quantize(1.0e30, 0.0), None);
    }
}
