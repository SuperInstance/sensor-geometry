# sensor-geometry

[![crates.io](https://img.shields.io/crates/v/sensor-geometry.svg)](https://crates.io/crates/sensor-geometry)
[![docs.rs](https://docs.rs/sensor-geometry/badge.svg)](https://docs.rs/sensor-geometry)
[![CI](https://github.com/SuperInstance/sensor-geometry/actions/workflows/ci.yml/badge.svg)](https://github.com/SuperInstance/sensor-geometry/actions/workflows/ci.yml)

Geometry for sensor drivers: exact orientation, snap sampling, deadband
filtering, and lattice quantization. `no_std`, zero dependencies, MIT.

## Thesis

Sensor code usually treats geometry as approximate float bookkeeping:
quaternions renormalized after drift, thresholds that chatter, uniform
sampling that spends its budget whether or not anything happened, range
returns rounded to whatever grid was handy. Each of those is a place
where error enters silently and compounds.

This crate takes the opposite position: **make every error exact,
bounded, or explicitly accounted.**

- Orientation is a *rational* rotation composed in exact integer
  arithmetic. Its norm is 1 by construction. It cannot drift.
- Sampling is *level-crossing*: the signal is watched against lattice
  thresholds and reported when it snaps to a new level. Time is a
  dimension — *when* the crossing happens carries the information — and
  finding the snap is sampling at the right time. A proximity-to-boundary
  hint says when to spend the next sample, and every sample is accounted
  against a budget.
- Transmission is *send-on-delta* with exact threshold semantics: the
  receiver's copy is provably within one threshold of the truth, and
  noise inside the band can never chatter.
- Quantization uses the *optimal* 2D lattice (Eisenstein/A2, hexagonal)
  for planar returns, with worst-case and mean-squared error stated as
  theorems and checked as tests.

## Exact orientation: Pythagorean rational rotors

A `Rotor` is a unit complex number

```text
r = (a + bi) / c,    a² + b² = c²,    c > 0,    gcd(|a|, |b|, c) = 1
```

so `cos θ = a/c` and `sin θ = b/c` are exact rationals. Composition is
Gaussian-integer multiplication followed by gcd reduction:

```text
(a₁ + b₁i)/c₁ · (a₂ + b₂i)/c₂
    = ((a₁a₂ − b₁b₂) + (a₁b₂ + b₁a₂)i) / (c₁c₂),   then divide by gcd
```

Every rational rotor arises from the Weierstrass half-angle substitution:
for `t = tan(θ/2) = p/q`,

```text
cos θ = (q² − p²)/(q² + p²),    sin θ = 2pq/(q² + p²)
```

which is `Rotor::from_half_angle_ratio(p, q)`. Going the other way,
`Rotor::from_angle_approx(θ, max_denominator)` approximates `tan(θ/2)` by
a continued-fraction convergent — a best rational approximation, in the
sense that no fraction with a smaller denominator lies closer — and
returns the exact rotor for that ratio.

### Worked example

The 3-4-5 rotor has `cos θ = 0.6`, `sin θ = 0.8`,
`θ = atan2(4, 3) ≈ 53.13010235°`. Composing it with itself:

```text
((3 + 4i)/5)² = (−7 + 24i)/25,    angle ≈ 106.26020471°
```

exactly — `−7² + 24² = 25²`. Composing with its inverse `(3 − 4i)/5`
gives `(25 + 0i)/25`, which gcd-reduces to the identity `(1, 0, 1)`.
A float quaternion integrated through the same steps gives back
*approximately* the identity, with an error that depends on the path.
The rotor gives back the identity, period.

### The exactness horizon, and rebasing

Exactness is not free: denominators multiply under composition. The
3-4-5 rotor raised to the `n`th power has irreducible denominator `5ⁿ`;
`5⁵⁴` fits in `i128` and `5⁵⁵` does not, so 54 exact steps is the
horizon for that step size (smaller steps, with larger denominators,
reach it sooner). Overflow is reported as `Error::Overflow` with state
unchanged — never wrapped, never silent.

`TiltIntegrator::rebase(max_denominator)` crosses the horizon: it
replaces the orientation by a bounded-denominator approximation of its
current angle and **returns the angular error it introduced**. Total
orientation error is then an auditable sum of reported rebase errors,
instead of unmeasured drift. That is the design bargain of the whole
crate in miniature.

## Snap sampling: level crossings on a lattice

`SnapSampler` holds a level `k` (reconstructed value `kΔ`, spacing `Δ`)
and reports an event only when the signal snaps to a different level.
Thresholds sit halfway between lattice points, widened by hysteresis
`h` (a Schmitt trigger):

```text
cross up from k:    value ≥ (k + ½)Δ + h
cross down from k:  value ≤ (k − ½)Δ − h        0 ≤ h < Δ/2
```

The up and down bands overlap, and the overlap is the point: inside it,
the level depends on history, so noise of amplitude less than `h`
around a boundary cannot flip the level back and forth. Chatter is not
filtered after the fact; it is geometrically impossible. Every accepted
observation is within `Δ/2 + h` of the reconstructed value.

Each observation spends one unit of a finite **budget**, accounted
exactly (`samples_spent`, `samples_remaining`, per-event receipts).
Exhaustion is an explicit outcome, not a silent stop, and rejected
(non-finite) input spends nothing.

Because crossings are the events that matter, *when* to sample matters
as much as *what* the sample says. `next_sample_hint(value, rate)`
extrapolates linearly from the current value at an estimated rate and
returns the time until the signal reaches the boundary it is heading
for: sample late when far from a boundary, soon when close.

### Worked example

`Δ = 1.0`, `h = 0.1`, holding level 0. The up-threshold is `0.6`, the
down-threshold `−0.6`. A signal oscillating between `0.41` and `0.59`
crosses the naive `0.5` boundary forever and produces **zero** events.
At value `0.2` rising at `0.4/s`, the hint is `(0.6 − 0.2)/0.4 = 1.0 s` —
spend the next sample in one second, when the snap is due, not on a
fixed clock.

## Deadband: send-on-delta with exact semantics

`DeadbandFilter` transmits a value iff it is the first finite value or

```text
|v − last_sent| ≥ abs + rel · |last_sent|
```

Equality sends; strictly inside is suppressed. The comparison is always
against the last *transmitted* value — what the receiver holds — never
against the previous reading. Two consequences are theorems, and both
are tested:

- **No chatter / bounded staleness.** The receiver's copy is within one
  threshold of every accepted reading, and oscillation inside the band
  sends nothing, forever.
- **Drift is never lost.** Slow movement accumulates against
  `last_sent` until it crosses the threshold. (Comparing against the
  previous reading instead would suppress a ramp of small steps
  indefinitely — the classic send-on-delta bug.) Consecutive sends
  differ by at least the threshold, so a monotone signal spanning range
  `R` sends at most `R/threshold + 1` times.

## Lattice quantization of range returns

**1D.** `Quantizer1D` rounds to a multiple of `step` (ties away from
zero): max error `step/2`, MSE `step²/12` for uniform input. A 1 cm step
means never worse than 5 mm, RMS ≈ 2.89 mm. `RangeQuantizer` adds the
sensor's rated range `[min, max]` and *rejects* returns outside it —
blind zone and no-return are facts, and clamping them to the rail would
be a lie about where the surface is.

**2D.** `A2Quantizer` rounds planar returns to the Eisenstein lattice

```text
points:  a · (i + j/2,  j√3/2),    i, j ∈ ℤ
```

the hexagonal A2 lattice: six nearest neighbours at distance `a`,
hexagonal Voronoi cells. Quantization finds the true nearest lattice
point (four candidate cells), not naive rounding in basis coordinates,
which would give parallelogram cells and a worse worst case.

| quantity | A2 (hexagonal) | square, same spacing `a` |
|---|---|---|
| max error (covering radius) | `a/√3 ≈ 0.577a` | `a/√2 ≈ 0.707a` |
| cell area | `(√3/2)a² ≈ 0.866a²` | `a²` |
| MSE (uniform input) | `5a²/36 ≈ 0.139a²` | `a²/6 ≈ 0.167a²` |

At *equal point density* the A2 MSE is a factor `5/(3√3) ≈ 0.962`
(≈0.17 dB) below the square lattice's — the normalized second moment
`5/(36√3)` is the 2D lattice optimum. Small, real, and free.

### Worked example

With `a = 1`, the return `(3.2, 1.1)` quantizes to cell `(3, 1)`,
reconstructing to `(3.5, 0.866025…)`, error `≈ 0.3805 ≤ 1/√3 ≈ 0.5774`.
The bound is attained at triangle centroids, e.g. `(0.5, √3/6)` is
exactly `1/√3` from its three nearest lattice points. With `a = 0.1 m`:
worst-case error 5.77 cm, RMS error `√5·a/6 ≈ 3.73 cm`.

## Usage

```rust
use sensor_geometry::{A2Quantizer, DeadbandFilter, Rotor, SnapSampler, SampleOutcome, TiltIntegrator};

// Exact tilt integration.
let step = Rotor::new(3, 4, 5).unwrap();
let mut tilt = TiltIntegrator::new();
tilt.integrate(step).unwrap();
assert_eq!(tilt.orientation().angle_f64(), step.angle_f64());

// Snap sampling with budget + hint.
let mut sampler = SnapSampler::new(0.1, 0.02, 1_000).unwrap();
assert!(matches!(sampler.observe(1.0), SampleOutcome::Snapped(_)));
let hint = sampler.next_sample_hint(1.0, 0.05); // seconds to boundary

// Send-on-delta.
let mut filter = DeadbandFilter::absolute(0.05).unwrap();
assert_eq!(filter.push(2.0), Some(2.0));
assert_eq!(filter.push(2.03), None);

// Planar return quantization.
let q = A2Quantizer::new(0.1).unwrap();
let ((i, j), (x, y), err) = q.quantize_with_error(0.32, 0.11).unwrap();
assert!(err <= q.max_error());
```

See `examples/tilt_and_snap.rs` for an end-to-end sketch.

## Honest limitations

- **2D orientation only.** Rotors are planar rotations. There is no 3D
  (quaternion) analogue here; rational points on S³ exist, but that is
  a different crate's work.
- **Finite exactness horizon.** Denominators grow multiplicatively;
  long integrations must rebase, paying a small reported error each
  time. If your step angles are tiny and your runs are long, you will
  rebase often — the error accounting stays honest, but exactness
  becomes a per-block property, not a whole-run one.
- **Sampler and quantizers take `f64` inputs.** Their thresholds and
  bounds are exact statements about those `f64` values, not about the
  physical signal before digitization.
- **The hint assumes linear motion.** It is a scheduling suggestion
  under an estimated rate, not a guarantee; clamp it to sane
  `[min, max]` intervals in real drivers. Hysteresis also delays
  detection: a crossing is reported `h/rate` late by design — that
  delay is the price of chatter immunity.
- **Deadband staleness is bounded in value, not in time.** A signal
  that stops inside the band is never re-sent. Pair with a heartbeat if
  the receiver needs liveness.
- **The A2 advantage is ~0.17 dB.** Worth taking when free; not a
  reason to re-architect a pipeline around.
- Internal `f64` helpers (`sqrt`, `atan2`, rounding) target ~1 ulp in
  the ranges used and are tested against `std`; angle reduction loses
  precision for very large inputs, as any `f64` method does.

## Interconnections

Part of a family of exact-arithmetic crates, designed to compose:

- **pythagorean-exact** — the exact-triple arithmetic substrate that
  `Rotor`'s invariants (`a² + b² = c²`, gcd reduction) are instances of.
- **conservation-core** — invariants conserved exactly rather than
  approximately; a rotor's unit norm is the orientation instance.
- **coboundary-core** — level crossings as boundary events between
  cells: a snap is the signal crossing from one lattice cell's domain
  to the next, hysteresis and all.
- **entropy-codec** — quantized indices, snap events, and deadband
  transmissions are the symbol stream; fewer, better-chosen symbols
  (snap instead of clock, delta instead of raw) is where the entropy
  savings are made before coding begins.

## License

MIT.
