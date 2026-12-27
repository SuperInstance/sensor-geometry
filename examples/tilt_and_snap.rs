//! End-to-end sketch: exact tilt integration, snap sampling with a
//! budget, deadband transmission, and A2 quantization of planar returns.

use sensor_geometry::{
    A2Quantizer, DeadbandFilter, Rotor, SampleOutcome, SnapSampler, TiltIntegrator,
};

fn main() {
    // 1. Exact tilt: integrate a 3-4-5 step (53.13010235... degrees) and
    //    watch the denominator grow; rebase before the i128 horizon.
    let step = Rotor::new(3, 4, 5).unwrap();
    let mut tilt = TiltIntegrator::new();
    for _ in 0..10 {
        tilt.integrate(step).unwrap();
    }
    let o = tilt.orientation();
    println!(
        "after {} exact steps: rotor ({}, {}, {}), angle {:.6} deg",
        tilt.steps(),
        o.a(),
        o.b(),
        o.c(),
        o.angle_f64().to_degrees()
    );
    let err = tilt.rebase(100).unwrap();
    println!(
        "rebased: introduced {err:.3e} rad, denominator now {}",
        tilt.orientation().c()
    );

    // 2. Snap sampling a slowly rising signal with boundary noise.
    let mut sampler = SnapSampler::new(0.5, 0.05, 40).unwrap();
    let mut filter = DeadbandFilter::absolute(0.4).unwrap();
    let mut transmitted = 0;
    for i in 0..40 {
        let t = i as f64 * 0.25;
        let value = 0.3 * t + if i % 2 == 0 { 0.03 } else { -0.03 };
        if let SampleOutcome::Snapped(event) = sampler.observe(value) {
            println!(
                "t={t:5.2}s snap to level {} (reconstructed {:.2}), budget left {}",
                event.to_level,
                sampler.reconstructed().unwrap(),
                event.samples_remaining
            );
            if filter.push(sampler.reconstructed().unwrap()).is_some() {
                transmitted += 1;
            }
        }
        if let Some(hint) = sampler.next_sample_hint(value, 0.3) {
            if i % 10 == 0 {
                println!("        next-sample hint at t={t:.2}s: {hint:.2}s");
            }
        }
    }
    println!(
        "sampler: {} spent, {} events; deadband transmitted {}",
        sampler.samples_spent(),
        sampler.events(),
        transmitted
    );

    // 3. Planar returns onto the Eisenstein lattice.
    let q = A2Quantizer::new(0.1).unwrap();
    for (x, y) in [(0.32, 0.11), (1.04, -0.57), (-0.23, 0.88)] {
        let ((i, j), (rx, ry), err) = q.quantize_with_error(x, y).unwrap();
        println!(
            "return ({x:.2}, {y:.2}) -> cell ({i}, {j}) = ({rx:.3}, {ry:.3}), err {err:.4} (max {:.4})",
            q.max_error()
        );
    }
}
