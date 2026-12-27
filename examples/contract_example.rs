// Compile-verified copy of the CONTRACT.md example.
fn main() {
    use sensor_geometry::Rotor;
    let step = Rotor::new(3, 4, 5).unwrap();
    let (x, y) = step.apply_f64(1.0, 0.0);
    println!(
        "({x:.3}, {y:.3}) angle {:.2} deg",
        step.angle_f64().to_degrees()
    );
}
