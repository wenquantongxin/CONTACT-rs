//! A single Hertzian contact patch in steady rolling (module 3), as shown in the README.
//!
//! Run with `cargo run --release --example hertz_patch`.
use contact_rs::module3::{
    solve_patch, Creepage, HertzGeometry, NormalControl, PatchProblem, PotentialContact,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // A Hertzian contact patch with semi-axes 6.6 mm × 9.3 mm and a normal force of 80 kN,
    // rolling at 2 m/s with prescribed creepages (CONTACT units: mm, N, s).
    let problem = PatchProblem {
        potential: PotentialContact::Hertz {
            geometry: HertzGeometry::SemiAxes { aa: 6.6, bb: 9.3 },
            mx: 60,
            my: 60,
            scale: 1.15,
        },
        control: NormalControl::Force(80_000.0),
        creepage: Creepage {
            cksi: 4.5e-4,
            ceta: 2.4e-3,
            cphi: 1.1e-4,
        },
        veloc: 2000.0,
        chi: 0.0,
        shear_modulus: 82_031.25,
        poisson: 0.28,
        fstat: 0.3,
        fkin: 0.3,
        maxgs: 999,
        maxin: 100,
        maxout: 1,
        eps: 1e-5,
    };
    let patch = solve_patch(&problem)?;
    let [fn_, fx, fy, _mz] = patch.contact_forces;
    println!("Fn = {fn_:.0} N, Fx = {fx:.0} N, Fy = {fy:.0} N");
    println!(
        "pmax = {:.0} N/mm², contact area = {:.1} mm²",
        patch.pmax, patch.areas[0]
    );
    Ok(())
}
