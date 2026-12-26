# CONTACT-rs

[中文说明](README.zh-CN.md)

CONTACT-rs is an independent Rust port of [CONTACT](https://github.com/eve70a/CONTACT), Vtech CMCC's program for three-dimensional frictional rolling and sliding contact, with a focus on wheel–rail contact. The port follows the Fortran code closely, one numerical kernel at a time. Every kernel in the table below is verified against the compiled Fortran library and, where possible, against independent references such as high-precision mpmath values and analytical solutions.

Version 0.1 contains the single-patch solvers and the wheel–rail module listed below, and the interfaces and solution methods added on top of them for multibody programs. The API will keep evolving as more of CONTACT is ported.

## What is ported

| Area | Contents | Checked against |
|---|---|---|
| Hertz theory | 3D Hertzian solution for given curvatures, ellipticity or semi-axes; elliptic integrals | Fortran library; mpmath |
| Influence coefficients | Elastic half-space, piecewise-constant elements | Fortran library; mpmath quadrature |
| Normal contact | NormCG with FFT preconditioner; initial contact estimate (eldiv0) | Fortran library |
| Tangential contact | Shift problems (TangCG); steady rolling in 2D and 3D: SteadyGS by default, ConvexGS where the contact reaches the trailing edge of the grid, and GDsteady, a gradient descent solver for fine grids and GPUs | Fortran library; Kalker's coefficients |
| FFT convolution | Self-written FFT for the influence matrix products | Direct summation; Fortran library |
| Single contact patch (module 3) | Explicit grid or Hertzian potential contact; prescribed force or penetration; forces, tractions, slip, areas, maximum tractions, wear quantities | Fortran library |
| Wheel–rail contact (module 1) | SIMPACK profile files and splines; wheelset placement; contact search; planar contact patches including combined sub-patches; creepages; total forces; iteration on the wheelset height for a prescribed vertical force | Fortran library on 166 wheelset states; official Manchester benchmark outputs |

Next to be ported: continuation between cases, transient rolling, and prescribed tangential forces.

## Beyond the ported core

The following stands on the kernels of the table above and leaves them unchanged; it is described in [docs/extensions](docs/extensions/) (in Chinese). Its reference is the verified solvers on the host; the GPU version of GDsteady is also compared with the Fortran library directly.

| Item | What it does | Checked against |
|---|---|---|
| One wheel from profile markers | A multibody program gives the position and orientation of the rail and wheel profiles in space and the rigid motion of the wheel, and gets back the force and moment of every contact patch on the wheel; the ported contact search and patch solves are reused. The friction coefficient is constant, or one for each patch that falls with its sliding speed | The module 1 entry for a given position; with falling friction, the same model at the constant coefficient of each patch, bit for bit |
| C interface | A header and a shared library for that entry, with observations and the pressure and tractions over the patches | The direct call into the library, bit for bit |
| Batched solves | The normal and tangential problems of a set of wheels go to a device in batches | Solving wheel by wheel, bit for bit, where the device solves on the host with the same tangential algorithm |
| Solvers on CUDA | NormCG and GDsteady on a GPU, solving in batches; optional | GDsteady against the Fortran library; both against the same method on the host; whole wheels against SteadyGS |
| Solve records | The solve calls of a run are written to a text file with the work each took, and can be solved again elsewhere | The inputs written, read back bit for bit; replayed on the host, the patches the C interface returned, bit for bit |

On 41 runs, wheel–rail patches included, GDsteady on the GPU finds the same stick and slip areas as the compiled Fortran library, with the same number of iterations in 39 of them, and the tractions typically agree to 1e-14 relative. The [GDsteady dossier](docs/migration/dossiers/gdsteady.md) (in Chinese) has the evidence.

## Verification

Every kernel listed under “What is ported” has a specification, an independent acceptance test and a verification dossier in [docs/migration](docs/migration/). The reference is the compiled Fortran library: where the compiler changed the arithmetic of the Fortran source, CONTACT-rs follows the binary. Highlights:

- **Elliptic integrals** agree with the Fortran library to 4 ulp and with 50-digit mpmath values to 1 ulp.
- **Influence coefficients** agree with the Fortran library to 1.3e-13 of the coefficient peak (32,112 coefficients on 13 grids).
- **NormCG, TangCG, SteadyGS and ConvexGS** reproduce the library's contact and slip areas element by element in the reference cases used for comparison. Relative differences in pressures and tractions are typically around 1e-13. The larger differences in these cases stay below 1e-8. They occur on ill-conditioned inputs and in a ConvexGS case where the library stops before the slipping elements have converged.
- **GDsteady** on the host ends with the library's stick and slip areas in all 43 runs and takes the same number of iterations in 42 of them. In 38 runs, GDsteady needed no other solver and input perturbations had little effect on tractions. One run reached its iteration limit. The counts of sticking and slipping elements matched in all 2,634 steps with updates large enough to compare against the library log. The version for GPUs is compared through its solutions and iteration counts. In a few kinds of problems the Fortran solver stops at a wrong solution without a message. The port adds a check at convergence and solves the problems that fail it with SteadyGS; all seven such problems of the reference data are solved correctly.
- **Wheel–rail module 1**, on 166 wheelset states:
  - the contact patches, element partitions, solver iteration counts and all 737 iterates of the wheelset height iteration are the same as the library's;
  - the final wheelset height agrees to 7.4e-13 mm;
  - all 42 cases of CONTACT's Manchester benchmark example (mbench_a22) reproduce the official reference output to print precision.
- **Findings in the Fortran code**: the [ledger](docs/migration/LEDGER.md) records 68 entries, among them latent bugs and robustness issues, accuracy and hygiene notes, and the places where the compiled binary differs from its source.

**Accuracy of steady rolling.** The wheel–rail patches from vehicle simulations were checked on grids with equal spacing in both directions. On cells much narrower laterally than longitudinally, small force differences can coexist with larger local traction errors. For local tractions, prefer SteadyGS if the trailing column is free of contact, or try a tighter tolerance such as `eps = 1e-6` and check convergence. The check at convergence limits an estimate of the force error; the error itself can be slightly larger. For peak reference tractions below 1e-6 MPa, compare absolute errors. See [L-065 to L-068](docs/migration/LEDGER.md) and the [four regression cases](tests/rolling_limits.rs).

The tests run on small data subsets in `tests/data`. The full reference data sets are regenerated with the scripts in `tools/fortran_ref`, which need a local build of the Fortran library.

## Performance

- **FFT convolution**: on a 96 × 96 grid, the normal and shift solvers are 23 and 17 times faster than with direct summation.
- **Shift problems**: end to end they take 0.9 to 2.4 times as long as the Fortran library on 24 × 24 to 192 × 192 grids.
- **Steady rolling**: SteadyGS is about twice as fast as the Fortran library or better, for example 24 s against 62 s on a 192 × 192 grid at a tolerance of 1e-8 (one thread, [timings](docs/migration/dossiers/fft_convolution.md#23-计时运行)).
- **GDsteady**: for steady rolling with 24,000 contact elements (192 × 192 grid, tolerance 1e-5), it takes 2.3 s on one host thread with FFT convolution, against 13.6 s with SteadyGS; on an RTX 4090 D one patch takes 0.46 s, and 0.092 s per patch in a batch of 64 ([timings](docs/migration/dossiers/gdsteady.md#性能)).

## Example: the IAVSD 2011 paper, test case 2

[examples/paper_case2](examples/paper_case2/) reproduces the CONTACT side of test case 2 in

> E.A.H. Vollebregt, C. Weidemann, A. Kienberger, *Use of "CONTACT" in multi-body vehicle dynamics and profile wear simulation: initial results*, IAVSD 2011.

In this case a wheelset is moved laterally from the centre to flange contact while its yaw angle grows to 24 mrad. The paper compares SIMPACK's equivalent-elastic contact with FASTSIM against CONTACT, using a Hertzian and a non-Hertzian contact geometry.

CONTACT-rs takes the role that CONTACT has in the paper: it works on the results of the multibody simulation. The inputs are SIMPACK 2021x results for its RE_083 model, namely the wheelset states and, per contact patch, the normal force, the creepages and the equivalent ellipse. CONTACT-rs computes everything on the contact side, including the undeformed distances from the wheel and rail profiles.

On the 22 states, CONTACT-rs gives the same discrete results as the Fortran library, for both module 1 and the Hertzian patches.

![Normal forces, penetrations, contact positions and maximum pressures](docs/images/paper_case2_fig3.png)

![Creep forces](docs/images/paper_case2_fig5.png)

<details>
<summary>Contact patches, tractions and wear density</summary>

![Pressure distribution and contact patches](docs/images/paper_case2_fig4.png)

![Tangential tractions and wear density at y = 1 mm](docs/images/paper_case2_fig6.png)

</details>

The figures follow the paper's Figures 3 to 6: SIMPACK in black, CONTACT-rs Hertzian in red, CONTACT-rs non-Hertzian in green. Compared with readings from the published figures:

- the non-Hertzian penetrations, maximum pressures and creep forces agree within the reading accuracy at 19 to 21 of the 21 lateral positions, depending on the quantity; the largest deviations are at y = 5 mm, where SIMPACK switches between one and two contact patches;
- the contact patch shapes and the traction and wear patterns at y = 1 mm match the paper's;
- for the normal force at prescribed penetration (Figure 3, top left), the Hertzian results match the paper. The paper's non-Hertzian curve in that panel does not fit its own penetrations (top right) under one common geometry; CONTACT-rs uses one geometry for both and follows the top right panel.

Details are in [docs/migration/SIMPACK_COUPLING.md](docs/migration/SIMPACK_COUPLING.md), section 8.7.

Run it from the repository root (the plot script needs Python 3 with numpy and matplotlib):

```sh
cargo run --release --example paper_case2 -- out/paper_case2
python3 examples/paper_case2/plot.py out/paper_case2 --lang en
```

## Usage

The library is used from Rust as `contact_rs`. A single Hertzian contact patch in steady rolling ([examples/hertz_patch.rs](examples/hertz_patch.rs)):

```rust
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
        creepage: Creepage { cksi: 4.5e-4, ceta: 2.4e-3, cphi: 1.1e-4 },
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
    println!("pmax = {:.0} N/mm², contact area = {:.1} mm²", patch.pmax, patch.areas[0]);
    Ok(())
}
```

This prints `Fn = 80000 N, Fx = -4215 N, Fy = -23238 N` and `pmax = 622 N/mm², contact area = 193.7 mm²`. For wheel–rail contact from profiles and wheelset states, see `wheelrail::solve_vertical_force` and [examples/paper_case2/main.rs](examples/paper_case2/main.rs).

A patch is also returned when an iteration stops at its limit. `patch.normal_converged` and `patch.tangential_converged` say whether the tolerance was reached.

## Building and testing

A Rust toolchain for the 2021 edition is needed. In the repository root:

```sh
cargo build
cargo test
cargo doc --no-deps
```

The main crate has no dependencies outside the standard library. The acceptance tests read the data subsets in `tests/data`. Some of them accept environment variables that point to the full data sets; see the comments at the top of each file in `tests/`.

The workspace has two more members, built and tested along with `--workspace`:

- `ffi/` is the C interface. `make -C ffi install PREFIX=<prefix>` installs the header and the shared library below a prefix, and `make -C ffi installcheck PREFIX=<prefix>` builds and runs a C example on those two installed files alone; see [docs/extensions/C_INTERFACE.md](docs/extensions/C_INTERFACE.md).
- `cuda/` is the device on CUDA that solves in batches. Its kernels are compiled only with the feature `kernels`, which needs nvcc and cuFFT; the feature is off by default, so a machine without CUDA builds and tests the whole workspace as before. The C library with the device is built with `make -C ffi install CUDA=1`; see [docs/extensions/GPU_SOLVERS.md](docs/extensions/GPU_SOLVERS.md).

## Repository layout

| Path | Contents |
|---|---|
| `src/` | The library: `hertz`, `influence`, `fft`, `normal`, `tangential`, `module3` (single contact patch), `profile`, `spline`, `wheelrail` (module 1) |
| `ffi/` | The C interface: header, shared library, the Makefile that installs them, and a C example |
| `cuda/` | The device on CUDA that solves in batches, and its kernels |
| `tests/` | Acceptance tests and their data subsets |
| `examples/` | `hertz_patch` and the paper's test case 2 |
| `tools/fortran_ref/` | Generators of reference data from the Fortran library |
| `tools/oracle/` | Independent high-precision references (mpmath) |
| `tools/simpack/` | Scripts that exported the SIMPACK results |
| `docs/migration/` | Specifications, verification dossiers, a ledger of defects and divergences found in the Fortran code, and the verification method (in Chinese) |
| `docs/extensions/` | What lies beyond the ported core: the entry by profile markers, the C interface, batched solves, the solvers on a GPU (in Chinese) |

## License and attribution

CONTACT-rs is licensed under the [Apache License 2.0](LICENSE). It is an independent project, not affiliated with or endorsed by Vtech CMCC. The [NOTICE](NOTICE) file collects the attributions below.

- **CONTACT**: CONTACT-rs is a port of CONTACT, Copyright 1979–2026 Vtech CMCC, which is also licensed under the Apache License 2.0. Code comments refer to the Fortran routines and line numbers each part is derived from. The numerical behaviour follows the Fortran library, but the code is restructured and rewritten in Rust.
- **Test data**: includes the MBench rail and wheel profiles and the reference outputs distributed with CONTACT's examples, and results generated with the CONTACT library.
- **SIMPACK data**: the tables in `examples/paper_case2/data` were produced with SIMPACK 2021x for its example model RE_083. SIMPACK is a trademark of Dassault Systèmes.
