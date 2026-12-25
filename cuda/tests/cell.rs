//! 直接运行设备上的局部求解与收敛核对，不依赖整斑迭代能否到达门槛。
#![cfg(feature = "kernels")]

#[path = "../build_support.rs"]
mod build_support;

use build_support::{cuda_lib_dir, nvcc, run};
use std::{fs, path::Path, process};

#[test]
fn local_solve_and_correction_limits() {
    let binary =
        Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("cell_test-{}", process::id()));
    let mut compile = nvcc();
    if let Some(lib) = cuda_lib_dir() {
        compile.arg("-L").arg(lib);
    }
    compile.arg("kernels/cell_test.cu").arg("-o").arg(&binary);
    run(compile);
    run(process::Command::new(&binary));
    fs::remove_file(binary).unwrap();
}
