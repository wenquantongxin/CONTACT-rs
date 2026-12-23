//! 特性 `kernels` 打开时，用 nvcc 把 `kernels/dispatch.cu` 编成静态库并声明链接。
//!
//! 浮点收缩关闭，优化级别固定，结果才与核的验收记录一致。`NVCC` 指定编译器（缺省 `nvcc`），
//! `CUDAFLAGS` 给出随机器而定的参数，例如 `-arch=sm_89 -ccbin g++-11`；设了 `CUDA_HOME` 就到它的
//! `lib64` 里找 cuFFT 和运行时库。
use std::{env, path::PathBuf, process::Command};

fn main() {
    println!("cargo:rerun-if-changed=kernels");
    for name in ["NVCC", "CUDAFLAGS", "CUDA_HOME"] {
        println!("cargo:rerun-if-env-changed={name}");
    }
    if env::var_os("CARGO_FEATURE_KERNELS").is_none() {
        return;
    }
    let out = PathBuf::from(env::var_os("OUT_DIR").expect("Cargo 给出 OUT_DIR"));
    let object = out.join("dispatch.o");
    let mut compile = Command::new(env::var("NVCC").unwrap_or_else(|_| "nvcc".into()));
    compile
        .args(["-O3", "--fmad=false", "-std=c++17", "-Xcompiler", "-fPIC"])
        .args(env::var("CUDAFLAGS").unwrap_or_default().split_whitespace())
        .args(["-c", "kernels/dispatch.cu", "-o"])
        .arg(&object);
    run(compile);
    let library = out.join("libcontact_rs_cuda_kernels.a");
    // ar 往已有的库里追加，先去掉上一次构建留下的。
    let _ = std::fs::remove_file(&library);
    let mut archive = Command::new("ar");
    archive.arg("crs").arg(&library).arg(&object);
    run(archive);

    println!("cargo:rustc-link-search=native={}", out.display());
    println!("cargo:rustc-link-lib=static=contact_rs_cuda_kernels");
    if let Some(home) = env::var_os("CUDA_HOME") {
        let lib = PathBuf::from(home).join("lib64");
        println!("cargo:rustc-link-search=native={}", lib.display());
    }
    for library in ["cufft", "cudart", "stdc++"] {
        println!("cargo:rustc-link-lib=dylib={library}");
    }
}

fn run(mut command: Command) {
    let status = command
        .status()
        .unwrap_or_else(|error| panic!("{command:?}：{error}"));
    assert!(status.success(), "{command:?} 失败");
}
