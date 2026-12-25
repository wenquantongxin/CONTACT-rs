//! 构建设备库与编译独立 CUDA 测试使用同一套工具和浮点选项。
use std::{env, path::PathBuf, process::Command};

pub fn nvcc() -> Command {
    let mut compile = Command::new(env::var("NVCC").unwrap_or_else(|_| "nvcc".into()));
    compile
        .args(["-O3", "--fmad=false", "-std=c++17", "-Xcompiler", "-fPIC"])
        .args(env::var("CUDAFLAGS").unwrap_or_default().split_whitespace());
    compile
}

pub fn cuda_lib_dir() -> Option<PathBuf> {
    env::var_os("CUDA_HOME").map(|home| PathBuf::from(home).join("lib64"))
}

pub fn run(mut command: Command) {
    let status = command
        .status()
        .unwrap_or_else(|error| panic!("{command:?}：{error}"));
    assert!(status.success(), "{command:?} 失败");
}
