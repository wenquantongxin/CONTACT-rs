# CONTACT-rs

CONTACT-rs 是一个处于起步阶段的 Rust 轮轨接触力学库。项目计划以现有 Fortran CONTACT 为数值对照，逐步实现和验证接触求解功能。首个预期使用方是 C++ 车辆动力学程序 OpenRailVehicleDynamics（ORVD），具体接入位置和调用接口待定。目前已实现三维 Hertz 点接触核（`contact_rs::hertz`），并与 Fortran 基线及独立的高精度参照完成了对照验收，证据见 [docs/migration/dossiers/hertz3d.md](docs/migration/dossiers/hertz3d.md)。其余求解器尚待实现，迁移进度见 [docs/migration/](docs/migration/README.md)。

## 本地开发

安装支持 Rust 2021 edition 的工具链，在仓库根目录运行以下命令。库在 Rust 代码中的名称为 `contact_rs`。

```sh
cargo build
cargo test
cargo doc --no-deps
```

库入口为 [src/lib.rs](src/lib.rs)。Cargo 默认将产物放在 `target/`。需要使用其他磁盘时，可在本机设置 `CARGO_TARGET_DIR`。

## 数值验证

Hertz 弹性接触是首个候选算例。固定材料和两个主曲率，把正法向载荷增至 8 倍，两个接触椭圆半轴应各增至 2 倍，压入量应增至 4 倍。这个关系可以独立检验 Rust 实现。与 Fortran 做差分时，双方使用相同的输入，记录单位、控制方式、求解容差及各输出量的误差。

可复现的最小算例和必要的测试代码应与实现一同维护。完整场数据、编译中间产物及探索性脚本放在仓库外的本地工作目录（文档中记为 `$CONTACT_WORK`）。

## 许可与来源

本项目自有代码采用 [Apache License 2.0](LICENSE)。引入或移植外部代码时，记录来源，保留适用的许可、署名和修改说明。Fortran 参考项目为 [eve70a/CONTACT](https://github.com/eve70a/CONTACT)。
