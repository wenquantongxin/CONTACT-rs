# 求解记录

一次运行里交给[按型面标记求解一侧车轮](WHEEL_RAIL_MARKERS.md)入口的各次调用，可以记进一个文本文件：建立模型所需的一切、每次调用的各车轮输入，以及这次调用实际用掉的工作量。它有两个用处：

- 读出原运行做了多少工作：法向与切向各解了多少次、迭代了多少、有多少法向解取自缓存、设备接下和留下了多少问题；
- 把其中的问题拿出来独立重放，换一种求解方式比较。

写下的设置、点列和各车轮的输入都能逐位读回。逐位读回的是输入，重放的结果与原运行一致到什么程度，另取决于求解方式，见第 6 节。源码在 [`src/wheelrail/solve/record.rs`](../../src/wheelrail/solve/record.rs)，C 接口在 [`ffi/include/contact_rs.h`](../../ffi/include/contact_rs.h)。

## 1. 记录了什么

**头部**（`RecordHeader`）：

- 模型设置 `MarkerSettings` 的各项；
- 摩擦的取法：常数，或整斑下降摩擦律的 $A$、$B$；
- 钢轨与车轮进入型面处理之前的点列 $(y,z)$（m）；
- 原运行里一个工作区保留的网格数、各工作区合用的法向解数，以及载荷是否交给批设备。后三项不影响模型，只说明原运行怎样求解，重放时可以照用。

`RecordHeader::model` 由头部重建模型，与 C 接口建立模型用的是同一段型面构造。型面处理的其他取法和工作区的切向算法不在记录里：自行构造型面或改了切向算法的运行，这份记录重建不出来。

**每一项**（`RecordedCall`）：

- 一个类别，是记录它的一方自己取的一个词，不含空白；
- 它在原运行里怎样求解（`Route`）：各车轮在主机上逐个求解的一次调用，成批交给批设备的一次调用，或者只有输入；
- 各车轮：侧别、钢轨标记、车轮标记、速度、角速度；
- 这次调用的工作量 `CallWork`：参与的各工作区统计之和，连同批设备的处置计数。

只有输入的一项不对应一次求解调用，工作量各数为零。它用来留下某一时刻的输入，那一时刻的解在原运行里可能取自更早的求解。

工作量是原运行里当时数下的。它不能靠重放推出来：法向解是否取自缓存，取决于此前存下过什么、几条线程怎样交错，设备接下的法向问题还不经过这份缓存。

## 2. 工作量各数

工作区统计 `WorkspaceStats`，一个工作区自己数：

| 名称 | 含义 |
|---|---|
| `matrix_builds`、`matrix_hits` | 构造的弹性影响矩阵数，与沿用已有矩阵的次数 |
| `normal_solves`、`normal_hits` | 实际求解的法向问题数，与直接取用已收敛法向解的次数 |
| `normal_iterations` | 实际执行的 NormCG 迭代总数 |
| `normal_unconverged`、`tangential_unconverged` | 未收敛的法向、切向求解数 |
| `tangential_solves` | 切向求解数，主机上的和设备给出的都算；接触区为空的不算 |
| `steady_gs_sweeps`、`convex_gs_sweeps` | 主机上 SteadyGS、ConvexGS 被采用的扫描总数；GDsteady 一轮停滞后由 SteadyGS 接手的扫描也在内 |
| `device_normal_offers`、`device_normal_solved` | 交给批设备的法向问题数，与其中由设备给出解的个数 |
| `device_tangential_offers`、`device_tangential_solved` | 切向问题的同样两个数 |
| `gd_*` | 主机上 GDsteady 的统计 `GdStats`：启动次数、梯度迭代数、算子应用次数、回退次数等 |

交给设备而没有得到解的问题随后在主机上求解，它们的迭代照常计入上面各数。

批设备的处置 `DeviceWork`，设备自己数，文件里各名称以 `on_device_` 开头：

| 名称 | 含义 |
|---|---|
| `normal_declined`、`tangential_declined` | 没有接下的问题数 |
| `normal_solved`、`normal_iterations` | 给出解的法向问题数，与这些解的迭代总数 |
| `tangential_solved`、`tangential_iterations` | 给出解的切向问题数，与这些解的内层迭代总数 |
| `tangential_returned`、`tangential_returned_iterations` | 接下之后解不下去、交回主机的切向问题数，与交回前已用的内层迭代总数 |

不计数的设备各数为零。CUDA 设备计数；“没有接下”包括进不了它的核的问题，范围见 [GPU_SOLVERS.md](GPU_SOLVERS.md)。它的内层迭代数是核里完成一次更新才加一的步数，停在线搜索里的那一步不在内；主机上 GDsteady 的 `gd_iterations` 数的是启动的迭代，两者不能直接相比。

## 3. 文件格式

文本文件，每行以一个词开头，各项以空白分隔。以 `#` 开头的行是注释。

```text
contact-rs solve record 1
# SI units; a marker is its origin and the columns of its rotation
settings <名义半径> <弹性模量> <泊松比> <摩擦系数> <纵向步长> <横向步长> <容差> <内层上限> <外层上限> <单元数上限>
friction constant                  或  friction exponential <A> <B>
origin <网格容量> <法向解容量> <host 或 device>
work <31 个名称，即第 2 节各数的次序>
rail <点数> <y z y z ...>
wheel <点数> <y z y z ...>
call <类别> <host、device 或 inputs> <车轮数> <31 个工作量> {<L 或 R> <30 个数>} ...
```

- 单位是 SI，与入口相同。
- 一个车轮的 30 个数依次是：钢轨标记的原点和旋转矩阵的三列，车轮标记的原点和旋转矩阵的三列，速度，角速度。
- 浮点数写成能逐位读回的最短十进制，负零带符号。
- `work` 一行列出各工作量的名称。读的一方只认与自己相同的一组名称。
- `call` 一行的第二项是它怎样求解：`host` 是主机上逐轮的一次调用，`device` 是成批交给批设备的一次调用，`inputs` 是只有输入的一项。
- 各项按写出的先后排列。几条线程同时追加时，这个次序是各行写出的次序，不必是各次求解开始或结束的次序。

## 4. 写与读

```rust
let recorder = SolveRecorder::create(path, &header)?;
recorder.append(&RecordedCall {
    kind: "loads".to_string(),
    route: Route::Host,
    wheels,
    work: CallWork::of(stats, device_work),
})?;
recorder.finish()?;

let (header, calls) = read_record(path)?;
let model = header.model()?;
```

`SolveRecorder` 可以由几条线程共用：一行在调用线程里拼好，只在写出时持锁，不跨过求解。`finish` 写出缓冲并关闭文件。

一次调用的工作量取它前后的差：求解之前把参与的工作区和设备的计数清零（`ContactWorkspace::reset_stats`、`BatchDevice::reset_work`），求解之后读出。清零只动计数，不动缓存和算子。

C 接口有对应的四个函数：`contact_rs_record_create`、`contact_rs_work_clear`、`contact_rs_record_append`、`contact_rs_record_finish`，见头文件。追加时给了设备的记作成批交给设备的调用，没给设备的记作主机上的调用，工作区和设备都不给的只记输入。

## 5. 输入与此前各项相比

`seen_before` 逐项、逐个车轮给出它的输入与此前各项的车轮的关系：

| 结果 | 含义 |
|---|---|
| `Same` | 此前有一个车轮，侧别、两个标记、速度和角速度都与它逐位相同 |
| `SameMarkers` | 没有全同的，但有一个侧别和两个标记与它逐位相同：只有速度或角速度不同 |
| `New` | 此前没有侧别和两个标记都与它相同的车轮 |

接触搜索和法向问题只取决于侧别和放置。侧别和两个标记逐位相同时，几何与法向问题保持不变，速度改变的是切向问题的运动学量和按滑动速度取定的摩擦系数。所以 `SameMarkers` 的车轮与那个车轮有相同的法向问题，差别只在切向。

这是由输入本身作出的判断，不知道调用方把哪两项看作一对。同一项里的车轮互不相比。

## 6. 重放的例子程序

[`ffi/examples/replay_record.rs`](../../ffi/examples/replay_record.rs)：

```sh
cargo run --release -p contact-rs-ffi --example replay_record -- 记录文件 [replay | replay-on-host]
```

- 只给文件：读出原运行的工作量，按类别汇总，只有输入的各项另列个数；再按第 5 节给出各类别里三种车轮的个数，单轮调用另分类汇总工作量。不求解，也不建立设备。
- `replay`：照各项所记的求解方式重放。成批交给批设备的仍交给设备，要求带 `cuda` 特性构建；主机上的仍在主机上；只有输入的各项按头部所记载荷的求解方式。
- `replay-on-host`：全部在主机上重放。

单轮调用分五类汇总：输入全同的；标记是新的；只有速度不同的再按这次调用的法向问题分成三类，即全部取用旧解（有命中、没有求解）、有重新求解的、没有法向问题的。只有速度不同而全部取用旧解的那一类，它的切向工作量就是在同一个法向问题上只改速度所花的。

重放用记录里的两个容量和工作区默认的切向算法，各项按文件里的次序。类别里第一个冒号之后的部分只当作标注，汇总时不分。重放的统计与原运行的分开给出：缓存的命中随求解次序和求解方式而变，两者不必相同。

重放的结果与原运行一致到什么程度，分三层：

- 写下的有限浮点输入和设置逐位读回；
- 原运行经 C 接口建立模型、在主机上以默认的切向算法求解时，主机上的重放在验收中与当时返回的接触斑逐位相同；
- 在 CUDA 设备上的重放，一致的程度不超出 [GPU_SOLVERS.md](GPU_SOLVERS.md) 对设备求解的验收范围。

## 7. 验收

- 写下再读回，设置、点列、各车轮的输入逐位相同，各项的类别、求解方式和工作量相同；负零、极小的数和不能写成有限小数的数原样回来。
- 由读回的头部重建的模型，在主机上把各次调用重放成与当时相同的接触斑，逐位相同。
- 同一工作区里接着再解同一个车轮，记下的是法向命中、没有法向求解，切向求解数和扫描数与第一次相同。
- GDsteady 一轮停滞、由 SteadyGS 接手时，记下的 SteadyGS 扫描数等于迭代记录里的扫描数。
- CUDA 设备上的切向迭代停滞而交回主机时，设备记下一次交回和交回前的迭代数，主机的扫描照常计入，这个切向问题只算一次。
- 成批求解时，各工作区数下的交出数与设备收到的问题数相符；设备不接每隔一个的法向问题时，给出解的个数减半。
- 经 C 接口记下的调用，读回后在主机上重放，与 C 接口当时返回的各斑逐位相同；不给工作区和设备时记下的是只有输入的一项。
- 类别为空或含空白时不写入；文件的标题、条目个数或名称不符时，读的一方指出所在的行。
