//! 读一份求解记录（`docs/extensions/SOLVE_RECORDS.md`），报告原运行的工作量，并可把各次调用
//! 按原次序重放一遍。
//!
//! ```sh
//! cargo run --release -p contact-rs-ffi --example replay_record -- \
//!     RECORD [replay | replay-on-host]
//! ```
//!
//! 只给文件时只读原运行的统计，不求解，也不建立设备。`replay` 照各项所记的求解方式重放：成批交给
//! 批设备的仍交给设备（要求带 `cuda` 特性构建），主机上的仍在主机上，只有输入的各项按头部所记
//! 载荷的求解方式；`replay-on-host` 全部在主机上。网格与法向解的保留容量取记录里的。类别里第一个
//! 冒号之后的部分只是标注，统计时不分。
use contact_rs::module3::{ContactWorkspace, SharedNormalCache};
use contact_rs::wheelrail::{
    read_record, seen_before, solve_at_markers, CallWork, RecordHeader, RecordedCall, Route, Seen,
};
use std::path::Path;
use std::time::Instant;

fn group(call: &RecordedCall) -> &str {
    call.kind.split(':').next().unwrap()
}

/// 各类别按首次出现的次序。
fn groups(calls: &[RecordedCall]) -> Vec<&str> {
    let mut names = Vec::new();
    for call in calls {
        if !names.contains(&group(call)) {
            names.push(group(call));
        }
    }
    names
}

fn print_work(title: &str, work: &CallWork) {
    println!("{title}");
    for (name, value) in work.named() {
        if value != 0 {
            println!("    {name} {value}");
        }
    }
}

/// 单轮调用按输入分的五类：只有速度不同的，再按这次调用的法向问题是取用旧解、重新求解还是没有。
const SINGLE: [&str; 5] = [
    "the same input",
    "other velocities only, every normal solution reused",
    "other velocities only, a normal problem solved",
    "other velocities only, no normal problem",
    "new markers",
];

fn single(seen: Seen, work: &CallWork) -> usize {
    let w = &work.workspace;
    match seen {
        Seen::Same => 0,
        Seen::SameMarkers if w.normal_solves > 0 => 2,
        Seen::SameMarkers if w.normal_hits > 0 => 1,
        Seen::SameMarkers => 3,
        Seen::New => 4,
    }
}

fn report_original(calls: &[RecordedCall]) {
    println!("== work of the recorded run");
    for name in groups(calls) {
        let (mut count, mut wheels, mut work) = (0, 0, CallWork::default());
        let mut inputs = [0; 2];
        for call in calls.iter().filter(|c| group(c) == name) {
            if call.route == Route::InputsOnly {
                inputs[0] += 1;
                inputs[1] += call.wheels.len();
            } else {
                count += 1;
                wheels += call.wheels.len();
                work.add(&call.work);
            }
        }
        if count != 0 {
            print_work(&format!("{name}: {count} calls, {wheels} wheels"), &work);
        }
        if inputs[0] != 0 {
            let [entries, wheels] = inputs;
            println!("{name}: {entries} entries of inputs only, {wheels} wheels");
        }
    }

    println!("== inputs against those of earlier entries");
    let seen = seen_before(calls);
    for name in groups(calls) {
        let mut wheels = [0; 3];
        let mut classes = [(0, CallWork::default()); 5];
        for (call, seen) in calls.iter().zip(&seen).filter(|(c, _)| group(c) == name) {
            for &s in seen {
                wheels[s as usize] += 1;
            }
            if let ([s], true) = (&seen[..], call.route != Route::InputsOnly) {
                let class = &mut classes[single(*s, &call.work)];
                class.0 += 1;
                class.1.add(&call.work);
            }
        }
        println!(
            "{name}: wheels with the same input {}, other velocities only {}, new markers {}",
            wheels[Seen::Same as usize],
            wheels[Seen::SameMarkers as usize],
            wheels[Seen::New as usize]
        );
        for (title, (count, work)) in SINGLE.iter().zip(&classes) {
            if *count != 0 {
                print_work(&format!("  {count} calls of one wheel with {title}"), work);
            }
        }
    }
}

/// 照各项所记的求解方式重放时，这一项是否交给批设备。
fn on_device(header: &RecordHeader, call: &RecordedCall) -> bool {
    match call.route {
        Route::Host => false,
        Route::Device => true,
        Route::InputsOnly => header.loads_on_device,
    }
}

#[cfg(feature = "cuda")]
fn replay_on_device(
    header: &RecordHeader,
    calls: &[RecordedCall],
    cache: &SharedNormalCache,
) -> Result<Vec<(CallWork, usize)>, String> {
    use contact_rs::module3::BatchDevice;
    use contact_rs::wheelrail::solve_wheels_in_batches;
    let model = header.model().map_err(|e| e.to_string())?;
    let mut device = contact_rs_cuda::CudaDevice::new()?;
    let most = calls.iter().map(|c| c.wheels.len()).max().unwrap_or(0);
    let mut works: Vec<_> = (0..most)
        .map(|_| ContactWorkspace::with_shared_normals(header.grid_capacity, cache.clone()))
        .collect();
    let mut host = ContactWorkspace::with_shared_normals(header.grid_capacity, cache.clone());
    Ok(calls
        .iter()
        .map(|call| {
            works.iter_mut().for_each(ContactWorkspace::reset_stats);
            host.reset_stats();
            device.reset_work();
            let failed = if on_device(header, call) {
                solve_wheels_in_batches(&model, &call.wheels, &mut works, &mut device)
                    .iter()
                    .filter(|solved| solved.is_err())
                    .count()
            } else {
                call.wheels
                    .iter()
                    .filter(|wheel| solve_at_markers(&model, wheel, &mut host).is_err())
                    .count()
            };
            let stats = works.iter().map(|w| w.stats()).chain([host.stats()]);
            (CallWork::of(stats, device.work()), failed)
        })
        .collect())
}

#[cfg(not(feature = "cuda"))]
fn replay_on_device(
    _: &RecordHeader,
    _: &[RecordedCall],
    _: &SharedNormalCache,
) -> Result<Vec<(CallWork, usize)>, String> {
    Err("this example was built without CUDA; replay-on-host solves every call on the host".into())
}

fn replay_on_host(
    header: &RecordHeader,
    calls: &[RecordedCall],
    cache: &SharedNormalCache,
) -> Result<Vec<(CallWork, usize)>, String> {
    let model = header.model().map_err(|e| e.to_string())?;
    let mut work = ContactWorkspace::with_shared_normals(header.grid_capacity, cache.clone());
    Ok(calls
        .iter()
        .map(|call| {
            work.reset_stats();
            let failed = call
                .wheels
                .iter()
                .filter(|wheel| solve_at_markers(&model, wheel, &mut work).is_err())
                .count();
            (CallWork::of([work.stats()], Default::default()), failed)
        })
        .collect())
}

fn main() -> Result<(), String> {
    let arguments: Vec<_> = std::env::args().skip(1).collect();
    let (path, mode) = match &arguments[..] {
        [path] => (path, None),
        [path, mode] if mode == "replay" || mode == "replay-on-host" => (path, Some(mode)),
        _ => return Err("usage: replay_record RECORD [replay | replay-on-host]".into()),
    };
    let (header, calls) = read_record(Path::new(path)).map_err(|e| e.to_string())?;
    println!(
        "{} entries; grids kept {}, normal solutions shared {}, loads on the {}",
        calls.len(),
        header.grid_capacity,
        header.normal_solution_capacity,
        if header.loads_on_device {
            "device"
        } else {
            "host"
        }
    );
    report_original(&calls);

    let Some(mode) = mode else { return Ok(()) };
    let cache = SharedNormalCache::new(header.normal_solution_capacity);
    let started = Instant::now();
    let as_recorded = mode == "replay";
    let replayed = if as_recorded && calls.iter().any(|call| on_device(&header, call)) {
        replay_on_device(&header, &calls, &cache)?
    } else {
        replay_on_host(&header, &calls, &cache)?
    };
    println!(
        "== work of the replay, {}, in {:.3} s",
        if as_recorded {
            "each entry solved the way it was recorded"
        } else {
            "every entry on the host"
        },
        started.elapsed().as_secs_f64()
    );
    for name in groups(&calls) {
        let (mut count, mut wheels, mut failed, mut work) = (0, 0, 0, CallWork::default());
        for (call, (one, errors)) in calls
            .iter()
            .zip(&replayed)
            .filter(|(c, _)| group(c) == name)
        {
            count += 1;
            wheels += call.wheels.len();
            failed += errors;
            work.add(one);
        }
        print_work(&format!("{name}: {count} entries, {wheels} wheels"), &work);
        if failed != 0 {
            println!("    wheels that failed to solve {failed}");
        }
    }
    Ok(())
}
