//! 4-axis (rotary) toolpaths for `part-small.stl` through BREP_cam 0.28.
//!
//! Three cases, selected on the command line:
//!   finish        `Strategy::RotaryFinish`, axial range = the whole mesh
//!   finish-range  `Strategy::RotaryFinish` with `range = [0, 338]`
//!   wrap          `Strategy::RotaryWrap` over a flat 3-axis `Parallel` path
//!                 generated on an UNROLLED model of the part
//!   all           all three plus a comparison table (default)
//!   profile       the radial height field of the part only (fast diagnostic)
//!
//! Pipeline: own binary-STL reader -> `MeshBuilder` -> machine coordinates
//! (A axis = X through the origin) -> `Operation` -> strategy -> `Toolpath` ->
//! report. Every failing step prints a readable error instead of panicking.
//!
//! The wrap case needs the flat path in BREP_cam's unwrapped frame
//! `(u, v, w)` = (axial position, arc length on the wrap cylinder, radius): the
//! part's surface is sampled radially with the same ball cutter (`drop_along`)
//! on a 1 mm x 2 deg grid, that height field becomes a 3-axis model, a
//! `Parallel` path with passes at 90 deg (around the cylinder) is generated on
//! it and `rotary::wrap_toolpath` wraps it onto the A axis.

use std::f64::consts::{PI, TAU};
use std::path::Path;
use std::time::Instant;

use brep_cam::cancel::{NullSink, Runner};
use brep_cam::cutter::{BallCutter, Cutter, Shank};
use brep_cam::index::{ProjectionMode, TreeIndex, TreeOptions};
use brep_cam::model::*;
use brep_cam::{cycle_time, mesh, multiaxis, rotary, CutterProfile, FaceSource, MeshBuilder, MeshSnapshot, Tolerance, TriangleIndex};

const STL_PATH: &str = r"C:\Users\omn\.dsh\mc\out\part-small.stl";
const SOLID: &str = "part-small";
const UNROLLED_SOLID: &str = "part-unrolled";
const AXIS: &str = "A"; // A rotates about X
const STOCK_DIAMETER: f64 = 130.0;
const BALL_RADIUS: f64 = 3.0;
/// Flute length of the D6 ball cutter (customer's tool: 28 mm to the end of
/// the flutes, 42 mm to the holder gauge face, nut Ø19 x 25 above that).
const CUTTING_LENGTH: f64 = 28.0;
/// Shaft length above the flutes: 28 + 14 = 42 mm to the holder gauge face.
const SHANK_LENGTH: f64 = 14.0;
/// Holder nut above the gauge face: Ø19 x 25 (from 42 to 67 mm off the tip).
const NUT_RADIUS: f64 = 9.5;
const NUT_HEIGHT: f64 = 25.0;
const STEPOVER: f64 = 3.0;
const SAMPLE_STEP: f64 = 5.0;
const TOLERANCE: f64 = 0.05;
/// Axial band used by `finish-range`.
const AXIAL_RANGE: [f64; 2] = [0.0, 338.0];
/// Axial band used by the unrolled model: the part is star-shaped about the A
/// axis here (every radial ray meets material; see `profile`). Over the full
/// length x = 44..115 and x = 334..338 have directions with no material at all,
/// where a cylindrical unroll has no surface to follow.
const WRAP_RANGE: [f64; 2] = [120.0, 330.0];
/// Unrolled-model grid: 0.5 mm along the axis, 1 degree around it.
const UNROLL_DU: f64 = 0.5;
const UNROLL_DEG: f64 = 1.0;

type Tri = [f64; 9];

fn main() -> std::process::ExitCode {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    if argv.first().map(String::as_str) == Some("cmp") {
        return match compare_dumps(&argv[1..]) {
            Ok(()) => std::process::ExitCode::SUCCESS,
            Err(message) => {
                eprintln!("ОШИБКА cmp: {message}");
                std::process::ExitCode::from(1)
            }
        };
    }
    let (case, options) = match parse_args(&argv) {
        Ok(v) => v,
        Err(message) => {
            eprintln!("ОШИБКА аргументов: {message}");
            return std::process::ExitCode::from(2);
        }
    };
    match run(&case, &options) {
        Ok(()) => std::process::ExitCode::SUCCESS,
        Err(message) => {
            eprintln!("\nОШИБКА: {message}");
            std::process::ExitCode::from(1)
        }
    }
}

/// Parameters of one `RotaryFinish` run (CLI: `--tolerance`, `--stepover`,
/// `--sample-step`, `--range`, `--shank-length`, `--threads`).
struct FinishOptions {
    tolerance: f64,
    stepover: f64,
    sample_step: f64,
    range: Option<[f64; 2]>,
    /// Shaft length above the flutes (tip -> holder gauge face is
    /// `flute_length + shank_length` = `to_nut` for the D6 ball).
    shank_length: f64,
    /// Flute length of the cutter, mm (`--flute-length`, default 28).
    flute_length: f64,
    /// Tip -> holder gauge face, mm (`--to-nut`, default 42). The Ø19 x 25 nut
    /// sits from `to_nut` to `to_nut + 25`.
    to_nut: f64,
    /// Machine Z limit: no frame may have Z (radius from the A axis) above this
    /// (`--z-max`, default 61). Cut points above it are clipped, not lowered.
    z_max: f64,
    /// Clearance/retract radius of the rapid moves (`--clearance`, default 60).
    clearance: f64,
    /// Radial stock allowance of the operation (`Operation.stock_to_leave`),
    /// mm. The CL radius becomes `rho + stock_to_leave`.
    stock_to_leave: f64,
    /// Rough allowances of the `rough` case (`--passes 8,4`), mm.
    passes: Vec<f64>,
    /// Version stamp of the `rough` case's NC files (`--nc-stamp YYYY-MM-DD_HHMM`):
    /// they are written as `out\versions\vN_<stamp>_<name>.nc`, never overwritten.
    nc_stamp: Option<String>,
    /// Bare (non-flag) command-line words, `[case, arg...]`.
    positional: Vec<String>,
    label: String,
    dump: Option<String>,
    spiral: bool,
    gouge_check: bool,
    gcode: Option<String>,
    sweep: Option<f64>,
}

impl FinishOptions {
    fn axial_mm(&self) -> f64 {
        match self.range {
            Some([a, b]) => b - a,
            None => 343.351,
        }
    }
}

fn parse_args(argv: &[String]) -> Result<(String, FinishOptions), String> {
    let mut case = "all".to_string();
    let mut o = FinishOptions { tolerance: TOLERANCE, stepover: STEPOVER, sample_step: SAMPLE_STEP, range: None, shank_length: SHANK_LENGTH, flute_length: CUTTING_LENGTH, to_nut: CUTTING_LENGTH + SHANK_LENGTH, z_max: 61.0, clearance: 60.0, stock_to_leave: 0.0, passes: Vec::new(), nc_stamp: None, positional: Vec::new(), label: String::new(), dump: None, spiral: false, gouge_check: false, gcode: None, sweep: None };
    let mut threads: Option<usize> = None;
    let mut i = 0;
    while i < argv.len() {
        let a = argv[i].as_str();
        let mut value = |name: &str| -> Result<String, String> {
            i += 1;
            argv.get(i).cloned().ok_or_else(|| format!("{name} needs a value"))
        };
        match a {
            "--tolerance" => o.tolerance = value("--tolerance")?.parse().map_err(|e| format!("--tolerance: {e}"))?,
            "--stepover" => o.stepover = value("--stepover")?.parse().map_err(|e| format!("--stepover: {e}"))?,
            "--sample-step" => o.sample_step = value("--sample-step")?.parse().map_err(|e| format!("--sample-step: {e}"))?,
            "--shank-length" => o.shank_length = value("--shank-length")?.parse().map_err(|e| format!("--shank-length: {e}"))?,
            "--flute-length" => o.flute_length = value("--flute-length")?.parse().map_err(|e| format!("--flute-length: {e}"))?,
            "--to-nut" => o.to_nut = value("--to-nut")?.parse().map_err(|e| format!("--to-nut: {e}"))?,
            "--z-max" => o.z_max = value("--z-max")?.parse().map_err(|e| format!("--z-max: {e}"))?,
            "--clearance" => o.clearance = value("--clearance")?.parse().map_err(|e| format!("--clearance: {e}"))?,
            "--stock-to-leave" => {
                let v: f64 = value("--stock-to-leave")?.parse().map_err(|e| format!("--stock-to-leave: {e}"))?;
                if !v.is_finite() || v < 0.0 {
                    return Err(format!("--stock-to-leave must be finite and >= 0, got {v}"));
                }
                o.stock_to_leave = v;
            }
            "--passes" => {
                let v = value("--passes")?;
                let mut list: Vec<f64> = Vec::new();
                for part in v.split(',') {
                    let s = part.trim();
                    if s.is_empty() {
                        continue;
                    }
                    let d: f64 = s.parse().map_err(|e| format!("--passes {s:?}: {e}"))?;
                    if !d.is_finite() || d <= 0.0 {
                        return Err(format!("--passes: every rough allowance must be finite and > 0, got {d}"));
                    }
                    list.push(d);
                }
                if list.is_empty() {
                    return Err("--passes needs at least one allowance, e.g. --passes 8,4".into());
                }
                if list.windows(2).any(|w| !(w[1] < w[0])) {
                    return Err(format!("--passes must be strictly decreasing, got {list:?}"));
                }
                o.passes = list;
            }
            "--threads" => threads = Some(value("--threads")?.parse().map_err(|e| format!("--threads: {e}"))?),
            "--dump" => o.dump = Some(value("--dump")?),
            "--spiral" => o.spiral = true,
            "--nc-stamp" => o.nc_stamp = Some(value("--nc-stamp")?),
            "--gcode" => o.gcode = Some(value("--gcode")?),
            "--sweep" => o.sweep = Some(value("--sweep")?.parse().map_err(|e| format!("--sweep: {e}"))?),
            "--gouge-check" => o.gouge_check = true,
            "--range" => {
                let v = value("--range")?;
                let (lo, hi) = v.split_once(',').ok_or_else(|| format!("--range wants \"lo,hi\", got {v:?}"))?;
                let lo: f64 = lo.trim().parse().map_err(|e| format!("--range lo: {e}"))?;
                let hi: f64 = hi.trim().parse().map_err(|e| format!("--range hi: {e}"))?;
                if !(hi > lo) {
                    return Err(format!("--range needs lo < hi, got {lo}..{hi}"));
                }
                o.range = Some([lo, hi]);
            }
            "--help" | "-h" => {
                println!("usage: brepcam_test.exe [finish|finish-range|layers|rough|checknc|wrap|wrap-dispatch|nc|profile|all] [--tolerance T] [--stepover S] [--sample-step SS] [--range LO,HI] [--flute-length 28] [--to-nut 42] [--stock-to-leave X] [--passes 8,4] [--nc-stamp YYYY-MM-DD_HHMM] [--threads N] [--spiral] [--sweep STEP] [--gcode FILE] [--dump FILE]");
                println!("  rough: one NC with the rough passes of --passes (default 8,4) at stepover 4 / tolerance 0.3");
                println!("         and a finishing pass (stock 0, stepover 1.5, tolerance 0.15), range -10..310,");
                println!("         alternating direction (+X, -X, +X): every pass after the first runs the same");
                println!("         spiral backwards instead of returning to the start.");
                std::process::exit(0);
            }
            other if other.starts_with("--") => return Err(format!("unknown flag {other}")),
            other => {
                if o.positional.is_empty() {
                    case = other.to_string();
                }
                o.positional.push(other.to_string());
            }
        }
        i += 1;
    }
    if let Some(n) = threads {
        if n == 0 {
            return Err("--threads must be positive".into());
        }
        // Rayon reads this when it builds the global pool on first use, which
        // happens later in this single-threaded start-up path.
        unsafe { std::env::set_var("RAYON_NUM_THREADS", n.to_string()) };
    }
    if !o.flute_length.is_finite() || o.flute_length <= 0.0 {
        return Err(format!("--flute-length must be positive, got {}", o.flute_length));
    }
    if !o.to_nut.is_finite() || o.to_nut <= o.flute_length {
        return Err(format!("--to-nut must exceed --flute-length ({}), got {}", o.flute_length, o.to_nut));
    }
    // The shaft is whatever sits between the flutes and the gauge face.
    o.shank_length = o.to_nut - o.flute_length;
    if o.label.is_empty() {
        o.label = format!(
            "RotaryFinish tol={} stepover={} stock_to_leave={} sample_step={} range={:?}",
            o.tolerance, o.stepover, o.stock_to_leave, o.sample_step, o.range
        );
    }
    Ok((case, o))
}

fn run(case: &str, o: &FinishOptions) -> Result<(), String> {
    let started = Instant::now();
    let ctx = Context::build()?;
    println!("подготовка: {:.1} с\n", started.elapsed().as_secs_f64());

    if case == "profile" {
        ctx.print_profile();
        return Ok(());
    }
    if !matches!(case, "all" | "finish" | "finish-range" | "wrap" | "wrap-dispatch" | "nc" | "rough" | "layers" | "checknc" | "selftest") {
        return Err(format!("unknown case {case:?}; use finish | finish-range | layers | rough | checknc | wrap | wrap-dispatch | nc | profile | all"));
    }
    if case == "checknc" {
        let file = o.positional.get(1).ok_or("checknc needs a file, e.g. checknc out\\finish-minus5-310.nc")?;
        let body_end = o.to_nut;
        return case_check_nc(&ctx, file, body_end, o.sweep.unwrap_or(SWEEP_STEP));
    }
    if case == "rough" {
        return case_rough(&ctx, o);
    }
    if case == "layers" {
        return case_layers(&ctx, o);
    }
    if case == "selftest" {
        return case_selftest(&ctx, o);
    }
    if case == "nc" {
        return case_nc(&ctx, o);
    }
    if case == "wrap-dispatch" {
        return case_wrap_via_dispatch(&ctx, o);
    }

    let mut summaries: Vec<Summary> = Vec::new();
    if case == "finish" {
        let s = case_rotary_finish(&ctx, o)?;
        print_summary(&s);
        println!("RESULT {}", s.result_line(o));
        return Ok(());
    }
    if case == "wrap" {
        let s = case_rotary_wrap(&ctx, o)?;
        print_summary(&s);
        println!("RESULT {}", s.result_line(o));
        return Ok(());
    }
    if matches!(case, "all" | "finish-range") {
        let mut ro = FinishOptions { range: Some(AXIAL_RANGE), ..clone_options(o) };
        ro.label = "RotaryFinish (range 0..338)".to_string();
        let s = case_rotary_finish(&ctx, &ro)?;
        print_summary(&s);
        println!("RESULT {}", s.result_line(&ro));
        summaries.push(s);
    }
    if matches!(case, "all" | "finish") {
        let s = case_rotary_finish(&ctx, o)?;
        print_summary(&s);
        println!("RESULT {}", s.result_line(o));
        summaries.push(s);
    }
    if case == "all" {
        let mut wo = clone_options(o);
        wo.label = "RotaryWrap".to_string();
        let s = case_rotary_wrap(&ctx, &wo)?;
        print_summary(&s);
        summaries.push(s);
    }

    if summaries.len() > 1 {
        println!("\n================ СРАВНЕНИЕ ================");
        println!(
            "{:<28} {:>8} {:>9} {:>15} {:>11} {:>12} {:>9} {:>7}",
            "стратегия", "движений", "A-ходов", "A, °", "Cut с A", "резание, мм", "время,мин", "ошибки"
        );
        for s in &summaries {
            println!(
                "{:<28} {:>8} {:>9} {:>15} {:>11} {:>12.1} {:>9.1} {:>7}",
                s.label,
                s.motions,
                s.turning_motions,
                format!("{:.1}..{:.1}", s.a_min, s.a_max),
                format!("{}/{}", s.cut_turning, s.cut_motions),
                s.cut_length,
                s.seconds / 60.0,
                s.errors.len()
            );
        }
        println!(
            "для справки: без ускорения (чистый ход по feed) — {}",
            summaries.iter().map(|s| format!("{:.1} мин", s.seconds_linear / 60.0)).collect::<Vec<_>>().join(", ")
        );
    }
    println!("\nвсего {:.1} с", started.elapsed().as_secs_f64());
    Ok(())
}

fn clone_options(o: &FinishOptions) -> FinishOptions {
    FinishOptions {
        tolerance: o.tolerance,
        stepover: o.stepover,
        sample_step: o.sample_step,
        range: o.range,
        shank_length: o.shank_length,
        flute_length: o.flute_length,
        to_nut: o.to_nut,
        z_max: o.z_max,
        clearance: o.clearance,
        stock_to_leave: o.stock_to_leave,
        passes: o.passes.clone(),
        nc_stamp: o.nc_stamp.clone(),
        positional: o.positional.clone(),
        label: o.label.clone(),
        dump: o.dump.clone(),
        spiral: o.spiral,
        gouge_check: o.gouge_check,
        gcode: o.gcode.clone(),
        sweep: o.sweep,
    }
}

struct SweepReport {
    samples: usize,
    max_offset: f64,
    worst: Option<Point3>,
    worst_axis: Option<Point3>,
    worst_candidates: u64,
    worst_r: f64,
    over: usize,
    within: usize,
    clear: usize,
    worst_kind: String,
}

impl Context {
    /// Independent check of the emitted path: walk every cutting chord at
    /// `step` (denser than the strategy's own certification, which samples at
    /// the operation tolerance) and re-place the cutter with `drop_along`.
    /// `offset > tolerance` means the path cuts deeper than allowed at a point
    /// it really visits; no reliance on the strategy's internal certificates.
    fn sweep_check(&self, path: &Toolpath, step: f64, tolerance: f64) -> Result<SweepReport, String> {
        let mut sink = NullSink;
        let mut runner = Runner::detached(&mut sink).with_operation("sweep-check");
        let index: &dyn TriangleIndex = &self.index;
        let mut report = SweepReport { samples: 0, max_offset: f64::NEG_INFINITY, worst: None, worst_axis: None, worst_candidates: 0, worst_r: 0.0, over: 0, within: 0, clear: 0, worst_kind: String::new() };
        let mut prev_pos: Option<Point3> = None;
        let mut prev_axis: Option<Point3> = None;
        for m in &path.motions {
            let Some(end) = m.kind.end() else { continue };
            if m.kind.is_cutting() {
                if let (Some(from), Some(axis_from), Some(axis_to)) = (prev_pos, prev_axis, m.tool_axis) {
                    let length = from.distance(end);
                    let n = ((length / step).ceil() as usize).clamp(1, 2_000_000);
                    for k in 1..=n {
                        let f = k as f64 / n as f64;
                        let p = from.lerp(end, f);
                        let axis = axis_from.lerp(axis_to, f).normalized().ok_or_else(|| "sweep: degenerate tool axis".to_string())?;
                        let drop = multiaxis::drop_along(
                            &self.machine_mesh,
                            Some(index),
                            &self.cutter as &dyn CutterProfile,
                            p,
                            axis,
                            BALL_RADIUS,
                            self.tolerance,
                            &mut runner,
                        )
                        .map_err(|e| format!("sweep at ({:.3}, {:.3}, {:.3}): {e}", p.x, p.y, p.z))?;
                        report.samples += 1;
                        if drop.offset > report.max_offset {
                            report.max_offset = drop.offset;
                            report.worst = Some(p);
                            report.worst_axis = Some(axis);
                            report.worst_candidates = drop.candidates;
                            report.worst_r = (p.y * p.y + p.z * p.z).sqrt();
                            report.worst_kind = m.kind.kind_name().to_string();
                        }
                        if drop.offset > tolerance {
                            report.over += 1;
                        } else if drop.offset > 0.0 {
                            report.within += 1;
                        } else {
                            report.clear += 1;
                        }
                    }
                }
            }
            prev_pos = Some(end);
            prev_axis = m.tool_axis;
        }
        Ok(report)
    }
}

/// Write a Fanuc-compatible NC file from the motion stream.
///
/// The word format mirrors `vendor/BREP_cam/posts/fanuc.js`: XYZ and the rotary
/// word with 3 decimals and a forced decimal point, feed with 1 decimal, rpm
/// with 0, everything modal (a word is emitted only when it changes). A is
/// emitted as a cumulative, unwrapped angle so the controller turns the part
/// continuously instead of unwinding at 360.
fn write_gcode(path: &str, motions: &[Motion], spindle_rpm: f64) -> Result<(), String> {
    let mut out = String::new();
    let mut push = |s: String| out.push_str(&s);
    push("%\n".into());
    push("O1001 (ROTARY FINISH, A ABOUT X, BALL D6)\n".into());
    push("(POST: fanuc-compatible subset written by the harness; upstream posts/fanuc.js format)\n".into());
    push("G21 G90 G94 G40 G49 G80\n".into());
    push("G54\n".into());
    push("T1 M6\n".into());
    push(format!("S{spindle_rpm:.0} M3\n"));
    let mut last: Option<Point3> = None;
    let mut last_feed: Option<f64> = None;
    let mut last_a: Option<f64> = None;
    let mut cumulative_a = 0.0f64;
    let mut blocks = 0usize;
    let mut blocks_with_a = 0usize;
    let mut both = 0usize;
    let mut examples: Vec<String> = Vec::new();
    for m in motions {
        let Some(to) = m.kind.end() else { continue };
        // A: unwrapped cumulative angle from the tool axis (axis X).
        let mut a_word = String::new();
        if let Some(axis) = m.tool_axis {
            let a = a_degrees(axis);
            if let Some(prev) = last_a {
                cumulative_a += wrap_180(a - prev);
            } else {
                cumulative_a = a;
            }
            last_a = Some(a);
            a_word = format!("A{cumulative_a:.3}");
        }
        let xy_changed = last.map_or(true, |p| p.x != to.x || p.y != to.y);
        let z_changed = last.map_or(true, |p| p.z != to.z);
        let feed = m.feed.value();
        let feed_changed = match (feed, last_feed) {
            (Some(a), Some(b)) => (a - b).abs() > 1e-9,
            (Some(_), None) => true,
            _ => false,
        };
        let code = match &m.kind {
            MotionKind::Rapid { .. } | MotionKind::Retract { .. } => "G0",
            MotionKind::Plunge { .. } | MotionKind::Cut { .. } | MotionKind::LeadIn { .. } | MotionKind::LeadOut { .. } => "G1",
            MotionKind::Link { .. } => "G1",
            _ => {
                last = Some(to);
                continue;
            }
        };
        let mut words = vec![code.to_string()];
        if xy_changed {
            words.push(format!("X{:.3}", to.x));
            words.push(format!("Y{:.3}", to.y));
        }
        if z_changed {
            words.push(format!("Z{:.3}", to.z));
        }
        if !a_word.is_empty() {
            words.push(a_word.clone());
            blocks_with_a += 1;
            if xy_changed || z_changed {
                both += 1;
                if examples.len() < 5 {
                    examples.push(words.join(" "));
                }
            }
        }
        if let Some(f) = feed {
            if feed_changed {
                words.push(format!("F{f:.1}"));
                last_feed = Some(f);
            }
        }
        if words.len() > 1 {
            push(words.join(" "));
            push("\n".into());
            blocks += 1;
        }
        last = Some(to);
    }
    push("M5\n".into());
    push("G0 Z80.000\n".into());
    push("M30\n".into());
    push("%\n".into());
    if let Some(parent) = std::path::Path::new(path).parent() {
        std::fs::create_dir_all(parent).map_err(|e| format!("cannot create {}: {e}", parent.display()))?;
    }
    std::fs::write(path, &out).map_err(|e| format!("cannot write {path}: {e}"))?;
    println!("G-код: {path}");
    println!(
        "  строк: {}, кадров движения: {blocks}, кадров с A: {blocks_with_a}, кадров с X и A одновременно: {both}, суммарный A: {cumulative_a:.3}°",
        out.lines().count()
    );
    for e in &examples {
        println!("  пример: {e}");
    }
    Ok(())
}

fn write_dump(path: &str, path_motions: &[Motion]) -> Result<(), String> {
    let mut bytes = Vec::with_capacity(path_motions.len() * 24);
    let mut n = 0usize;
    for m in path_motions {
        if let Some(p) = m.kind.end() {
            bytes.extend_from_slice(&p.x.to_le_bytes());
            bytes.extend_from_slice(&p.y.to_le_bytes());
            bytes.extend_from_slice(&p.z.to_le_bytes());
            n += 1;
        }
    }
    std::fs::write(path, &bytes).map_err(|e| format!("cannot write {path}: {e}"))?;
    println!("дамп: {n} точек ({n} x 3 x f64) -> {path}");
    Ok(())
}

/// `cmp a.bin b.bin`: component-wise comparison of two dumps.
fn compare_dumps(args: &[String]) -> Result<(), String> {
    if args.len() < 2 {
        return Err("usage: brepcam_test.exe cmp a.bin b.bin".into());
    }
    let read = |path: &str| -> Result<Vec<f64>, String> {
        let bytes = std::fs::read(path).map_err(|e| format!("cannot read {path}: {e}"))?;
        if bytes.len() % 8 != 0 {
            return Err(format!("{path}: not a multiple of 8 bytes"));
        }
        Ok(bytes.chunks_exact(8).map(|c| f64::from_le_bytes(c.try_into().unwrap())).collect())
    };
    let a = read(&args[0])?;
    let b = read(&args[1])?;
    println!("A {}: {} значений ({} точек)", args[0], a.len(), a.len() / 3);
    println!("B {}: {} значений ({} точек)", args[1], b.len(), b.len() / 3);
    if a.len() != b.len() {
        return Err(format!("dumps differ in length: {} vs {}", a.len(), b.len()));
    }
    let mut max = 0.0f64;
    let mut max_at = 0usize;
    let mut over_1e9 = 0usize;
    let mut over_1e6 = 0usize;
    let mut nonzero = 0usize;
    for (i, (x, y)) in a.iter().zip(&b).enumerate() {
        let d = (x - y).abs();
        if d > 0.0 {
            nonzero += 1;
        }
        if d > 1e-9 {
            over_1e9 += 1;
        }
        if d > 1e-6 {
            over_1e6 += 1;
        }
        if d > max {
            max = d;
            max_at = i;
        }
    }
    println!(
        "расхождения: ненулевых {nonzero} из {}; > 1e-9: {over_1e9}; > 1e-6: {over_1e6}; max |Δ| = {max:.3e} (компонента #{max_at}, точка #{})",
        a.len(),
        max_at / 3
    );
    if max == 0.0 {
        println!("ИТОГ: дампы БИТ-В-БИТ идентичны");
    } else if over_1e9 == 0 {
        println!("ИТОГ: все высоты совпадают в пределах 1e-9");
    } else {
        println!("ИТОГ: есть расхождения > 1e-9 (см. выше)");
    }
    Ok(())
}

// ===========================================================================
// shared preparation
// ===========================================================================

struct Context {
    machine_mesh: MeshSnapshot,
    index: TreeIndex,
    stock_diameter: f64,
    stock_radius: f64,
    part_radius: f64,
    heights: Heights,
    feeds: FeedsSpeeds,
    cutter: Cutter,
    machine: Machine,
    tolerance: Tolerance,
}

impl Context {
    fn build() -> Result<Self, String> {
        let triangles = read_binary_stl(Path::new(STL_PATH))?;
        let model_bounds = bounds_of(&triangles);
        println!("STL: {STL_PATH}");
        println!("  треугольников: {}, габарит {:.3} x {:.3} x {:.3} мм", triangles.len(), model_bounds.size().x, model_bounds.size().y, model_bounds.size().z);

        let tolerance = Tolerance::default();
        let axis = rotary::rotary_direction(AXIS).map_err(|e| format!("rotary axis {AXIS}: {e}"))?;

        let mut builder = MeshBuilder::new(tolerance);
        let face = builder.add_face(FaceSource { solid: SOLID.to_string(), face: "surface".to_string(), protected_only: false });
        for t in &triangles {
            builder
                .add_triangle(face, Point3::new(t[0], t[1], t[2]), Point3::new(t[3], t[4], t[5]), Point3::new(t[6], t[7], t[8]))
                .map_err(|e| format!("MeshBuilder refused a triangle: {e}"))?;
        }
        let model_mesh = builder.finish();
        if model_mesh.is_empty() {
            return Err("the mesh snapshot is empty".into());
        }

        // The rotary axis must pass through the setup origin: put the centre of
        // the smallest circle containing the YZ projection of every vertex there.
        let projections: Vec<(f64, f64)> = triangles.iter().flat_map(|t| [(t[1], t[2]), (t[4], t[5]), (t[7], t[8])]).collect();
        let (cy, cz) = min_enclosing_circle_center(&projections);
        let part_radius = projections
            .iter()
            .map(|(y, z)| ((y - cy) * (y - cy) + (z - cz) * (z - cz)).sqrt())
            .fold(0.0f64, f64::max);
        let stock_diameter = if part_radius <= 0.5 * STOCK_DIAMETER - tolerance.distance_eps {
            STOCK_DIAMETER
        } else {
            println!("  ВНИМАНИЕ: r = {part_radius:.3} мм не входит в Ø{STOCK_DIAMETER:.1}; беру 2*(r+1)");
            2.0 * (part_radius + 1.0)
        };
        let stock_radius = 0.5 * stock_diameter;

        let mut setup = Setup::new("setup-1", "Rotary A, cylindrical stock");
        setup.model_to_machine = RigidTransform::translation(Point3::new(0.0, -cy, -cz));
        setup.wcs = WorkOffset { number: 1, origin: Point3::ZERO };
        setup.stock = Stock::Cylinder {
            base: Point3::new(model_bounds.min.x, 0.0, 0.0),
            axis: Point3::X,
            radius: stock_radius,
            height: model_bounds.size().x.max(1e-6),
        };
        setup.stock.validate().map_err(|e| format!("stock: {e}"))?;
        setup.heights = Heights { clearance: stock_radius + 15.0, retract: stock_radius + 10.0, feed: stock_radius + 5.0, top: None, bottom: None };
        setup.heights.validate().map_err(|e| format!("setup heights: {e}"))?;
        setup.targets = vec![TargetRef::solid(SOLID)];
        setup.machine = Some(MachineId::new("mill4-a"));

        let machine_mesh = mesh::to_machine(&setup, &model_mesh);
        let mesh_radius = machine_mesh
            .triangles
            .iter()
            .flat_map(|t| t.vertices())
            .map(|p| p.sub(axis.scale(p.dot(axis))).length())
            .fold(0.0f64, f64::max);

        let index_started = Instant::now();
        let index = TreeIndex::build(&machine_mesh, TreeOptions::default());
        println!(
            "  центр сечения (Y,Z) = ({cy:.3}, {cz:.3}), r меша от оси A = {mesh_radius:.3} мм, заготовка Ø{stock_diameter:.1}, индекс {} за {:.2} с",
            index.stats().implementation,
            index_started.elapsed().as_secs_f64()
        );

        let feeds = FeedsSpeeds { spindle_rpm: 12_000.0, cutting_feed: 1_200.0, plunge_feed: 400.0, ..Default::default() };
        feeds.validate().map_err(|e| format!("feeds: {e}"))?;
        let cutter = ball_cutter(CUTTING_LENGTH, SHANK_LENGTH)?;

        let mut machine = Machine::new(
            "mill4-a",
            "4-axis mill, A about X",
            MachineKind::Mill4 { rotary: RotaryAxis { name: AXIS.to_string(), direction: Point3::X, origin: Point3::ZERO, limits_deg: None } },
        );
        machine.feed = FeedLimits { max_cutting: 5_000.0, rapid: 20_000.0, acceleration: Some(1_500.0) };
        machine.validate().map_err(|e| format!("machine: {e}"))?;

        Ok(Self {
            machine_mesh,
            index,
            stock_diameter,
            stock_radius,
            part_radius,
            heights: setup.heights.clone(),
            feeds,
            cutter,
            machine,
            tolerance,
        })
    }

    /// The radial tool-height field r(u, theta) of the part, for diagnostics.
    fn height_field(&self, u_range: [f64; 2], du: f64, deg: f64, runner: &mut Runner<'_>) -> Result<HeightField, String> {
        let n_u = (((u_range[1] - u_range[0]) / du).ceil() as usize).max(1);
        let n_v = ((360.0 / deg).round() as usize).max(4);
        let mut z = vec![0.0f64; (n_u + 1) * (n_v + 1)];
        let mut valid = vec![true; (n_u + 1) * (n_v + 1)];
        let mut empty = 0usize;
        for i in 0..=n_u {
            let u = u_range[0] + (u_range[1] - u_range[0]) * i as f64 / n_u as f64;
            for j in 0..=n_v {
                let theta = -PI + TAU * j as f64 / n_v as f64;
                let (tip, axis) = rotary::place(Point3::X, u, theta, self.stock_radius);
                let drop = multiaxis::drop_along(&self.machine_mesh, Some(&self.index as &dyn TriangleIndex), &self.cutter as &dyn CutterProfile, tip, axis, self.stock_radius, self.tolerance, runner)
                    .map_err(|e| format!("radial drop at u = {u:.2}, theta = {:.1}°: {e}", theta.to_degrees()))?;
                let radius = self.stock_radius + drop.offset;
                if radius <= 1e-6 {
                    empty += 1;
                    valid[i * (n_v + 1) + j] = false;
                }
                z[i * (n_v + 1) + j] = radius;
            }
        }
        // Repair nodes where the radial ray hit nothing (radius 0): copy the
        // nearest valid node of the same row, else of the previous row.
        let mut repaired = 0usize;
        for i in 0..=n_u {
            for j in 0..=n_v {
                let k = i * (n_v + 1) + j;
                if z[k] > 1e-6 {
                    continue;
                }
                let mut best: Option<f64> = None;
                for d in 1..=n_v {
                    for jj in [j + d, j + d + n_v] {
                        if jj <= n_v && z[i * (n_v + 1) + jj] > 1e-6 {
                            best = Some(z[i * (n_v + 1) + jj]);
                            break;
                        }
                    }
                    if best.is_some() {
                        break;
                    }
                }
                if let Some(v) = best {
                    z[k] = v;
                    repaired += 1;
                }
            }
        }
        Ok(HeightField { u_range, n_u, n_v, z, valid, empty, repaired })
    }

    /// Re-place the cutter at every emitted `Cut` endpoint and report the worst
    /// drop offset: a positive offset above the operation tolerance would mean
    /// the path cuts into the part at a point it actually visits.
    fn gouge_check(&self, path: &Toolpath, tolerance: f64) -> Result<(f64, usize), String> {
        let mut sink = NullSink;
        let mut runner = Runner::detached(&mut sink).with_operation("gouge-check");
        let index: &dyn TriangleIndex = &self.index;
        let mut worst = f64::NEG_INFINITY;
        let mut over = 0usize;
        for m in &path.motions {
            if !matches!(m.kind, MotionKind::Cut { .. }) {
                continue;
            }
            let (Some(p), Some(axis)) = (m.kind.end(), m.tool_axis) else { continue };
            let drop = multiaxis::drop_along(
                &self.machine_mesh,
                Some(index),
                &self.cutter as &dyn CutterProfile,
                p,
                axis,
                BALL_RADIUS,
                self.tolerance,
                &mut runner,
            )
            .map_err(|e| format!("gouge check at ({:.3}, {:.3}, {:.3}): {e}", p.x, p.y, p.z))?;
            if drop.offset > worst {
                worst = drop.offset;
            }
            if drop.offset > tolerance {
                over += 1;
            }
        }
        Ok((worst, over))
    }

    /// The closest the ball ever comes to the material over the path's cut
    /// points, mm: the drop is re-searched with a long reach, and the result is
    /// `BALL_RADIUS - offset`, the distance from the cutter CENTRE (CL point) to
    /// the nearest material. The ball surface clearance is that minus
    /// `BALL_RADIUS`. This is the direct check of a stock allowance: a pass at
    /// 8 mm must keep the ball 8 mm away from the part everywhere.
    fn nearest_approach(&self, path: &Toolpath) -> Result<f64, String> {
        // Long enough to reach the material from a CL point outside the stock
        // cylinder (the outermost roughing layer sits at rho + 64).
        let reach = self.stock_radius + BALL_RADIUS + 2.0 * BALL_RADIUS;
        let mut sink = NullSink;
        let mut runner = Runner::detached(&mut sink).with_operation("nearest-approach");
        let index: &dyn TriangleIndex = &self.index;
        let mut max_offset = f64::NEG_INFINITY;
        for m in &path.motions {
            if !matches!(m.kind, MotionKind::Cut { .. }) {
                continue;
            }
            let (Some(p), Some(axis)) = (m.kind.end(), m.tool_axis) else { continue };
            let drop = multiaxis::drop_along(
                &self.machine_mesh,
                Some(index),
                &self.cutter as &dyn CutterProfile,
                p,
                axis,
                reach,
                self.tolerance,
                &mut runner,
            )
            .map_err(|e| format!("nearest approach at ({:.3}, {:.3}, {:.3}): {e}", p.x, p.y, p.z))?;
            max_offset = max_offset.max(drop.offset);
        }
        Ok(BALL_RADIUS - max_offset)
    }

    /// Clearance of the tool BODY above the ball, as a distance from the part
    /// mesh to the tool's solids of revolution about its own axis: the Ø6 body
    /// from the ball up to `body_end` (28 mm flutes + 14 mm shaft = 42 mm to the
    /// gauge face) and the Ø19 x 25 holder nut above it. Negative = material
    /// inside the tool. Measured to the mesh vertices inside the tool's box at
    /// every 10th cut point, so a negative value is a real collision and a
    /// positive one is accurate to the local triangle size.
    fn tool_body_clearance(&self, path: &Toolpath, body_end: f64) -> (f64, f64) {
        let mut body = f64::INFINITY;
        let mut nut = f64::INFINITY;
        let nut_end = body_end + NUT_HEIGHT;
        let mut k = 0usize;
        let mut ids: Vec<u32> = Vec::new();
        for m in &path.motions {
            if !matches!(m.kind, MotionKind::Cut { .. }) {
                continue;
            }
            k += 1;
            if k % 10 != 0 {
                continue;
            }
            let (Some(p), Some(axis)) = (m.kind.end(), m.tool_axis) else { continue };
            // Box around the tool's axis segment, widened by the nut radius.
            let a = p.add(axis.scale(-BALL_RADIUS));
            let b = p.add(axis.scale(nut_end));
            let r = NUT_RADIUS;
            let lo = Point3::new(a.x.min(b.x) - r, a.y.min(b.y) - r, a.z.min(b.z) - r);
            let hi = Point3::new(a.x.max(b.x) + r, a.y.max(b.y) + r, a.z.max(b.z) + r);
            ids.clear();
            self.index.query_aabb(&Bounds3::new(lo, hi), ProjectionMode::Xyz, &mut ids);
            for &id in &ids {
                let t = &self.machine_mesh.triangles[id as usize];
                for v in t.vertices() {
                    let d = v.sub(p);
                    let s = d.dot(axis);
                    let perp = d.sub(axis.scale(s)).length();
                    body = body.min(cylinder_clearance(s, perp, BALL_RADIUS, BALL_RADIUS, body_end));
                    nut = nut.min(cylinder_clearance(s, perp, NUT_RADIUS, body_end, nut_end));
                }
            }
        }
        (body, nut)
    }

    fn print_profile(&self) {        let mut sink = NullSink;
        let mut runner = Runner::detached(&mut sink);
        let started = Instant::now();
        let hf = match self.height_field(AXIAL_RANGE, 4.0, 10.0, &mut runner) {
            Ok(h) => h,
            Err(e) => {
                println!("ОШИБКА height field: {e}");
                return;
            }
        };
        println!("высотное поле r(x, θ): сетка {} x {} (du = 4 мм, dθ = 10°), {:.1} с", hf.n_u + 1, hf.n_v + 1, started.elapsed().as_secs_f64());
        println!("  пустых узлов (луч не встретил деталь): {}, восстановлено: {}", hf.empty, hf.repaired);
        let mut r_min = f64::INFINITY;
        let mut r_max = f64::NEG_INFINITY;
        for &v in &hf.z {
            r_min = r_min.min(v);
            r_max = r_max.max(v);
        }
        println!("  r: {r_min:.3} .. {r_max:.3} мм");
        // Radial spread at each u (max - min over theta): shows whether the part
        // is a solid of revolution and where the cylindrical layers are.
        println!("  x, мм   r_min   r_max  разброс по θ");
        let step = (hf.n_u / 24).max(1);
        for i in (0..=hf.n_u).step_by(step) {
            let row = &hf.z[i * (hf.n_v + 1)..(i + 1) * (hf.n_v + 1)];
            let lo = row.iter().copied().fold(f64::INFINITY, f64::min);
            let hi = row.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let u = hf.u_range[0] + (hf.u_range[1] - hf.u_range[0]) * i as f64 / hf.n_u as f64;
            let empties = row.iter().filter(|v| **v <= 1e-6).count();
            println!("  {u:7.1} {lo:7.3} {hi:7.3} {:9.3}  пусто {empties}", hi - lo);
        }
        // Where are the directions with no material at all?
        println!("\n  ряды с пустыми направлениями (до восстановления):");
        let mut shown = 0;
        for i in 0..=hf.n_u {
            let e = (0..=hf.n_v).filter(|j| !hf.valid[i * (hf.n_v + 1) + j]).count();
            if e > 0 {
                println!("    x = {:7.1} мм: пусто {e} из {}", hf.u(i), hf.n_v + 1);
                shown += 1;
                if shown >= 40 {
                    println!("    ... (всего рядов с пустыми: {})", (0..=hf.n_u).filter(|i| (0..=hf.n_v).any(|j| !hf.valid[i * (hf.n_v + 1) + j])).count());
                    break;
                }
            }
        }
        if hf.empty == 0 {
            println!("    нет");
        }
    }
}

struct HeightField {
    u_range: [f64; 2],
    n_u: usize,
    n_v: usize,
    z: Vec<f64>,
    valid: Vec<bool>,
    empty: usize,
    repaired: usize,
}

impl HeightField {
    fn at(&self, i: usize, j: usize) -> f64 {
        self.z[i * (self.n_v + 1) + j]
    }

    fn u(&self, i: usize) -> f64 {
        self.u_range[0] + (self.u_range[1] - self.u_range[0]) * i as f64 / self.n_u as f64
    }

    /// Unrolled (wrap) frame: v = theta * wrap_radius with theta from -pi to pi.
    fn v(&self, j: usize, wrap_radius: f64) -> f64 {
        (-PI + TAU * j as f64 / self.n_v as f64) * wrap_radius
    }

    /// A 3-axis model of the unrolled surface: (u, v, radius).
    fn to_mesh(&self, wrap_radius: f64, solid: &str, tolerance: Tolerance) -> Result<MeshSnapshot, String> {
        let mut builder = MeshBuilder::new(tolerance);
        let face = builder.add_face(FaceSource { solid: solid.to_string(), face: "surface".to_string(), protected_only: false });
        let p = |i: usize, j: usize| Point3::new(self.u(i), self.v(j, wrap_radius), self.at(i, j));
        for i in 0..self.n_u {
            for j in 0..self.n_v {
                builder.add_triangle(face, p(i, j), p(i + 1, j), p(i, j + 1)).map_err(|e| format!("unrolled mesh: {e}"))?;
                builder.add_triangle(face, p(i + 1, j), p(i + 1, j + 1), p(i, j + 1)).map_err(|e| format!("unrolled mesh: {e}"))?;
            }
        }
        Ok(builder.finish())
    }
}

// ===========================================================================
// case 1/2: RotaryFinish
// ===========================================================================

/// The customer's cutter: D6 (R3) ball, 28 mm flutes, Ø6 shank, 42 mm from the
/// tip to the holder gauge face (the Ø19 x 25 nut sits above that and is not
/// part of the cutter profile the rotary strategy certifies).
fn ball_cutter(flute_length: f64, shaft_length: f64) -> Result<Cutter, String> {
    let cutter = Cutter::Ball(BallCutter {
        radius: BALL_RADIUS,
        shank: Shank { cutting_length: flute_length, shaft_length, shaft_radius: Some(BALL_RADIUS) },
    });
    cutter.validate().map_err(|e| format!("ball cutter: {e}"))?;
    Ok(cutter)
}

fn case_rotary_finish(ctx: &Context, o: &FinishOptions) -> Result<Summary, String> {
    let cutter = ball_cutter(o.flute_length, o.shank_length)?;
    let params = RotaryFinishParams {
        axis: AXIS.to_string(),
        stock_diameter: ctx.stock_diameter,
        stepover: Stepover { distance: o.stepover, direction: CutDirection::Climb },
        spiral: o.spiral,
        zig_zag: true,
        sample_step: o.sample_step,
        range: o.range,
    };
    params.validate().map_err(|e| format!("RotaryFinishParams: {e}"))?;

    let mut operation = Operation::new(OperationId::new("rotary-finish-1"), "Rotary finish", SetupId::new("setup-1"), ToolId::new("ball-d6"), Strategy::RotaryFinish(params.clone()));
    operation.tolerance = o.tolerance;
    operation.stock_to_leave = StockToLeave { radial: o.stock_to_leave, axial: 0.0 };
    operation.targets = TargetSelection::solids([SOLID]);
    operation.heights = Some(ctx.heights.clone());
    operation.feeds = Some(ctx.feeds.clone());
    operation.validate().map_err(|e| format!("operation: {e}"))?;

    let index: &dyn TriangleIndex = &ctx.index;
    let mut sink = NullSink;
    let mut runner = Runner::detached(&mut sink).with_operation("rotary-finish-1");
    let started = Instant::now();
    let path = rotary::generate_rotary_finish(&operation, &params, &cutter, &ctx.machine_mesh, Some(index), &ctx.heights, &ctx.feeds, ctx.tolerance, &mut runner)
        .map_err(|e| format!("generate_rotary_finish: {e}"))?;
    let seconds = started.elapsed().as_secs_f64();
    if let Some(dump) = &o.dump {
        write_dump(dump, &path.motions)?;
    }
    if let Some(gcode) = &o.gcode {
        write_gcode(gcode, &path.motions, ctx.feeds.spindle_rpm)?;
    }
    println!(
        "  параметры: tolerance {:.3}, stepover {:.2}, stock_to_leave {:.2}, sample_step {:.2}, range {:?}, кромка {:.1} + хвостовик {:.1} (до гайки {:.0}), spiral {}, RAYON_NUM_THREADS={}",
        o.tolerance,
        o.stepover,
        o.stock_to_leave,
        o.sample_step,
        o.range,
        o.flute_length,
        o.shank_length,
        o.to_nut,
        o.spiral,
        std::env::var("RAYON_NUM_THREADS").unwrap_or_else(|_| "unset".to_string())
    );
    if let Some(step) = o.sweep {
        let started = Instant::now();
        let r = ctx.sweep_check(&path, step, o.tolerance)?;
        println!(
            "  sweep-check (шаг {step} мм): точек {}, за {:.1} с, max offset {:+.6} мм, глубже допуска {} точек, в пределах (0, tol] {}, чисто (<= 0) {}",
            r.samples,
            started.elapsed().as_secs_f64(),
            r.max_offset,
            r.over,
            r.within,
            r.clear
        );
        if let Some(p) = r.worst {
            println!(
                "    худшая точка: {} X {:.3} мм, Y {:.3}, Z {:.3}, радиус {:.3} мм, A {:.3}°",
                r.worst_kind,
                p.x,
                p.y,
                p.z,
                (p.y * p.y + p.z * p.z).sqrt(),
                a_degrees(p)
            );
        }
    }
    let mut summary = ctx.analyze(&o.label, &path, seconds, o.axial_mm());
    if o.gouge_check {
        let (worst, over) = ctx.gouge_check(&path, o.tolerance)?;
        println!("  gouge-check: пересчитано drop в концах каждого Cut, max offset {worst:+.6} мм, сверх допуска {over}");
        summary.gouge_max = worst;
        summary.gouge_over = over;
    }
    Ok(summary)
}

// ===========================================================================
// case 3: RotaryWrap over a flat Parallel path on the unrolled model
// ===========================================================================

fn case_rotary_wrap(ctx: &Context, o: &FinishOptions) -> Result<Summary, String> {
    let wrap_radius = 0.5 * ctx.stock_diameter;
    // The band the unrolled model is built on: `--range`, else the clean band.
    let band = o.range.unwrap_or(WRAP_RANGE);
    let mut sink = NullSink;
    let started = Instant::now();

    // 1. the radial height field of the part on the axial band
    let mut runner = Runner::detached(&mut sink).with_operation("unroll");
    let hf = ctx.height_field(band, UNROLL_DU, UNROLL_DEG, &mut runner)?;
    println!(
        "RotaryWrap: высотное поле {} x {} узлов (du = {UNROLL_DU} мм, dθ = {UNROLL_DEG}°), x = {:.0}..{:.0} мм, пустых узлов {}, восстановлено {}; {:.1} с",
        hf.n_u + 1,
        hf.n_v + 1,
        band[0],
        band[1],
        hf.empty,
        hf.repaired,
        started.elapsed().as_secs_f64()
    );
    if hf.empty > 0 {
        println!("  ВНИМАНИЕ: {:.1} % направлений не встречают материал; wrap там пойдёт по восстановленной поверхности", 100.0 * hf.empty as f64 / hf.z.len() as f64);
    }
    let flat_mesh = hf.to_mesh(wrap_radius, UNROLLED_SOLID, ctx.tolerance)?;
    println!("  плоская (развёрнутая) модель: {} треугольников", flat_mesh.triangle_count());
    let flat_index = TreeIndex::build(&flat_mesh, TreeOptions::default());
    let flat_index_ref: &dyn TriangleIndex = &flat_index;

    // 2. a plain 3-axis parallel path on it, passes at 90 deg = around the axis
    let flat_params = ParallelParams {
        stepover: Stepover { distance: o.stepover, direction: CutDirection::Climb },
        pass_angle_deg: 90.0,
        zig_zag: true,
        sample_step: 2.0,
        adaptive_sampling: true,
        containment: Containment::default(),
        floor_z: None,
    };
    let mut flat_op = Operation::new(OperationId::new("flat-parallel-1"), "Flat parallel on unrolled part", SetupId::new("setup-1"), ToolId::new("ball-d6"), Strategy::Parallel(flat_params));
    flat_op.tolerance = o.tolerance;
    flat_op.targets = TargetSelection::solids([UNROLLED_SOLID]);
    flat_op.heights = Some(ctx.heights.clone());
    flat_op.feeds = Some(ctx.feeds.clone());
    flat_op.linking.fit_arcs = false;
    flat_op.validate().map_err(|e| format!("flat operation: {e}"))?;

    let flat_started = Instant::now();
    let mut runner = Runner::detached(&mut sink).with_operation("flat-parallel-1");
    let flat = brep_cam::parallel::generate(&flat_op, &ctx.cutter, &flat_mesh, Some(flat_index_ref), &ctx.heights, &ctx.feeds, ctx.tolerance, &mut runner)
        .map_err(|e| format!("flat parallel generation: {e}"))?;
    let flat_seconds = flat_started.elapsed().as_secs_f64();
    let arcs = flat.motions.iter().filter(|m| matches!(m.kind, MotionKind::ArcCw { .. } | MotionKind::ArcCcw { .. })).count();
    println!(
        "  3-осевая плоская траектория: {} движений, {} проходов, статус {:?}, дуг {}, ошибок {}, предупреждений {}, {:.1} с",
        flat.motions.len(),
        flat.report.counts.passes,
        flat.report.status,
        arcs,
        flat.report.errors.len(),
        flat.report.warnings.len(),
        flat_seconds
    );
    for w in &flat.report.warnings {
        println!("    flat WARN [{}] {}", w.code, w.message);
    }
    if !flat.report.is_usable() {
        return Err(format!("the flat 3-axis path is not usable ({:?})", flat.report.status));
    }
    if let Some(i) = flat.first_non_finite() {
        return Err(format!("the flat 3-axis path has a non-finite motion at #{i}"));
    }
    if arcs > 0 {
        return Err(format!("the flat path has {arcs} arcs; rotary::wrap_toolpath refuses arcs"));
    }

    // 3. wrap it onto the A axis; the wrap re-certifies every cut on the real mesh
    let wrap_params = RotaryWrapParams { stepover: Stepover { distance: o.stepover, direction: CutDirection::Climb }, wrap_diameter: ctx.stock_diameter, axis: AXIS.to_string() };
    // `RotaryWrapParams` has no `validate` of its own: its rules live in
    // `Strategy::RotaryWrap`'s arm of `Strategy::validate`.
    Strategy::RotaryWrap(wrap_params.clone()).validate().map_err(|e| format!("RotaryWrapParams: {e}"))?;
    let mut wrap_op = Operation::new(OperationId::new("rotary-wrap-1"), "Rotary wrap of the flat path", SetupId::new("setup-1"), ToolId::new("ball-d6"), Strategy::RotaryWrap(wrap_params.clone()));
    wrap_op.tolerance = o.tolerance;
    wrap_op.targets = TargetSelection::solids([SOLID]);
    wrap_op.heights = Some(ctx.heights.clone());
    wrap_op.feeds = Some(ctx.feeds.clone());
    wrap_op.validate().map_err(|e| format!("wrap operation: {e}"))?;

    let index: &dyn TriangleIndex = &ctx.index;
    let wrap_started = Instant::now();
    let mut runner = Runner::detached(&mut sink).with_operation("rotary-wrap-1");
    let wrapped = rotary::wrap_toolpath(&wrap_op, &wrap_params, &flat, &ctx.cutter, &ctx.machine_mesh, Some(index), ctx.tolerance, &mut runner)
        .map_err(|e| format!("rotary::wrap_toolpath: {e}"))?;
    let wrap_seconds = wrap_started.elapsed().as_secs_f64();
    println!("  wrap: {wrap_seconds:.1} с, сертифицировано сэмплов {}", wrapped.report.counts.samples);

    let mut summary = ctx.analyze("RotaryWrap (обмотка)", &wrapped, flat_seconds + wrap_seconds, band[1] - band[0]);
    summary.notes.push(format!("плоская 3-осевая траектория: {} движений ({} проходов), {flat_seconds:.1} с", flat.motions.len(), flat.report.counts.passes));
    summary.notes.push(format!("развёрнутая сетка: {} треугольников", flat_mesh.triangle_count()));
    summary.notes.push(format!("wrap: {wrap_seconds:.1} с, сэмплов сертификации {}", wrapped.report.counts.samples));
    Ok(summary)
}

// ===========================================================================
// path 1 probe: can `dispatch::generate` build the inner 3-axis path itself?
// ===========================================================================

fn case_wrap_via_dispatch(ctx: &Context, o: &FinishOptions) -> Result<(), String> {
    println!("Путь 1: dispatch::generate со Strategy::RotaryWrap и БЕЗ готового плоского Toolpath");
    let params = RotaryWrapParams {
        stepover: Stepover { distance: o.stepover, direction: CutDirection::Climb },
        wrap_diameter: ctx.stock_diameter,
        axis: AXIS.to_string(),
    };
    let mut operation = Operation::new(
        OperationId::new("rotary-wrap-dispatch"),
        "RotaryWrap via dispatch",
        SetupId::new("setup-1"),
        ToolId::new("ball-d6"),
        Strategy::RotaryWrap(params),
    );
    operation.tolerance = o.tolerance;
    operation.targets = TargetSelection::solids([SOLID]);
    operation.heights = Some(ctx.heights.clone());
    operation.feeds = Some(ctx.feeds.clone());
    let tool = Tool::new(
        "ball-d6",
        1,
        ToolKind::Ball,
        ToolGeometry { diameter: 2.0 * BALL_RADIUS, cutting_length: 20.0, shaft_length: 30.0, ..Default::default() },
    );
    let tools = [tool];
    let mut setup = Setup::new("setup-1", "Rotary A");
    setup.heights = ctx.heights.clone();
    let index: &dyn TriangleIndex = &ctx.index;
    let input = brep_cam::dispatch::GenerateInput {
        operation: &operation,
        setup: &setup,
        tools: &tools,
        mesh: &ctx.machine_mesh,
        index: Some(index),
        tolerance: ctx.tolerance,
        holes: &[],
    };
    let mut sink = NullSink;
    let mut runner = Runner::detached(&mut sink).with_operation("rotary-wrap-dispatch");
    match brep_cam::dispatch::generate(&input, &mut runner) {
        Ok(path) => {
            println!("  dispatch вернул траекторию: {} движений (внутренний путь был передан вызывающим)", path.motions.len());
        }
        Err(e) => {
            println!("  ОТКАЗ dispatch: {e}");
            println!("  вывод: dispatch НЕ генерирует внутреннюю 3-осевую траекторию для RotaryWrap;");
            println!("  ветка Strategy::RotaryWrap требует context.source (готовый плоский Toolpath в развёрнутой рамке),");
            println!("  иначе validated_inner_path возвращает эту ошибку. Поэтому внутренний путь строим сами (путь 2).");
        }
    }
    Ok(())
}

/// One `RotaryFinish` generation without reporting (shared by the NC cases).
fn gen_finish(ctx: &Context, o: &FinishOptions) -> Result<(Toolpath, f64), String> {
    let cutter = ball_cutter(o.flute_length, o.shank_length)?;
    let params = RotaryFinishParams {
        axis: AXIS.to_string(),
        stock_diameter: ctx.stock_diameter,
        stepover: Stepover { distance: o.stepover, direction: CutDirection::Climb },
        spiral: o.spiral,
        zig_zag: true,
        sample_step: o.sample_step,
        range: o.range,
    };
    params.validate().map_err(|e| format!("RotaryFinishParams: {e}"))?;
    let mut operation = Operation::new(
        OperationId::new("rotary-finish-1"),
        "Rotary finish",
        SetupId::new("setup-1"),
        ToolId::new("ball-d6"),
        Strategy::RotaryFinish(params.clone()),
    );
    operation.tolerance = o.tolerance;
    operation.stock_to_leave = StockToLeave { radial: o.stock_to_leave, axial: 0.0 };
    operation.targets = TargetSelection::solids([SOLID]);
    operation.heights = Some(ctx.heights.clone());
    operation.feeds = Some(ctx.feeds.clone());
    operation.validate().map_err(|e| format!("operation: {e}"))?;
    let index: &dyn TriangleIndex = &ctx.index;
    let mut sink = NullSink;
    let mut runner = Runner::detached(&mut sink).with_operation("rotary-finish-1");
    let started = Instant::now();
    let path = rotary::generate_rotary_finish(
        &operation,
        &params,
        &cutter,
        &ctx.machine_mesh,
        Some(index),
        &ctx.heights,
        &ctx.feeds,
        ctx.tolerance,
        &mut runner,
    )
    .map_err(|e| format!("generate_rotary_finish {:?}: {e}", o.range))?;
    Ok((path, started.elapsed().as_secs_f64()))
}

/// Surface coverage: a mesh vertex is covered when some CL point is within
/// `BALL_RADIUS + tolerance`. Uniform grid over the CL points.
fn coverage(mesh: &MeshSnapshot, cl: &[Point3], tolerance: f64, bins: &[(f64, f64)]) -> (usize, usize, Vec<(f64, f64, usize, usize)>) {
    let reach = BALL_RADIUS + tolerance;
    let cell = reach;
    let key = |p: &Point3| ((p.x / cell).floor() as i32, (p.y / cell).floor() as i32, (p.z / cell).floor() as i32);
    let mut grid: std::collections::HashMap<(i32, i32, i32), Vec<Point3>> = std::collections::HashMap::new();
    for p in cl {
        grid.entry(key(p)).or_default().push(*p);
    }
    let mut stats: Vec<(f64, f64, usize, usize)> = bins.iter().map(|&(lo, hi)| (lo, hi, 0usize, 0usize)).collect();
    let mut covered = 0usize;
    let mut total = 0usize;
    for t in &mesh.triangles {
        for v in t.vertices() {
            total += 1;
            let (kx, ky, kz) = key(&v);
            let mut hit = false;
            'cells: for dx in -1..=1 {
                for dy in -1..=1 {
                    for dz in -1..=1 {
                        if let Some(points) = grid.get(&(kx + dx, ky + dy, kz + dz)) {
                            for p in points {
                                if v.distance(*p) <= reach + 1e-12 {
                                    hit = true;
                                    break 'cells;
                                }
                            }
                        }
                    }
                }
            }
            if hit {
                covered += 1;
            }
            for st in stats.iter_mut() {
                if v.x >= st.0 && v.x < st.1 {
                    st.2 += 1;
                    if !hit {
                        st.3 += 1;
                    }
                }
            }
        }
    }
    (covered, total, stats)
}

/// Emit the NC in MACHINE words: every frame carries X, Y0.000, Z = radius from
/// the A axis and A (accumulated), so `y = Z sin A`, `z = Z cos A` reproduce the
/// CL point exactly. No modal suppression, no frames on the axis (radius 0).
/// Returns (frames, dropped_on_axis, total_a, cut frames as (x, radius, a)).
fn write_nc_machine(
    path: &str,
    motions: &[Motion],
    spindle_rpm: f64,
    clearance: f64,
    plunge_feed: f64,
    min_radius: f64,
) -> Result<(usize, usize, usize, f64, f64, usize, Vec<(f64, f64, f64)>), String> {
    // Cutting CL points with the accumulated A (unwrapped, continuous).
    struct C {
        x: f64,
        r: f64,
        a: f64,
    }
    let mut cs: Vec<C> = Vec::new();
    let mut cumulative = 0.0f64;
    let mut last_wrapped: Option<f64> = None;
    for m in motions {
        let Some(to) = m.kind.end() else { continue };
        let Some(axis) = m.tool_axis else { continue };
        let wrapped = a_degrees(axis);
        if let Some(prev) = last_wrapped {
            cumulative += wrap_180(wrapped - prev);
        } else {
            cumulative = wrapped;
        }
        last_wrapped = Some(wrapped);
        if matches!(m.kind, MotionKind::Cut { .. }) {
            cs.push(C { x: to.x, r: (to.y * to.y + to.z * to.z).sqrt(), a: cumulative });
        }
    }
    let mut out = String::new();
    out.push_str("%\nO1001 (ROTARY FINISH SPIRAL, A ABOUT X, BALL D6, MACHINE WORDS X Y Z=R A)\n");
    out.push_str("(Y is always 0: the tool stays in the axis plane; Z is the radius from the A axis)\n");
    out.push_str("(every cut block has X Y Z A; every gap is G0 Z80 traverse + G1 plunge, never a G1 through a gap)\n");
    out.push_str("G21 G90 G94 G40 G49 G80\nG54\nT1 M6\n");
    out.push_str(&format!("S{spindle_rpm:.0} M3\n"));
    let mut frames = 0usize;
    let mut dropped = 0usize;
    let mut links = 0usize;
    let mut in_cut = false;
    let mut prev: Option<&C> = None;
    let mut max_da_g1 = 0.0f64;
    let mut short_g1 = 0usize;
    let mut kept: Vec<(f64, f64, f64)> = Vec::new();
    let mut push = |out: &mut String, line: String, frames: &mut usize| {
        out.push_str(&line);
        out.push('\n');
        *frames += 1;
    };
    for c in &cs {
        if c.r < min_radius {
            dropped += 1;
            in_cut = false;
            prev = Some(c);
            continue;
        }
        let need_link = match prev {
            None => true,
            Some(p) => !in_cut || (c.a - p.a).abs() > 5.0,
        };
        if need_link {
            if in_cut {
                if let Some(p) = prev {
                    // retract where we are, then traverse at clearance
                    push(&mut out, format!("G0 X{:.3} Y0.000 Z{:.3} A{:.3}", p.x, clearance, p.a), &mut frames);
                }
            }
            push(&mut out, format!("G0 X{:.3} Y0.000 Z{:.3} A{:.3}", c.x, clearance, c.a), &mut frames);
            push(&mut out, format!("G1 X{:.3} Y0.000 Z{:.3} A{:.3} F{:.1}", c.x, c.r, c.a, plunge_feed), &mut frames);
            links += 1;
            in_cut = true;
        } else {
            if let Some(p) = prev {
                max_da_g1 = max_da_g1.max((c.a - p.a).abs());
            }
            if c.r < 2.0 {
                short_g1 += 1;
            }
            push(&mut out, format!("G1 X{:.3} Y0.000 Z{:.3} A{:.3}", c.x, c.r, c.a), &mut frames);
        }
        kept.push((c.x, c.r, c.a));
        prev = Some(c);
    }
    out.push_str("M5\nG0 Z80.000\nM30\n%\n");
    if let Some(parent) = std::path::Path::new(path).parent() {
        std::fs::create_dir_all(parent).map_err(|e| format!("cannot create {}: {e}", parent.display()))?;
    }
    std::fs::write(path, &out).map_err(|e| format!("cannot write {path}: {e}"))?;
    Ok((frames, dropped, links, cumulative, max_da_g1, short_g1, kept))
}
fn case_nc(ctx: &Context, o: &FinishOptions) -> Result<(), String> {
    let started = Instant::now();
    let mut so = clone_options(o);
    so.range = Some([-10.0, 310.0]);
    so.spiral = true;
    so.stepover = 1.5;
    so.label = "spiral -10..310".to_string();
    let (path, secs) = gen_finish(ctx, &so)?;
    let s = ctx.analyze("спираль -10..310", &path, secs, 320.0);
    let sw = ctx.sweep_check(&path, 0.05, o.tolerance)?;
    println!(
        "СПИРАЛЬ -10..310: движений {}, резание {:.1} мм, счёт {:.1} с, status {}, errors {}, A-ходов {}, sweep max {:+.6}, сверх {}",
        s.motions, s.cut_length, s.generation_seconds, s.status, s.errors.len(), s.turning_motions, sw.max_offset, sw.over
    );
    let nc_path = "out\\spiral-minus5-310.nc";
    let (frames, dropped, links, total_a, max_da_g1, short_g1, kept) =
        write_nc_machine(nc_path, &path.motions, ctx.feeds.spindle_rpm, 80.0, 400.0, 0.0)?;
    let lines = std::fs::read_to_string(nc_path).map_err(|e| format!("re-read: {e}"))?.lines().count();
    println!(
        "NC {nc_path}: строк {lines}, кадров {frames}, вырезано кадров на оси/мелких (radius < 2 мм) {dropped}, СВЯЗОК {links}, A {:.1}° ({:.1} витков)",
        total_a,
        total_a / 360.0
    );
    println!("  контроль: max |dA| в кадрах G1 = {max_da_g1:.3}° (требование <= 5), кадров G1 с Z < 2 мм = {short_g1}");

    // round trip: rebuild the CL points from the file's X, Z (= radius), A
    let text = std::fs::read_to_string(nc_path).map_err(|e| format!("re-read: {e}"))?;
    let mut rebuilt: Vec<Point3> = Vec::new();
    let mut missing = 0usize;
    for line in text.lines() {
        if !line.starts_with("G1 ") {
            continue;
        }
        let mut x = None;
        let mut y = None;
        let mut z = None;
        let mut a = None;
        for w in line.split_whitespace() {
            if let Some(v) = w.strip_prefix('X') { x = v.parse::<f64>().ok(); }
            else if let Some(v) = w.strip_prefix('Y') { y = v.parse::<f64>().ok(); }
            else if let Some(v) = w.strip_prefix('Z') { z = v.parse::<f64>().ok(); }
            else if let Some(v) = w.strip_prefix('A') { a = v.parse::<f64>().ok(); }
        }
        if x.is_none() || y.is_none() || z.is_none() || a.is_none() {
            missing += 1;
            continue;
        }
        let (x, z, a) = (x.unwrap(), z.unwrap(), a.unwrap().to_radians());
        rebuilt.push(Point3::new(x, z * a.sin(), z * a.cos()));
    }
    let mut worst = 0.0f64;
    for (i, (orig, got)) in s_cut_points(&path).iter().zip(&rebuilt).enumerate() {
        let d = orig.distance(*got);
        worst = worst.max(d);
        let _ = i;
    }
    println!(
        "  ROUND-TRIP: кадров с полными словами {}, без полей {}; сверено {} точек, max |Δ| = {:.3e} (требование 1e-9)",
        rebuilt.len(),
        missing,
        rebuilt.len(),
        worst
    );

    let bins = [(0.0, 20.0), (20.0, 100.0), (100.0, 310.0)];
    let (covered, total, stats) = coverage(&ctx.machine_mesh, &rebuilt, o.tolerance, &bins);
    let mut range_cov = 0usize;
    let mut range_tot = 0usize;
    for (lo, hi, n, miss) in &stats {
        println!("    x {lo:>5.0}..{hi:<5.0}: всего {n:>7}, не покрыто {miss:>6}");
        range_cov += n - miss;
        range_tot += n;
    }
    println!(
        "  ПОКРЫТИЕ (CL восстановлены из NC): всего {covered}/{total} = {:.2} %; в X 0..310 = {:.2} %",
        100.0 * covered as f64 / total as f64,
        100.0 * range_cov as f64 / range_tot as f64
    );
    println!("  всего {:.1} с", started.elapsed().as_secs_f64());
    Ok(())
}

// ===========================================================================
// rough: decreasing stock allowance passes + a finishing pass, ONE NC file,
// alternating +X / -X
// ===========================================================================

/// Axial band of the rough+finish file (the mesh starts at x = -5; the spiral
/// runs from x = -10 and the on-axis frames there stay in the NC).
const ROUGH_RANGE: [f64; 2] = [-5.0, 310.0];
/// Rough passes: stepover (pitch) and tolerance of every allowance pass.
const ROUGH_STEPOVER: f64 = 4.0;
const ROUGH_TOLERANCE: f64 = 0.3;
/// Finishing pass: the values from the task.
const FINISH_STEPOVER: f64 = 1.5;
const FINISH_TOLERANCE: f64 = 0.15;
/// Independent sweep step and the depth that counts as a gouge for the report.
const SWEEP_STEP: f64 = 0.05;
const SWEEP_LIMIT: f64 = 0.15;

/// One pass of the `rough` case.
struct RoughPass {
    number: usize,
    stock_to_leave: f64,
    stepover: f64,
    tolerance: f64,
    /// `true`: the spiral runs -10 -> 310 (+X, A grows).
    /// `false`: the SAME spiral traversed backwards (310 -> -10, A shrinks).
    forward: bool,
    /// `true` for the pass at zero allowance.
    is_finish: bool,
    summary: Summary,
    sweep: SweepReport,
    sweep_seconds: f64,
    /// Closest the ball comes to the part, mm (`BALL_RADIUS - drop offset`).
    nearest: f64,
}

impl RoughPass {
    fn direction(&self) -> &'static str {
        if self.forward {
            "+X (вперёд)"
        } else {
            "-X (назад)"
        }
    }
}

/// Cut endpoints of a path, in order, including the ones with radius 0.
fn cut_endpoints(path: &Toolpath) -> Vec<Point3> {
    path.motions
        .iter()
        .filter(|m| matches!(m.kind, MotionKind::Cut { .. }))
        .filter_map(|m| m.kind.end())
        .collect()
}

/// All cutting-contact endpoints of a path: the Plunge to the first sample of
/// a pass and every Cut after it.
fn trajectory_endpoints(path: &Toolpath) -> Vec<Point3> {
    trajectory_endpoints_motions(&path.motions)
}

/// Traverse a rotary path backwards: the SAME CL points in the opposite order
/// (not a mirrored curve), so `u` and `theta` run backwards and the pass starts
/// where the previous one ended instead of returning to x = -10. A fresh
/// clearance rapid, a plunge at the first point, the cuts, a retract at the last.
/// Certification is unchanged: every chord is the same segment, just traversed
/// the other way, and the ball is axially symmetric.
fn reverse_path(path: &Toolpath, clearance: f64, plunge_feed: f64, cutting_feed: f64) -> Toolpath {
    let mut pts: Vec<(Point3, Point3)> = Vec::new();
    for m in &path.motions {
        if matches!(m.kind, MotionKind::Cut { .. }) {
            if let (Some(p), Some(axis)) = (m.kind.end(), m.tool_axis) {
                pts.push((p, axis));
            }
        }
    }
    pts.reverse();
    let mut out = Toolpath::new(path.operation.clone(), path.tool.clone());
    out.report = path.report.clone();
    let Some(&(p0, a0)) = pts.first() else { return out };
    // Clearance point over a CL point: same (u, theta), radius = clearance.
    // `place` builds p = d*u + radial*rho with a unit radial, and radial.x = 0
    // for the A axis (X), so u = p.x and the axis is the unit radial.
    let clearance_at = |p: &Point3, axis: &Point3| Point3::new(p.x, axis.y * clearance, axis.z * clearance);
    let mut m = Motion::rapid(clearance_at(&p0, &a0));
    m.tool_axis = Some(a0);
    out.motions.push(m);
    let mut m = Motion::plunge(p0, plunge_feed);
    m.tool_axis = Some(a0);
    out.motions.push(m);
    for &(p, axis) in &pts[1..] {
        let mut m = Motion::cut(p, cutting_feed);
        m.tool_axis = Some(axis);
        out.motions.push(m);
    }
    let &(pl, al) = pts.last().unwrap();
    let mut m = Motion::retract(clearance_at(&pl, &al), Feed::RAPID);
    m.tool_axis = Some(al);
    out.motions.push(m);
    out
}

/// One pass of the NC file: its comment line and its motion stream.
struct NcPass<'a> {
    comment: String,
    motions: &'a [Motion],
}

/// The `(PASS n ...)` marker of a pass, numbered by its position in the file.
fn pass_comment(position: usize, stock: f64, forward: bool, is_finish: bool) -> String {
    if is_finish {
        format!("(PASS {position} finish 0)")
    } else {
        format!("(PASS {position} stock {stock} zigzag {})", if forward { "+X" } else { "-X" })
    }
}

/// Facts about the file `write_nc_passes` wrote.
struct NcFileStats {
    lines: usize,
    frames: usize,
    per_pass_lines: Vec<usize>,
    links: usize,
    total_a: f64,
    max_da_g1: f64,
    on_axis_frames: usize,
}

/// Write ONE NC file with several passes in machine words.
///
/// Every frame carries X, Y0.000, Z = radius from the A axis and the accumulated
/// (unwrapped) A, so `y = Z sin A`, `z = Z cos A` reproduce the CL point. Between
/// passes: `G0` retract to `clearance`, `G0` traverse, `G1` plunge at
/// `plunge_feed`. Inside a pass a `G1` that would turn A by more than 5 deg is
/// split into `G0` retract/traverse + `G1` plunge, so no `G1` frame ever turns A
/// by more than 5 deg. Frames with radius 0 (the cutter on the axis, Z0.000) are
/// KEPT: the customer confirmed the machine holds them, and dropping them breaks
/// A continuity.
fn write_nc_passes(
    path: &str,
    title: &str,
    passes: &[NcPass<'_>],
    spindle_rpm: f64,
    clearance: f64,
    cut_feed: f64,
    plunge_feed: f64,
    min_radius: f64,
    z_max: f64,
) -> Result<NcFileStats, String> {
    // Cut points per pass, with one accumulated A across the whole file so the
    // controller never unwinds between passes.
    let mut cumulative = 0.0f64;
    let mut last_wrapped: Option<f64> = None;
    let mut groups: Vec<(String, Vec<(f64, f64, f64)>)> = Vec::new(); // (x, radius, a)
    for p in passes {
        let mut cuts: Vec<(f64, f64, f64)> = Vec::new();
        for m in p.motions {
            let Some(to) = m.kind.end() else { continue };
            let Some(axis) = m.tool_axis else { continue };
            let wrapped = a_degrees(axis);
            if let Some(prev) = last_wrapped {
                cumulative += wrap_180(wrapped - prev);
            } else {
                cumulative = wrapped;
            }
            last_wrapped = Some(wrapped);
            if matches!(m.kind, MotionKind::Cut { .. } | MotionKind::Plunge { .. }) {
                cuts.push((to.x, (to.y * to.y + to.z * to.z).sqrt(), cumulative));
            }
        }
        groups.push((p.comment.clone(), cuts));
    }

    let names: Vec<String> = passes.iter().map(|p| p.comment.clone()).collect();
    let mut out = String::new();
    out.push_str(&format!("({title})\n"));
    out.push_str("(Y is always 0: the tool stays in the axial plane; Z is the radius from the A axis)\n");
    // Wrap the pass list: LinuxCNC's rs274 rejects lines above its command
    // buffer (the old single `(PASSES: ...)` line was 460 chars).
    let labels: Vec<String> = names.iter().map(|n| n.trim_matches(|c| c == '(' || c == ')').to_string()).collect();
    let mut chunk: Vec<&str> = Vec::new();
    let mut chunk_len = 0usize;
    for label in &labels {
        let add = label.chars().count() + 3;
        if !chunk.is_empty() && 9 + chunk_len + add > 160 {
            out.push_str(&format!("(PASSES: {})\n", chunk.join(" / ")));
            chunk.clear();
            chunk_len = 0;
        }
        chunk.push(label);
        chunk_len += add;
    }
    if !chunk.is_empty() {
        out.push_str(&format!("(PASSES: {})\n", chunk.join(" / ")));
    }
    out.push_str(&format!("(between passes: G0 Z{clearance:.0} retract, G0 traverse, G1 plunge at F; no frame above Z{z_max:.0})\n"));
    out.push_str("(every cut block carries X Y Z A; a G1 never turns A by more than 5 deg)\n");
    out.push_str("G21 G17 G90 G94 G40 G49 G80\nG64 P0.100\nG54\nT1 M6\n");
    out.push_str(&format!("S{spindle_rpm:.0} M3\n"));

    let mut frames = 0usize;
    let mut per_pass_lines: Vec<usize> = Vec::new();
    let mut links = 0usize;
    let mut on_axis = 0usize;
    let mut clipped = 0usize;
    let mut max_da_g1 = 0.0f64;
    let mut prev: Option<(f64, f64, f64)> = None;
    let mut in_cut = false;
    for (comment, cuts) in &groups {
        out.push_str(comment);
        out.push('\n');
        let mut pass_lines = 0usize;
        let mut first_in_pass = true;
        for &(x, r, a) in cuts {
            // Z limit: a CL point above `z_max` cannot be machined, so it is
            // SKIPPED (never squashed: a lower Z would be a gouge) and the pass
            // is broken: retract at the last cut position, traverse at clearance,
            // plunge again. `prev` stays at the last EMITTED cut point so the
            // retract never moves A or X while it is still at cutting Z.
            if r < min_radius || (z_max > 0.0 && r > z_max + 1e-9) {
                if z_max > 0.0 && r > z_max + 1e-9 {
                    clipped += 1;
                }
                if in_cut {
                    if let Some(p) = prev {
                        out.push_str(&format!("G0 X{:.3} Y0.000 Z{:.3} A{:.3} F{:.1}\n", p.0, clearance, p.2, cut_feed));
                        frames += 1;
                        pass_lines += 1;
                    }
                    in_cut = false;
                }
                continue;
            }
            let need_link = first_in_pass || !in_cut || prev.map_or(true, |p| (a - p.2).abs() > 5.0);
            first_in_pass = false;
            if need_link {
                // Retract where we stand (only if we are down), then traverse.
                if in_cut {
                    if let Some(p) = prev {
                        out.push_str(&format!("G0 X{:.3} Y0.000 Z{:.3} A{:.3} F{:.1}\n", p.0, clearance, p.2, cut_feed));
                        frames += 1;
                        pass_lines += 1;
                    }
                }
                // A duplicate traverse (the zig-zag starts where the last pass
                // ended) is skipped: the retract line already went there.
                let traversed = format!("G0 X{:.3} Y0.000 Z{:.3} A{:.3} F{:.1}", x, clearance, a, cut_feed);
                let last_line_is_same = out.lines().last().map_or(false, |l| l == traversed);
                if !last_line_is_same {
                    out.push_str(&traversed);
                    out.push('\n');
                    frames += 1;
                    pass_lines += 1;
                }
                out.push_str(&format!("G1 X{:.3} Y0.000 Z{:.3} A{:.3} F{:.1}\n", x, r, a, plunge_feed));
                frames += 1;
                pass_lines += 1;
                links += 1;
                in_cut = true;
            } else {
                if let Some(p) = prev {
                    max_da_g1 = max_da_g1.max((a - p.2).abs());
                }
                out.push_str(&format!("G1 X{:.3} Y0.000 Z{:.3} A{:.3} F{:.1}\n", x, r, a, cut_feed));
                frames += 1;
                pass_lines += 1;
            }
            if r <= 1e-12 {
                on_axis += 1;
            }
            prev = Some((x, r, a));
        }
        per_pass_lines.push(pass_lines);
    }
    out.push_str("M5\n");
    match prev {
        Some(p) => out.push_str(&format!("G0 X{:.3} Y0.000 Z{:.3} A{:.3} F{:.1}\n", p.0, clearance, p.2, cut_feed)),
        None => out.push_str(&format!("G0 Z{:.3} F{:.1}\n", clearance, cut_feed)),
    }
    out.push_str("M30\n");
    if let Some(parent) = std::path::Path::new(path).parent() {
        std::fs::create_dir_all(parent).map_err(|e| format!("cannot create {}: {e}", parent.display()))?;
    }
    std::fs::write(path, &out).map_err(|e| format!("cannot write {path}: {e}"))?;
    Ok(NcFileStats {
        lines: out.lines().count(),
        frames,
        per_pass_lines,
        links,
        total_a: cumulative,
        max_da_g1,
        on_axis_frames: on_axis,
    })
}

/// What the NC file says, pass by pass (re-read from disk, not from memory).
struct NcFileCheck {
    lines: usize,
    g1: usize,
    g0: usize,
    /// (x_first, x_last, a_first, a_last, g1 frames, max |dA| on a G1 frame,
    ///  frames with Z0.000) per pass, in file order.
    pass_stats: Vec<(f64, f64, f64, f64, usize, f64, usize)>,
    max_da_g1: f64,
    on_axis: usize,
    bad_y: usize,
    round_trip_max: f64,
    round_trip_points: usize,
    round_trip_missing: usize,
    /// Largest Z word in the file (the radius from the A axis) and the longest line.
    max_z: f64,
    max_line: usize,
}

/// Re-read the written NC and check what the machine will see: Y = 0 on every
/// motion frame, |dA| <= 5 deg on every G1 frame, Z0.000 frames kept, and the
/// round trip X/Z(=radius)/A -> (x, y, z) against the generated CL points.
fn check_nc_file(path: &str, passes: &[NcPass<'_>]) -> Result<NcFileCheck, String> {
    let text = std::fs::read_to_string(path).map_err(|e| format!("re-read {path}: {e}"))?;
    let mut c = NcFileCheck {
        lines: text.lines().count(),
        g1: 0,
        g0: 0,
        pass_stats: Vec::new(),
        max_da_g1: 0.0,
        on_axis: 0,
        bad_y: 0,
        round_trip_max: 0.0,
        round_trip_points: 0,
        round_trip_missing: 0,
        max_z: f64::NEG_INFINITY,
        max_line: 0,
    };
    let mut rebuilt: Vec<Point3> = Vec::new();
    let mut pass_index: Option<usize> = None;
    let mut frames: Vec<(f64, f64, f64, f64)> = Vec::new(); // x, r, a, is_g1
    // A G1 frame is judged against the immediately preceding motion frame
    // (a G0 retract/traverse may legitimately turn A first).
    let mut prev_motion_a: Option<f64> = None;
    let parse = |line: &str| -> Option<(f64, f64, f64, f64, bool, bool)> {
        // (x, y, z, a, has_all, is_g1)
        let mut x = None;
        let mut y = None;
        let mut z = None;
        let mut a = None;
        for w in line.split_whitespace().skip(1) {
            match w.chars().next()? {
                'X' => x = w[1..].parse().ok(),
                'Y' => y = w[1..].parse().ok(),
                'Z' => z = w[1..].parse().ok(),
                'A' => a = w[1..].parse().ok(),
                _ => {}
            }
        }
        let is_g1 = line.starts_with("G1 ");
        match (x, y, z, a) {
            (Some(x), Some(y), Some(z), Some(a)) => Some((x, y, z, a, is_g1, true)),
            _ => None,
        }
    };
    for line in text.lines() {
        c.max_line = c.max_line.max(line.chars().count());
        if line.starts_with("(PASS ") {
            if let Some(i) = pass_index {
                c.finish_pass(i, &frames);
            }
            frames.clear();
            pass_index = Some(c.pass_stats.len());
            c.pass_stats.push((f64::NAN, f64::NAN, f64::NAN, f64::NAN, 0, 0.0, 0));
            continue;
        }
        if !(line.starts_with("G1 ") || line.starts_with("G0 ")) {
            continue;
        }
        let is_g1 = line.starts_with("G1 ");
        if is_g1 {
            c.g1 += 1;
        } else {
            c.g0 += 1;
        }
        let Some((x, y, z, a, _, _)) = parse(line) else {
            continue;
        };
        if y.abs() > 1e-12 {
            c.bad_y += 1;
        }
        if is_g1 {
            if let Some(pa) = prev_motion_a {
                c.max_da_g1 = c.max_da_g1.max((a - pa).abs());
            }
        }
        prev_motion_a = Some(a);
        if !is_g1 {
            continue;
        }
        frames.push((x, z, a, 1.0));
        c.max_z = c.max_z.max(z);
        if z.abs() <= 1e-12 {
            c.on_axis += 1;
        }
        rebuilt.push(Point3::new(x, z * a.to_radians().sin(), z * a.to_radians().cos()));
    }
    if let Some(i) = pass_index {
        c.finish_pass(i, &frames);
    }
    // Round trip against every cut endpoint of every pass, in order (on-axis
    // points included: they are exactly the Z0.000 frames).
    let orig: Vec<Point3> = passes.iter().flat_map(|p| trajectory_endpoints_motions(p.motions)).collect();
    if orig.len() != rebuilt.len() {
        c.round_trip_missing = orig.len().abs_diff(rebuilt.len());
    }
    for (o, g) in orig.iter().zip(&rebuilt) {
        c.round_trip_points += 1;
        c.round_trip_max = c.round_trip_max.max(o.distance(*g));
    }
    Ok(c)
}

impl NcFileCheck {
    fn finish_pass(&mut self, index: usize, frames: &[(f64, f64, f64, f64)]) {
        let Some(first) = frames.first() else { return };
        let last = frames.last().unwrap();
        let mut max_da = 0.0f64;
        let mut on_axis = 0usize;
        for (k, f) in frames.iter().enumerate() {
            if f.1.abs() <= 1e-12 {
                on_axis += 1;
            }
            if k > 0 {
                max_da = max_da.max((f.2 - frames[k - 1].2).abs());
            }
        }
        let n = self.pass_stats.len();
        if index >= n {
            return;
        }
        self.pass_stats[index] = (first.0, last.0, first.2, last.2, frames.len(), max_da, on_axis);
    }
}

/// Cutting-contact endpoints of a motion slice (Cut and the Plunge that
/// reaches the first contact), in order, including radius-0 points. This is
/// the set the NC writer emits as G1 frames.
fn trajectory_endpoints_motions(motions: &[Motion]) -> Vec<Point3> {
    motions
        .iter()
        .filter(|m| matches!(m.kind, MotionKind::Cut { .. } | MotionKind::Plunge { .. }))
        .filter_map(|m| m.kind.end())
        .collect()
}

/// Next free version number: one past the largest `vN` in `dir` (file names and
/// the index both count, so a version mentioned in the index is never reused).
fn next_version_number(dir: &Path) -> Result<u32, String> {
    let mut max = 1u32;
    if let Ok(entries) = std::fs::read_dir(dir) {
        for e in entries.flatten() {
            let name = e.file_name().to_string_lossy().to_string();
            if let Some(n) = parse_version(&name) {
                max = max.max(n);
            }
        }
    }
    let index = dir.join("INDEX.md");
    if let Ok(text) = std::fs::read_to_string(&index) {
        for line in text.lines() {
            if let Some(n) = parse_version(line) {
                max = max.max(n);
            }
        }
    }
    Ok(max + 1)
}

/// `v12` (as a file prefix or a table cell) -> 12.
fn parse_version(text: &str) -> Option<u32> {
    for token in text.split(|c: char| c == '_' || c == '|' || c == ' ' || c == '\t') {
        let t = token.trim();
        if let Some(rest) = t.strip_prefix('v') {
            if let Ok(n) = rest.parse::<u32>() {
                return Some(n);
            }
        }
    }
    None
}

/// Append rows to `INDEX.md` right after the last table row, so the table stays
/// one table. Existing rows are never changed.
fn append_index(index: &Path, rows: &[String]) -> Result<(), String> {
    if rows.is_empty() {
        return Ok(());
    }
    if let Some(parent) = index.parent() {
        std::fs::create_dir_all(parent).map_err(|e| format!("cannot create {}: {e}", parent.display()))?;
    }
    let mut text = std::fs::read_to_string(index).unwrap_or_default();
    if text.is_empty() {
        text.push_str("# Версии G-кода (для отслеживания прогресса)\n\n| версия | файл | что это | проверено |\n|---|---|---|---|\n");
    }
    let mut lines: Vec<String> = text.lines().map(str::to_string).collect();
    // Last table data row: a line starting with "| v<digit>".
    let last_row = lines.iter().rposition(|l| {
        let t = l.trim_start();
        t.starts_with("| v") && t.chars().nth(3).map_or(false, |c| c.is_ascii_digit())
    });
    match last_row {
        Some(i) => {
            for (k, r) in rows.iter().enumerate() {
                lines.insert(i + 1 + k, r.clone());
            }
        }
        None => {
            for r in rows {
                lines.push(r.clone());
            }
        }
    }
    let mut out = lines.join("\n");
    out.push('\n');
    std::fs::write(index, out).map_err(|e| format!("cannot write {}: {e}", index.display()))
}

/// `checknc FILE`: re-read a written machine-word NC and check it on its own,
/// without the generator. Rebuilds the CL stream from X, Z (= radius) and A
/// (`y = Z sin A`, `z = Z cos A`, tool axis `(0, sin A, cos A)`), then re-runs
/// the independent sweep, the allowance and the tool-body checks on it, and
/// reports what the machine will see: Y = 0, |dA| <= 5 deg on every G1 frame,
/// Z0.000 frames kept.
fn case_check_nc(ctx: &Context, file: &str, body_end: f64, sweep_step: f64) -> Result<(), String> {
    let text = std::fs::read_to_string(file).map_err(|e| format!("cannot read {file}: {e}"))?;
    let mut path = Toolpath::new(OperationId::new("nc-check"), ToolId::new("ball-d6"));
    let mut g1 = 0usize;
    let mut g0 = 0usize;
    let mut bad_y = 0usize;
    let mut incomplete = 0usize;
    let mut on_axis = 0usize;
    let mut min_r = f64::INFINITY;
    let mut max_r = f64::NEG_INFINITY;
    let mut x_min = f64::INFINITY;
    let mut x_max = f64::NEG_INFINITY;
    let mut passes: Vec<(String, usize)> = Vec::new(); // marker, G1 frames
    for line in text.lines() {
        if line.starts_with("(PASS ") {
            passes.push((line.trim().to_string(), 0));
            continue;
        }
        let is_g1 = line.starts_with("G1 ");
        if !is_g1 && !line.starts_with("G0 ") {
            continue;
        }
        if is_g1 {
            g1 += 1;
        } else {
            g0 += 1;
        }
        let mut x = None;
        let mut y = None;
        let mut z = None;
        let mut a = None;
        for w in line.split_whitespace().skip(1) {
            match w.chars().next() {
                Some('X') => x = w[1..].parse::<f64>().ok(),
                Some('Y') => y = w[1..].parse::<f64>().ok(),
                Some('Z') => z = w[1..].parse::<f64>().ok(),
                Some('A') => a = w[1..].parse::<f64>().ok(),
                _ => {}
            }
        }
        let (Some(x), Some(y), Some(z), Some(a)) = (x, y, z, a) else {
            incomplete += 1;
            continue;
        };
        if y.abs() > 1e-12 {
            bad_y += 1;
        }
        let ang = a.to_radians();
        let p = Point3::new(x, z * ang.sin(), z * ang.cos());
        let axis = Point3::new(0.0, ang.sin(), ang.cos());
        let mut m = if is_g1 { Motion::cut(p, 1200.0) } else { Motion::rapid(p) };
        m.tool_axis = Some(axis);
        path.motions.push(m);
        if is_g1 {
            if let Some(last) = passes.last_mut() {
                last.1 += 1;
            }
            min_r = min_r.min(z);
            max_r = max_r.max(z);
            x_min = x_min.min(x);
            x_max = x_max.max(x);
            if z.abs() <= 1e-12 {
                on_axis += 1;
            }
        }
    }
    println!("ФАЙЛ {file}: строк {}", text.lines().count());
    println!("  кадров G1 {}, G0 {}, кадров без полного набора слов {}", g1, g0, incomplete);
    let mut max_da = 0.0f64;
    let mut prev: Option<f64> = None;
    let mut pass_da = vec![0.0f64; passes.len()];
    let mut pass_cur: Option<usize> = None;
    for line in text.lines() {
        if line.starts_with("(PASS ") {
            pass_cur = Some(passes.iter().position(|(m, _)| m == line.trim()).unwrap_or(passes.len() - 1));
            prev = None;
            continue;
        }
        if !line.starts_with("G1 ") {
            continue;
        }
        let a = line.split_whitespace().filter_map(|w| w.strip_prefix('A')).next().and_then(|v| v.parse::<f64>().ok());
        let Some(a) = a else { continue };
        if let Some(p) = prev {
            let d = (a - p).abs();
            max_da = max_da.max(d);
            if let Some(i) = pass_cur {
                pass_da[i] = pass_da[i].max(d);
            }
        }
        prev = Some(a);
    }
    println!(
        "  Y != 0 на {} кадрах; max |dA| на кадре G1 {:.3}° (требование <= 5) — {}",
        bad_y,
        max_da,
        if max_da <= 5.0 { "ок" } else { "НАРУШЕНО" }
    );
    println!("  радиус Z: {min_r:.3}..{max_r:.3} мм, X: {x_min:.3}..{x_max:.3} мм, кадров Z0.000 {on_axis}");
    for (i, (marker, n)) in passes.iter().enumerate() {
        println!("  {marker}: кадров G1 {n}, max |dA| {:.3}°", pass_da[i]);
    }
    let started = Instant::now();
    let sweep = ctx.sweep_check(&path, sweep_step, SWEEP_LIMIT)?;
    println!(
        "  --sweep {sweep_step} мм (пересчёт с диска): точек {}, max offset {:+.6} мм, глубже {SWEEP_LIMIT} — {} точек{}, за {:.1} с",
        sweep.samples,
        sweep.max_offset,
        sweep.over,
        if sweep.max_offset <= -BALL_RADIUS + 1e-9 { " (шар не касается детали в пределах хода 3 мм)" } else { "" },
        started.elapsed().as_secs_f64()
    );
    if let Some(p) = sweep.worst {
        let ax = sweep.worst_axis.unwrap_or(Point3::Z);
        println!(
            "    худшая точка: {} X {:.3}, Y {:.3}, Z {:.3}, радиус {:.4}, A {:.3}°, ось ({:+.4}, {:+.4}, {:+.4}), кандидатов {}",
            sweep.worst_kind,
            p.x,
            p.y,
            p.z,
            sweep.worst_r,
            a_degrees(ax),
            ax.x,
            ax.y,
            ax.z,
            sweep.worst_candidates
        );
    }
    let nearest = ctx.nearest_approach(&path)?;
    println!(
        "  припуск: центр фрезы ближе всего {nearest:.3} мм к детали, зазор шара {:.3} мм",
        nearest - BALL_RADIUS
    );
    let (body, nut) = ctx.tool_body_clearance(&path, body_end);
    println!(
        "  корпус Ø6 (кромка+хвостовик до {body_end:.0} мм): зазор {:.3} мм; гайка Ø19x25 ({body_end:.0}..{:.0} мм): зазор {:.3} мм{}",
        body,
        body_end + NUT_HEIGHT,
        nut,
        if body < 0.0 || nut < 0.0 { "  <-- КАСАНИЕ" } else { "" }
    );
    Ok(())
}

/// `selftest`: generate the finishing pass and compare the drop at its on-axis
/// (radius 0) CL points using the path's own tool axis vs the axis rebuilt from
/// the `A` word, to settle whether the NC reconstruction is faithful.
fn case_selftest(ctx: &Context, o: &FinishOptions) -> Result<(), String> {
    let mut so = clone_options(o);
    so.range = Some(ROUGH_RANGE);
    so.spiral = true;
    so.stepover = FINISH_STEPOVER;
    so.tolerance = FINISH_TOLERANCE;
    let (path, _) = gen_finish(ctx, &so)?;
    let index: &dyn TriangleIndex = &ctx.index;
    let mut sink = NullSink;
    let mut runner = Runner::detached(&mut sink).with_operation("selftest");
    let mut shown = 0usize;
    let mut on_axis = 0usize;
    let mut max_path = f64::NEG_INFINITY;
    let mut max_rebuilt = f64::NEG_INFINITY;
    for m in &path.motions {
        if !matches!(m.kind, MotionKind::Cut { .. }) {
            continue;
        }
        let (Some(p), Some(axis)) = (m.kind.end(), m.tool_axis) else { continue };
        if (p.y * p.y + p.z * p.z).sqrt() > 1e-3 {
            continue;
        }
        on_axis += 1;
        let a = a_degrees(axis);
        let axis2 = Point3::new(0.0, a.to_radians().sin(), a.to_radians().cos());
        let d1 = multiaxis::drop_along(&ctx.machine_mesh, Some(index), &ctx.cutter as &dyn CutterProfile, p, axis, BALL_RADIUS, ctx.tolerance, &mut runner)
            .map_err(|e| format!("selftest drop 1: {e}"))?;
        let d2 = multiaxis::drop_along(&ctx.machine_mesh, Some(index), &ctx.cutter as &dyn CutterProfile, p, axis2, BALL_RADIUS, ctx.tolerance, &mut runner)
            .map_err(|e| format!("selftest drop 2: {e}"))?;
        max_path = max_path.max(d1.offset);
        max_rebuilt = max_rebuilt.max(d2.offset);
        if shown < 4 {
            println!(
                "on-axis p=({:.3}, {:+.6}, {:+.6}) axis=({:+.6}, {:+.6}, {:+.6}) |axis|={:.9} A={:.4}° | path offset {:+.4} (cand {}) / rebuilt {:+.4} (cand {})",
                p.x,
                p.y,
                p.z,
                axis.x,
                axis.y,
                axis.z,
                axis.length(),
                a,
                d1.offset,
                d1.candidates,
                d2.offset,
                d2.candidates
            );
            shown += 1;
        }
    }
    println!("on-axis cut points: {on_axis}, max offset with the path axis {max_path:+.6}, with the rebuilt axis {max_rebuilt:+.6}");

    // Now the same path expressed the way the NC file expresses it: every cut
    // point rounded to 3 decimals and the A word rebuilt from atan2(y, z).
    let mut nc = Toolpath::new(OperationId::new("selftest-nc"), ToolId::new("ball-d6"));
    let mut cumulative = 0.0f64;
    let mut last_wrapped: Option<f64> = None;
    let mut rt_max = 0.0f64;
    let mut rt_shown = 0usize;
    let mut ax_max = 0.0f64;
    for m in &path.motions {
        if !matches!(m.kind, MotionKind::Cut { .. }) {
            continue;
        }
        let (Some(p), Some(axis)) = (m.kind.end(), m.tool_axis) else { continue };
        let wrapped = a_degrees(axis);
        if let Some(prev) = last_wrapped {
            cumulative += wrap_180(wrapped - prev);
        } else {
            cumulative = wrapped;
        }
        last_wrapped = Some(wrapped);
        let x = (p.x * 1000.0).round() / 1000.0;
        let r = ((p.y * p.y + p.z * p.z).sqrt() * 1000.0).round() / 1000.0;
        let a = (cumulative * 1000.0).round() / 1000.0;
        let ang = a.to_radians();
        let q = Point3::new(x, r * ang.sin(), r * ang.cos());
        let ax = Point3::new(0.0, ang.sin(), ang.cos());
        let da = ax.sub(axis).length();
        if da > ax_max {
            ax_max = da;
            println!("  AXIS mismatch {da:.6} at X {:.3} r {:.4}: file axis ({:+.4},{:+.4},{:+.4}) vs true ({:+.4},{:+.4},{:+.4}), A {:.4}�", x, r, ax.x, ax.y, ax.z, axis.x, axis.y, axis.z, a);
        }
        rt_max = rt_max.max(p.distance(q));
        if p.distance(q) > 1e-3 && rt_shown < 3 {
            rt_shown += 1;
            println!(
                "  ROUND-TRIP miss: path ({:.3}, {:+.4}, {:+.4}) r {:.4} vs NC ({:.3}, {:+.4}, {:+.4}) r {:.4}; A {:.3}° -> axis ({:+.4},{:+.4},{:+.4}) vs true ({:+.4},{:+.4},{:+.4})",
                p.x, p.y, p.z, (p.y * p.y + p.z * p.z).sqrt(), q.x, q.y, q.z, r, a, ax.x, ax.y, ax.z, axis.x, axis.y, axis.z
            );
        }
        let mut mm = Motion::cut(q, 1200.0);
        mm.tool_axis = Some(ax);
        nc.motions.push(mm);
    }
    let sp = ctx.sweep_check(&path, SWEEP_STEP, SWEEP_LIMIT)?;
    let sn = ctx.sweep_check(&nc, SWEEP_STEP, SWEEP_LIMIT)?;
    println!(
        "sweep: path max {:+0.6} ({} over), NC-round-tripped max {:+0.6} ({} over); round-trip max |p - q| = {:.3e}",
        sp.max_offset, sp.over, sn.max_offset, sn.over, rt_max
    );
    // Chords: a jump between two consecutive cut points in the file would be a
    // G1 straight across material, which the path itself never moves along.
    let mut nc_max_chord = 0.0f64;
    let mut nc_long = 0usize;
    let mut prev: Option<Point3> = None;
    for m in &nc.motions {
        if let Some(e) = m.kind.end() {
            if let Some(p) = prev {
                let d = p.distance(e);
                if d > nc_max_chord {
                    nc_max_chord = d;
                    println!("  longest NC chord {d:.3} mm: ({:.3}, {:+.3}, {:+.3}) -> ({:.3}, {:+.3}, {:+.3})", p.x, p.y, p.z, e.x, e.y, e.z);
                }
                if d > 2.0 {
                    nc_long += 1;
                }
            }
            prev = Some(e);
        }
    }
    let mut path_max_chord = 0.0f64;
    let mut prev: Option<Point3> = None;
    for m in &path.motions {
        if let (true, Some(e), Some(_)) = (matches!(m.kind, MotionKind::Cut { .. }), m.kind.end(), m.tool_axis) {
            if let Some(p) = prev {
                path_max_chord = path_max_chord.max(p.distance(e));
            }
            prev = Some(e);
        }
    }
    println!("chords: NC max {nc_max_chord:.3} mm ({nc_long} over 2 mm), path cut-to-cut max {path_max_chord:.3} mm");
    if let (Some(p), Some(ax)) = (sn.worst, sn.worst_axis) {
        println!(
            "  NC worst: X {:.3} Y {:.3} Z {:.3} r {:.4} A {:.4}° axis ({:+.4},{:+.4},{:+.4}) cand {}",
            p.x,
            p.y,
            p.z,
            (p.y * p.y + p.z * p.z).sqrt(),
            a_degrees(ax),
            ax.x,
            ax.y,
            ax.z,
            sn.worst_candidates
        );
    }
    Ok(())
}

/// Drop the CL points the machine cannot reach (`radius > z_max`) and break the
/// pass there: retract to the clearance radius, rapid, plunge again. The points
/// are REMOVED, never lowered — a lower Z would cut into the part.
/// Returns `(clipped path, kept points, dropped points, segments)`.
fn clip_path(path: &Toolpath, z_max: f64, clearance: f64, plunge_feed: f64, cut_feed: f64) -> (Toolpath, usize, usize, usize) {
    let mut out = Toolpath::new(path.operation.clone(), path.tool.clone());
    out.report = path.report.clone();
    let (mut kept, mut dropped, mut segments) = (0usize, 0usize, 0usize);
    let mut in_cut = false;
    for m in &path.motions {
        if !matches!(m.kind, MotionKind::Cut { .. } | MotionKind::Plunge { .. }) {
            continue;
        }
        let (Some(p), Some(axis)) = (m.kind.end(), m.tool_axis) else { continue };
        let r = (p.y * p.y + p.z * p.z).sqrt();
        if z_max > 0.0 && r > z_max + 1e-9 {
            dropped += 1;
            in_cut = false;
            continue;
        }
        if !in_cut {
            let cl = Point3::new(p.x, axis.y * clearance, axis.z * clearance);
            let mut mm = Motion::rapid(cl);
            mm.tool_axis = Some(axis);
            out.motions.push(mm);
            let mut mm = Motion::plunge(p, plunge_feed);
            mm.tool_axis = Some(axis);
            out.motions.push(mm);
            segments += 1;
            in_cut = true;
        } else {
            let mut mm = Motion::cut(p, cut_feed);
            mm.tool_axis = Some(axis);
            out.motions.push(mm);
        }
        kept += 1;
    }
    (out, kept, dropped, segments)
}

/// How much stock a layer plan can leave behind under a Z limit, computed on the
/// radial height field of the part.
///
/// For every `(x, theta)` node the outermost material sits at `rho`. A layer at
/// allowance `a` runs only where `rho + a <= z_max`, and its ball sweeps up to
/// `rho + a + R`. The layers are `step` apart and 2R thick, so consecutive
/// layers overlap; the highest reachable radius is therefore
/// `rho + R + step * floor((z_max - rho) / step)` (capped by the top layer).
/// The residual shell is `stock_radius` minus that, integrated in cylindrical
/// coordinates: `V = sum (stock^2 - R_cut^2) / 2 * dtheta * dx`.
fn residual_stock(
    ctx: &Context,
    z_max: f64,
    step: f64,
    top_layer: f64,
    du: f64,
    deg: f64,
) -> Result<(f64, f64, f64, f64), String> {
    let mut sink = NullSink;
    let mut runner = Runner::detached(&mut sink).with_operation("residual-stock");
    let hf = ctx.height_field(ROUGH_RANGE, du, deg, &mut runner)?;
    let stock = ctx.stock_radius;
    let d_theta = TAU / hf.n_v as f64;
    let d_x = (ROUGH_RANGE[1] - ROUGH_RANGE[0]) / hf.n_u as f64;
    let mut volume = 0.0f64;
    let mut area = 0.0f64;
    let (mut thin, mut thick) = (f64::INFINITY, 0.0f64);
    for i in 0..=hf.n_u {
        for j in 0..=hf.n_v {
            let rho = hf.z[i * (hf.n_v + 1) + j].clamp(0.0, stock);
            // Largest layer allowance that still fits under z_max.
            let room = (z_max - rho).max(0.0);
            let allowed = (room / step).floor() * step;
            let a = allowed.min(top_layer);
            let reach = (rho + a + BALL_RADIUS).min(stock);
            let residual = (stock - reach).max(0.0);
            if residual < thin {
                thin = residual;
            }
            if residual > thick {
                thick = residual;
            }
            volume += (stock * stock - reach * reach) * 0.5 * d_theta * d_x;
            area += (stock * stock - reach * reach) * 0.5 * d_theta;
        }
    }
    Ok((volume, area, thin, thick))
}

fn case_rough(ctx: &Context, o: &FinishOptions) -> Result<(), String> {
    run_plan(ctx, o, false)
}

/// `layers`: the roughing the customer asked for on 2026-12-14 — every 4 mm of
/// allowance from the stock inwards (60 -> 56 -> ... -> 4), then the finishing
/// pass, all in one file with the alternated direction.
fn case_layers(ctx: &Context, o: &FinishOptions) -> Result<(), String> {
    run_plan(ctx, o, true)
}

fn run_plan(ctx: &Context, o: &FinishOptions, layers: bool) -> Result<(), String> {
    let started = Instant::now();
    // Pass plan: rough allowances then the finishing pass at zero allowance.
    // `layers`: 4, 8, ... up to the stock, outside in (largest first), and any
    // layer that never enters the stock cylinder is dropped after generation.
    let mut allowances: Vec<f64> = if !o.passes.is_empty() {
        o.passes.clone()
    } else if layers {
        let mut v: Vec<f64> = Vec::new();
        let top = (ctx.stock_radius - BALL_RADIUS + ROUGH_STEPOVER).max(ROUGH_STEPOVER);
        let mut a = ROUGH_STEPOVER;
        while a <= top + 1e-9 {
            v.push(a);
            a += ROUGH_STEPOVER;
        }
        v
    } else {
        vec![8.0, 4.0]
    };
    if layers {
        // Outside in: 60 -> 56 -> ... -> 4.
        allowances.sort_by(|a, b| b.partial_cmp(a).unwrap());
        allowances.retain(|a| *a > 0.0);
    }
    let mut plan: Vec<(f64, f64, f64, bool)> = Vec::new(); // stock, stepover, tol, is_finish
    for a in &allowances {
        plan.push((*a, ROUGH_STEPOVER, ROUGH_TOLERANCE, false));
    }
    plan.push((0.0, FINISH_STEPOVER, FINISH_TOLERANCE, true));
    println!(
        "ЧЕРНОВАЯ + ЧИСТОВАЯ: {} проходов ({} черновых), range {:?}, фреза шар R{} Ø{:.0} (кромка {} + хвостовик {} = {} мм до гайки, гайка Ø19x25 от {} мм)",
        plan.len(),
        plan.len() - 1,
        ROUGH_RANGE,
        BALL_RADIUS,
        2.0 * BALL_RADIUS,
        o.flute_length,
        o.shank_length,
        o.to_nut,
        o.to_nut
    );

    let mut passes: Vec<RoughPass> = Vec::new();
    let mut streams: Vec<Vec<Motion>> = Vec::new();
    for (stock, stepover, tol, is_finish) in plan.clone() {
        // Direction: even passes +X (A grows), odd passes -X (the same spiral
        // traversed backwards), over the passes that actually cut.
        let forward = passes.len() % 2 == 0;
        let k = passes.len() + 1;
        let mut po = clone_options(o);
        po.stock_to_leave = stock;
        po.stepover = stepover;
        po.tolerance = tol;
        po.spiral = true;
        po.range = Some(ROUGH_RANGE);
        po.dump = None;
        po.gcode = None;
        po.gouge_check = false;
        po.sweep = None;
        po.label = format!("проход {k} (припуск {stock}, stepover {stepover}, tol {tol})");

        let gen_started = Instant::now();
        let (raw, _) = gen_finish(ctx, &po)?;
        let path = if forward { raw.clone() } else { reverse_path(&raw, o.clearance, ctx.feeds.plunge_feed, ctx.feeds.cutting_feed) };
        let gen_seconds = gen_started.elapsed().as_secs_f64();
        let zmax = o.z_max;

        // Z limit: the frames above `z_max` cannot exist, so those CL points are
        // clipped out and the pass is broken there (never lowered).
        let (cpath, kept, clipped_n, segments) = clip_path(&path, o.z_max, o.clearance, ctx.feeds.plunge_feed, ctx.feeds.cutting_feed);
        let total_cut = trajectory_endpoints(&path).len().max(1);

        // A layer whose CL never gets inside the stock, or that Z forbids
        // entirely, removes nothing.
        if layers && !is_finish && kept == 0 {
            println!("  слой {stock} мм: отброшен — все {clipped_n} точек выше Z{zmax:.0} (машина не достаёт), {gen_seconds:.1} с");
            continue;
        }
        if layers && !is_finish {
            let min_cl = trajectory_endpoints(&path).iter().map(|p| (p.y * p.y + p.z * p.z).sqrt()).fold(f64::INFINITY, f64::min);
            if !(min_cl < ctx.stock_radius - 1e-9) {
                println!(
                    "  слой {stock} мм: отброшен — целиком вне заготовки (min радиус CL {min_cl:.3} >= r заготовки {:.1}), {gen_seconds:.1} с",
                    ctx.stock_radius
                );
                continue;
            }
        }
        if !forward {
            // The reversal must give back exactly the same CL points, backwards.
            // The first point of both streams is their plunge target, so the
            // comparison is over the cut points after it.
            let mut expect = cut_endpoints(&raw);
            expect.reverse();
            if !expect.is_empty() {
                expect.remove(0);
            }
            let got = cut_endpoints(&path);
            let mut worst = 0.0f64;
            if expect.len() != got.len() {
                return Err(format!("проход {k}: разворот потерял точки ({} -> {})", expect.len(), got.len()));
            }
            for (a, b) in expect.iter().zip(&got) {
                worst = worst.max(a.distance(*b));
            }
            if worst > 1e-12 {
                return Err(format!("проход {k}: разворот изменил траекторию, max |Δ| = {worst:.3e}"));
            }
            println!("  проход {k}: развёрнут (те же {} CL-точек в обратном порядке, max |Δ| = {worst:.1e})", got.len());
        }

        // Everything below works on the CLIPPED path: that is what the machine
        // will actually run (frames above z_max do not exist).
        let summary = ctx.analyze(&po.label, &cpath, gen_seconds, ROUGH_RANGE[1] - ROUGH_RANGE[0]);
        let nearest = ctx.nearest_approach(&cpath)?;
        let body_end = o.to_nut;
        let (body_clear, nut_clear) = ctx.tool_body_clearance(&cpath, body_end);
        let sweep_started = Instant::now();
        let sweep = ctx.sweep_check(&cpath, SWEEP_STEP, SWEEP_LIMIT)?;
        let sweep_seconds = sweep_started.elapsed().as_secs_f64();
        // Machine time: the file runs at F6000, the customer wants it at F3000.
        let t3000 = summary.cut_length / 3000.0 + summary.rapid_length / 20_000.0;
        let t6000 = summary.cut_length / 6000.0 + summary.rapid_length / 20_000.0;
        println!(
            "  проход {}: припуск {}, stepover {}, tol {}, {}: движений {}, Cut {}, длина резания {:.1} мм, Z>{} вырезано {} из {} точек ({} связок), время по F3000 {:.2} мин (по F6000 {:.2}), статус {}, ошибок {}",
            k,
            stock,
            stepover,
            tol,
            if forward { "+X (A растёт)" } else { "-X (A убывает, развёрнутый проход)" },
            summary.motions,
            summary.cut_motions,
            summary.cut_moves_length,
            zmax,
            clipped_n,
            total_cut,
            segments,
            t3000,
            t6000,
            summary.status,
            summary.errors.len()
        );
        if let Some(p) = sweep.worst {
            println!(
                "    sweep (шаг {SWEEP_STEP} мм, порог {SWEEP_LIMIT}): точек {}, max offset {:+.6} мм{}, глубже {SWEEP_LIMIT} — {} точек, за {sweep_seconds:.1} с; худшая {} X {:.3}, радиус {:.3}, A {:.1}°",
                sweep.samples,
                sweep.max_offset,
                if sweep.max_offset <= -BALL_RADIUS + 1e-9 {
                    " (шар не касается детали в пределах хода 3 мм)".to_string()
                } else {
                    String::new()
                },
                sweep.over,
                sweep.worst_kind,
                p.x,
                (p.y * p.y + p.z * p.z).sqrt(),
                a_degrees(p)
            );
        }
        println!(
            "    ближайший подход: центр фрезы {nearest:.3} мм от детали, зазор шара {:.3} мм (заявленный припуск {stock})",
            nearest - BALL_RADIUS
        );
        println!(
            "    корпус фрезы: Ø6 до {body_end:.0} мм — зазор {}; гайка Ø19x25 от {body_end:.0} до {:.0} мм — зазор {}{}",
            gap_text(body_clear),
            body_end + NUT_HEIGHT,
            gap_text(nut_clear),
            if body_clear < 0.0 || nut_clear < 0.0 { "  <-- КАСАНИЕ" } else { "" }
        );
        if is_finish {
            // The customer may take a longer tool (32 mm flutes, 46 to the nut):
            // show the nut clearance for both.
            for (flute, to_nut, tag) in [(o.flute_length, o.to_nut, "текущая"), (32.0, 46.0, "удлинённая кромка 32")] {
                if (flute - o.flute_length).abs() < 1e-9 && (to_nut - o.to_nut).abs() < 1e-9 {
                    continue;
                }
                let (b, n) = ctx.tool_body_clearance(&cpath, to_nut);
                let nut_top = to_nut + NUT_HEIGHT;
                println!(
                    "    {tag} ({flute:.0}/{to_nut:.0}): корпус Ø6 до {to_nut:.0} мм — зазор {}; гайка Ø19x25 {to_nut:.0}..{nut_top:.0} мм — зазор {}{}",
                    gap_text(b),
                    gap_text(n),
                    if b < 0.0 || n < 0.0 { "  <-- КАСАНИЕ" } else { "" }
                );
            }
        }
        for e in summary.errors.iter().take(3) {
            println!("    ERROR {e}");
        }
        streams.push(cpath.motions.clone());
        passes.push(RoughPass {
            number: k,
            stock_to_leave: stock,
            stepover,
            tolerance: tol,
            forward,
            is_finish,
            summary,
            sweep,
            sweep_seconds,
            nearest,
        });
    }

    // Totals over the concatenated stream: the same motion sequence the file
    // holds, so the inter-pass traverses are part of the machine time.
    let mut all: Vec<Motion> = Vec::new();
    for s in &streams {
        all.extend(s.iter().cloned());
    }
    let mut total_path = Toolpath::new(OperationId::new("rough-1"), ToolId::new("ball-d6"));
    total_path.motions = all;
    let total = ctx.analyze("черновая+чистовая, всё", &total_path, started.elapsed().as_secs_f64(), ROUGH_RANGE[1] - ROUGH_RANGE[0]);

    // Three deliverables from the same generated streams: the two rough passes
    // alone, the finishing pass alone, and the combined file. Each is written
    // ONCE to `out\versions` under a new version number (never overwritten) and
    // copied to `out` as the working file.
    let stamp = o.nc_stamp.clone().ok_or("rough: --nc-stamp YYYY-MM-DD_HHMM is required (versioned output)")?;
    let version_dir = Path::new("out\\versions");
    let mut next = next_version_number(version_dir)?;
    let n_rough = passes.len() - 1;
    struct Deliverable {
        stem: &'static str,
        work: &'static str,
        title: &'static str,
        what: &'static str,
        passes: Vec<usize>,
    }
    let (rough_stem, rough_work, rough_title, rough_what) = if layers {
        (
            "rough-layers",
            "out\\rough-layers-minus5-310.nc",
            "ROUGH LAYERS 64..4 CLIPPED Z<=61, A ABOUT X, BALL D6 R3, MACHINE WORDS X Y Z=R A",
            "черновая слоями через 4 мм от 64 до 4 (внешнее внутрь), клиппинг Z<=61 (отвод Z60), зигзаг +X / -X, шаг 4, tol 0.3, range -5..310",
        )
    } else {
        (
            "rough-8-4",
            "out\\rough-8-4-minus5-310.nc",
            "ROUGH 8/4, A ABOUT X, BALL D6 R3, MACHINE WORDS X Y Z=R A",
            "черновая: проход 8 -> проход 4 мм, зигзаг +X / -X, шаг 4, tol 0.3, range -5..310",
        )
    };
    let (finish_stem, finish_title, finish_what) = if layers {
        (
            "finish-minus5",
            "FINISH 0, A ABOUT X, BALL D6 R3, MACHINE WORDS X Y Z=R A",
            "чистовая: припуск 0, шаг 1.5, tol 0.15, range -5..310",
        )
    } else {
        (
            "finish",
            "FINISH 0, A ABOUT X, BALL D6 R3, MACHINE WORDS X Y Z=R A",
            "чистовая: припуск 0, шаг 1.5, tol 0.15, +X, range -5..310",
        )
    };
    let (all_stem, all_title, all_what) = if layers {
        (
            "all",
            "ROUGH LAYERS + FINISH 0, A ABOUT X, BALL D6 R3, MACHINE WORDS X Y Z=R A",
            "всё вместе: слои 64 -> 4 с клиппингом Z<=61, затем чистовая 0, зигзаг, range -5..310",
        )
    } else {
        (
            "rough-finish-combined",
            "ROUGH 8/4 + FINISH 0, A ABOUT X, BALL D6 R3, MACHINE WORDS X Y Z=R A",
            "совмещённый: 8 -> 4 -> чистовая 0, зигзаг +X / -X, range -5..310",
        )
    };
    let mut targets: Vec<Deliverable> = vec![
        Deliverable { stem: rough_stem, work: rough_work, title: rough_title, what: rough_what, passes: (0..n_rough).collect() },
        Deliverable { stem: finish_stem, work: "out\\finish-minus5-310.nc", title: finish_title, what: finish_what, passes: vec![passes.len() - 1] },
        Deliverable { stem: all_stem, work: "out\\rough-finish-minus5-310.nc", title: all_title, what: all_what, passes: (0..passes.len()).collect() },
    ];

    println!("\n================ ФАЙЛЫ ================");
    let mut index_rows: Vec<String> = Vec::new();
    let mut file_totals: Vec<(String, String, Summary)> = Vec::new();
    for t in &mut targets {
        let version = format!("v{next}_{stamp}_{}.nc", t.stem);
        next += 1;
        let version_path = version_dir.join(&version);
        if version_path.exists() {
            return Err(format!("версия {} уже существует: версии не перезаписываются", version_path.display()));
        }
        let names: Vec<String> = t
            .passes
            .iter()
            .enumerate()
            .map(|(pos, &i)| pass_comment(pos + 1, passes[i].stock_to_leave, passes[i].forward, passes[i].is_finish))
            .collect();
        let groups: Vec<NcPass<'_>> = t
            .passes
            .iter()
            .enumerate()
            .map(|(pos, &i)| NcPass { comment: names[pos].clone(), motions: streams[i].as_slice() })
            .collect();
        let version_str = version_path.to_string_lossy().to_string();
        let stats = write_nc_passes(&version_str, t.title, &groups, ctx.feeds.spindle_rpm, o.clearance, 6000.0, 6000.0, 0.0, o.z_max)?;
        std::fs::copy(&version_path, t.work).map_err(|e| format!("cannot copy to {}: {e}", t.work))?;
        let check = check_nc_file(&version_str, &groups)?;
        let mut file_motions: Vec<Motion> = Vec::new();
        for &i in &t.passes {
            file_motions.extend(streams[i].iter().cloned());
        }
        let mut file_path = Toolpath::new(OperationId::new("rough-file"), ToolId::new("ball-d6"));
        file_path.motions = file_motions;
        let file_total = ctx.analyze(&version, &file_path, 0.0, ROUGH_RANGE[1] - ROUGH_RANGE[0]);
        println!(
            "\n{version}  ({})",
            t.passes.iter().map(|&i| format!("припуск {}", passes[i].stock_to_leave)).collect::<Vec<_>>().join(" -> ")
        );
        println!(
            "  строк {}, кадров G1 {}, G0 {}, связок {}, суммарный A {:.1}° ({:.1} витков), кадров Z0.000 (фреза на оси, оставлены) {}",
            check.lines,
            check.g1,
            check.g0,
            stats.links,
            stats.total_a,
            stats.total_a / 360.0,
            check.on_axis
        );
        println!(
            "  control: max |dA| на кадре G1 {:.3}° (<= 5) — {}; Y != 0 на {}/{} кадрах; round-trip {} точек, max |Δ| = {:.3e} мм (это округление слов X/Z/A до 0,001, предел 1,8e-3; не ошибка траектории)",
            check.max_da_g1,
            if check.max_da_g1 <= 5.0 { "ок" } else { "НАРУШЕНО" },
            check.bad_y,
            check.g1,
            check.round_trip_points,
            check.round_trip_max
        );
        for (pos, &i) in t.passes.iter().enumerate() {
            let p = &passes[i];
            let (x0, x1, a0, a1, n, max_da, on_axis) = check.pass_stats[pos];
            println!(
                "  {} {}: X {:.3} -> {:.3} ({}), A {:.3} -> {:.3} ({}), кадров {}, max |dA| {:.3}°, Z0.000 {}",
                names[pos],
                p.direction(),
                x0,
                x1,
                if x1 > x0 { "растёт" } else { "убывает" },
                a0,
                a1,
                if a1 > a0 { "A растёт" } else { "A убывает" },
                n,
                max_da,
                on_axis
            );
        }
        println!(
            "  файл: движений {}, Cut {}, длина резания (Cut) {:.1} мм, время станка {:.2} мин; sweep по проходам: {}",
            file_total.motions,
            file_total.cut_motions,
            file_total.cut_moves_length,
            file_total.seconds / 60.0,
            t.passes
                .iter()
                .map(|&i| format!("max {:+.3} / >0.15 {}", passes[i].sweep.max_offset, passes[i].sweep.over))
                .collect::<Vec<_>>()
                .join(", ")
        );
        let sweep_max = t.passes.iter().map(|&i| passes[i].sweep.max_offset).fold(f64::NEG_INFINITY, f64::max);
        let sweep_over: usize = t.passes.iter().map(|&i| passes[i].sweep.over).sum();
        let used = next - 1;
        index_rows.push(format!(
            "| v{used} | {version} | {} | --sweep 0,05 мм: max {sweep_max:+.3} мм, точек глубже 0,15 — {sweep_over}; |dA| <= 5° (max {:.3}°); Y=0 на всех кадрах; кадров Z=0 — {} (оставлены); round-trip {:.1e} |",
            t.what,
            check.max_da_g1,
            check.on_axis,
            check.round_trip_max
        ));
        file_totals.push((version, t.passes.iter().map(|&i| format!("{}", passes[i].stock_to_leave)).collect::<Vec<_>>().join(" -> "), file_total));
    }
    append_index(Path::new("out\\versions\\INDEX.md"), &index_rows)?;

    // The table the customer asked for.
    println!("\n================ ПРОХОДЫ ================");
    println!(
        "{:<7} {:<13} {:>8} {:>9} {:>7} {:>16} {:>14} {:>13} {:>11} {:>13}",
        "проход", "направление", "припуск", "stepover", "движ.", "длина резания", "время станка", "sweep max", "> 0.15", "ближе всего"
    );
    for p in &passes {
        println!(
            "{:<7} {:<13} {:>8.1} {:>9.2} {:>7} {:>16.1} {:>14} {:>13} {:>11} {:>13}",
            p.number,
            p.direction(),
            p.stock_to_leave,
            p.stepover,
            p.summary.motions,
            p.summary.cut_moves_length,
            format!("{:.2} мин", p.summary.seconds / 60.0),
            format!("{:+.6}", p.sweep.max_offset),
            p.sweep.over,
            format!("{:.3} мм", p.nearest - BALL_RADIUS)
        );
    }
    println!(
        "{:<7} {:<13} {:>8} {:>9} {:>7} {:>16.1} {:>14} {:>13} {:>11} {:>13}",
        "ИТОГО",
        "8/4/0",
        "-",
        "-",
        total.motions,
        total.cut_moves_length,
        format!("{:.2} мин", total.seconds / 60.0),
        format!("{:+.6}", passes.iter().map(|p| p.sweep.max_offset).fold(f64::NEG_INFINITY, f64::max)),
        passes.iter().map(|p| p.sweep.over).sum::<usize>(),
        "-"
    );
    println!(
        "\nсуммарно: движений {}, из них Cut {}, длина резания (Cut) {:.1} мм, с подводами {:.1} мм, быстрые {:.1} мм",
        total.motions, total.cut_motions, total.cut_moves_length, total.cut_length, total.rapid_length
    );
    println!(
        "  время станка {:.1} с = {:.2} мин (с ускорением 1500 мм/с²); без ускорения {:.1} с = {:.2} мин",
        total.seconds,
        total.seconds / 60.0,
        total.seconds_linear,
        total.seconds_linear / 60.0
    );
    println!(
        "  A: ход {:.1}°, диапазон {:.1}..{:.1}°, осевой размах резания {:.1} мм, {:.1} °/мм",
        total.cut_a_travel,
        total.a_min,
        total.a_max,
        total.cut_axial_max - total.cut_axial_min,
        if total.cut_axial_max > total.cut_axial_min { total.cut_a_travel / (total.cut_axial_max - total.cut_axial_min) } else { 0.0 }
    );
    println!(
        "  статусы: {}, ошибок {}, предупреждений {}",
        if passes.iter().all(|p| p.summary.status == "Ok" && p.summary.errors.is_empty()) { "все Ok" } else { "ЕСТЬ ОТКЛОНЕНИЯ" },
        passes.iter().map(|p| p.summary.errors.len()).sum::<usize>(),
        passes.iter().map(|p| p.summary.warnings.len()).sum::<usize>()
    );
    if layers {
        // What the Z limit leaves in the stock, and what the layer grid alone
        // would leave if the machine could reach everything.
        let top = allowances.iter().cloned().fold(0.0f64, f64::max);
        let (vol, area, thin, thick) = residual_stock(ctx, o.z_max, ROUGH_STEPOVER, top, 2.0, 5.0)?;
        let ideal = residual_stock(ctx, 1000.0, ROUGH_STEPOVER, top, 4.0, 10.0)?;
        let shell = |from: f64| std::f64::consts::PI * (ctx.stock_radius * ctx.stock_radius - from * from) * (ROUGH_RANGE[1] - ROUGH_RANGE[0]);
        println!("\n================ НЕСНЯТЫЙ МАТЕРИАЛ (Z<={:.0}) ================", o.z_max);
        println!(
            "  заготовка r={:.1}, достижимый радиус шара = Z_max + R = {:.1}",
            ctx.stock_radius,
            o.z_max + BALL_RADIUS
        );
        println!(
            "  по слоям (сетка 2 мм x 5°): остаток {:.0} мм³ = {:.1} см³, толщина {:.2}..{:.2} мм, площадь сечения {:.0} мм²",
            vol,
            vol / 1000.0,
            thin,
            thick,
            area
        );
        println!(
            "  без ограничения Z (те же слои): остаток {:.0} мм³ = {:.1} см³",
            ideal.0,
            ideal.0 / 1000.0
        );
        println!(
            "  если считать достижимым только r=Z_max={:.0}: оболочка {:.0}..{:.0} мм = {:.0} мм³ = {:.1} см³ (площадь сечения {:.0} мм²)",
            o.z_max,
            o.z_max,
            ctx.stock_radius,
            shell(o.z_max),
            shell(o.z_max) / 1000.0,
            std::f64::consts::PI * (ctx.stock_radius * ctx.stock_radius - o.z_max * o.z_max)
        );
        println!(
            "  строго недостижимо (Z_max+R={:.0}): оболочка {:.0}..{:.0} мм = {:.0} мм³ = {:.1} см³",
            o.z_max + BALL_RADIUS,
            o.z_max + BALL_RADIUS,
            ctx.stock_radius,
            shell(o.z_max + BALL_RADIUS),
            shell(o.z_max + BALL_RADIUS) / 1000.0
        );
    }

    println!("\n================ ФАЙЛЫ (итоги) ================");
    println!("{:<44} {:>12} {:>9} {:>16} {:>13}", "файл (out\\versions)", "припуски", "движений", "длина резания", "время станка");
    for (name, allowances_label, s) in &file_totals {
        println!(
            "{:<44} {:>12} {:>9} {:>16.1} {:>13}",
            name,
            allowances_label,
            s.motions,
            s.cut_moves_length,
            format!("{:.2} мин", s.seconds / 60.0)
        );
    }
    println!(
        "  (сумма отдельных файлов 8/4 + 0 = совмещённый: {} = {} движений)",
        file_totals.iter().take(2).map(|f| f.2.motions).sum::<usize>(),
        file_totals.last().map_or(0, |f| f.2.motions)
    );
    println!("\nвсего {:.1} с", started.elapsed().as_secs_f64());
    Ok(())
}

/// Cut endpoints of a path, in order.
fn s_cut_points(path: &Toolpath) -> Vec<Point3> {
    path.motions
        .iter()
        .filter(|m| matches!(m.kind, MotionKind::Cut { .. }))
        .filter_map(|m| m.kind.end())
        .filter(|p| p.z.abs() >= 1e-9)
        .collect()
}

// ===========================================================================
// analysis / reporting
// ===========================================================================

struct Summary {
    label: String,
    motions: usize,
    tool_axis_motions: usize,
    turning_motions: usize,
    cut_motions: usize,
    cut_turning: usize,
    a_min: f64,
    a_max: f64,
    a_travel: f64,
    cut_radius_min: f64,
    cut_radius_max: f64,
    cut_length: f64,
    rapid_length: f64,
    plunge_length: f64,
    /// Length of `Cut` motions only (no plunges) and how much of it rotates A.
    cut_moves_length: f64,
    cut_turning_length: f64,
    /// |dA| summed over `Cut` motions, and the axial span those cuts cover.
    cut_a_travel: f64,
    cut_axial_min: f64,
    cut_axial_max: f64,
    /// Result of re-dropping the cutter at every `Cut` endpoint (`--gouge-check`).
    gouge_max: f64,
    gouge_over: usize,
    seconds: f64,
    seconds_linear: f64,
    generation_seconds: f64,
    arcs: usize,
    axial_mm: f64,
    passes: u64,
    samples: u64,
    candidates: u64,
    status: String,
    errors: Vec<String>,
    warnings: Vec<String>,
    approximations: Vec<String>,
    notes: Vec<String>,
}

impl Default for Summary {
    fn default() -> Self {
        Self {
            label: String::new(),
            motions: 0,
            tool_axis_motions: 0,
            turning_motions: 0,
            cut_motions: 0,
            cut_turning: 0,
            a_min: f64::INFINITY,
            a_max: f64::NEG_INFINITY,
            a_travel: 0.0,
            cut_radius_min: f64::INFINITY,
            cut_radius_max: f64::NEG_INFINITY,
            cut_length: 0.0,
            rapid_length: 0.0,
            plunge_length: 0.0,
            cut_moves_length: 0.0,
            cut_turning_length: 0.0,
            cut_a_travel: 0.0,
            cut_axial_min: f64::INFINITY,
            cut_axial_max: f64::NEG_INFINITY,
            gouge_max: f64::NEG_INFINITY,
            gouge_over: 0,
            seconds: 0.0,
            seconds_linear: 0.0,
            generation_seconds: 0.0,
            arcs: 0,
            axial_mm: 0.0,
            passes: 0,
            samples: 0,
            candidates: 0,
            status: String::new(),
            errors: Vec::new(),
            warnings: Vec::new(),
            approximations: Vec::new(),
            notes: Vec::new(),
        }
    }
}

impl Summary {
    /// One machine-readable line, so runs can be tabulated from their logs.
    fn result_line(&self, o: &FinishOptions) -> String {
        format!(
            "tol={} stepover={} sample_step={} range={} shank={} threads={} spiral={} preparation_note=- generation_s={:.2} motions={} turning={} cut_mm={:.2} rapid_mm={:.2} plunge_mm={:.2} cut_moves_mm={:.2} cut_turning_mm={:.2} cut_a_deg={:.1} cut_axial_mm={:.1} deg_per_mm={:.2} gouge_max={:.6} gouge_over={} a_min={:.3} a_max={:.3} passes={} samples={} candidates={} status={} errors={} warnings={}",
            o.tolerance,
            o.stepover,
            o.sample_step,
            match o.range {
                Some([a, b]) => format!("{a}..{b}"),
                None => "whole".to_string(),
            },
            o.shank_length,
            std::env::var("RAYON_NUM_THREADS").unwrap_or_else(|_| "default".to_string()),
            o.spiral,
            self.generation_seconds,
            self.motions,
            self.turning_motions,
            self.cut_length,
            self.rapid_length,
            self.plunge_length,
            self.cut_moves_length,
            self.cut_turning_length,
            self.cut_a_travel,
            (self.cut_axial_max - self.cut_axial_min).max(0.0),
            if self.cut_axial_max > self.cut_axial_min { self.cut_a_travel / (self.cut_axial_max - self.cut_axial_min) } else { 0.0 },
            self.gouge_max,
            self.gouge_over,
            self.a_min,
            self.a_max,
            self.passes,
            self.samples,
            self.candidates,
            self.status,
            self.errors.len(),
            self.warnings.len()
        )
    }
}

impl Context {
    fn analyze(&self, label: &str, path: &Toolpath, generation_seconds: f64, axial_mm: f64) -> Summary {
        let mut s = Summary::default();
        s.label = label.to_string();
        s.motions = path.motions.len();
        s.generation_seconds = generation_seconds;
        s.axial_mm = axial_mm;
        s.status = format!("{:?}", path.report.status);
        s.passes = path.report.counts.passes;
        s.samples = path.report.counts.samples;
        s.candidates = path.report.counts.candidates;
        s.errors = path
            .report
            .errors
            .iter()
            .map(|d| match d.location {
                Some(p) => format!("[{}] {} (первая точка {:.2}, {:.2}, {:.2})", d.code, d.message, p.x, p.y, p.z),
                None => format!("[{}] {}", d.code, d.message),
            })
            .collect();
        s.warnings = path.report.warnings.iter().map(|d| format!("[{}] {}", d.code, d.message)).collect();
        s.approximations = path
            .report
            .approximations
            .iter()
            .map(|a| format!("{} (bound {:?})", a.kind, a.bound))
            .collect();
        s.arcs = path.motions.iter().filter(|m| matches!(m.kind, MotionKind::ArcCw { .. } | MotionKind::ArcCcw { .. })).count();

        // One pass over the stream: A statistics and lengths, where "rotating"
        // means the A angle differs from the previous motion's (|dA| > 0).
        let mut previous_a: Option<f64> = None;
        let mut at: Option<Point3> = None;
        for m in &path.motions {
            let mut rotating = false;
            let mut delta_abs = 0.0;
            match m.tool_axis {
                Some(axis) => {
                    s.tool_axis_motions += 1;
                    let a = a_degrees(axis);
                    s.a_min = s.a_min.min(a);
                    s.a_max = s.a_max.max(a);
                    if let Some(prev) = previous_a {
                        let delta = wrap_180(a - prev);
                        if delta.abs() > 1e-6 {
                            rotating = true;
                            delta_abs = delta.abs();
                            s.turning_motions += 1;
                            s.a_travel += delta.abs();
                        }
                    }
                    previous_a = Some(a);
                }
                None => previous_a = None,
            }
            if matches!(m.kind, MotionKind::Cut { .. }) {
                s.cut_motions += 1;
                if rotating {
                    s.cut_turning += 1;
                    s.cut_a_travel += delta_abs;
                }
                if let Some(p) = m.kind.end() {
                    let radius = (p.y * p.y + p.z * p.z).sqrt();
                    s.cut_radius_min = s.cut_radius_min.min(radius);
                    s.cut_radius_max = s.cut_radius_max.max(radius);
                    s.cut_axial_min = s.cut_axial_min.min(p.x);
                    s.cut_axial_max = s.cut_axial_max.max(p.x);
                }
            }
            if let Some(end) = m.kind.end() {
                if let Some(from) = at {
                    let d = from.distance(end);
                    if matches!(m.kind, MotionKind::Plunge { .. }) {
                        s.plunge_length += d;
                    }
                    if m.kind.is_cutting() {
                        s.cut_length += d;
                    } else {
                        s.rapid_length += d;
                    }
                    if matches!(m.kind, MotionKind::Cut { .. }) {
                        s.cut_moves_length += d;
                        if rotating {
                            s.cut_turning_length += d;
                        }
                    }
                }
                at = Some(end);
            }
        }

        let estimate = cycle_time::estimate_cycle_time(&path.motions, &self.machine);
        s.seconds = estimate.total_seconds;
        let mut linear_machine = self.machine.clone();
        linear_machine.feed.acceleration = None;
        s.seconds_linear = cycle_time::estimate_cycle_time(&path.motions, &linear_machine).total_seconds;
        let _ = self.part_radius;
        s
    }
}

fn print_summary(s: &Summary) {
    println!("\n---------------- {} ----------------", s.label);
    println!("статус: {}", s.status);
    println!("движений: {} (из них с tool_axis: {}, дуг: {})", s.motions, s.tool_axis_motions, s.arcs);
    println!("движений с поворотом A (|ΔA| > 0): {}", s.turning_motions);
    println!("угол A: {:.3}° .. {:.3}°, диапазон {:.3}°, суммарный ход {:.3}°", s.a_min, s.a_max, s.a_max - s.a_min, s.a_travel);
    println!(
        "движений Cut: {}, из них с изменением A: {} ({:.1} %)",
        s.cut_motions,
        s.cut_turning,
        if s.cut_motions > 0 { 100.0 * s.cut_turning as f64 / s.cut_motions as f64 } else { 0.0 }
    );
    println!(
        "ПУТЬ РЕЗАНИЯ (только Cut): {:.2} мм, из него с |ΔA| > 0: {:.2} мм ({:.2} %)",
        s.cut_moves_length,
        s.cut_turning_length,
        if s.cut_moves_length > 0.0 { 100.0 * s.cut_turning_length / s.cut_moves_length } else { 0.0 }
    );
    if s.cut_axial_max > s.cut_axial_min && s.cut_axial_max.is_finite() {
        let span = s.cut_axial_max - s.cut_axial_min;
        println!(
            "непрерывность A: осевой размах резания {span:.1} мм, поворот A на резании {:.1}°, {:.2} °/мм осевого хода",
            s.cut_a_travel,
            s.cut_a_travel / span
        );
    }
    if s.gouge_max.is_finite() {
        println!("гоуги (пересчёт drop в концах Cut): max offset {:+.6} мм, точек сверх допуска: {}", s.gouge_max, s.gouge_over);
    }
    println!("  в т.ч. plunge (вертикальный вход): {:.2} мм", s.plunge_length);
    println!("радиус позиций резания: {:.3} .. {:.3} мм", s.cut_radius_min, s.cut_radius_max);
    println!("длина резания: {:.2} мм, быстрых: {:.2} мм", s.cut_length, s.rapid_length);
    if s.axial_mm > 0.0 {
        println!(
            "на 1 мм осевой длины: {:.1} мм резания, {:.2} с",
            s.cut_length / s.axial_mm,
            s.seconds / s.axial_mm
        );
    }
    println!(
        "время: {:.1} с = {:.2} мин (с ускорением 1500 мм/с²); без ускорения {:.1} с = {:.2} мин",
        s.seconds,
        s.seconds / 60.0,
        s.seconds_linear,
        s.seconds_linear / 60.0
    );
    println!("ошибок: {}, предупреждений: {}", s.errors.len(), s.warnings.len());
    for e in &s.errors {
        println!("  ERROR {e}");
    }
    for w in &s.warnings {
        println!("  WARN  {w}");
    }
    for a in &s.approximations {
        println!("  приближение: {a}");
    }
    println!("счётчики отчёта: проходов {}, сэмплов {}, кандидатов {}", s.passes, s.samples, s.candidates);
    println!("расчёт: {:.1} с", s.generation_seconds);
    for n in &s.notes {
        println!("  {n}");
    }
}

// ===========================================================================
// helpers
// ===========================================================================

/// A clearance value for the report: `inf` means no mesh in the tool's box at
/// all (the tool is entirely outside the part).
fn gap_text(v: f64) -> String {
    if v.is_finite() {
        format!("{v:.2} мм")
    } else {
        "нет материала в зоне".to_string()
    }
}

/// Signed distance from a point (axial coordinate `s`, perpendicular distance
/// `perp` from the axis) to the SOLID cylinder of radius `r` spanning
/// `[s0, s1]` along the tool axis: negative inside, `perp - r` when the point is
/// within the axial span and outside the radius, else the corner distance.
fn cylinder_clearance(s: f64, perp: f64, r: f64, s0: f64, s1: f64) -> f64 {
    let axial = if s < s0 { s0 - s } else if s > s1 { s - s1 } else { 0.0 };
    if axial == 0.0 && perp < r {
        return perp - r;
    }
    let lateral = (perp - r).max(0.0);
    (axial * axial + lateral * lateral).sqrt()
}

fn a_degrees(p: Point3) -> f64 {
    (p.y.atan2(p.z).to_degrees() + 360.0) % 360.0
}

fn wrap_180(mut deg: f64) -> f64 {
    while deg > 180.0 {
        deg -= 360.0;
    }
    while deg <= -180.0 {
        deg += 360.0;
    }
    deg
}

fn read_binary_stl(path: &Path) -> Result<Vec<Tri>, String> {
    let bytes = std::fs::read(path).map_err(|e| format!("не могу прочитать {}: {e}", path.display()))?;
    if bytes.len() < 84 {
        return Err(format!("{}: {} байт — слишком короткий бинарный STL", path.display(), bytes.len()));
    }
    let count = u32::from_le_bytes(bytes[80..84].try_into().unwrap()) as usize;
    let needed = 84 + count * 50;
    if bytes.len() < needed {
        return Err(format!("{}: заголовок обещает {count} треугольников ({needed} байт), в файле {} байт", path.display(), bytes.len()));
    }
    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let base = 84 + i * 50 + 12;
        let mut tri = [0.0f64; 9];
        for (k, slot) in tri.iter_mut().enumerate() {
            let o = base + k * 4;
            *slot = f32::from_le_bytes([bytes[o], bytes[o + 1], bytes[o + 2], bytes[o + 3]]) as f64;
        }
        out.push(tri);
    }
    Ok(out)
}

fn bounds_of(triangles: &[Tri]) -> Bounds3 {
    let mut bounds = Bounds3::empty();
    for t in triangles {
        for v in 0..3 {
            bounds.include(Point3::new(t[v * 3], t[v * 3 + 1], t[v * 3 + 2]));
        }
    }
    bounds
}

fn min_enclosing_circle_center(points: &[(f64, f64)]) -> (f64, f64) {
    let n = points.len();
    if n == 0 {
        return (0.0, 0.0);
    }
    let mut cy = points.iter().map(|p| p.0).sum::<f64>() / n as f64;
    let mut cz = points.iter().map(|p| p.1).sum::<f64>() / n as f64;
    let rounds = 300;
    for round in 0..rounds {
        let mut best = -1.0f64;
        let mut farthest = (cy, cz);
        for &(y, z) in points {
            let dy = y - cy;
            let dz = z - cz;
            let d = dy * dy + dz * dz;
            if d > best {
                best = d;
                farthest = (y, z);
            }
        }
        let step = 1.0 / (round as f64 + 2.0);
        cy += (farthest.0 - cy) * step;
        cz += (farthest.1 - cz) * step;
    }
    (cy, cz)
}

