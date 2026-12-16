//! Render the rootfinder runtime-reduction evidence as SVG, PNG and PDF
//! using Cairo (same pattern as
//! `research/summation_split_scaling_20261208/chart.rs`).
//!
//! Input CSV (comments with `#` skipped):
//!
//! ```text
//! phase,<arm>,<phase name>,<median ms>
//! round,<round #>,<arm>,<full-method wall ms>
//! ```
//!
//! Build: `rustc --edition=2021 -C opt-level=2 research/rootfind_runtime_reduce_20261210/chart.rs -L <dir with libcairo.so> -lcairo -o /tmp/rf-chart`
//! Run: `/tmp/rf-chart research/rootfind_runtime_reduce_20261210/results/evidence.csv /absolute/output/dir`

use std::{
    env,
    ffi::CString,
    fs,
    os::raw::{c_char, c_double, c_int, c_void},
    path::Path,
};
#[link(name = "cairo")]
extern "C" {
    fn cairo_svg_surface_create(path: *const c_char, w: c_double, h: c_double) -> *mut c_void;
    fn cairo_pdf_surface_create(path: *const c_char, w: c_double, h: c_double) -> *mut c_void;
    fn cairo_image_surface_create(format: c_int, w: c_int, h: c_int) -> *mut c_void;
    fn cairo_surface_status(s: *mut c_void) -> c_int;
    fn cairo_surface_write_to_png(s: *mut c_void, path: *const c_char) -> c_int;
    fn cairo_surface_finish(s: *mut c_void);
    fn cairo_surface_destroy(s: *mut c_void);
    fn cairo_create(s: *mut c_void) -> *mut c_void;
    fn cairo_destroy(c: *mut c_void);
    fn cairo_scale(c: *mut c_void, x: c_double, y: c_double);
    fn cairo_set_source_rgb(c: *mut c_void, r: c_double, g: c_double, b: c_double);
    fn cairo_paint(c: *mut c_void);
    fn cairo_rectangle(c: *mut c_void, x: c_double, y: c_double, w: c_double, h: c_double);
    fn cairo_fill(c: *mut c_void);
    fn cairo_move_to(c: *mut c_void, x: c_double, y: c_double);
    fn cairo_line_to(c: *mut c_void, x: c_double, y: c_double);
    fn cairo_set_line_width(c: *mut c_void, w: c_double);
    fn cairo_stroke(c: *mut c_void);
    fn cairo_select_font_face(c: *mut c_void, f: *const c_char, slant: c_int, weight: c_int);
    fn cairo_set_font_size(c: *mut c_void, size: c_double);
    fn cairo_show_text(c: *mut c_void, t: *const c_char);
}
fn cs(s: &str) -> CString {
    CString::new(s).unwrap()
}
unsafe fn color(c: *mut c_void, r: f64, g: f64, b: f64) {
    cairo_set_source_rgb(c, r, g, b)
}
unsafe fn text(c: *mut c_void, x: f64, y: f64, size: f64, bold: bool, s: &str) {
    cairo_select_font_face(c, cs("DejaVu Sans").as_ptr(), 0, i32::from(bold));
    cairo_set_font_size(c, size);
    cairo_move_to(c, x, y);
    cairo_show_text(c, cs(s).as_ptr());
}
unsafe fn rect(c: *mut c_void, x: f64, y: f64, w: f64, h: f64) {
    cairo_rectangle(c, x, y, w, h);
    cairo_fill(c)
}

struct Chart {
    phases: Vec<(String, String, f64)>, // arm, phase, ms
    rounds: Vec<(u32, String, f64)>,    // round, arm, ms
}

fn read_chart(path: &str) -> Chart {
    let mut chart = Chart {
        phases: Vec::new(),
        rounds: Vec::new(),
    };
    for line in fs::read_to_string(path).unwrap().lines() {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let v: Vec<&str> = line.split(',').collect();
        match v[0] {
            "phase" => chart
                .phases
                .push((v[1].into(), v[2].into(), v[3].parse().unwrap())),
            "round" => chart
                .rounds
                .push((v[1].parse().unwrap(), v[2].into(), v[3].parse().unwrap())),
            other => panic!("unknown record `{other}`"),
        }
    }
    chart
}

unsafe fn phase_panel(c: *mut c_void, y: f64, chart: &Chart) {
    color(c, 0.09, 0.14, 0.20);
    text(c, 52.0, y, 18.0, true, "Phase wall medians, p31 full method (ms, shared host, L0)");
    let left = 250.0;
    let span = 700.0;
    let mut max = 1.0f64;
    for (_, _, ms) in &chart.phases {
        max = max.max(*ms);
    }
    let top = y + 20.0;
    let row_h = 30.0;
    // Gridlines.
    color(c, 0.86, 0.89, 0.91);
    cairo_set_line_width(c, 1.0);
    for i in 0..=4 {
        let x = left + span * i as f64 / 4.0;
        color(c, 0.86, 0.89, 0.91);
        cairo_move_to(c, x, top);
        cairo_line_to(c, x, top + row_h * 5.0);
        cairo_stroke(c);
        color(c, 0.35, 0.40, 0.45);
        text(c, x - 12.0, top + row_h * 5.0 + 20.0, 11.0, false, &format!("{:.0}", max * i as f64 / 4.0));
    }
    let phases = ["prepare", "relations", "linear_algebra", "full_method"];
    let mut row = 0usize;
    for phase in phases {
        let v1 = chart
            .phases
            .iter()
            .find(|(a, p, _)| a == "v1" && p == phase)
            .map(|(_, _, ms)| *ms);
        let v2 = chart
            .phases
            .iter()
            .find(|(a, p, _)| a == "v2" && p == phase)
            .map(|(_, _, ms)| *ms);
        let (Some(a), Some(b)) = (v1, v2) else {
            continue;
        };
        let ry = top + row as f64 * row_h;
        color(c, 0.28, 0.35, 0.42);
        text(c, 40.0, ry + 14.0, 14.0, false, &phase.replace('_', " "));
        color(c, 0.75, 0.30, 0.20);
        rect(c, left, ry, span * a / max, 11.0);
        color(c, 0.04, 0.48, 0.50);
        rect(c, left, ry + 13.0, span * b / max, 11.0);
        color(c, 0.07, 0.12, 0.16);
        text(c, (left + span * a / max + 8.0).min(1010.0), ry + 10.0, 12.0, true, &format!("v1 {a:.1}"));
        text(c, (left + span * b / max + 8.0).min(1010.0), ry + 23.0, 12.0, true, &format!("v2 {b:.1}"));
        row += 1;
    }
    color(c, 0.35, 0.40, 0.45);
    text(c, left, top + row as f64 * row_h + 14.0, 12.0, false, "red = rootfind-floor-batch-v1 (serial, walk-prime-batch-8)   teal = rootfind-floor-batch-v2 (8 threads, walk-prime-batch-256)");
}

unsafe fn round_panel(c: *mut c_void, y: f64, chart: &Chart) {
    color(c, 0.09, 0.14, 0.20);
    text(c, 52.0, y, 18.0, true, "Full-method wall per interleaved AB round (ms)");
    let left = 250.0;
    let span = 700.0;
    let mut max = 1.0f64;
    for (_, _, ms) in &chart.rounds {
        max = max.max(*ms);
    }
    let top = y + 20.0;
    let group_w = 90.0;
    color(c, 0.86, 0.89, 0.91);
    cairo_set_line_width(c, 1.0);
    for i in 0..=4 {
        let yy = top + (top + 130.0 - top) * 0.0 + 130.0 * i as f64 / 4.0;
        color(c, 0.86, 0.89, 0.91);
        cairo_move_to(c, left, top + 130.0 - 130.0 * i as f64 / 4.0);
        cairo_line_to(c, left + span, top + 130.0 - 130.0 * i as f64 / 4.0);
        cairo_stroke(c);
        color(c, 0.35, 0.40, 0.45);
        text(c, left - 46.0, top + 134.0 - 130.0 * i as f64 / 4.0, 11.0, false, &format!("{:.0}", max * i as f64 / 4.0));
        let _ = yy;
    }
    let mut rounds: Vec<u32> = Vec::new();
    for (r, _, _) in &chart.rounds {
        if !rounds.contains(r) {
            rounds.push(*r);
        }
    }
    rounds.sort();
    for (i, r) in rounds.iter().enumerate() {
        let x = left + i as f64 * group_w + 8.0;
        let v1 = chart.rounds.iter().find(|(rr, a, _)| rr == r && a == "v1").map(|(_, _, ms)| *ms);
        let v2 = chart.rounds.iter().find(|(rr, a, _)| rr == r && a == "v2").map(|(_, _, ms)| *ms);
        color(c, 0.28, 0.35, 0.42);
        text(c, x + 14.0, top + 152.0, 12.0, false, &format!("round {r}"));
        if let Some(a) = v1 {
            color(c, 0.75, 0.30, 0.20);
            rect(c, x, top + 130.0 - 130.0 * a / max, 30.0, 130.0 * a / max);
            color(c, 0.07, 0.12, 0.16);
            text(c, x - 2.0, top + 124.0 - 130.0 * a / max, 11.0, true, &format!("{a:.1}"));
        }
        if let Some(b) = v2 {
            color(c, 0.04, 0.48, 0.50);
            rect(c, x + 34.0, top + 130.0 - 130.0 * b / max, 30.0, 130.0 * b / max);
            color(c, 0.07, 0.12, 0.16);
            text(c, x + 32.0, top + 124.0 - 130.0 * b / max, 11.0, true, &format!("{b:.1}"));
        }
    }
}

unsafe fn draw(c: *mut c_void, chart: &Chart) {
    color(c, 0.97, 0.97, 0.95);
    cairo_paint(c);
    color(c, 0.09, 0.14, 0.20);
    text(c, 52.0, 44.0, 22.0, true, "Prime-field rootfinder runtime reduction: v1 vs v2 on the frozen p31 control");
    color(c, 0.35, 0.40, 0.45);
    text(c, 52.0, 70.0, 13.0, false, "p = 2^31-1, y^2 = x^3-3x+21, r = 2147487637, A = 640; one target, seed 20261126, 5 repeats/arm/round; shared Threadripper PRO 9975WX, L0, [pcc:unverified]");
    text(c, 52.0, 90.0, 13.0, false, "Both arms recover and verify the same scalar (20261127); the trial stream differs (256 vs 8 walk lanes), like the --fast flag's documented stream change.");
    phase_panel(c, 120.0, chart);
    round_panel(c, 380.0, chart);
    color(c, 0.35, 0.40, 0.45);
    text(c, 52.0, 640.0, 12.0, false, "Engineering throughput on the generic-decomposition track; charged S unchanged per target. Interim diagnostics pending the isolated paired A/B.");
    text(c, 52.0, 660.0, 12.0, false, "Source: research/rootfind_runtime_reduce_20261210/ (ic bench, taskset -c 2-11, cargo 1.100.1 release, RUSTFLAGS=-C target-cpu=native).");
}

fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 3);
    let chart = read_chart(&a[1]);
    let out = Path::new(&a[2]);
    fs::create_dir_all(out).unwrap();
    unsafe {
        for (kind, name) in [(0, "chart.svg"), (1, "chart.pdf"), (2, "chart.png")] {
            let path = cs(out.join(name).to_str().unwrap());
            let surface = match kind {
                0 => cairo_svg_surface_create(path.as_ptr(), 1200.0, 700.0),
                1 => cairo_pdf_surface_create(path.as_ptr(), 1200.0, 700.0),
                _ => cairo_image_surface_create(0, 2400, 1400),
            };
            assert!(!surface.is_null() && cairo_surface_status(surface) == 0);
            let ctx = cairo_create(surface);
            if kind == 2 {
                cairo_scale(ctx, 2.0, 2.0);
            }
            draw(ctx, &chart);
            cairo_destroy(ctx);
            if kind == 2 {
                assert_eq!(cairo_surface_write_to_png(surface, path.as_ptr()), 0);
            }
            cairo_surface_finish(surface);
            assert_eq!(cairo_surface_status(surface), 0);
            cairo_surface_destroy(surface);
        }
    }
}
