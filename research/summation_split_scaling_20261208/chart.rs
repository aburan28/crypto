//! Render operation-count evidence as SVG, PNG, and PDF using Cairo.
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
#[derive(Clone, Copy)]
struct Row {
    p: u64,
    w: usize,
    bg: u64,
    cg: u64,
    be: u64,
    ce: u64,
}
fn read_rows(path: &str) -> Vec<Row> {
    fs::read_to_string(path)
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            let v: Vec<u64> = l.split(',').map(|s| s.parse().unwrap()).collect();
            assert_eq!(v.len(), 16);
            Row {
                p: v[0],
                w: v[1] as usize,
                bg: v[5] + v[6] + v[7],
                cg: v[8] + v[9] + v[10],
                be: v[14],
                ce: v[15],
            }
        })
        .collect()
}
unsafe fn panel(c: *mut c_void, y: f64, title: &str, a: u64, b: u64, max: f64) {
    color(c, 0.09, 0.14, 0.20);
    text(c, 52.0, y, 18.0, true, title);
    let left = 240.0;
    let span = 760.0;
    let top = y + 18.0;
    color(c, 0.86, 0.89, 0.91);
    cairo_set_line_width(c, 1.0);
    for i in 0..=4 {
        let x = left + span * i as f64 / 4.0;
        color(c, 0.86, 0.89, 0.91);
        cairo_move_to(c, x, top);
        cairo_line_to(c, x, top + 76.0);
        cairo_stroke(c);
        color(c, 0.35, 0.40, 0.45);
        text(
            c,
            x - 9.0,
            top + 98.0,
            11.0,
            false,
            &(max * i as f64 / 4.0).to_string(),
        );
    }
    color(c, 0.28, 0.35, 0.42);
    text(c, 65.0, top + 24.0, 15.0, false, "Baseline");
    rect(c, left, top + 7.0, span * (a as f64 / 1e6) / max, 19.0);
    color(c, 0.04, 0.48, 0.50);
    text(c, 65.0, top + 53.0, 15.0, false, "Candidate");
    rect(c, left, top + 36.0, span * (b as f64 / 1e6) / max, 19.0);
    color(c, 0.07, 0.12, 0.16);
    text(
        c,
        (left + span * (a as f64 / 1e6) / max + 8.0).min(1005.0),
        top + 22.0,
        13.0,
        true,
        &format!("{:.2}M", a as f64 / 1e6),
    );
    text(
        c,
        (left + span * (b as f64 / 1e6) / max + 8.0).min(1005.0),
        top + 51.0,
        13.0,
        true,
        &format!("{:.2}M", b as f64 / 1e6),
    );
}
unsafe fn draw(c: *mut c_void, rows: &[Row]) {
    let small = rows.iter().find(|r| r.p == 65519 && r.w == 160).unwrap();
    let large = rows
        .iter()
        .find(|r| r.p == 4294967291 && r.w == 160)
        .unwrap();
    color(c, 1.0, 1.0, 1.0);
    cairo_paint(c);
    color(c, 0.07, 0.12, 0.16);
    text(
        c,
        52.0,
        48.0,
        27.0,
        true,
        "Scaling the Rust split-domain solver",
    );
    text(
        c,
        52.0,
        78.0,
        15.0,
        false,
        "Counted field operations on planted S4 inputs, width 160 (4,096,000 cells)",
    );
    panel(
        c,
        130.0,
        "Grid evaluation  |  p = 65,519",
        small.bg,
        small.cg,
        70.0,
    );
    panel(
        c,
        290.0,
        "Grid evaluation  |  p = 4,294,967,291",
        large.bg,
        large.cg,
        70.0,
    );
    panel(
        c,
        450.0,
        "Interpolation  |  p = 65,519; 528 solutions",
        small.be,
        small.ce,
        340.0,
    );
    color(c, 0.22, 0.27, 0.31);
    text(
        c,
        52.0,
        630.0,
        13.0,
        false,
        "Axes show millions of operations. Grid counts include coefficient loading and powers.",
    );
    text(
        c,
        52.0,
        653.0,
        13.0,
        false,
        "Interpolation counts cover pivot normalization and elimination. Inversions are excluded.",
    );
    text(
        c,
        52.0,
        676.0,
        13.0,
        false,
        "S4 replay 20261212T0208Z  |  One fixed input per field  |  Partial operation counts",
    );
}
fn main() {
    // Draw once in logical 1200 x 710 units. At 150 dpi the 7.2 x 4.26
    // inch figure fits the repository's 64 KiB PNG threshold.
    const WIDTH: i32 = 1080;
    const HEIGHT: i32 = 639;
    const PT_PER_PIXEL: f64 = 72.0 / 150.0;
    let w = f64::from(WIDTH) * PT_PER_PIXEL;
    let h = f64::from(HEIGHT) * PT_PER_PIXEL;
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 3);
    let rows = read_rows(&a[1]);
    let out = Path::new(&a[2]);
    fs::create_dir_all(out).unwrap();
    unsafe {
        for (kind, name) in [(0, "chart.svg"), (1, "chart.pdf"), (2, "chart.png")] {
            let path = cs(out.join(name).to_str().unwrap());
            let surface = match kind {
                0 => cairo_svg_surface_create(path.as_ptr(), w, h),
                1 => cairo_pdf_surface_create(path.as_ptr(), w, h),
                _ => cairo_image_surface_create(0, WIDTH, HEIGHT),
            };
            assert!(!surface.is_null() && cairo_surface_status(surface) == 0);
            let ctx = cairo_create(surface);
            let scale = if kind == 2 { f64::from(WIDTH) } else { w } / 1200.0;
            cairo_scale(ctx, scale, scale);
            draw(ctx, &rows);
            cairo_destroy(ctx);
            if kind == 2 {
                assert_eq!(cairo_surface_write_to_png(surface, path.as_ptr()), 0);
            }
            cairo_surface_finish(surface);
            assert_eq!(cairo_surface_status(surface), 0);
            cairo_surface_destroy(surface);
        }
    }
    assert!(
        fs::metadata(out.join("chart.png")).unwrap().len() < 64 * 1024,
        "chart.png exceeds the Git data-file threshold"
    );
}
