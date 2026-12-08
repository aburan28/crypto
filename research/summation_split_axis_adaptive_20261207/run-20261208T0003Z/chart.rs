//! Render the eight larger-grid simulated data-cache ratios as SVG.
use std::{env, fmt::Write, fs};
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 3);
    let data = fs::read_to_string(&a[1]).unwrap();
    let mut out = String::from(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="470" viewBox="0 0 1000 470"><rect width="1000" height="470" fill="white"/><g font-family="DejaVu Sans, sans-serif" fill="#182b3a"><text x="24" y="30" font-size="20" font-weight="bold">Simulated L1 data misses relative to original loop</text><text x="24" y="55" font-size="13">Eight previously inspected S4 grids; logarithmic axis, baseline = 1</text>"##,
    );
    for tick in [1u32, 2, 4, 8, 16, 32] {
        let x = 250.0 + 115.0 * (tick as f64).log2();
        write!(out,"<line x1='{x}' x2='{x}' y1='85' y2='394' stroke='#d5dde2'/><text x='{x}' y='416' text-anchor='middle' font-size='13'>{tick}×</text>").unwrap();
    }
    let mut n = 0;
    for line in data.lines().skip(1) {
        let f: Vec<_> = line.split(',').collect();
        if f[3] != "cache" {
            continue;
        }
        let base: f64 = f[9].parse().unwrap();
        let reordered: f64 = f[10].parse().unwrap();
        let blocked: f64 = f[11].parse().unwrap();
        let y = 95 + n * 36;
        write!(
            out,
            "<text x='235' y='{}' text-anchor='end' font-size='13'>p={} · width {}</text>",
            y + 12,
            f[1],
            f[2]
        )
        .unwrap();
        for (ratio, offset, color) in [
            (reordered / base, 0, "#db7e2b"),
            (blocked / base, 13, "#247b85"),
        ] {
            let width = 115.0 * ratio.log2();
            assert!(width >= 0.0);
            write!(out,"<rect x='250' y='{}' width='{width:.2}' height='10' fill='{color}'/><text x='{:.2}' y='{}' font-size='11'>{ratio:.2}×</text>",y+offset,255.0+width,y+offset+9).unwrap();
        }
        n += 1;
    }
    assert_eq!(n, 8);
    out.push_str("<rect x='30' y='443' width='14' height='10' fill='#db7e2b'/><text x='51' y='453' font-size='12'>reordered</text><rect x='160' y='443' width='14' height='10' fill='#247b85'/><text x='181' y='453' font-size='12'>conditional</text><text x='330' y='453' font-size='12'>Callgrind model; not hardware counters or wall time</text></g></svg>");
    fs::write(&a[2], out).unwrap();
}
