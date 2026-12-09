//! Render per-case instruction changes relative to the reordered loop.
use std::{env, fmt::Write, fs};
fn main() {
    let a: Vec<_> = env::args().collect();
    assert_eq!(a.len(), 3);
    let data = fs::read_to_string(&a[1]).unwrap();
    let mut out = String::from(
        r##"<svg xmlns="http://www.w3.org/2000/svg" width="1000" height="730" viewBox="0 0 1000 730"><rect width="1000" height="730" fill="white"/><g font-family="DejaVu Sans,sans-serif" fill="#182b3a"><text x="24" y="30" font-size="20" font-weight="bold">Instruction change: guarded reciprocal versus reordered Rust loop</text><text x="24" y="55" font-size="13">20 previously inspected S4 cases; instruction count does not measure latency</text>"##,
    );
    for tick in [-2i32, 0, 2, 4] {
        let x = 390.0 + f64::from(tick) * 65.0;
        write!(out,"<line x1='{x}' x2='{x}' y1='80' y2='640' stroke='#d5dde2'/><text x='{x}' y='665' text-anchor='middle' font-size='13'>{tick}%</text>").unwrap();
    }
    let mut n = 0;
    for line in data.lines().skip(1) {
        let f: Vec<_> = line.split(',').collect();
        if f[3] != "fresh" {
            continue;
        }
        let reference: f64 = f[6].parse().unwrap();
        let candidate: f64 = f[7].parse().unwrap();
        let delta = (candidate / reference - 1.0) * 100.0;
        let y = 91 + n * 27;
        let (x, width, color) = if delta < 0.0 {
            (390.0 + 65.0 * delta, -65.0 * delta, "#247b85")
        } else {
            (390.0, 65.0 * delta, "#db7e2b")
        };
        write!(out,"<text x='190' y='{}' text-anchor='end' font-size='12'>p={} · width {}</text><rect x='{x:.2}' y='{}' width='{width:.2}' height='14' fill='{color}'/><text x='{:.2}' y='{}' font-size='11'>{delta:+.2}%</text>",y+11,f[1],f[2],y,if delta<0.0 {x-48.0} else {x+width+5.0},y+11).unwrap();
        n += 1;
    }
    assert_eq!(n, 20);
    out.push_str("<rect x='28' y='697' width='14' height='10' fill='#247b85'/><text x='50' y='707' font-size='12'>fewer instructions</text><rect x='195' y='697' width='14' height='10' fill='#db7e2b'/><text x='217' y='707' font-size='12'>more instructions</text><text x='384' y='707' font-size='12'>Callgrind Ir; contended host, no wall-time claim</text></g></svg>");
    fs::write(&a[2], out).unwrap();
}
