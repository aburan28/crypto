//! Hand-written SVG figures (no dependencies, no plotting library).
use crate::run::PanelOut;
use crate::stats::{mean, sd};

const PALETTE: [&str; 8] = [
    "#2b6cb0", "#c53030", "#2f855a", "#b7791f", "#6b46c1", "#319795", "#718096", "#d53f8c",
];

fn esc(s: &str) -> String {
    s.replace('&', "&amp;").replace('<', "&lt;").replace('>', "&gt;")
}

struct Axes {
    x0: f64,
    y0: f64,
    w: f64,
    h: f64,
    xmin: f64,
    xmax: f64,
    ymin: f64,
    ymax: f64,
}

impl Axes {
    fn px(&self, x: f64) -> f64 {
        self.x0 + (x - self.xmin) / (self.xmax - self.xmin) * self.w
    }
    fn py(&self, y: f64) -> f64 {
        self.y0 + self.h - (y - self.ymin) / (self.ymax - self.ymin) * self.h
    }
    fn frame(&self, out: &mut String, xlabel: &str, ylabel: &str, xticks: &[(f64, String)], yticks: &[f64]) {
        out.push_str(&format!(
            "<rect x='{:.1}' y='{:.1}' width='{:.1}' height='{:.1}' fill='none' stroke='#2d3748' stroke-width='1'/>",
            self.x0, self.y0, self.w, self.h
        ));
        for &(v, ref lab) in xticks {
            let x = self.px(v);
            out.push_str(&format!(
                "<line x1='{:.1}' y1='{:.1}' x2='{:.1}' y2='{:.1}' stroke='#2d3748'/><text x='{:.1}' y='{:.1}' font-size='11' text-anchor='middle' fill='#2d3748'>{}</text>",
                x, self.y0 + self.h, x, self.y0 + self.h + 5.0, x, self.y0 + self.h + 18.0, esc(lab)
            ));
        }
        for &v in yticks {
            let y = self.py(v);
            out.push_str(&format!(
                "<line x1='{:.1}' y1='{:.1}' x2='{:.1}' y2='{:.1}' stroke='#e2e8f0'/><line x1='{:.1}' y1='{:.1}' x2='{:.1}' y2='{:.1}' stroke='#2d3748'/><text x='{:.1}' y='{:.1}' font-size='11' text-anchor='end' fill='#2d3748'>{:.3}</text>",
                self.x0, y, self.x0 + self.w, y, self.x0 - 5.0, y, self.x0, y, self.x0 - 8.0, y + 4.0, v
            ));
        }
        out.push_str(&format!(
            "<text x='{:.1}' y='{:.1}' font-size='12' text-anchor='middle' fill='#1a202c'>{}</text>",
            self.x0 + self.w / 2.0,
            self.y0 + self.h + 36.0,
            esc(xlabel)
        ));
        out.push_str(&format!(
            "<text transform='translate({:.1},{:.1}) rotate(-90)' font-size='12' text-anchor='middle' fill='#1a202c'>{}</text>",
            self.x0 - 44.0,
            self.y0 + self.h / 2.0,
            esc(ylabel)
        ));
    }
}

/// Giant-component fraction against field size, one line per arm, with +-1 sd whiskers.
pub fn figure_giant(panel: &PanelOut, title: &str) -> String {
    let arms: Vec<&str> = panel.arms.iter().map(|a| a.name()).collect();
    let xs: Vec<f64> = panel.cells.iter().map(|c| (c.p as f64).log2()).collect();
    let (w, h) = (860.0, 440.0);
    let ax = Axes {
        x0: 70.0,
        y0: 50.0,
        w: 560.0,
        h: 330.0,
        xmin: xs.first().copied().unwrap_or(14.0) - 0.4,
        xmax: xs.last().copied().unwrap_or(22.0) + 0.4,
        ymin: 0.0,
        ymax: 1.05,
    };
    let mut out = String::new();
    out.push_str(&format!(
        "<svg xmlns='http://www.w3.org/2000/svg' width='{}' height='{}' viewBox='0 0 {} {}' font-family='DejaVu Sans, Helvetica, Arial, sans-serif'><rect width='100%' height='100%' fill='#ffffff'/>",
        w, h, w, h
    ));
    out.push_str(&format!(
        "<text x='{:.1}' y='26' font-size='14' fill='#1a202c'>{}</text>",
        ax.x0, esc(title)
    ));
    let xticks: Vec<(f64, String)> = panel
        .cells
        .iter()
        .zip(&xs)
        .map(|(c, &x)| (x, format!("{} bit", c.bits)))
        .collect();
    ax.frame(&mut out, "log2(p)", "giant component / n_cols", &xticks, &[0.0, 0.2, 0.4, 0.6, 0.8, 1.0]);
    for (ai, arm) in arms.iter().enumerate() {
        let color = PALETTE[ai % PALETTE.len()];
        let mut pts: Vec<(f64, f64, f64)> = Vec::new();
        for (ci, cell) in panel.cells.iter().enumerate() {
            let v: Vec<f64> = panel
                .records
                .iter()
                .filter(|r| r.p == cell.p && r.n_cols == cell.n_cols && &r.arm == arm)
                .map(|r| r.giant as f64 / cell.n_cols as f64)
                .collect();
            if v.is_empty() {
                continue;
            }
            pts.push((xs[ci], mean(&v), sd(&v)));
        }
        let path: Vec<String> = pts
            .iter()
            .map(|&(x, y, _)| format!("{:.2},{:.2}", ax.px(x), ax.py(y)))
            .collect();
        if path.len() > 1 {
            out.push_str(&format!(
                "<polyline points='{}' fill='none' stroke='{}' stroke-width='2'/>",
                path.join(" "),
                color
            ));
        }
        for &(x, y, s) in &pts {
            out.push_str(&format!(
                "<line x1='{:.2}' y1='{:.2}' x2='{:.2}' y2='{:.2}' stroke='{}' stroke-width='1'/><circle cx='{:.2}' cy='{:.2}' r='3.2' fill='{}'/>",
                ax.px(x), ax.py((y - s).max(0.0)), ax.px(x), ax.py((y + s).min(1.05)), color,
                ax.px(x), ax.py(y), color
            ));
        }
        out.push_str(&format!(
            "<rect x='{:.1}' y='{:.1}' width='10' height='10' fill='{}'/><text x='{:.1}' y='{:.1}' font-size='11' fill='#1a202c'>{}</text>",
            ax.x0 + ax.w + 22.0,
            ax.y0 + 6.0 + ai as f64 * 18.0,
            color,
            ax.x0 + ax.w + 38.0,
            ax.y0 + 15.0 + ai as f64 * 18.0,
            esc(arm)
        ));
    }
    out.push_str("</svg>");
    out
}

/// Density sub-panel: giant fraction against coverage delta at fixed p.
pub fn figure_density(panel: &PanelOut, title: &str) -> String {
    let arms: Vec<&str> = panel.arms.iter().map(|a| a.name()).collect();
    let xs: Vec<f64> = panel.cells.iter().map(|c| c.delta.log2()).collect();
    let (w, h) = (760.0, 420.0);
    let ax = Axes {
        x0: 70.0,
        y0: 50.0,
        w: 520.0,
        h: 310.0,
        xmin: xs.iter().cloned().fold(f64::INFINITY, f64::min) - 0.3,
        xmax: xs.iter().cloned().fold(f64::NEG_INFINITY, f64::max) + 0.3,
        ymin: 0.0,
        ymax: 1.05,
    };
    let mut out = String::new();
    out.push_str(&format!(
        "<svg xmlns='http://www.w3.org/2000/svg' width='{}' height='{}' viewBox='0 0 {} {}' font-family='DejaVu Sans, Helvetica, Arial, sans-serif'><rect width='100%' height='100%' fill='#ffffff'/>",
        w, h, w, h
    ));
    out.push_str(&format!(
        "<text x='{:.1}' y='26' font-size='14' fill='#1a202c'>{}</text>",
        ax.x0, esc(title)
    ));
    let xticks: Vec<(f64, String)> = panel
        .cells
        .iter()
        .zip(&xs)
        .map(|(c, &x)| (x, format!("{:.2}", c.delta)))
        .collect();
    ax.frame(
        &mut out,
        "coverage delta = 4*C(n_cols,2)/r   (log2 axis, p = 262147 fixed)",
        "giant component / n_cols",
        &xticks,
        &[0.0, 0.2, 0.4, 0.6, 0.8, 1.0],
    );
    for (ai, arm) in arms.iter().enumerate() {
        let color = PALETTE[ai % PALETTE.len()];
        let mut pts: Vec<(f64, f64, f64)> = Vec::new();
        for (ci, cell) in panel.cells.iter().enumerate() {
            let v: Vec<f64> = panel
                .records
                .iter()
                .filter(|r| r.p == cell.p && r.n_cols == cell.n_cols && &r.arm == arm)
                .map(|r| r.giant as f64 / cell.n_cols as f64)
                .collect();
            if v.is_empty() {
                continue;
            }
            pts.push((xs[ci], mean(&v), sd(&v)));
        }
        let path: Vec<String> = pts
            .iter()
            .map(|&(x, y, _)| format!("{:.2},{:.2}", ax.px(x), ax.py(y)))
            .collect();
        if path.len() > 1 {
            out.push_str(&format!(
                "<polyline points='{}' fill='none' stroke='{}' stroke-width='2'/>",
                path.join(" "),
                color
            ));
        }
        for &(x, y, s) in &pts {
            out.push_str(&format!(
                "<line x1='{:.2}' y1='{:.2}' x2='{:.2}' y2='{:.2}' stroke='{}' stroke-width='1'/><circle cx='{:.2}' cy='{:.2}' r='3.2' fill='{}'/>",
                ax.px(x), ax.py((y - s).max(0.0)), ax.px(x), ax.py((y + s).min(1.05)), color,
                ax.px(x), ax.py(y), color
            ));
        }
        out.push_str(&format!(
            "<rect x='{:.1}' y='{:.1}' width='10' height='10' fill='{}'/><text x='{:.1}' y='{:.1}' font-size='11' fill='#1a202c'>{}</text>",
            ax.x0 + ax.w + 20.0,
            ax.y0 + 6.0 + ai as f64 * 18.0,
            color,
            ax.x0 + ax.w + 36.0,
            ax.y0 + 15.0 + ai as f64 * 18.0,
            esc(arm)
        ));
    }
    out.push_str("</svg>");
    out
}

/// Standardized differences on `giant` for every control pair, as a signed bar chart per cell.
pub fn figure_controls(panel: &PanelOut, title: &str) -> String {
    let pairs: Vec<(&str, &str)> = vec![
        ("ap_chain", "iid"),
        ("ap_shuffled", "ap_chain"),
        ("ap_shuffled", "iid"),
        ("ap_reorder", "ap_chain"),
        ("ap_reorder", "iid"),
        ("ap_dedup", "ap_chain"),
        ("ap_nonconsec", "iid"),
        ("ap_step_g", "ap_chain"),
        ("ap_step_2g", "ap_chain"),
        ("ap_step_fb", "ap_chain"),
        ("planted_block", "iid"),
        ("iid_AA", "iid"),
    ];
    let cap = 8.0f64;
    let (w, h) = (900.0, 480.0);
    let ax = Axes { x0: 180.0, y0: 56.0, w: 560.0, h: 360.0, xmin: -cap, xmax: cap, ymin: 0.0, ymax: pairs.len() as f64 };
    let mut out = String::new();
    out.push_str(&format!(
        "<svg xmlns='http://www.w3.org/2000/svg' width='{}' height='{}' viewBox='0 0 {} {}' font-family='DejaVu Sans, Helvetica, Arial, sans-serif'><rect width='100%' height='100%' fill='#ffffff'/>",
        w, h, w, h
    ));
    out.push_str(&format!("<text x='20' y='26' font-size='14' fill='#1a202c'>{}</text>", esc(title)));
    out.push_str(&format!(
        "<text x='20' y='44' font-size='11' fill='#4a5568'>standardized difference d on `giant`; bars clipped at +-{:.0}; dashed lines are the frozen |d| = 3 threshold</text>",
        cap
    ));
    out.push_str(&format!(
        "<rect x='{:.1}' y='{:.1}' width='{:.1}' height='{:.1}' fill='none' stroke='#2d3748'/>",
        ax.x0, ax.y0, ax.w, ax.h
    ));
    for v in [-3.0f64, 3.0] {
        out.push_str(&format!(
            "<line x1='{:.1}' y1='{:.1}' x2='{:.1}' y2='{:.1}' stroke='#c53030' stroke-dasharray='4 3'/>",
            ax.px(v), ax.y0, ax.px(v), ax.y0 + ax.h
        ));
    }
    out.push_str(&format!(
        "<line x1='{:.1}' y1='{:.1}' x2='{:.1}' y2='{:.1}' stroke='#2d3748'/>",
        ax.px(0.0), ax.y0, ax.px(0.0), ax.y0 + ax.h
    ));
    for v in [-8.0f64, -3.0, 0.0, 3.0, 8.0] {
        out.push_str(&format!(
            "<text x='{:.1}' y='{:.1}' font-size='11' text-anchor='middle' fill='#2d3748'>{:.0}</text>",
            ax.px(v),
            ax.y0 + ax.h + 16.0,
            v
        ));
    }
    let band = ax.h / pairs.len() as f64;
    let ncell = panel.cells.len().max(1);
    for (pi, (a, b)) in pairs.iter().enumerate() {
        let y_top = ax.y0 + pi as f64 * band;
        if pi % 2 == 1 {
            out.push_str(&format!(
                "<rect x='{:.1}' y='{:.1}' width='{:.1}' height='{:.1}' fill='#f7fafc'/>",
                ax.x0, y_top, ax.w, band
            ));
        }
        out.push_str(&format!(
            "<text x='{:.1}' y='{:.1}' font-size='11' text-anchor='end' fill='#1a202c'>{} vs {}</text>",
            ax.x0 - 8.0,
            y_top + band / 2.0 + 4.0,
            esc(a),
            esc(b)
        ));
        let bh = (band - 4.0) / ncell as f64;
        for (ci, cell) in panel.cells.iter().enumerate() {
            let c = panel
                .comparisons
                .iter()
                .find(|c| c.stat == "giant" && c.a == *a && c.b == *b && c.p == cell.p && c.n_cols == cell.n_cols);
            let d = match c {
                Some(c) => {
                    if c.d.is_infinite() {
                        cap * c.d.signum()
                    } else {
                        c.d.clamp(-cap, cap)
                    }
                }
                None => continue,
            };
            let y = y_top + 2.0 + ci as f64 * bh;
            let (x1, x2) = if d >= 0.0 { (ax.px(0.0), ax.px(d)) } else { (ax.px(d), ax.px(0.0)) };
            out.push_str(&format!(
                "<rect x='{:.2}' y='{:.2}' width='{:.2}' height='{:.2}' fill='{}' opacity='0.9'><title>{} vs {} at p={} n_cols={}: d={:.2}</title></rect>",
                x1, y, (x2 - x1).max(0.6), (bh - 1.0).max(1.0), PALETTE[ci % PALETTE.len()],
                esc(a), esc(b), cell.p, cell.n_cols, d
            ));
        }
    }
    for (ci, cell) in panel.cells.iter().enumerate() {
        out.push_str(&format!(
            "<rect x='{:.1}' y='{:.1}' width='10' height='10' fill='{}'/><text x='{:.1}' y='{:.1}' font-size='11' fill='#1a202c'>p={}</text>",
            ax.x0 + ax.w + 18.0,
            ax.y0 + 4.0 + ci as f64 * 18.0,
            PALETTE[ci % PALETTE.len()],
            ax.x0 + ax.w + 34.0,
            ax.y0 + 13.0 + ci as f64 * 18.0,
            cell.p
        ));
    }
    out.push_str("</svg>");
    out
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::run::run_panel;

    #[test]
    fn svgs_are_well_formed() {
        let panel = run_panel("density", Some(2), false, u64::MAX);
        for svg in [
            figure_density(&panel, "t"),
            figure_giant(&panel, "t"),
            figure_controls(&panel, "t"),
        ] {
            assert!(svg.starts_with("<svg xmlns="));
            assert!(svg.ends_with("</svg>"));
            assert_eq!(svg.matches("<svg").count(), 1);
            assert!(!svg.contains("NaN"), "NaN leaked into the SVG");
        }
    }
}
