//! Hand-written SVG figures (no dependencies): standardized differences against `iid` per bit size and
//! arm, and the consecutive-target overlap rate per bit size and arm.
use crate::run::{figure_data, PanelOut, CELLS};
use std::collections::HashMap;

const W: f64 = 900.0;
const H: f64 = 420.0;
const MARGIN: f64 = 60.0;

const COLORS: [(&str, &str); 7] = [
    ("ap_chain", "#1f77b4"),
    ("ap_chain_TinV", "#d62728"),
    ("ap_chain_ToutV", "#2ca02c"),
    ("iid", "#7f7f7f"),
    ("ap_chain_randrep", "#9467bd"),
    ("ap_chain_noQ", "#8c564b"),
    ("er_null", "#ff7f0e"),
];

fn color(arm: &str) -> &'static str {
    COLORS.iter().find(|(a, _)| *a == arm).map(|(_, c)| *c).unwrap_or("black")
}

struct Frame {
    x0: f64,
    y0: f64,
    w: f64,
    h: f64,
    xmin: f64,
    xmax: f64,
    ymin: f64,
    ymax: f64,
}

impl Frame {
    fn sx(&self, x: f64) -> f64 {
        self.x0 + (x - self.xmin) / (self.xmax - self.xmin) * self.w
    }
    fn sy(&self, y: f64) -> f64 {
        self.y0 + self.h - (y - self.ymin) / (self.ymax - self.ymin) * self.h
    }
    fn axes(&self, title: &str, xlabel: &str, ylabel: &str, yticks: &[f64]) -> String {
        let mut s = String::new();
        s.push_str(&format!(
            "<rect x=\"{:.1}\" y=\"{:.1}\" width=\"{:.1}\" height=\"{:.1}\" fill=\"none\" stroke=\"black\"/>\n",
            self.x0,
            self.y0,
            self.w,
            self.h
        ));
        for yt in yticks {
            let y = self.sy(*yt);
            s.push_str(&format!(
                "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"#ddd\"/>\n",
                self.x0,
                y,
                self.x0 + self.w,
                y
            ));
            s.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"11\" text-anchor=\"end\">{}</text>\n",
                self.x0 - 6.0,
                y + 4.0,
                yt
            ));
        }
        for c in CELLS.iter() {
            let x = self.sx(c.bits as f64);
            s.push_str(&format!(
                "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"11\" text-anchor=\"middle\">{}</text>\n",
                x,
                self.y0 + self.h + 15.0,
                c.bits
            ));
        }
        s.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"13\" text-anchor=\"middle\">{}</text>\n",
            self.x0 + self.w / 2.0,
            self.y0 + self.h + 32.0,
            xlabel
        ));
        s.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"13\" text-anchor=\"middle\" transform=\"rotate(-90 {:.1} {:.1})\">{}</text>\n",
            self.x0 - 42.0,
            self.y0 + self.h / 2.0,
            ylabel,
            self.x0 - 42.0,
            self.y0 + self.h / 2.0
        ));
        s.push_str(&format!(
            "<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"14\" text-anchor=\"start\">{}</text>\n",
            self.x0,
            self.y0 - 10.0,
            title
        ));
        s
    }
    fn series(&self, s: &mut String, arm: &str, pts: &[(u32, f64, f64)], err: bool) {
        if pts.is_empty() {
            return;
        }
        let col = color(arm);
        let poly: Vec<String> = pts.iter().map(|(b, m, _)| format!("{:.1},{:.1}", self.sx(*b as f64), self.sy(*m))).collect();
        s.push_str(&format!(
            "<polyline points=\"{}\" fill=\"none\" stroke=\"{}\" stroke-width=\"1.5\"/>\n",
            poly.join(" "),
            col
        ));
        for (b, m, sd) in pts {
            let (x, y) = (self.sx(*b as f64), self.sy(*m));
            s.push_str(&format!("<circle cx=\"{:.1}\" cy=\"{:.1}\" r=\"3\" fill=\"{}\"/>\n", x, y, col));
            if err {
                let (y1, y2) = (self.sy(m - sd), self.sy(m + sd));
                s.push_str(&format!(
                    "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{}\" stroke-opacity=\"0.5\"/>\n",
                    x, y1.min(y2), x, y1.max(y2), col
                ));
            }
        }
    }
}

fn svg(body: String) -> String {
    format!(
        "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"{:.0}\" height=\"{:.0}\" viewBox=\"0 0 {:.0} {:.0}\">\n<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n{}\n</svg>\n",
        W, H, W, H, body
    )
}

fn legend(arms: &[&str], y0: f64) -> String {
    let mut s = String::new();
    for (i, arm) in arms.iter().enumerate() {
        let (x, y) = (MARGIN + 10.0, y0 + 16.0 * i as f64);
        s.push_str(&format!("<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"{}\" stroke-width=\"2\"/>\n", x, y - 4.0, x + 24.0, y - 4.0, color(arm)));
        s.push_str(&format!("<text x=\"{:.1}\" y=\"{:.1}\" font-size=\"12\">{}</text>\n", x + 30.0, y, arm));
    }
    s
}

/// d against `iid` on `giant` (left) and on factor-base `rank` (right), per bit size and arm.
pub fn figure_d(panel: &PanelOut, cmps: &[crate::run::Cmp]) -> String {
    let arms: Vec<&str> = ["ap_chain", "ap_chain_TinV", "ap_chain_ToutV", "er_null"].to_vec();
    let mut body = String::new();
    for (k, stat) in ["giant", "rank"].iter().enumerate() {
        let pts_by: HashMap<&str, Vec<crate::run::SeriesItem>> = {
            let mut m = HashMap::new();
            for arm in &arms {
                let mut v = Vec::new();
                for c in CELLS.iter() {
                    if let Some(cm) = cmps.iter().find(|c2| c2.p == c.p && c2.stat == *stat && c2.a == *arm && c2.b == "iid") {
                        v.push((c.bits, cm.d, 0.0));
                    }
                }
                m.insert(*arm, v);
            }
            m
        };
        let all: Vec<f64> = pts_by.values().flatten().map(|p| p.1).collect();
        let ymin = all.iter().cloned().fold(f64::INFINITY, f64::min).min(-3.0) - 1.0;
        let ymax = all.iter().cloned().fold(f64::NEG_INFINITY, f64::max).max(3.0) + 1.0;
        let fr = Frame {
            x0: MARGIN + k as f64 * (W / 2.0),
            y0: MARGIN,
            w: W / 2.0 - 2.0 * MARGIN + 20.0,
            h: H - 2.0 * MARGIN,
            xmin: 13.0,
            xmax: 23.0,
            ymin,
            ymax,
        };
        let step = if ymax - ymin > 40.0 { 10.0 } else { 5.0 };
        let ticks: Vec<f64> = {
            let mut t = Vec::new();
            let mut y = (ymin / step).ceil() * step;
            while y <= ymax {
                t.push(y);
                y += step;
            }
            t
        };
        body.push_str(&fr.axes(&format!("standardized difference d vs iid — {} ({} panel)", stat, panel.panel), "bits of p", "d (negative = smaller than iid)", &ticks));
        for y in [-3.0, 3.0] {
            body.push_str(&format!(
                "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"black\" stroke-dasharray=\"4,3\"/>\n",
                fr.x0,
                fr.sy(y),
                fr.x0 + fr.w,
                fr.sy(y)
            ));
        }
        body.push_str(&format!(
            "<line x1=\"{:.1}\" y1=\"{:.1}\" x2=\"{:.1}\" y2=\"{:.1}\" stroke=\"black\"/>\n",
            fr.x0,
            fr.sy(0.0),
            fr.x0 + fr.w,
            fr.sy(0.0)
        ));
        for arm in &arms {
            fr.series(&mut body, arm, &pts_by[arm], false);
        }
    }
    body.push_str(&legend(&arms, H - 3.0 * MARGIN + 40.0));
    svg(body)
}

/// The consecutive-target overlap rate (mean ± sd) per bit size and arm.
pub fn figure_overlap(panel: &PanelOut) -> String {
    let data = figure_data(panel, "overlap_rate");
    let arms: Vec<&str> = data.iter().map(|(a, _)| *a).filter(|a| *a != "er_null" && *a != "ap_chain_randrep").collect();
    let all: Vec<(u32, f64, f64)> = data.iter().flat_map(|(_, p)| p.iter().copied()).collect();
    let ymax = all.iter().map(|p| p.1 + p.2).fold(0.0f64, f64::max) * 1.15 + 1e-3;
    let fr = Frame { x0: MARGIN, y0: MARGIN, w: W - 2.0 * MARGIN, h: H - 2.0 * MARGIN - 20.0, xmin: 13.0, xmax: 23.0, ymin: 0.0, ymax };
    let ticks: Vec<f64> = (0..=5).map(|i| ymax * i as f64 / 5.0).collect();
    let mut body = fr.axes(&format!("edge-overlap rate of consecutive targets (|S_j ∩ S_j+1| / |S_j ∪ S_j+1|), mean ± sd ({} panel)", panel.panel), "bits of p", "overlap rate", &ticks);
    for (arm, pts) in &data {
        if arms.contains(arm) {
            fr.series(&mut body, arm, pts, true);
        }
    }
    body.push_str(&legend(&arms, H - MARGIN - 10.0));
    svg(body)
}
