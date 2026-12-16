use std::collections::{BTreeMap, BTreeSet};

use crate::curve::{Curve, Ledger, Pt};
use crate::linalg::Echelon;
use crate::prng::SplitMix;

#[derive(Clone, Debug)]
pub struct Expr {
    pub children: Vec<usize>,
    pub label: (u64, u64),
}

#[derive(Clone, Debug, Default)]
pub struct Draws {
    pub pts: Vec<Pt>,
    pub labs: Vec<(u64, u64)>,
    pub attempts: u64,
    pub rej_inf: u64,
    pub rej_dupx: u64,
    pub rng_rej: u64,
}

/// Draw n labeled points R = [u]G + [v]Q, u,v uniform in Z_r, rejecting infinity and duplicate x.
pub fn draw_base(
    cv: &Curve,
    g: Pt,
    q: Pt,
    r: u64,
    rng: &mut SplitMix,
    n: usize,
    l: &mut Ledger,
) -> Draws {
    let mut out = Draws::default();
    let mut xs: BTreeSet<u64> = BTreeSet::new();
    while out.pts.len() < n {
        out.attempts += 1;
        let mut rej = 0u64;
        let u = rng.uniform_below(r, &mut rej);
        let v = rng.uniform_below(r, &mut rej);
        out.rng_rej += rej;
        l.rng_draw += 2 + rej;
        let pu = cv.mul(g, u, l);
        let pv = cv.mul(q, v, l);
        let pt = cv.add(pu, pv, l);
        match pt {
            Pt::O => out.rej_inf += 1,
            Pt::A(x, _) => {
                l.hash_probe += 1;
                if !xs.insert(x) {
                    out.rej_dupx += 1;
                } else {
                    out.pts.push(pt);
                    out.labs.push((u, v));
                }
            }
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct Closure {
    pub s: usize,
    pub a: usize,
    pub pts: Vec<Pt>,
    pub labs: Vec<(u64, u64)>,
    pub exprs: Vec<Vec<Expr>>,
    pub pair_index: BTreeMap<(usize, usize), usize>,
    pub triple_total: u64,
    pub triple_inf: u64,
    pub alt_hits: u64,
}

fn place(
    pts: &mut Vec<Pt>,
    labs: &mut Vec<(u64, u64)>,
    exprs: &mut Vec<Vec<Expr>>,
    map: &mut BTreeMap<(u64, u64), usize>,
    p: Pt,
    children: Vec<usize>,
    label: (u64, u64),
    l: &mut Ledger,
    alt: &mut u64,
) -> usize {
    let (x, y) = match p {
        Pt::A(x, y) => (x, y),
        Pt::O => unreachable!("placed point at infinity"),
    };
    l.hash_probe += 1;
    if let Some(&z) = map.get(&(x, y)) {
        exprs[z].push(Expr { children, label });
        *alt += 1;
        z
    } else {
        let z = pts.len();
        pts.push(p);
        labs.push(label);
        exprs.push(vec![Expr { children, label }]);
        map.insert((x, y), z);
        l.hash_probe += 1;
        z
    }
}

pub fn build(cv: &Curve, seeds: &Draws, r: u64, l: &mut Ledger) -> Closure {
    let a = seeds.pts.len();
    let mut pts = seeds.pts.clone();
    let mut labs = seeds.labs.clone();
    let mut exprs: Vec<Vec<Expr>> = (0..a)
        .map(|i| vec![Expr { children: vec![i], label: labs[i] }])
        .collect();
    let mut map: BTreeMap<(u64, u64), usize> = BTreeMap::new();
    for (i, p) in pts.iter().enumerate() {
        if let Pt::A(x, y) = *p {
            map.insert((x, y), i);
            l.hash_probe += 1;
        }
    }
    let mut pair_pt: BTreeMap<(usize, usize), Pt> = BTreeMap::new();
    let mut pair_index: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    let mut alt = 0u64;
    for i in 0..a {
        for j in (i + 1)..a {
            let p = cv.add(pts[i], pts[j], l);
            l.label_op += 2;
            let lab = ((labs[i].0 + labs[j].0) % r, (labs[i].1 + labs[j].1) % r);
            let z = place(&mut pts, &mut labs, &mut exprs, &mut map, p, vec![i, j], lab, l, &mut alt);
            pair_index.insert((i, j), z);
            pair_pt.insert((i, j), p);
        }
    }
    let mut triple_total = 0u64;
    let mut triple_inf = 0u64;
    for i in 0..a {
        for j in (i + 1)..a {
            for k in (j + 1)..a {
                triple_total += 1;
                let t = cv.add(pair_pt[&(i, j)], pts[k], l);
                l.label_op += 4;
                if t == Pt::O {
                    triple_inf += 1;
                    continue;
                }
                let lab = (
                    (labs[i].0 + labs[j].0 + labs[k].0) % r,
                    (labs[i].1 + labs[j].1 + labs[k].1) % r,
                );
                place(&mut pts, &mut labs, &mut exprs, &mut map, t, vec![i, j, k], lab, l, &mut alt);
            }
        }
    }
    Closure {
        s: pts.len(),
        a,
        pts,
        labs,
        exprs,
        pair_index,
        triple_total,
        triple_inf,
        alt_hits: alt,
    }
}

/// Signed incidence row of an expression for point z: e_z - sum e_child; leaf (children=[z]) gives 0.
pub fn expr_row(s: usize, z: usize, children: &[usize], r: u64) -> Vec<u64> {
    let mut row = vec![0u64; s];
    row[z] = 1;
    for &c in children {
        row[c] = (row[c] + r - 1) % r;
    }
    row
}

#[derive(Clone, Debug)]
pub struct AliasInfo {
    pub gens: Vec<Vec<u64>>,
    pub basis: Echelon,
    pub rank_alias: usize,
    pub chosen_rows: u64,
    pub alt_rows: u64,
    pub zero_rows: u64,
    pub dup_rows: u64,
    pub rank_increments: u64,
}

pub fn alias_info(cl: &Closure, r: u64, l: &mut Ledger) -> AliasInfo {
    let s = cl.s;
    let mut rows: Vec<(Vec<u64>, bool)> = Vec::new();
    for z in 0..s {
        let ex = &cl.exprs[z];
        let crow = expr_row(s, z, &ex[0].children, r);
        if ex[0].children != vec![z] {
            rows.push((crow.clone(), false));
        }
        for e in &ex[1..] {
            let arow = expr_row(s, z, &e.children, r);
            let diff: Vec<u64> = (0..s).map(|k| (arow[k] + r - crow[k]) % r).collect();
            rows.push((diff, true));
        }
    }
    let mut basis = Echelon::new(s, r);
    let mut seen: BTreeSet<Vec<u64>> = BTreeSet::new();
    let mut gens: Vec<Vec<u64>> = Vec::new();
    let (mut chosen_rows, mut alt_rows, mut zero_rows, mut dup_rows, mut inc) = (0u64, 0u64, 0u64, 0u64, 0u64);
    for (row, is_alt) in rows {
        if is_alt {
            alt_rows += 1;
        } else {
            chosen_rows += 1;
        }
        if row.iter().all(|&x| x == 0) {
            zero_rows += 1;
            continue;
        }
        if !seen.insert(row.clone()) {
            dup_rows += 1;
            continue;
        }
        if basis.insert(&row, l) {
            inc += 1;
        }
        gens.push(row);
    }
    AliasInfo {
        gens,
        rank_alias: basis.rank(),
        basis,
        chosen_rows,
        alt_rows,
        zero_rows,
        dup_rows,
        rank_increments: inc,
    }
}
