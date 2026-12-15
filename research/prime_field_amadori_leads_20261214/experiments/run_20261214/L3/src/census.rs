use std::collections::BTreeSet;

use crate::curve::{inv_mod, Ledger, Pt};
use crate::json::J;
use crate::linalg::{in_span_full, rank_full, Echelon};
use crate::oracle::{Fx, Oracle};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Class {
    Nonzero,
    Alias,
    B0,
    Informative,
    Invalid(&'static str),
}

impl Class {
    pub fn name(self) -> &'static str {
        match self {
            Class::Nonzero => "nonzero_rejected",
            Class::Alias => "alias",
            Class::B0 => "b_zero",
            Class::Informative => "non_alias_informative",
            Class::Invalid(r) => r,
        }
    }
}

#[derive(Clone, Debug)]
pub struct Inf {
    pub idx: [usize; 3],
    pub sg: [i8; 3],
    pub labs: [(u64, u64); 3],
    pub a: u64,
    pub b: u64,
    pub d: u64,
    pub v: Vec<u64>,
}

#[derive(Clone, Debug, Default)]
pub struct Tally {
    pub triples: u64,
    pub patterns: u64,
    pub nonzero: u64,
    pub zero_raw: u64,
    pub alias: u64,
    pub b0: u64,
    pub informative: u64,
    pub invalid_dupx: u64,
    pub invalid_replay: u64,
    pub invalid_target: u64,
    pub invalid_dup_index: u64,
    pub route_mismatch: u64,
    pub dedup_collapsed: u64,
}

#[derive(Clone, Debug)]
pub struct Summary {
    pub s: usize,
    pub rank_alias: usize,
    pub rank_raw: usize,
    pub rank_gens_full: usize,
    pub quotient_rank: usize,
}

fn canon(idx: [usize; 3], sg: [i8; 3]) -> ([usize; 3], [i8; 3]) {
    let mut t = [(idx[0], sg[0]), (idx[1], sg[1]), (idx[2], sg[2])];
    t.sort_by_key(|e| e.0);
    let mut out_idx = [t[0].0, t[1].0, t[2].0];
    let mut out_sg = [t[0].1, t[1].1, t[2].1];
    if out_sg[0] < 0 {
        for x in out_sg.iter_mut() {
            *x = -*x;
        }
    }
    out_idx.sort();
    (out_idx, out_sg)
}

pub struct Census {
    pub fx: Fx,
    pub orc: Oracle,
    pub s: usize,
    pub pts: Vec<Pt>,
    pub labs: Vec<(u64, u64)>,
    pub wa: Echelon,
    pub wg: Vec<Vec<u64>>,
    pub raw_rows: Vec<Vec<u64>>,
    pub raw: Echelon,
    seen: BTreeSet<([usize; 3], [i8; 3])>,
    pub tally: Tally,
    pub inf: Vec<Inf>,
    pub zlog: Vec<([usize; 3], [i8; 3], Class)>,
    pub l_census: Ledger,
    pub l_alias: Ledger,
    pub l_replay: Ledger,
    pub l_target: Ledger,
    pub l_verify: Ledger,
}

fn smod_label(u: u64, sg: i8, r: u64) -> u64 {
    if sg > 0 {
        u % r
    } else {
        (r - u % r) % r
    }
}

impl Census {
    pub fn new(fx: &Fx, pts: Vec<Pt>, labs: Vec<(u64, u64)>, wa: Echelon, wg: Vec<Vec<u64>>) -> Self {
        let s = pts.len();
        Census {
            fx: fx.clone(),
            orc: Oracle::new(fx.curve),
            s,
            pts,
            labs,
            wa,
            wg,
            raw_rows: Vec::new(),
            raw: Echelon::new(s, fx.r),
            seen: BTreeSet::new(),
            tally: Tally::default(),
            inf: Vec::new(),
            zlog: Vec::new(),
            l_census: Ledger::default(),
            l_alias: Ledger::default(),
            l_replay: Ledger::default(),
            l_target: Ledger::default(),
            l_verify: Ledger::default(),
        }
    }

    pub fn incidence(&self, idx: [usize; 3], sg: [i8; 3]) -> Vec<u64> {
        let r = self.fx.r;
        let mut v = vec![0u64; self.s];
        for t in 0..3 {
            v[idx[t]] = if sg[t] > 0 { 1 } else { r - 1 };
        }
        v
    }

    pub fn classify(&mut self, idx0: [usize; 3], sg0: [i8; 3]) -> Class {
        let (idx, sg) = canon(idx0, sg0);
        if idx[0] == idx[1] || idx[1] == idx[2] {
            self.tally.invalid_dup_index += 1;
            return Class::Invalid("invalid_dup_index");
        }
        let p = [self.pts[idx[0]], self.pts[idx[1]], self.pts[idx[2]]];
        let xs: Vec<u64> = p
            .iter()
            .map(|pt| match pt {
                Pt::A(x, _) => *x,
                Pt::O => u64::MAX,
            })
            .collect();
        if xs[0] == xs[1] || xs[1] == xs[2] || xs[0] == xs[2] {
            self.tally.invalid_dupx += 1;
            self.zlog.push((idx, sg, Class::Invalid("invalid_dup_x")));
            return Class::Invalid("invalid_dup_x");
        }
        let cv = self.fx.curve;
        let mut lc = Ledger::default();
        let t1 = if sg[1] > 0 { p[1] } else { cv.neg(p[1], &mut lc) };
        let t2 = if sg[2] > 0 { p[2] } else { cv.neg(p[2], &mut lc) };
        let s1 = cv.add(p[0], t1, &mut lc);
        let s2 = cv.add(s1, t2, &mut lc);
        self.l_census.absorb(&lc);

        let mut lr = Ledger::default();
        let ro = self.orc.signed_sum(&[(p[0], 1), (p[1], sg[1]), (p[2], sg[2])], &mut lr);
        self.l_replay.absorb(&lr);
        if ro != s2 {
            self.tally.invalid_replay += 1;
            self.zlog.push((idx, sg, Class::Invalid("invalid_replay_mismatch")));
            return Class::Invalid("invalid_replay_mismatch");
        }
        if s2 != Pt::O {
            self.tally.nonzero += 1;
            return Class::Nonzero;
        }
        self.tally.zero_raw += 1;

        let r = self.fx.r;
        let lab = [self.labs[idx[0]], self.labs[idx[1]], self.labs[idx[2]]];
        let a = (lab[0].0 + smod_label(lab[1].0, sg[1], r) + smod_label(lab[2].0, sg[2], r)) % r;
        let b = (lab[0].1 + smod_label(lab[1].1, sg[1], r) + smod_label(lab[2].1, sg[2], r)) % r;
        self.l_census.label_op += 6;

        let v = self.incidence(idx, sg);
        self.raw_rows.push(v.clone());
        let mut lcen = Ledger::default();
        self.raw.insert(&v, &mut lcen);
        self.l_census.absorb(&lcen);

        let mut la = Ledger::default();
        let in_a = self.wa.in_span(&v, &mut la);
        self.l_alias.absorb(&la);
        let mut lv = Ledger::default();
        let in_b = in_span_full(&self.wg, &v, self.s, r, &mut lv);
        self.l_verify.absorb(&lv);
        if in_a != in_b {
            self.tally.route_mismatch += 1;
        }
        if in_a {
            self.tally.alias += 1;
            self.zlog.push((idx, sg, Class::Alias));
            return Class::Alias;
        }
        if b == 0 {
            self.tally.b0 += 1;
            self.zlog.push((idx, sg, Class::B0));
            return Class::B0;
        }
        let mut lt = Ledger::default();
        lt.rank_op += 1;
        let d = (r - a) % r * inv_mod(b, r) % r;
        let dg = self.orc.mul(self.fx.g, d, &mut lt);
        self.l_target.absorb(&lt);
        if dg != self.fx.q {
            self.tally.invalid_target += 1;
            self.zlog.push((idx, sg, Class::Invalid("invalid_target_mismatch")));
            return Class::Invalid("invalid_target_mismatch");
        }
        self.tally.informative += 1;
        self.inf.push(Inf {
            idx,
            sg,
            labs: lab,
            a,
            b,
            d,
            v,
        });
        self.zlog.push((idx, sg, Class::Informative));
        Class::Informative
    }

    pub fn run_all(&mut self) {
        let s = self.s;
        for i in 0..s {
            for j in (i + 1)..s {
                for k in (j + 1)..s {
                    self.tally.triples += 1;
                    for (ej, ek) in [(1i8, 1i8), (1, -1), (-1, 1), (-1, -1)] {
                        self.tally.patterns += 1;
                        let key = canon([i, j, k], [1, ej, ek]);
                        self.l_census.hash_probe += 1;
                        if !self.seen.insert(key) {
                            self.tally.dedup_collapsed += 1;
                            continue;
                        }
                        self.classify([i, j, k], [1, ej, ek]);
                    }
                }
            }
        }
    }

    pub fn finish(&mut self) -> Summary {
        let r = self.fx.r;
        let s = self.s;
        let mut la = Ledger::default();
        let mut lv = Ledger::default();
        let rank_alias = self.wa.rank();
        let full_w = rank_full(&self.wg, s, r, &mut lv);
        if full_w != rank_alias {
            self.tally.route_mismatch += 1;
        }
        let raw_full = rank_full(&self.raw_rows, s, r, &mut lv);
        let rank_raw = self.raw.rank();
        if raw_full != rank_raw {
            self.tally.route_mismatch += 1;
        }
        let mut q = self.wa.clone();
        let mut quot = 0usize;
        for inf in &self.inf {
            if q.insert(&inf.v, &mut la) {
                quot += 1;
            }
        }
        let mut all = self.wg.clone();
        all.extend(self.inf.iter().map(|x| x.v.clone()));
        let full_q = rank_full(&all, s, r, &mut lv) - full_w;
        if full_q != quot {
            self.tally.route_mismatch += 1;
        }
        self.l_alias.absorb(&la);
        self.l_verify.absorb(&lv);
        Summary {
            s,
            rank_alias,
            rank_raw,
            rank_gens_full: full_w,
            quotient_rank: quot,
        }
    }

    pub fn json(&self, sm: &Summary) -> J {
        let t = &self.tally;
        let infs: Vec<J> = self
            .inf
            .iter()
            .map(|x| {
                J::obj(vec![
                    ("indices", J::A(x.idx.iter().map(|&i| J::U(i as u64)).collect())),
                    ("signs", J::A(x.sg.iter().map(|&i| J::I(i as i64)).collect())),
                    (
                        "labels_uv",
                        J::A(x.labs.iter().map(|&(u, v)| J::A(vec![J::U(u), J::U(v)])).collect()),
                    ),
                    ("A", J::U(x.a)),
                    ("B", J::U(x.b)),
                    ("d", J::U(x.d)),
                    ("incidence", J::A(x.v.iter().map(|&c| J::U(c)).collect())),
                ])
            })
            .collect();
        J::obj(vec![
            ("triples", J::U(t.triples)),
            ("sign_patterns_checked", J::U(t.patterns)),
            ("dedup_collapsed", J::U(t.dedup_collapsed)),
            ("nonzero_rejected", J::U(t.nonzero)),
            ("zero_sum_raw", J::U(t.zero_raw)),
            ("alias", J::U(t.alias)),
            ("b_zero", J::U(t.b0)),
            ("non_alias_informative", J::U(t.informative)),
            ("invalid_dup_index", J::U(t.invalid_dup_index)),
            ("invalid_dup_x", J::U(t.invalid_dupx)),
            ("invalid_replay_mismatch", J::U(t.invalid_replay)),
            ("invalid_target_mismatch", J::U(t.invalid_target)),
            ("route_mismatch", J::U(t.route_mismatch)),
            ("rank_alias", J::U(sm.rank_alias as u64)),
            ("rank_raw", J::U(sm.rank_raw as u64)),
            ("rank_W_plus_informative_minus_rank_W", J::U(sm.quotient_rank as u64)),
            ("informative_rows", J::A(infs)),
        ])
    }
}
