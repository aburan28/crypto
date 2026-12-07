//! Exact maximum-edge bicliques of the multiplication relation M_p under
//! balanced partitions of the 3b terminal bits — the door-4 cover-number
//! check (campaign NEXT.md item 4 follow-up, delphi a5 Lemma 1).
//!
//! Relation: M_p = {(x, y, z) : z = x*y mod p}, x, y, z in [0, p), p < 2^b.
//! A balanced partition (A | B) of the 3b bits, |A| = floor(3b/2), gives a
//! bipartite graph whose vertices are ASSIGNMENTS to the A-bits (rows) and to
//! the B-bits (columns); each triple is one edge (the row/col pair determines
//! the triple, so |E| = p^2 and every biclique S x T satisfies
//! |S|*|T| <= p^2 — asserted). A biclique is a rectangle of bit patterns all
//! of whose combinations are valid triples.
//!
//! Solver: exact branch-and-bound over rows with common-neighbourhood
//! bitsets (rows with identical neighbourhoods are merged into weighted
//! super-rows). Pruning at every node: (i) incumbent —
//! (|S| + remaining candidate weight) * |N(S)| <= best; (ii) degree-fibre
//! bound — any row that can still join while the column side keeps t columns
//! must be adjacent to >= t of them, so |S'|*|T'| <= max_t (|S| + W(t)) * t
//! with W(t) the weight of candidates adjacent to >= t columns of N(S). The
//! optimum is attained at a closed pair, so the search is exact.
//! `--check-pairs N` re-solves N partitions with an independent exact method
//! (closure of every column pair) and asserts equality; every solved
//! partition's argmax witness is re-verified against the field arithmetic
//! (all |S|*|T| triples) and against |S|*|T| <= p^2. The V4 symmetry
//! (complement = transpose, x<->y swap) only caches results; `--verify-orbits`
//! re-solves non-canonical partitions directly and asserts equality.
//!
//! Prediction (a5 Lemma 1): max biclique = 2^{b+O(1)}, rho -> 1.
//! Kill: a partition family sustaining rho >= 1.5. Weak-form check: rho >= 5/3.

use serde_json::{json, Value};
use std::collections::{HashMap, HashSet};
use std::time::Instant;

type Mask = u32;

// ---------------------------------------------------------------------------
// Small utilities
// ---------------------------------------------------------------------------

struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
}

fn binom(n: usize, k: usize) -> u64 {
    let mut r = 1u64;
    for i in 0..k {
        r = r * (n - i) as u64 / (i + 1) as u64;
    }
    r
}

/// Gosper's hack: next integer with the same popcount.
fn next_combination(c: u64) -> u64 {
    let t = (c | (c - 1)) + 1;
    t | ((((t & t.wrapping_neg()) / (c & c.wrapping_neg())) >> 1) - 1)
}

// ---------------------------------------------------------------------------
// The relation M_p
// ---------------------------------------------------------------------------

struct Relation {
    b: usize,
    p: usize,
    ztab: Vec<u16>,
}

impl Relation {
    fn build(b: usize, p: usize) -> Self {
        let mut ztab = vec![0u16; p * p];
        for x in 0..p {
            for y in 0..p {
                ztab[x * p + y] = ((x * y) % p) as u16;
            }
        }
        Relation { b, p, ztab }
    }
    fn valid(&self, x: usize, y: usize, z: usize) -> bool {
        x < self.p && y < self.p && z < self.p && self.ztab[x * self.p + y] as usize == z
    }
    /// The x<->y swap of M_p on bit positions.
    fn swap_xy(&self, am: Mask) -> Mask {
        let b = self.b;
        let xm = (1u32 << b) - 1;
        let xpart = am & xm;
        let ypart = (am >> b) & xm;
        (am & (xm << (2 * b))) | (ypart | (xpart << b))
    }
    fn complement(&self, am: Mask) -> Mask {
        ((1u32 << (3 * self.b)) - 1) ^ am
    }
    /// Smallest member of the V4 orbit that has |A| = popcount(am) (for odd b
    /// the complement has |A|+1 bits; it is the transposed graph and carries
    /// the same value, but is not a member of the enumerated class).
    fn canonical(&self, am: Mask) -> Mask {
        let sw = self.swap_xy(am);
        if 3 * self.b % 2 == 0 {
            am.min(self.complement(am)).min(sw).min(self.complement(sw))
        } else {
            am.min(sw)
        }
    }
    fn orbit(&self, am: Mask) -> Vec<Mask> {
        let sw = self.swap_xy(am);
        let mut v = vec![am, self.complement(am), sw, self.complement(sw)];
        v.sort_unstable();
        v.dedup();
        v
    }
}

// ---------------------------------------------------------------------------
// Graph construction
// ---------------------------------------------------------------------------

/// Reusable buffers for building the bipartite graph of one partition.
struct Builder {
    p: usize,
    na: usize,
    nb: usize,
    wc: usize,
    wr: usize,
    pos_a: Vec<u32>,
    pos_b: Vec<u32>,
    orig_a: Vec<usize>,
    orig_b: Vec<usize>,
    pa: [Vec<Mask>; 3],
    pb: [Vec<Mask>; 3],
    raw_adj: Vec<u64>,
    raw_deg: Vec<Mask>,
    touched: Vec<Mask>,
    hashed: Vec<(u64, Mask)>,
}

/// The compressed graph of the current partition: super-rows (twin classes
/// of raw rows, ordered by decreasing degree then weight) over `raw_adj`,
/// and column bitsets over super-row indices.
struct Graph {
    n: usize,
    ncols: usize,
    rep: Vec<Mask>,
    w: Vec<Mask>,
    deg: Vec<Mask>,
    members: Vec<Mask>,
    moff: Vec<u32>,
    cols: Vec<u64>,
    colweight: Vec<Mask>,
}

impl Builder {
    fn new(p: usize, b: usize, na: usize, nb: usize) -> Self {
        let wc = (1usize << nb).div_ceil(64);
        let wr = (1usize << na).div_ceil(64);
        Builder {
            p,
            na,
            nb,
            wc,
            wr,
            pos_a: vec![0; 3 * b],
            pos_b: vec![0; 3 * b],
            orig_a: vec![0; na],
            orig_b: vec![0; nb],
            pa: [vec![0; p], vec![0; p], vec![0; p]],
            pb: [vec![0; p], vec![0; p], vec![0; p]],
            raw_adj: vec![0u64; (1usize << na) * wc],
            raw_deg: vec![0; 1usize << na],
            touched: Vec::new(),
            hashed: Vec::new(),
        }
    }

    fn reset(&mut self) {
        for &r in &self.touched {
            self.raw_deg[r as usize] = 0;
            let s = r as usize * self.wc;
            self.raw_adj[s..s + self.wc].fill(0);
        }
        self.touched.clear();
    }

    fn layout(&mut self, b: usize, am: Mask) {
        let n = 3 * b;
        if am.count_ones() as usize != self.na {
            panic!("unbalanced partition {am:#x} ({} A-bits, expected {})", am.count_ones(), self.na);
        }
        let (mut ca, mut cb) = (0usize, 0usize);
        for i in 0..n {
            if (am >> i) & 1 == 1 {
                self.pos_a[i] = ca as u32;
                self.orig_a[ca] = i;
                ca += 1;
            } else {
                self.pos_b[i] = cb as u32;
                self.orig_b[cb] = i;
                cb += 1;
            }
        }
        assert_eq!(ca, self.na);
        assert_eq!(cb, self.nb);
        for g in 0..3 {
            for v in 0..self.p {
                let (mut a, mut c) = (0u32, 0u32);
                for j in 0..b {
                    if (v >> j) & 1 == 1 {
                        let i = g * b + j;
                        if (am >> i) & 1 == 1 {
                            a |= 1 << self.pos_a[i];
                        } else {
                            c |= 1 << self.pos_b[i];
                        }
                    }
                }
                self.pa[g][v] = a;
                self.pb[g][v] = c;
            }
        }
    }

    fn build(&mut self, rel: &Relation, am: Mask, g: &mut Graph) {
        self.reset();
        self.layout(rel.b, am);
        let p = self.p;
        let wc = self.wc;
        let wr = self.wr;
        let (px, py, pz) = (&self.pa[0], &self.pa[1], &self.pa[2]);
        let (qx, qy, qz) = (&self.pb[0], &self.pb[1], &self.pb[2]);
        for x in 0..p {
            let rx = px[x] as Mask;
            let cx = qx[x] as Mask;
            let zrow = &rel.ztab[x * p..(x + 1) * p];
            for y in 0..p {
                let z = zrow[y] as usize;
                let r = (rx | py[y] | pz[z]) as usize;
                let c = (cx | qy[y] | qz[z]) as usize;
                if self.raw_deg[r] == 0 {
                    self.touched.push(r as Mask);
                }
                self.raw_deg[r] += 1;
                self.raw_adj[r * wc + (c >> 6)] |= 1u64 << (c & 63);
            }
        }
        // Twin classes: rows with identical neighbourhoods (hash, then verify).
        self.hashed.clear();
        for &r in &self.touched {
            let s = r as usize * wc;
            let mut h = 0x9E37_79B9_7F4A_7C15u64;
            for &wd in &self.raw_adj[s..s + wc] {
                h ^= wd;
                h = h.wrapping_mul(0xBF58_476D_1CE4_E5B9);
                h ^= h >> 31;
            }
            self.hashed.push((h, r));
        }
        self.hashed.sort_unstable();
        let mut rep: Vec<Mask> = Vec::new();
        let mut w: Vec<Mask> = Vec::new();
        let mut mem: Vec<Mask> = Vec::new();
        let mut off: Vec<u32> = Vec::new();
        let mut i = 0;
        while i < self.hashed.len() {
            let r0 = self.hashed[i].1;
            let s0 = r0 as usize * wc;
            let mut j = i + 1;
            while j < self.hashed.len() && self.hashed[j].0 == self.hashed[i].0 {
                let sj = self.hashed[j].1 as usize * wc;
                if self.raw_adj[sj..sj + wc] == self.raw_adj[s0..s0 + wc] {
                    j += 1;
                } else {
                    break;
                }
            }
            off.push(mem.len() as u32);
            for t in i..j {
                mem.push(self.hashed[t].1);
            }
            rep.push(r0);
            w.push((j - i) as Mask);
            i = j;
        }
        let n = rep.len();
        let deg: Vec<Mask> = rep
            .iter()
            .map(|&r| {
                let s = r as usize * wc;
                self.raw_adj[s..s + wc].iter().map(|&v| v.count_ones()).sum()
            })
            .collect();
        // Global order: decreasing degree, then decreasing weight.
        let mut order: Vec<usize> = (0..n).collect();
        order.sort_by(|&a, &b| deg[b].cmp(&deg[a]).then(w[b].cmp(&w[a])).then(a.cmp(&b)));
        let ncols = 1usize << self.nb;
        g.n = n;
        g.ncols = ncols;
        g.rep.clear();
        g.w.clear();
        g.deg.clear();
        g.members.clear();
        g.moff.clear();
        for &o in &order {
            g.rep.push(rep[o]);
            g.w.push(w[o]);
            g.deg.push(deg[o]);
            g.moff.push(g.members.len() as u32);
            let lo = off[o] as usize;
            let hi = if o + 1 < off.len() { off[o + 1] as usize } else { mem.len() };
            g.members.extend_from_slice(&mem[lo..hi]);
        }
        g.moff.push(g.members.len() as u32);
        // Column bitsets over super-row indices.
        g.cols.clear();
        g.cols.resize(ncols * wr, 0);
        g.colweight.clear();
        g.colweight.resize(ncols, 0);
        for (i, &r) in g.rep.iter().enumerate() {
            let s = r as usize * wc;
            for q in 0..wc {
                let mut bits = self.raw_adj[s + q];
                while bits != 0 {
                    let c = q * 64 + bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    g.cols[c * wr + (i >> 6)] |= 1u64 << (i & 63);
                    g.colweight[c] += g.w[i];
                }
            }
        }
        let total: Mask = g.w.iter().sum();
        let edges: u64 = g.deg.iter().zip(&g.w).map(|(d, wt)| *d as u64 * *wt as u64).sum();
        assert_eq!(total as usize, self.touched.len());
        assert_eq!(edges, (p * p) as u64, "edge count must be p^2");
    }
}

// ---------------------------------------------------------------------------
// Exact branch-and-bound
// ---------------------------------------------------------------------------

#[derive(Default)]
struct Level {
    cset: Vec<u64>,
    cand: Vec<Mask>,
    cnts: Vec<Mask>,
    suf: Vec<Mask>,
    cnt: Vec<Mask>,
    touch: Vec<Mask>,
    hist: Vec<Mask>,
}

struct Incumbent {
    best: u64,
    best_rows: Vec<Mask>,
    best_cols: Vec<u64>,
    path: Vec<Mask>,
    nodes: u64,
}

fn expand(bld: &Builder, g: &Graph, levels: &mut Vec<Level>, inc: &mut Incumbent, d: usize, sw: Mask) {
    let n = g.n;
    let wc = bld.wc;
    let wr = bld.wr;
    if levels.len() == d + 1 {
        let mut lv = Level::default();
        lv.cset = vec![0; wc];
        lv.cnt = vec![0; n];
        lv.hist = vec![0; g.ncols + 2];
        levels.push(lv);
    }
    let m = levels[d].cand.len();
    for pos in 0..m {
        let r = levels[d].cand[pos] as usize;
        let recurse;
        let swr;
        {
            let (head, tail) = levels.split_at_mut(d + 1);
            let lv = &head[d];
            let next = &mut tail[0];
            let cp = lv.cnts[pos] as u64;
            if cp == 0 {
                continue;
            }
            inc.nodes += 1;
            swr = sw + g.w[r];
            let val = swr as u64 * cp;
            let s = g.rep[r] as usize * wc;
            let a = &bld.raw_adj[s..s + wc];
            if val > inc.best {
                inc.best = val;
                inc.path.push(r as Mask);
                inc.best_rows.clone_from(&inc.path);
                inc.path.pop();
                for q in 0..wc {
                    next.cset[q] = lv.cset[q] & a[q];
                }
                inc.best_cols.clear();
                inc.best_cols.extend_from_slice(&next.cset[..wc]);
            }
            if (swr as u64 + lv.suf[pos] as u64) * cp <= inc.best {
                continue;
            }
            for q in 0..wc {
                next.cset[q] = lv.cset[q] & a[q];
            }
            // Counts |N(r'') & cnew| for every candidate r'' > r.
            let w0 = r / 64;
            let m0 = if r & 63 == 63 { 0u64 } else { u64::MAX << ((r & 63) + 1) };
            let mut maxt = 0usize;
            for q in 0..wc {
                let mut bits = next.cset[q];
                while bits != 0 {
                    let c = (q * 64 + bits.trailing_zeros() as usize) * wr;
                    bits &= bits - 1;
                    let cb = &g.cols[c..c + wr];
                    let mut ww = w0;
                    let mut rb = cb[w0] & m0;
                    while ww < wr {
                        while rb != 0 {
                            let rr = ww * 64 + rb.trailing_zeros() as usize;
                            rb &= rb - 1;
                            let c0 = next.cnt[rr];
                            next.cnt[rr] = c0 + 1;
                            if c0 == 0 {
                                next.touch.push(rr as Mask);
                            }
                            if c0 as usize + 1 > maxt {
                                maxt = c0 as usize + 1;
                            }
                        }
                        ww += 1;
                        if ww < wr {
                            rb = cb[ww];
                        }
                    }
                }
            }
            // Degree-fibre bound over the candidates.
            for &t in &next.touch {
                next.hist[next.cnt[t as usize] as usize] += g.w[t as usize];
            }
            let mut hw: Mask = 0;
            let mut bound: u64 = 0;
            for t in (1..=maxt).rev() {
                hw += next.hist[t];
                bound = bound.max((swr + hw) as u64 * t as u64);
            }
            for t in 1..=maxt {
                next.hist[t] = 0;
            }
            recurse = bound > inc.best;
            if recurse {
                next.touch.sort_unstable();
                next.cand.clone_from(&next.touch);
                next.cnts = next.cand.iter().map(|&rr| next.cnt[rr as usize]).collect();
                next.suf.clear();
                next.suf.resize(next.cand.len(), 0);
                let mut acc = 0;
                for j in (0..next.cand.len()).rev() {
                    next.suf[j] = acc;
                    acc += g.w[next.cand[j] as usize];
                }
            }
            for &t in &next.touch {
                next.cnt[t as usize] = 0;
            }
            next.touch.clear();
        }
        if recurse {
            inc.path.push(r as Mask);
            expand(bld, g, levels, inc, d + 1, swr);
            inc.path.pop();
        }
    }
}

/// Exact maximum |S|*|T|; leaves the argmax witness in `inc`.
fn solve_exact(bld: &Builder, g: &Graph, levels: &mut Vec<Level>, inc: &mut Incumbent) -> u64 {
    inc.best = 0;
    inc.best_rows.clear();
    inc.best_cols.clear();
    inc.path.clear();
    inc.nodes = 0;
    levels.clear();
    let wc = bld.wc;
    let mut root = Level::default();
    root.cset = vec![u64::MAX; wc];
    if g.ncols % 64 != 0 {
        root.cset[wc - 1] = (1u64 << (g.ncols % 64)) - 1;
    }
    root.cand = (0..g.n as Mask).collect();
    root.cnts = g.deg.clone();
    root.suf = vec![0; g.n];
    let mut acc = 0;
    for i in (0..g.n).rev() {
        root.suf[i] = acc;
        acc += g.w[i];
    }
    root.cnt = vec![0; g.n];
    root.hist = vec![0; g.ncols + 2];
    levels.push(root);
    expand(bld, g, levels, inc, 0, 0);
    let t: u64 = inc.best_cols.iter().map(|&v| v.count_ones() as u64).sum();
    let s: Mask = inc.best_rows.iter().map(|&r| g.w[r as usize]).sum();
    assert_eq!(s as u64 * t, inc.best);
    assert!(inc.best >= 1);
    inc.best
}

/// Independent exact method: closure of every column pair, plus single
/// super-rows and single columns. Used only to cross-check `solve_exact`.
fn solve_pairs(bld: &Builder, g: &Graph, scratch: &mut Vec<u64>, rows: &mut Vec<Mask>) -> u64 {
    let wc = bld.wc;
    let wr = bld.wr;
    let mut best: u64 = 0;
    for i in 0..g.n {
        best = best.max(g.w[i] as u64 * g.deg[i] as u64);
    }
    for &cw in &g.colweight {
        best = best.max(cw as u64);
    }
    scratch.clear();
    scratch.resize(wc, 0);
    for c1 in 0..g.ncols {
        if g.colweight[c1] == 0 {
            continue;
        }
        for c2 in c1 + 1..g.ncols {
            if g.colweight[c2] == 0 {
                continue;
            }
            rows.clear();
            let mut sw: Mask = 0;
            let mut mind: u64 = u64::MAX;
            for q in 0..wr {
                let mut bits = g.cols[c1 * wr + q] & g.cols[c2 * wr + q];
                while bits != 0 {
                    let rr = (q * 64 + bits.trailing_zeros() as usize) as Mask;
                    bits &= bits - 1;
                    rows.push(rr);
                    sw += g.w[rr as usize];
                    mind = mind.min(g.deg[rr as usize] as u64);
                }
            }
            if sw == 0 || sw as u64 * mind <= best {
                continue;
            }
            // T = intersection of the neighbourhoods of all rows of S.
            let first = g.rep[rows[0] as usize] as usize * wc;
            scratch.copy_from_slice(&bld.raw_adj[first..first + wc]);
            let mut alive = true;
            for &rr in rows.iter().skip(1) {
                let s = g.rep[rr as usize] as usize * wc;
                let a = &bld.raw_adj[s..s + wc];
                let mut any = false;
                for q in 0..wc {
                    scratch[q] &= a[q];
                    any |= scratch[q] != 0;
                }
                if !any {
                    alive = false;
                    break;
                }
            }
            if !alive {
                continue;
            }
            let tp: u64 = scratch.iter().map(|&v| v.count_ones() as u64).sum();
            best = best.max(sw as u64 * tp);
        }
    }
    best
}

// ---------------------------------------------------------------------------
// Witness decoding and verification
// ---------------------------------------------------------------------------

struct WitnessSummary {
    valid: bool,
    n_triples: u64,
    x_zero: u64,
    y_zero: u64,
    both_zero: u64,
    distinct_x: usize,
    distinct_y: usize,
    distinct_z: usize,
    max_x: usize,
    max_y: usize,
    max_z: usize,
    same_y: Option<usize>,
    same_x: Option<usize>,
    same_z: Option<usize>,
    rows: Vec<(usize, usize, usize)>,
    cols: Vec<(usize, usize, usize)>,
}

fn verify_witness(rel: &Relation, bld: &Builder, g: &Graph, inc: &Incumbent, stamps: &mut [Vec<u32>]) -> WitnessSummary {
    let b = rel.b;
    let mut ws = WitnessSummary {
        valid: true,
        n_triples: 0,
        x_zero: 0,
        y_zero: 0,
        both_zero: 0,
        distinct_x: 0,
        distinct_y: 0,
        distinct_z: 0,
        max_x: 0,
        max_y: 0,
        max_z: 0,
        same_y: None,
        same_x: None,
        same_z: None,
        rows: Vec::new(),
        cols: Vec::new(),
    };
    let mut row_bits: Vec<Mask> = Vec::new();
    for &sr in &inc.best_rows {
        let lo = g.moff[sr as usize] as usize;
        let hi = g.moff[sr as usize + 1] as usize;
        row_bits.extend_from_slice(&g.members[lo..hi]);
    }
    let mut col_bits: Vec<Mask> = Vec::new();
    for (q, &wd) in inc.best_cols.iter().enumerate() {
        let mut bits = wd;
        while bits != 0 {
            col_bits.push((q * 64 + bits.trailing_zeros() as usize) as Mask);
            bits &= bits - 1;
        }
    }
    // Expand compressed A/B patterns back to 3b-bit triples.
    let expand = |pat: Mask, orig: &[usize]| -> Mask {
        orig.iter().enumerate().fold(0u32, |t, (q, &i)| t | (((pat >> q) & 1) << i))
    };
    let row_bits: Vec<Mask> = row_bits.iter().map(|&rb| expand(rb, &bld.orig_a)).collect();
    let col_bits: Vec<Mask> = col_bits.iter().map(|&cb| expand(cb, &bld.orig_b)).collect();
    stamps[0].resize(rel.p, 0);
    stamps[1].resize(rel.p, 0);
    stamps[2].resize(rel.p, 0);
    let gen = stamps[3][0].wrapping_add(1);
    stamps[3][0] = gen;
    for &rb in &row_bits {
        for &cb in &col_bits {
            let t = rb | cb;
            let x = (t & ((1 << b) - 1)) as usize;
            let y = ((t >> b) & ((1 << b) - 1)) as usize;
            let z = ((t >> (2 * b)) & ((1 << b) - 1)) as usize;
            if !rel.valid(x, y, z) {
                ws.valid = false;
            }
            ws.n_triples += 1;
            ws.x_zero += (x == 0) as u64;
            ws.y_zero += (y == 0) as u64;
            ws.both_zero += (x == 0 && y == 0) as u64;
            ws.max_x = ws.max_x.max(x);
            ws.max_y = ws.max_y.max(y);
            ws.max_z = ws.max_z.max(z);
            if stamps[0][x] != gen {
                stamps[0][x] = gen;
                ws.distinct_x += 1;
            }
            if stamps[1][y] != gen {
                stamps[1][y] = gen;
                ws.distinct_y += 1;
            }
            if stamps[2][z] != gen {
                stamps[2][z] = gen;
                ws.distinct_z += 1;
            }
        }
    }
    let t0 = row_bits[0] | col_bits[0];
    let low = (1u32 << b) - 1;
    if ws.distinct_y == 1 {
        ws.same_y = Some(((t0 >> b) & low) as usize);
    }
    if ws.distinct_x == 1 {
        ws.same_x = Some((t0 & low) as usize);
    }
    if ws.distinct_z == 1 {
        ws.same_z = Some(((t0 >> (2 * b)) & low) as usize);
    }
    for t in row_bits.iter().take(12) {
        let low = (1u32 << b) - 1;
        ws.rows.push(((t & low) as usize, ((t >> b) & low) as usize, ((t >> (2 * b)) & low) as usize));
    }
    for t in col_bits.iter().take(12) {
        let low = (1u32 << b) - 1;
        ws.cols.push(((t & low) as usize, ((t >> b) & low) as usize, ((t >> (2 * b)) & low) as usize));
    }
    ws.valid &= ws.n_triples == inc.best && inc.best <= (rel.p * rel.p) as u64;
    ws
}

// ---------------------------------------------------------------------------
// Partition families
// ---------------------------------------------------------------------------

fn bit_run(b: usize, kind: usize, n: usize) -> Mask {
    // 0: low n bits, 1: high n bits, 2: even-indexed bits first, 3: odd first.
    let mut seq: Vec<usize> = Vec::new();
    match kind {
        0 => seq.extend(0..n),
        1 => seq.extend(b - n..b),
        2 => {
            seq.extend((0..b).filter(|i| i % 2 == 0));
            seq.extend((0..b).filter(|i| i % 2 == 1));
            seq.truncate(n);
        }
        _ => {
            seq.extend((0..b).filter(|i| i % 2 == 1));
            seq.extend((0..b).filter(|i| i % 2 == 0));
            seq.truncate(n);
        }
    }
    seq.iter().fold(0u32, |m, &i| m | (1 << i))
}

/// Structured partitions: every grid composition (nx, ny, nz) of k with
/// low/high/even-first/odd-first runs inside each operand, plus the global
/// low/high/interleaved splits of the 3b-bit string.
fn special_partitions(b: usize, k: usize) -> Vec<Mask> {
    let mut set = HashSet::new();
    for nx in 0..=b {
        for ny in 0..=b {
            let nz = k as i64 - nx as i64 - ny as i64;
            if !(0..=b as i64).contains(&nz) {
                continue;
            }
            let nz = nz as usize;
            for kx in 0..4 {
                for ky in 0..4 {
                    for kz in 0..4 {
                        let m = bit_run(b, kx, nx) | (bit_run(b, ky, ny) << b) | (bit_run(b, kz, nz) << (2 * b));
                        set.insert(m);
                    }
                }
            }
        }
    }
    let n = 3 * b;
    set.insert((1u32 << k) - 1);
    set.insert((((1u32 << k) - 1) << (n - k)) & ((1u32 << n) - 1));
    for par in 0..2 {
        let m: Mask = (0..n).filter(|i| i % 2 == par).fold(0, |m, i| m | (1 << i));
        if m.count_ones() as usize == k {
            set.insert(m);
        }
    }
    let mut v: Vec<Mask> = set.into_iter().filter(|m| m.count_ones() as usize == k).collect();
    v.sort_unstable();
    v
}

/// Partitions with one whole operand in A and floor(b/2) bits of another:
/// the zero-product cross {(x, y, 0) : x = 0 or y = 0} is then (almost) a
/// single row's neighbourhood.
fn cross_partitions(b: usize) -> HashSet<Mask> {
    let half = b / 2;
    let mut set = HashSet::new();
    let full = (1u32 << b) - 1;
    for bits in 0..(1u32 << b) {
        if bits.count_ones() as usize != half {
            continue;
        }
        set.insert(full | (bits << b));
        set.insert(full | (bits << (2 * b)));
        set.insert((full << b) | bits);
        set.insert((full << b) | (bits << (2 * b)));
        set.insert((full << (2 * b)) | bits);
        set.insert((full << (2 * b)) | (bits << b));
    }
    set
}

fn sample_partitions(rng: &mut Rng, n: usize, k: usize, count: usize, exclude: &HashSet<Mask>) -> Vec<Mask> {
    let mut out = HashSet::new();
    while out.len() < count {
        // Floyd's algorithm: uniform k-subset of [0, n).
        let mut s = HashSet::new();
        for i in n - k..n {
            let r = (rng.next_u64() % (i as u64 + 1)) as usize;
            if !s.insert(r) {
                s.insert(i);
            }
        }
        let m: Mask = s.iter().fold(0, |m, &i| m | (1 << i));
        if !exclude.contains(&m) {
            out.insert(m);
        }
    }
    let mut v: Vec<Mask> = out.into_iter().collect();
    v.sort_unstable();
    v
}

// ---------------------------------------------------------------------------
// Driver
// ---------------------------------------------------------------------------

struct RowOut {
    am: Mask,
    canon: Mask,
    orbit: usize,
    family: &'static str,
    max: u64,
    s: u64,
    t: u64,
}

fn fmt_bits(m: Mask, b: usize) -> String {
    let f = |off: usize| -> String {
        (0..b).rev().map(|i| if (m >> (off + i)) & 1 == 1 { 'A' } else { 'b' }).collect()
    };
    format!("{}|{}|{}", f(0), f(b), f(2 * b))
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut bits: Vec<usize> = Vec::new();
    let mut prime: Vec<usize> = Vec::new();
    let mut mode = String::from("special");
    let mut samples = 0usize;
    let mut seed = 20261204u64;
    let mut partition: Option<Mask> = None;
    let mut out: Option<String> = None;
    let mut csv: Option<String> = None;
    let mut csv_min = 0u64;
    let mut check_pairs = 0usize;
    let mut verify_orbits = 24usize;
    let mut top = 12usize;
    let mut include_all = false;
    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        let val = |i: usize| args.get(i + 1).cloned().unwrap_or_default();
        let flags = ["--include-all"];
        if flags.contains(&a) {
            match a {
                "--include-all" => include_all = true,
                _ => {}
            }
            i += 1;
            continue;
        }
        match a {
            "--bits" => bits = val(i).split(',').filter_map(|v| v.parse().ok()).collect(),
            "--prime" => prime = val(i).split(',').filter_map(|v| v.parse().ok()).collect(),
            "--mode" => mode = val(i),
            "--samples" => samples = val(i).parse().unwrap_or(0),
            "--seed" => seed = val(i).parse().unwrap_or(seed),
            "--partition" => {
                partition = Some(val(i).split(',').filter_map(|v| v.parse::<usize>().ok()).fold(0u32, |m, j| m | (1 << j)));
            }
            "--out" => out = Some(val(i)),
            "--csv" => csv = Some(val(i)),
            "--csv-min" => csv_min = val(i).parse().unwrap_or(0),
            "--check-pairs" => check_pairs = val(i).parse().unwrap_or(0),
            "--verify-orbits" => verify_orbits = val(i).parse().unwrap_or(0),
            "--top" => top = val(i).parse().unwrap_or(0),
            other => {
                eprintln!("unknown option {other}");
                std::process::exit(1);
            }
        }
        i += 2;
    }
    if bits.is_empty() {
        eprintln!(
            "tensor-biclique --bits B --prime P (--mode exhaustive|special|random [--samples N --seed S] | --partition i,j,...) \
             [--out file.json] [--csv file.csv --csv-min X] [--check-pairs N] [--verify-orbits N] [--top N] [--include-all]"
        );
        std::process::exit(1);
    }
    let defaults = [(4usize, 13usize), (5, 31), (6, 61), (7, 127), (8, 251), (9, 509), (10, 1021)];
    let mut report = serde_json::Map::new();
    report.insert("tool".into(), json!("tensor-biclique"));
    report.insert(
        "method".into(),
        json!("exact branch-and-bound over rows (twin-merged) with incumbent and degree-fibre pruning; vertices are bit-pattern assignments; |S|*|T| <= p^2 asserted; every witness re-verified against field arithmetic"),
    );
    report.insert("mode".into(), json!(mode));
    report.insert("seed".into(), json!(seed));
    report.insert("samples".into(), json!(samples));
    let mut per_b = Vec::new();
    for (bi, &b) in bits.iter().enumerate() {
        let p = prime
            .get(bi)
            .copied()
            .or_else(|| defaults.iter().find(|d| d.0 == b).map(|d| d.1))
            .unwrap_or(0);
        let started = Instant::now();
        let rel = Relation::build(b, p);
        let k = 3 * b / 2;
        let (na, nb) = (k, 3 * b - k);
        let total = binom(3 * b, k);
        let special: HashSet<Mask> = special_partitions(b, k).into_iter().collect();
        let cross = cross_partitions(b);
        let family_of = |m: &Mask| -> &'static str {
            if cross.contains(m) {
                "cross"
            } else if special.contains(m) {
                "special"
            } else {
                "generic"
            }
        };
        let parts: Vec<(Mask, &'static str)> = if let Some(m) = partition {
            assert_eq!(m.count_ones() as usize, k, "partition must be balanced");
            vec![(m, family_of(&m))]
        } else if mode == "exhaustive" {
            let n = 3 * b;
            let mut v = Vec::with_capacity(total as usize);
            let last = ((1u64 << k) - 1) << (n - k);
            let mut c: u64 = (1u64 << k) - 1;
            loop {
                let m = c as Mask;
                v.push((m, family_of(&m)));
                if c == last {
                    break;
                }
                c = next_combination(c);
            }
            assert_eq!(v.len() as u64, total);
            v
        } else {
            let mut v: Vec<(Mask, &'static str)> = special.iter().map(|&m| (m, family_of(&m))).collect();
            if mode == "random" && samples > 0 {
                let mut rng = Rng(seed ^ ((b as u64) << 32) ^ 0x5EED_C0DE);
                for m in sample_partitions(&mut rng, 3 * b, k, samples, &special) {
                    v.push((m, family_of(&m)));
                }
            }
            v.sort_by_key(|&(m, _)| m);
            v.dedup_by_key(|&mut (m, _)| m);
            v
        };
        let expected_orbits = if mode == "exhaustive" { (parts.len() / 4).max(1) } else { parts.len().max(1) };
        let pair_stride = if check_pairs > 0 { (&expected_orbits / check_pairs.max(1)).max(1) } else { usize::MAX };
        let mut bld = Builder::new(p, b, na, nb);
        let mut g = Graph {
            n: 0,
            ncols: 0,
            rep: Vec::new(),
            w: Vec::new(),
            deg: Vec::new(),
            members: Vec::new(),
            moff: Vec::new(),
            cols: Vec::new(),
            colweight: Vec::new(),
        };
        let mut levels: Vec<Level> = Vec::new();
        let mut inc = Incumbent {
            best: 0,
            best_rows: Vec::new(),
            best_cols: Vec::new(),
            path: Vec::new(),
            nodes: 0,
        };
        let mut scratch = Vec::new();
        let mut prow = Vec::new();
        let mut stamps = vec![Vec::new(), Vec::new(), Vec::new(), vec![0u32]];
        let mut cache: HashMap<Mask, (u64, u64, u64)> = HashMap::new();
        let mut rows: Vec<RowOut> = Vec::with_capacity(parts.len());
        let (mut pair_checks, mut pair_mismatch) = (0usize, 0usize);
        let (mut orbit_checks, mut orbit_mismatch) = (0usize, 0usize);
        let mut witness_fail = 0usize;
        let mut solved = 0usize;
        let mut nodes_total = 0u64;
        let mut max_depth = 0usize;
        let mut progress = Instant::now();
        for (idx, &(am, fam)) in parts.iter().enumerate() {
            let canon = rel.canonical(am);
            let (mx, s, t) = if let Some(&v) = cache.get(&canon) {
                (v.0, v.1, v.2)
            } else {
                bld.build(&rel, canon, &mut g);
                let mx = solve_exact(&bld, &g, &mut levels, &mut inc);
                max_depth = max_depth.max(levels.len());
                nodes_total += inc.nodes;
                let (s, t) = (
                    inc.best_rows.iter().map(|&r| g.w[r as usize]).sum::<Mask>() as u64,
                    inc.best_cols.iter().map(|&v| v.count_ones() as u64).sum::<u64>(),
                );
                let ws = verify_witness(&rel, &bld, &g, &inc, &mut stamps);
                if !ws.valid {
                    witness_fail += 1;
                    eprintln!("WITNESS FAILURE at b={b} partition {am:#x}");
                }
                if pair_checks < check_pairs && solved % pair_stride == 0 {
                    let alt = solve_pairs(&bld, &g, &mut scratch, &mut prow);
                    pair_checks += 1;
                    if alt != mx {
                        pair_mismatch += 1;
                        eprintln!("PAIR MISMATCH at b={b} partition {am:#x}: bnb={mx} pairs={alt}");
                    }
                }
                cache.insert(canon, (mx, s, t));
                solved += 1;
                (mx, s, t)
            };
            if am != canon && orbit_checks < verify_orbits {
                bld.build(&rel, am, &mut g);
                let mx2 = solve_exact(&bld, &g, &mut levels, &mut inc);
                if !verify_witness(&rel, &bld, &g, &inc, &mut stamps).valid {
                    witness_fail += 1;
                }
                orbit_checks += 1;
                if mx2 != mx {
                    orbit_mismatch += 1;
                    eprintln!("ORBIT MISMATCH at b={b}: {am:#x} vs {canon:#x}: {mx2} vs {mx}");
                }
            }
            rows.push(RowOut {
                am,
                canon,
                orbit: rel.orbit(am).len(),
                family: fam,
                max: mx,
                s,
                t,
            });
            if mode == "exhaustive" && progress.elapsed().as_secs() >= 60 {
                eprintln!(
                    "b={b}: {}/{} partitions, {} orbits solved, {:.1}s",
                    idx + 1,
                    parts.len(),
                    solved,
                    started.elapsed().as_secs_f64()
                );
                progress = Instant::now();
            }
        }
        // Re-solve the argmax partitions to record their witnesses.
        let mx_all = rows.iter().map(|r| r.max).max().unwrap_or(0);
        let mut argmax: Vec<&RowOut> = rows.iter().filter(|r| r.max == mx_all).collect();
        argmax.sort_by_key(|r| r.am);
        let mut witnesses: HashMap<Mask, Value> = HashMap::new();
        for r in argmax.iter().take(top) {
            bld.build(&rel, r.am, &mut g);
            solve_exact(&bld, &g, &mut levels, &mut inc);
            let ws = verify_witness(&rel, &bld, &g, &inc, &mut stamps);
            witnesses.insert(
                r.am,
                json!({
                    "valid": ws.valid,
                    "triples": ws.n_triples,
                    "S": r.s,
                    "T": r.t,
                    "x_zero": ws.x_zero,
                    "y_zero": ws.y_zero,
                    "both_zero": ws.both_zero,
                    "distinct_x": ws.distinct_x,
                    "distinct_y": ws.distinct_y,
                    "distinct_z": ws.distinct_z,
                    "max_x": ws.max_x,
                    "max_y": ws.max_y,
                    "max_z": ws.max_z,
                    "same_y": ws.same_y,
                    "same_x": ws.same_x,
                    "same_z": ws.same_z,
                    "rows_first12": ws.rows.iter().map(|(x, y, z)| json!([x, y, z])).collect::<Vec<_>>(),
                    "cols_first12": ws.cols.iter().map(|(x, y, z)| json!([x, y, z])).collect::<Vec<_>>(),
                }),
            );
        }
        let seconds = started.elapsed().as_secs_f64();
        // Distributions.
        let mut logs: Vec<f64> = rows.iter().map(|r| (r.max as f64).log2()).collect();
        logs.sort_by(|a, b| a.partial_cmp(b).unwrap());
        let quant = |q: f64| -> f64 {
            if logs.is_empty() {
                return 0.0;
            }
            let idx = ((q * (logs.len() - 1) as f64).round() as usize).min(logs.len() - 1);
            logs[idx]
        };
        let count_ge = |thr: f64| rows.iter().filter(|r| (r.max as f64) >= 2f64.powf(thr * b as f64)).count();
        let mut cg = serde_json::Map::new();
        for thr in [1.0, 1.05, 1.1, 1.2, 1.5, 5.0 / 3.0] {
            cg.insert(format!("{thr:.4}"), json!(count_ge(thr)));
        }
        let mut hist: Vec<(f64, usize)> = Vec::new();
        if !rows.is_empty() {
            let lo = (quant(0.0) / 0.05).floor() as i64;
            let hi = (quant(1.0) / 0.05).floor() as i64;
            let mut counts = vec![0usize; (hi - lo + 1) as usize];
            for r in &rows {
                counts[((r.max as f64).log2() / 0.05).floor() as i64 as usize - lo as usize] += 1;
            }
            for (j, c) in counts.into_iter().enumerate() {
                if c > 0 {
                    hist.push(((lo + j as i64) as f64 * 0.05, c));
                }
            }
        }
        let fam_stats = |fam: &'static str| -> Value {
            let v: Vec<&RowOut> = rows.iter().filter(|r| r.family == fam).collect();
            let m = v.iter().map(|r| r.max).max().unwrap_or(0);
            let topv: Vec<Value> = v
                .iter()
                .filter(|r| r.max == m)
                .take(6)
                .map(|r| json!({"A": fmt_bits(r.am, b), "A_mask": r.am, "S": r.s, "T": r.t}))
                .collect();
            json!({
                "count": v.len(),
                "max": m,
                "max_log2_per_bit": if m > 0 { (m as f64).log2() / b as f64 } else { 0.0 },
                "argmax": topv,
            })
        };
        let cross_pred = p as u64 + (1u64 << (b - b / 2)) - 1;
        let cross_at_max = rows.iter().filter(|r| r.family == "cross" && r.max == mx_all).count();
        let cross_total = rows.iter().filter(|r| r.family == "cross").count();
        let argmax_list: Vec<Value> = argmax
            .iter()
            .take(top)
            .map(|r| {
                let mut o = serde_json::Map::new();
                o.insert("A".into(), json!(fmt_bits(r.am, b)));
                o.insert("B".into(), json!(fmt_bits(rel.complement(r.am), b)));
                o.insert("A_bits".into(), json!((0..3 * b).filter(|&i| (r.am >> i) & 1 == 1).collect::<Vec<_>>()));
                o.insert("A_mask".into(), json!(r.am));
                o.insert("orbit_size".into(), json!(r.orbit));
                o.insert("family".into(), json!(r.family));
                o.insert(
                    "sizes_xyz".into(),
                    json!([
                        (r.am & ((1 << b) - 1)).count_ones(),
                        ((r.am >> b) & ((1 << b) - 1)).count_ones(),
                        ((r.am >> (2 * b)) & ((1 << b) - 1)).count_ones()
                    ]),
                );
                o.insert("max".into(), json!(r.max));
                o.insert("S".into(), json!(r.s));
                o.insert("T".into(), json!(r.t));
                if let Some(w) = witnesses.get(&r.am) {
                    o.insert("witness".into(), w.clone());
                }
                Value::Object(o)
            })
            .collect();
        let cover_log2 = ((p * p) as f64).log2() - (mx_all as f64).log2();
        let mut summary = serde_json::Map::new();
        summary.insert("bits".into(), json!(b));
        summary.insert("prime".into(), json!(p));
        summary.insert("k".into(), json!(k));
        summary.insert("total_balanced_partitions".into(), json!(total));
        summary.insert("partitions_evaluated".into(), json!(rows.len()));
        summary.insert("orbits_solved".into(), json!(solved));
        summary.insert("seconds".into(), json!(seconds));
        summary.insert("nodes_total".into(), json!(nodes_total));
        summary.insert("max_search_depth".into(), json!(max_depth));
        summary.insert("max_biclique".into(), json!(mx_all));
        summary.insert("max_log2".into(), json!((mx_all as f64).log2()));
        summary.insert("rho_max".into(), json!((mx_all as f64).log2() / b as f64));
        summary.insert("argmax_count".into(), json!(argmax.len()));
        summary.insert("cross_prediction".into(), json!(cross_pred));
        summary.insert("cross_partitions".into(), json!(cross_total));
        summary.insert("cross_partitions_at_max".into(), json!(cross_at_max));
        summary.insert(
            "cover_lower_bound".into(),
            json!({"triples": p * p, "cover_ge": ((p * p) as f64 / mx_all.max(1) as f64).floor() as u64, "log2": cover_log2, "per_bit": cover_log2 / b as f64}),
        );
        summary.insert(
            "families".into(),
            json!({"cross": fam_stats("cross"), "special": fam_stats("special"), "generic": fam_stats("generic")}),
        );
        summary.insert(
            "distribution_log2".into(),
            json!({
                "min": quant(0.0), "p1": quant(0.01), "p10": quant(0.10), "p25": quant(0.25), "median": quant(0.5),
                "p75": quant(0.75), "p90": quant(0.90), "p99": quant(0.99), "max": quant(1.0),
                "count_ge_rho": cg,
                "histogram_bin_0.05": hist.iter().map(|(c, n)| json!([c, n])).collect::<Vec<_>>(),
            }),
        );
        summary.insert("argmax_partitions".into(), Value::Array(argmax_list));
        summary.insert(
            "checks".into(),
            json!({
                "witness_verified_orbits": solved + orbit_checks,
                "witness_failures": witness_fail,
                "pair_checks": pair_checks,
                "pair_mismatches": pair_mismatch,
                "orbit_checks": orbit_checks,
                "orbit_mismatches": orbit_mismatch,
                "max_le_p2": mx_all <= (p * p) as u64,
            }),
        );
        if include_all || rows.len() <= 7000 {
            summary.insert(
                "partitions".into(),
                Value::Array(
                    rows.iter()
                        .map(|r| {
                            json!({"A": fmt_bits(r.am, b), "A_mask": r.am, "orbit": r.orbit, "family": r.family, "max": r.max, "S": r.s, "T": r.t})
                        })
                        .collect(),
                ),
            );
        }
        if let Some(path) = &csv {
            let mut s = String::from("A_mask,A,orbit_rep,orbit_size,family,max,S,T\n");
            for r in &rows {
                if r.max < csv_min {
                    continue;
                }
                s.push_str(&format!(
                    "{:#x},{},{:#x},{},{},{},{},{}\n",
                    r.am,
                    fmt_bits(r.am, b),
                    r.canon,
                    r.orbit,
                    r.family,
                    r.max,
                    r.s,
                    r.t
                ));
            }
            std::fs::write(path, s).unwrap();
        }
        println!(
            "b={b} p={p}: {} partitions ({} orbits solved, {:.1}s) max={mx_all} (log2 {:.3}, rho {:.4}) argmax={} cross@max={cross_at_max}/{cross_total} (pred {cross_pred}) cover_lb/b={:.4} checks: witness_fail={witness_fail} pair={pair_checks}/{pair_mismatch} orbit={orbit_checks}/{orbit_mismatch}",
            rows.len(),
            solved,
            seconds,
            (mx_all as f64).log2(),
            (mx_all as f64).log2() / b as f64,
            argmax.len(),
            cover_log2 / b as f64
        );
        per_b.push(Value::Object(summary));
    }
    report.insert("per_bits".into(), Value::Array(per_b));
    let text = serde_json::to_string_pretty(&Value::Object(report)).unwrap() + "\n";
    if let Some(path) = &out {
        std::fs::write(path, &text).unwrap();
    }
}
