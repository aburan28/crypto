// EXP-AMO-L2 toy exactness driver: Riemann-Roch / L(4O) representation-membership parity.
// Writes out/l2_raw.json. See RESULTS.md for methodology. All outputs [pcc:unverified].

mod arith;
mod l2;

use arith::*;
use l2::*;
use std::collections::BTreeSet;
use std::collections::HashSet;

const PROTOCOL_PATH: &str = "/Volumes/SSD990-2/crypto-amadori-8298/research/prime_field_amadori_leads_20261214/experiments/EXP-AMO-L2-PROTOCOL.md";
const CONTRACT_PATH: &str = "/Volumes/SSD990-2/crypto-amadori-8298/research/prime_field_amadori_leads_20261214/EXPERIMENTS.md";
const SEEDS_PATH: &str = "/Volumes/SSD990-2/crypto-amadori-8298/research/prime_field_amadori_leads_20261214/SEED_MANIFEST.json";
const CRYPTO_REPO: &str = "/Volumes/SSD990-2/crypto-amadori-8298";
const CRATE_DIR: &str = env!("CARGO_MANIFEST_DIR");
const SEEDS: [u8; 3] = [0, 1, 2];
const PART_SIZE: usize = 4;
const BASE_SIZE: usize = 16;

// ---------- minimal JSON writer ----------

#[derive(Clone)]
enum J {
    Null,
    Bool(bool),
    Int(i128),
    Str(String),
    Arr(Vec<J>),
    Obj(Vec<(String, J)>),
}

fn js(s: &str) -> J {
    J::Str(s.to_string())
}

fn jo(pairs: Vec<(&str, J)>) -> J {
    J::Obj(pairs.into_iter().map(|(k, v)| (k.to_string(), v)).collect())
}

fn jn(v: u64) -> J {
    J::Int(v as i128)
}

fn jopt_u(v: Option<u64>) -> J {
    match v {
        Some(x) => jn(x),
        None => J::Null,
    }
}

fn jopt_b(v: Option<bool>) -> J {
    match v {
        Some(x) => J::Bool(x),
        None => J::Null,
    }
}

fn esc(s: &str) -> String {
    let mut o = String::from("\"");
    for ch in s.chars() {
        match ch {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            c if (c as u32) < 0x20 => o.push_str(&format!("\\u{:04x}", c as u32)),
            c => o.push(c),
        }
    }
    o.push('"');
    o
}

fn render(j: &J, out: &mut String) {
    match j {
        J::Null => out.push_str("null"),
        J::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
        J::Int(i) => out.push_str(&i.to_string()),
        J::Str(s) => out.push_str(&esc(s)),
        J::Arr(v) => {
            out.push('[');
            for (k, x) in v.iter().enumerate() {
                if k > 0 {
                    out.push(',');
                }
                render(x, out);
            }
            out.push(']');
        }
        J::Obj(v) => {
            out.push('{');
            for (k, (key, x)) in v.iter().enumerate() {
                if k > 0 {
                    out.push(',');
                }
                out.push_str(&esc(key));
                out.push(':');
                render(x, out);
            }
            out.push('}');
        }
    }
}

// ---------- fixtures ----------

struct Fixture {
    id: &'static str,
    curve: Curve,
    g: Pt,
    q: Pt,
    r: u64,
    public_log: Option<u64>,
}

fn fixtures() -> Vec<Fixture> {
    vec![
        Fixture {
            id: "T101",
            curve: Curve { p: 101, a: 59, b: 6 },
            g: Pt::A(78, 4),
            q: Pt::A(28, 28),
            r: 107,
            public_log: Some(37),
        },
        Fixture {
            id: "T211",
            curve: Curve { p: 211, a: 166, b: 158 },
            g: Pt::A(155, 121),
            q: Pt::A(79, 79),
            r: 227,
            public_log: Some(73),
        },
        Fixture {
            id: "T1009",
            curve: Curve { p: 1009, a: 1, b: 14 },
            g: Pt::A(0, 425),
            q: Pt::A(779, 357),
            r: 1013,
            public_log: None,
        },
    ]
}

fn pt_xy(p: Pt) -> (u64, u64) {
    match p {
        Pt::A(x, y) => (x, y),
        Pt::O => panic!("point at infinity where affine point expected"),
    }
}

fn dlog(c: &Curve, g: Pt, q: Pt, r: u64) -> Option<u64> {
    (0..r).find(|&k| c.mul(k, g) == q)
}

fn validate_fixture(f: &Fixture) -> J {
    let c = f.curve;
    let disc = (4 * c.a % c.p * c.a % c.p * c.a % c.p + 27 * c.b % c.p * c.b % c.p) % c.p;
    let count = c.order_by_count();
    let rg = c.mul(f.r, f.g);
    let d = dlog(&c, f.g, f.q, f.r);
    let d_ok = d.is_some();
    let d_match = match (d, f.public_log) {
        (Some(x), Some(y)) => Some(x == y),
        _ => None,
    };
    let ok = is_prime(c.p)
        && is_prime(f.r)
        && disc != 0
        && c.on_curve(f.g)
        && c.on_curve(f.q)
        && count == f.r
        && rg == Pt::O
        && f.g != Pt::O
        && d_ok
        && d_match != Some(false);
    assert!(ok, "fixture {} failed validation", f.id);
    jo(vec![
        ("fixture", js(f.id)),
        ("p", jn(c.p)),
        ("a", jn(c.a)),
        ("b", jn(c.b)),
        ("r", jn(f.r)),
        ("p_is_prime", J::Bool(is_prime(c.p))),
        ("r_is_prime", J::Bool(is_prime(f.r))),
        ("discriminant_nonzero", J::Bool(disc != 0)),
        ("G_on_curve", J::Bool(c.on_curve(f.g))),
        ("Q_on_curve", J::Bool(c.on_curve(f.q))),
        ("counted_group_order", jn(count)),
        ("counted_order_equals_r", J::Bool(count == f.r)),
        ("rG_is_O", J::Bool(rg == Pt::O)),
        ("dlog_Q_base_G", jopt_u(d)),
        ("dlog_matches_public_log", jopt_b(d_match)),
        ("pass", J::Bool(ok)),
    ])
}

// ---------- protocol / seed manifest ----------

fn read_text(path: &str) -> String {
    std::fs::read_to_string(path).unwrap_or_else(|e| panic!("read {}: {}", path, e))
}

fn json_string_field(text: &str, key: &str) -> String {
    let pat = format!("\"{}\"", key);
    let i = text.find(&pat).unwrap_or_else(|| panic!("missing key {}", key));
    let rest = &text[i + pat.len()..];
    let q1 = rest.find('"').unwrap() + 1;
    let rest2 = &rest[q1..];
    let q2 = rest2.find('"').unwrap();
    rest2[..q2].to_string()
}

fn file_sha256(path: &str) -> (String, usize) {
    let bytes = std::fs::read(path).unwrap_or_else(|e| panic!("read {}: {}", path, e));
    (hex(&sha256(&bytes)), bytes.len())
}

// ---------- base sampling (SEED_MANIFEST base-selection stream) ----------

struct BasePt {
    idx: usize,
    u: u64,
    v: u64,
    pt: Pt,
    part: usize,
}

struct BaseOut {
    pts: Vec<BasePt>,
    stream_seed: u64,
    stream_digest: String,
    rejected_u64_draws: u64,
    rejections: Vec<J>,
    pair_dup: u64,
    infinity: u64,
    x_dup: u64,
}

fn sample_base(f: &Fixture, rep: u8, domain: &str, master: &[u8; 32]) -> BaseOut {
    let (seed, digest) = child_seed(domain, master, f.id, rep, "base-selection", 0);
    let mut rng = SplitMix64::new(seed);
    let r = f.r;
    let mut used_pairs: HashSet<(u64, u64)> = HashSet::new();
    let mut xs: Vec<u64> = vec![];
    let mut pts: Vec<BasePt> = vec![];
    let mut rejections: Vec<J> = vec![];
    let (mut pair_dup, mut infinity, mut x_dup) = (0u64, 0u64, 0u64);
    let mut draw = 0u64;
    while pts.len() < BASE_SIZE {
        let u = rng.uniform_below(r);
        let v = rng.uniform_below(r);
        draw += 1;
        if used_pairs.contains(&(u, v)) {
            pair_dup += 1;
            rejections.push(jo(vec![("draw", jn(draw)), ("kind", js("pair_duplicate")), ("u", jn(u)), ("v", jn(v))]));
            continue;
        }
        used_pairs.insert((u, v));
        let rp = f.curve.add(f.curve.mul(u, f.g), f.curve.mul(v, f.q));
        match rp {
            Pt::O => {
                infinity += 1;
                rejections.push(jo(vec![("draw", jn(draw)), ("kind", js("infinity")), ("u", jn(u)), ("v", jn(v))]));
            }
            Pt::A(x, _) => {
                if xs.contains(&x) {
                    x_dup += 1;
                    rejections.push(jo(vec![("draw", jn(draw)), ("kind", js("x_duplicate")), ("u", jn(u)), ("v", jn(v)), ("x", jn(x))]));
                    continue;
                }
                xs.push(x);
                let idx = pts.len();
                pts.push(BasePt { idx, u, v, pt: rp, part: idx / PART_SIZE });
            }
        }
    }
    BaseOut {
        pts,
        stream_seed: seed,
        stream_digest: digest,
        rejected_u64_draws: rng.rejected,
        rejections,
        pair_dup,
        infinity,
        x_dup,
    }
}

// ---------- subsets, oracle ----------

fn subsets4(n: usize) -> Vec<[usize; 4]> {
    let mut out = vec![];
    for a in 0..n {
        for b in a + 1..n {
            for c in b + 1..n {
                for d in c + 1..n {
                    out.push([a, b, c, d]);
                }
            }
        }
    }
    out
}

// Sign vector from canonical mask (bit i set => eps_i = -1; eps_0 always +1).
fn eps_of_mask(mask: u8) -> [i8; 4] {
    let mut e = [1i8; 4];
    for i in 0..4 {
        if (mask >> i) & 1 == 1 {
            e[i] = -1;
        }
    }
    e
}

// Expand sign vector with wildcards (eps=0) into canonical masks (eps_0 = +1).
fn canon_masks(eps: [i8; 4]) -> Vec<u8> {
    let mut out: Vec<u8> = vec![];
    let free: Vec<usize> = (0..4).filter(|&i| eps[i] == 0).collect();
    for bits in 0..(1u32 << free.len()) {
        let mut e = eps;
        for (k, &i) in free.iter().enumerate() {
            e[i] = if (bits >> k) & 1 == 1 { -1 } else { 1 };
        }
        if e[0] < 0 {
            for x in e.iter_mut() {
                *x = -*x;
            }
        }
        let mut m = 0u8;
        for i in 0..4 {
            if e[i] < 0 {
                m |= 1 << i;
            }
        }
        if !out.contains(&m) {
            out.push(m);
        }
    }
    out
}

// Sum of eps_i * (u_i, v_i) modulo r.
fn label_sum(labels: &[(u64, u64)], s: &[usize; 4], eps: &[i8; 4], r: u64) -> (u64, u64) {
    let (mut a, mut b) = (0u64, 0u64);
    for i in 0..4 {
        let (u, v) = labels[s[i]];
        let (uu, vv) = if eps[i] > 0 { (u, v) } else { ((r - u) % r, (r - v) % r) };
        a = fadd(a, uu, r);
        b = fadd(b, vv, r);
    }
    (a, b)
}

#[derive(Clone)]
struct ZeroRec {
    subset_index: usize,
    idx: [usize; 4],
    mask: u8,
    a: u64,
    b: u64,
    informative: bool,
    b0_trivial: bool,
    d: Option<u64>,
    d_check_group: Option<bool>,
    d_equals_public: Option<bool>,
}

struct OracleOut {
    per_subset: Vec<BTreeSet<u8>>,
    zeros: Vec<ZeroRec>,
    anomalies: u64,
}

// Independent affine oracle: group addition only (no algebraic chart).
fn oracle(
    c: &Curve,
    g: Pt,
    q: Pt,
    r: u64,
    pts: &[Pt],
    labels: Option<&[(u64, u64)]>,
    public_d: Option<u64>,
    subs: &[[usize; 4]],
) -> OracleOut {
    let mut per_subset = vec![BTreeSet::new(); subs.len()];
    let mut zeros = vec![];
    let mut anomalies = 0u64;
    for (si, s) in subs.iter().enumerate() {
        for m in 0..8u8 {
            let mask = m << 1;
            let eps = eps_of_mask(mask);
            let mut acc = Pt::O;
            for i in 0..4 {
                let p = pts[s[i]];
                let pe = if eps[i] < 0 { c.neg(p) } else { p };
                acc = c.add(acc, pe);
            }
            if acc != Pt::O {
                continue;
            }
            per_subset[si].insert(mask);
            let mut rec = ZeroRec {
                subset_index: si,
                idx: *s,
                mask,
                a: 0,
                b: 0,
                informative: false,
                b0_trivial: false,
                d: None,
                d_check_group: None,
                d_equals_public: None,
            };
            if let Some(lab) = labels {
                let (a, b) = label_sum(lab, s, &eps, r);
                rec.a = a;
                rec.b = b;
                if b == 0 {
                    rec.b0_trivial = a == 0;
                    if a != 0 {
                        anomalies += 1;
                    }
                } else {
                    rec.informative = true;
                    let d = fmul((r - a) % r, finv(b, r), r);
                    rec.d = Some(d);
                    rec.d_check_group = Some(c.mul(d, g) == q);
                    rec.d_equals_public = public_d.map(|t| t == d);
                }
            }
            zeros.push(rec);
        }
    }
    OracleOut { per_subset, zeros, anomalies }
}

fn zero_json(z: &ZeroRec, labels_present: bool) -> J {
    let mut v = vec![
        ("subset_index", jn(z.subset_index as u64)),
        ("point_indices", J::Arr(z.idx.iter().map(|&i| jn(i as u64)).collect())),
        ("signs", J::Arr((0..4).map(|i| J::Int(if (z.mask >> i) & 1 == 1 { -1 } else { 1 })).collect())),
    ];
    if labels_present {
        v.push(("A", jn(z.a)));
        v.push(("B", jn(z.b)));
        v.push(("informative", J::Bool(z.informative)));
        v.push(("B0_trivial", J::Bool(z.b0_trivial)));
        v.push(("d_recovered", jopt_u(z.d)));
        v.push(("dG_eq_Q", jopt_b(z.d_check_group)));
        v.push(("d_equals_public_log", jopt_b(z.d_equals_public)));
    }
    jo(v)
}

fn part_class(idx: &[usize; 4]) -> &'static str {
    let mut parts: Vec<usize> = idx.iter().map(|&i| i / PART_SIZE).collect();
    parts.sort();
    parts.dedup();
    if parts.len() == 4 {
        "cross_one_per_part"
    } else {
        "within_or_straddling"
    }
}

// ---------- L2 arm ----------

struct L2Out {
    per_subset: Vec<BTreeSet<u8>>,
    accepted_alpha: u64,
    candidates: u64,
    inconsistent_sign: u64,
    omitted: Vec<J>,
    extra: Vec<J>,
    omitted_count: u64,
    extra_count: u64,
    count_identity_fail: u64,
    replay_checked: u64,
    replay_pass: u64,
    ambiguous_skipped: u64,
    b0_accepted: u64,
    informative_accepted: u64,
    informative_d_ok: u64,
    recovery_d_matches_public: u64,
    recovery_d_public_checked: u64,
    alpha0_structural: u64,
    alpha0_structural_accepts: u64,
    alpha0_enumerated_accepts: u64,
    alpha0_enumerated_subsets: u64,
    repeated_root_subsets: u64,
    ordinate_zero_subsets: u64,
    zero_sets_l2: u64,
    cross_subsets: u64,
    cross_l2_zero: u64,
    cross_mismatch: u64,
    zeros_out: Vec<J>,
}

#[allow(clippy::too_many_arguments)]
fn l2_arm(
    c: &Curve,
    g: Pt,
    q: Pt,
    r: u64,
    pts: &[Pt],
    labels: &[(u64, u64)],
    public_d: Option<u64>,
    subs: &[[usize; 4]],
    inv_table: &[u64],
    oracle_sets: &[BTreeSet<u8>],
    enum_alpha0: bool,
) -> L2Out {
    let mut out = L2Out {
        per_subset: vec![BTreeSet::new(); subs.len()],
        accepted_alpha: 0,
        candidates: 0,
        inconsistent_sign: 0,
        omitted: vec![],
        extra: vec![],
        omitted_count: 0,
        extra_count: 0,
        count_identity_fail: 0,
        replay_checked: 0,
        replay_pass: 0,
        ambiguous_skipped: 0,
        b0_accepted: 0,
        informative_accepted: 0,
        informative_d_ok: 0,
        recovery_d_matches_public: 0,
        recovery_d_public_checked: 0,
        alpha0_structural: 0,
        alpha0_structural_accepts: 0,
        alpha0_enumerated_accepts: 0,
        alpha0_enumerated_subsets: 0,
        repeated_root_subsets: 0,
        ordinate_zero_subsets: 0,
        zero_sets_l2: 0,
        cross_subsets: 0,
        cross_l2_zero: 0,
        cross_mismatch: 0,
        zeros_out: vec![],
    };
    for (si, s) in subs.iter().enumerate() {
        let p4: [(u64, u64); 4] = [pt_xy(pts[s[0]]), pt_xy(pts[s[1]]), pt_xy(pts[s[2]]), pt_xy(pts[s[3]])];
        let xs = [p4[0].0, p4[1].0, p4[2].0, p4[3].0];
        let mut dup = false;
        for i in 0..4 {
            for j in i + 1..4 {
                if xs[i] == xs[j] {
                    dup = true;
                }
            }
        }
        if dup {
            out.repeated_root_subsets += 1;
        }
        if p4.iter().any(|&(_, y)| y == 0) {
            out.ordinate_zero_subsets += 1;
        }
        // alpha = 0 (degree-drop) chart: structural, one per subset
        out.alpha0_structural += 1;
        out.alpha0_structural_accepts += alpha0_structural_accepts();
        if enum_alpha0 {
            out.alpha0_enumerated_subsets += 1;
            out.alpha0_enumerated_accepts += alpha0_enumerated_accepts(c, &xs);
        }
        let (acc, st) = membership(c, &p4, inv_table);
        out.candidates += st.alpha_candidates;
        out.accepted_alpha += st.alpha_accepted;
        out.inconsistent_sign += st.inconsistent_sign;
        let mut l2set: BTreeSet<u8> = BTreeSet::new();
        for a in &acc {
            for m in canon_masks(a.eps) {
                l2set.insert(m);
            }
            if a.eps.iter().any(|&e| e == 0) {
                out.ambiguous_skipped += 1;
                out.zeros_out.push(jo(vec![
                    ("subset_index", jn(si as u64)),
                    ("alpha", jn(a.alpha)),
                    ("ambiguous_eps", J::Arr(a.eps.iter().map(|&e| J::Int(e as i128)).collect())),
                    ("boundary", js("ordinate_zero_2torsion")),
                ]));
                continue;
            }
            let (aa, bb) = label_sum(labels, s, &a.eps, r);
            // replay: [A]G + [B]Q must be O (second path: scalar mults on label sums)
            let lhs = c.add(c.mul(aa, g), c.mul(bb, q));
            out.replay_checked += 1;
            if lhs == Pt::O {
                out.replay_pass += 1;
            }
            let informative = bb != 0;
            let mut d_out = None;
            let mut d_ok = None;
            let mut d_pub = None;
            if bb == 0 {
                out.b0_accepted += 1;
            } else {
                out.informative_accepted += 1;
                let d = fmul((r - aa) % r, finv(bb, r), r);
                d_out = Some(d);
                d_ok = Some(c.mul(d, g) == q);
                if d_ok == Some(true) {
                    out.informative_d_ok += 1;
                }
                if let Some(t) = public_d {
                    out.recovery_d_public_checked += 1;
                    d_pub = Some(t == d);
                    if t == d {
                        out.recovery_d_matches_public += 1;
                    }
                }
            }
            if out.zeros_out.len() < 100000 {
                out.zeros_out.push(jo(vec![
                    ("subset_index", jn(si as u64)),
                    ("alpha", jn(a.alpha)),
                    ("s", jn(a.s)),
                    ("t", jn(a.t)),
                    ("eps", J::Arr(a.eps.iter().map(|&e| J::Int(e as i128)).collect())),
                    ("A", jn(aa)),
                    ("B", jn(bb)),
                    ("B0_trivial", J::Bool(bb == 0 && aa == 0)),
                    ("informative", J::Bool(informative)),
                    ("d_recovered", jopt_u(d_out)),
                    ("dG_eq_Q", jopt_b(d_ok)),
                    ("d_equals_public_log", jopt_b(d_pub)),
                ]));
            }
        }
        out.per_subset[si] = l2set.clone();
        if !l2set.is_empty() {
            out.zero_sets_l2 += 1;
        }
        // alpha-count identity: each zero-sum canonical mask has 2 accepted alphas (16 full patterns)
        let oracle_set = &oracle_sets[si];
        let full_expected = 2 * oracle_set.len() as u64;
        let full_got = acc.len() as u64;
        if full_expected != full_got && !acc.iter().any(|a| a.eps.iter().any(|&e| e == 0)) {
            out.count_identity_fail += 1;
        }
        for m in oracle_set.iter() {
            if !l2set.contains(m) {
                out.omitted_count += 1;
                out.omitted.push(jo(vec![("subset_index", jn(si as u64)), ("mask", jn(*m as u64))]));
            }
        }
        for m in l2set.iter() {
            if !oracle_set.contains(m) {
                out.extra_count += 1;
                out.extra.push(jo(vec![("subset_index", jn(si as u64)), ("mask", jn(*m as u64))]));
            }
        }
        if part_class(s) == "cross_one_per_part" {
            out.cross_subsets += 1;
            if !l2set.is_empty() {
                out.cross_l2_zero += 1;
            }
            if l2set != *oracle_set {
                out.cross_mismatch += 1;
            }
        }
    }
    out
}

// ---------- base + cell run ----------

fn sets_equal_keys(a: &BTreeSet<(Vec<usize>, u8)>, b: &BTreeSet<(Vec<usize>, u8)>) -> bool {
    a == b
}

// Key a zero-sum pattern independently of point order and global sign.
fn norm_key(orig: [usize; 4], eps: [i8; 4]) -> (Vec<usize>, u8) {
    let mut pairs: Vec<(usize, i8)> = (0..4).map(|i| (orig[i], eps[i])).collect();
    pairs.sort_by_key(|p| p.0);
    if pairs[0].1 < 0 {
        for p in pairs.iter_mut() {
            p.1 = -p.1;
        }
    }
    let mut m = 0u8;
    for (k, p) in pairs.iter().enumerate() {
        if p.1 < 0 {
            m |= 1 << k;
        }
    }
    (pairs.iter().map(|p| p.0).collect(), m)
}

fn run_cell(
    f: &Fixture,
    rep: u8,
    domain: &str,
    master: &[u8; 32],
    subs: &[[usize; 4]],
    enum_alpha0: bool,
) -> (J, bool) {
    let c = f.curve;
    let r = f.r;
    let snap0 = snapshot();
    let base = sample_base(f, rep, domain, master);
    let snap1 = snapshot();
    let pts: Vec<Pt> = base.pts.iter().map(|b| b.pt).collect();
    let labels: Vec<(u64, u64)> = base.pts.iter().map(|b| (b.u, b.v)).collect();
    let xs_check: HashSet<u64> = pts.iter().map(|&p| pt_xy(p).0).collect();
    assert_eq!(xs_check.len(), BASE_SIZE, "base x-coordinates must be distinct");
    for b in &base.pts {
        assert_eq!(c_rg(&c, f.g, f.q, b.u, b.v), b.pt, "label recheck");
    }
    let true_d = f.public_log;
    let or = oracle(&c, f.g, f.q, r, &pts, Some(&labels), true_d, subs);
    let snap2 = snapshot();
    // label/sign control: reversal (labels permuted) and global negation (signs flipped)
    let n = BASE_SIZE;
    let rev_pts: Vec<Pt> = (0..n).map(|i| pts[n - 1 - i]).collect();
    let rev_lab: Vec<(u64, u64)> = (0..n).map(|i| labels[n - 1 - i]).collect();
    let neg_pts: Vec<Pt> = pts.iter().map(|&p| c.neg(p)).collect();
    let neg_lab: Vec<(u64, u64)> = labels.iter().map(|&(u, v)| ((r - u) % r, (r - v) % r)).collect();
    let orig_keys: BTreeSet<(Vec<usize>, u8)> = or
        .zeros
        .iter()
        .map(|z| norm_key(z.idx, eps_of_mask(z.mask)))
        .collect();
    let rev_out = oracle(&c, f.g, f.q, r, &rev_pts, Some(&rev_lab), true_d, subs);
    let rev_keys: BTreeSet<(Vec<usize>, u8)> = rev_out
        .zeros
        .iter()
        .map(|z| {
            let orig = [n - 1 - z.idx[0], n - 1 - z.idx[1], n - 1 - z.idx[2], n - 1 - z.idx[3]];
            norm_key(orig, eps_of_mask(z.mask))
        })
        .collect();
    let neg_out = oracle(&c, f.g, f.q, r, &neg_pts, Some(&neg_lab), true_d, subs);
    let neg_keys: BTreeSet<(Vec<usize>, u8)> = neg_out
        .zeros
        .iter()
        .map(|z| norm_key(z.idx, eps_of_mask(z.mask)))
        .collect();
    let neg_info_same = {
        let a: BTreeSet<(Vec<usize>, bool)> = or.zeros.iter().map(|z| (z.idx.to_vec(), z.informative)).collect();
        let b: BTreeSet<(Vec<usize>, bool)> = neg_out.zeros.iter().map(|z| (z.idx.to_vec(), z.informative)).collect();
        a == b
    };
    let label_sign_pass = sets_equal_keys(&orig_keys, &rev_keys) && sets_equal_keys(&orig_keys, &neg_keys);
    let snap3 = snapshot();
    // inverse table: setup for the L2 membership arm (charged as field inversions)
    let p = c.p;
    let mut inv_table = vec![0u64; p as usize];
    for v in 1..p {
        inv_table[v as usize] = finv(v, p);
    }
    let snap4 = snapshot();
    let l2o = l2_arm(&c, f.g, f.q, r, &pts, &labels, true_d, subs, &inv_table, &or.per_subset, enum_alpha0);
    let snap5 = snapshot();

    let oracle_zero_subsets = or.per_subset.iter().filter(|s| !s.is_empty()).count() as u64;
    let oracle_canon_patterns: u64 = or.per_subset.iter().map(|s| s.len() as u64).sum();
    let oracle_info = or.zeros.iter().filter(|z| z.informative).count() as u64;
    let oracle_b0 = or.zeros.iter().filter(|z| z.b0_trivial).count() as u64;
    let oracle_cross_zero: u64 = or
        .per_subset
        .iter()
        .enumerate()
        .filter(|(si, _)| part_class(&subs[*si]) == "cross_one_per_part")
        .filter(|(_, s)| !s.is_empty())
        .count() as u64;
    let oracle_cross_subsets: u64 = subs.iter().filter(|s| part_class(s) == "cross_one_per_part").count() as u64;
    let oracle_informative_d_all_ok = or.zeros.iter().filter(|z| z.informative).all(|z| z.d_check_group == Some(true));
    let oracle_informative_d_public = or.zeros.iter().filter(|z| z.informative).all(|z| z.d_equals_public != Some(false));
    let l2_full_patterns_expected_identity = l2o.count_identity_fail == 0;

    let parity_pass = l2o.omitted_count == 0
        && l2o.extra_count == 0
        && l2o.cross_mismatch == 0
        && l2o.inconsistent_sign == 0
        && l2o.replay_pass == l2o.replay_checked
        && l2o.ambiguous_skipped == 0
        && l2_full_patterns_expected_identity
        && oracle_informative_d_all_ok
        && oracle_informative_d_public
        && label_sign_pass
        && or.anomalies == 0
        && l2o.informative_d_ok == l2o.informative_accepted
        && l2o.recovery_d_matches_public == l2o.recovery_d_public_checked;
    let parity_pass = parity_pass && (l2o.alpha0_enumerated_accepts == 0);

    let zero_json_list: Vec<J> = or.zeros.iter().map(|z| zero_json(z, true)).collect();

    let cnt = |a: &[u64; NCTR], b: &[u64; NCTR]| -> J {
        let d = delta(a, b);
        jo(CTR_NAMES.iter().enumerate().map(|(i, nm)| (*nm, jn(d[i]))).collect())
    };
    let rec = jo(vec![
        ("schema", js("amadori-l2-cell/v1")),
        ("experiment_id", js("EXP-AMO-L2")),
        ("arm_set", js("oracle+L2_membership(enumeration)+label_sign_control+replay")),
        ("fixture_id", js(f.id)),
        ("seed_id", jn(rep as u64)),
        ("derived_seed_u64", jn(base.stream_seed)),
        ("stream_digest_sha256", js(&base.stream_digest)),
        ("p", jn(p)),
        ("r", jn(r)),
        ("status", js("complete")),
        ("base", jo(vec![
            ("points", J::Arr(base.pts.iter().map(|b| jo(vec![
                ("index", jn(b.idx as u64)),
                ("part", jn(b.part as u64 + 1)),
                ("u", jn(b.u)),
                ("v", jn(b.v)),
                ("x", jn(pt_xy(b.pt).0)),
                ("y", jn(pt_xy(b.pt).1)),
            ])).collect())),
            ("rejections", J::Arr(base.rejections.clone())),
            ("rejected_pair_duplicates", jn(base.pair_dup)),
            ("rejected_infinity", jn(base.infinity)),
            ("rejected_x_duplicates", jn(base.x_dup)),
            ("rejected_uniform_u64_draws", jn(base.rejected_u64_draws)),
        ])),
        ("oracle", jo(vec![
            ("subsets_total", jn(subs.len() as u64)),
            ("sign_patterns_per_subset", jn(8)),
            ("zero_sum_subsets", jn(oracle_zero_subsets)),
            ("zero_sum_canonical_patterns", jn(oracle_canon_patterns)),
            ("informative_patterns", jn(oracle_info)),
            ("B0_trivial_patterns", jn(oracle_b0)),
            ("anomalies_B0_with_A_nonzero", jn(or.anomalies)),
            ("cross_part_subsets", jn(oracle_cross_subsets)),
            ("cross_part_zero_sum_subsets", jn(oracle_cross_zero)),
            ("informative_recovery_all_dG_eq_Q", J::Bool(oracle_informative_d_all_ok)),
            ("informative_recovery_eq_public_log", J::Bool(oracle_informative_d_public)),
            ("zero_sum_patterns", J::Arr(zero_json_list)),
        ])),
        ("l2", jo(vec![
            ("solve_status", js("complete")),
            ("method", js("exhaustive enumeration over alpha in F_p^*; s,t from x^3,x^2 equations; x^1,x^0 checked exactly")),
            ("alpha_candidates", jn(l2o.candidates)),
            ("alpha_accepted", jn(l2o.accepted_alpha)),
            ("subsets_with_L2_zero_sum", jn(l2o.zero_sets_l2)),
            ("inconsistent_sign", jn(l2o.inconsistent_sign)),
            ("omitted_vs_oracle", jn(l2o.omitted_count)),
            ("extra_vs_oracle", jn(l2o.extra_count)),
            ("alpha_count_identity_failures", jn(l2o.count_identity_fail)),
            ("cross_part_subsets", jn(l2o.cross_subsets)),
            ("cross_part_L2_zero_sum_subsets", jn(l2o.cross_l2_zero)),
            ("cross_part_mismatches", jn(l2o.cross_mismatch)),
            ("replay_checked", jn(l2o.replay_checked)),
            ("replay_pass", jn(l2o.replay_pass)),
            ("omitted_examples", J::Arr(l2o.omitted.iter().take(50).cloned().collect())),
            ("extra_examples", J::Arr(l2o.extra.iter().take(50).cloned().collect())),
            ("accepted_tuples", J::Arr(l2o.zeros_out.clone())),
        ])),
        ("boundary", jo(vec![
            ("alpha0_degree_drop_charts", jn(l2o.alpha0_structural)),
            ("alpha0_degree_drop_accepts_structural", jn(l2o.alpha0_structural_accepts)),
            ("alpha0_enumerated_subsets", jn(l2o.alpha0_enumerated_subsets)),
            ("alpha0_enumerated_accepts", jn(l2o.alpha0_enumerated_accepts)),
            ("B0_trivial_accepted", jn(l2o.b0_accepted)),
            ("repeated_root_or_vertical_subsets", jn(l2o.repeated_root_subsets)),
            ("ordinate_zero_2torsion_subsets", jn(l2o.ordinate_zero_subsets)),
            ("ordinate_zero_ambiguous_accepts", jn(l2o.ambiguous_skipped)),
        ])),
        ("label_sign_control", jo(vec![
            ("labels_permuted_reversal_zero_sum_set_equal", J::Bool(sets_equal_keys(&orig_keys, &rev_keys))),
            ("signs_flipped_global_negation_zero_sum_set_equal", J::Bool(sets_equal_keys(&orig_keys, &neg_keys))),
            ("subset_informative_flags_equal_under_negation", J::Bool(neg_info_same)),
            ("pass", J::Bool(label_sign_pass)),
        ])),
        ("counters", jo(vec![
            ("base_sampling", cnt(&snap0, &snap1)),
            ("oracle", cnt(&snap1, &snap2)),
            ("label_sign_control_oracles", cnt(&snap2, &snap3)),
            ("L2_inverse_table_setup", cnt(&snap3, &snap4)),
            ("L2_membership_and_replay", cnt(&snap4, &snap5)),
        ])),
        ("memory", jo(vec![
            ("table_entries_inverse", jn(p)),
            ("peak_bytes_if_measured", J::Null),
        ])),
        ("timing", jo(vec![
            ("wall_ns", J::Null),
            ("cpu_ns", J::Null),
            ("note", js("not measured; no timing claim")),
        ])),
        ("parity_pass", J::Bool(parity_pass)),
    ]);
    (rec, parity_pass)
}

// Used only by the label recheck; uses counted group ops via base computation semantics.
fn c_rg(c: &Curve, g: Pt, q: Pt, u: u64, v: u64) -> Pt {
    c.add(c.mul(u, g), c.mul(v, q))
}

// ---------- controls ----------

struct ControlOut {
    json: J,
    pass: bool,
}

fn control_record(
    name: &str,
    expectation: &str,
    c: &Curve,
    g: Pt,
    q: Pt,
    r: u64,
    pts: &[Pt],
    labels: Option<&[(u64, u64)]>,
    public_d: Option<u64>,
    l2_labels: &[(u64, u64)],
    expected_masks: Option<Vec<u8>>,
    expected_pass_mode: &str,
) -> ControlOut {
    let subs = vec![[0usize, 1, 2, 3]];
    let inv_table: Vec<u64> = {
        let mut t = vec![0u64; c.p as usize];
        for v in 1..c.p {
            t[v as usize] = finv(v, c.p);
        }
        t
    };
    let or = oracle(c, g, q, r, pts, labels, public_d, &subs);
    let xs: Vec<u64> = pts.iter().map(|&p| match p { Pt::A(x, _) => x, Pt::O => u64::MAX }).collect();
    let mut dup = false;
    for i in 0..4 {
        for j in i + 1..4 {
            if xs[i] == xs[j] {
                dup = true;
            }
        }
    }
    let p4: [(u64, u64); 4] = [pt_xy(pts[0]), pt_xy(pts[1]), pt_xy(pts[2]), pt_xy(pts[3])];
    let (acc, st) = membership(c, &p4, &inv_table);
    let mut l2set: BTreeSet<u8> = BTreeSet::new();
    let mut ambig = 0u64;
    for a in &acc {
        if a.eps.iter().any(|&e| e == 0) {
            ambig += 1;
        }
        for m in canon_masks(a.eps) {
            l2set.insert(m);
        }
    }
    let oset = or.per_subset[0].clone();
    let l2_replay: Vec<J> = acc
        .iter()
        .filter(|a| a.eps.iter().all(|&e| e != 0))
        .map(|a| {
            let (aa, bb) = label_sum(l2_labels, &[0, 1, 2, 3], &a.eps, r);
            let lhs = c.add(c.mul(aa, g), c.mul(bb, q));
            jo(vec![
                ("alpha", jn(a.alpha)),
                ("eps", J::Arr(a.eps.iter().map(|&e| J::Int(e as i128)).collect())),
                ("A", jn(aa)),
                ("B", jn(bb)),
                ("AG_plus_BQ_is_O", J::Bool(lhs == Pt::O)),
            ])
        })
        .collect();
    let replay_ok = l2_replay.iter().all(|x| {
        if let J::Obj(v) = x {
            v.iter().any(|(k, val)| k == "AG_plus_BQ_is_O" && matches!(val, J::Bool(true)))
        } else {
            false
        }
    });
    let mode_pass = match expected_pass_mode {
        "oracle_equals_expected" => expected_masks
            .as_ref()
            .map(|e| oset == e.iter().cloned().collect::<BTreeSet<u8>>())
            .unwrap_or(false),
        "L2_equals_oracle" => l2set == oset,
        "none_both" => oset.is_empty() && l2set.is_empty(),
        "record_only" => true,
        _ => false,
    };
    let info_ok = or.zeros.iter().filter(|z| z.informative).all(|z| z.d_equals_public != Some(false));
    let pass = mode_pass && replay_ok && info_ok && or.anomalies == 0;
    let json = jo(vec![
        ("name", js(name)),
        ("expectation", js(expectation)),
        ("expected_check_mode", js(expected_pass_mode)),
        ("repeated_root_or_vertical_pair", J::Bool(dup)),
        ("oracle_canonical_masks", J::Arr(oset.iter().map(|&m| jn(m as u64)).collect())),
        ("oracle_zero_sum_records", J::Arr(or.zeros.iter().map(|z| zero_json(z, labels.is_some())).collect())),
        ("L2_alpha_candidates", jn(st.alpha_candidates)),
        ("L2_alpha_accepted", jn(st.alpha_accepted)),
        ("L2_inconsistent_sign", jn(st.inconsistent_sign)),
        ("L2_canonical_masks", J::Arr(l2set.iter().map(|&m| jn(m as u64)).collect())),
        ("L2_ambiguous_accepts", jn(ambig)),
        ("L2_equals_oracle", J::Bool(l2set == oset)),
        ("L2_replay", J::Arr(l2_replay)),
        ("replay_all_pass", J::Bool(replay_ok)),
        ("pass", J::Bool(pass)),
    ]);
    ControlOut { json, pass }
}

fn run_controls() -> (J, bool) {
    let mut items = vec![];
    let mut all = true;
    let c = Curve { p: 101, a: 59, b: 6 };
    let g = Pt::A(78, 4);
    let q = Pt::A(28, 28);
    let r = 107u64;
    let d = 37u64;

    // C1 planted informative zero-sum (R4 = -(R1+R2+R3)), label u4 chosen with v4 = 1.
    let lab_a = [(3u64, 1u64), (9, 4), (20, 7)];
    let rs: Vec<Pt> = lab_a.iter().map(|&(u, v)| c.add(c.mul(u, g), c.mul(v, q))).collect();
    let s3 = c.add(c.add(rs[0], rs[1]), rs[2]);
    let r4 = c.neg(s3);
    let w4 = dlog(&c, g, r4, r).unwrap();
    let v4 = 1u64;
    let u4 = (w4 + r - (v4 * d % r)) % r;
    let mut pts1 = rs.clone();
    pts1.push(r4);
    let mut lab1 = lab_a.to_vec();
    lab1.push((u4, v4));
    assert_eq!(c.add(c.mul(u4, g), c.mul(v4, q)), r4);
    let ctl1 = control_record(
        "C1_planted_informative_zero_sum",
        "all-plus zero-sum (mask 0) present in oracle and L2 with B=1+4+7+1 != 0; recovered d = 37 = public log",
        &c, g, q, r, &pts1, Some(&lab1), Some(d), &lab1, Some(vec![0]), "oracle_equals_expected",
    );
    all &= ctl1.pass;
    items.push(ctl1.json);

    // C2 non-zero-sum subset: multiples of G with small labels, no sign pattern sums to O.
    let lab2 = [(1u64, 1u64), (2, 3), (4, 7), (8, 15)];
    let pts2: Vec<Pt> = lab2.iter().map(|&(u, v)| c.add(c.mul(u, g), c.mul(v, q))).collect();
    let ctl2 = control_record(
        "C2_non_zero_sum_subset",
        "no sign pattern sums to O; oracle and L2 both empty",
        &c, g, q, r, &pts2, Some(&lab2), Some(d), &lab2, Some(vec![]), "none_both",
    );
    all &= ctl2.pass;
    items.push(ctl2.json);

    // C3 duplicate-abscissa two-pair: {P1,-P1,P3,-P3}; zero-sum patterns (+,+,+,+) and (+,+,-,-), both B=0.
    let lab3 = [(5u64, 2u64), (r - 5, r - 2), (7, 3), (r - 7, r - 3)];
    let pts3: Vec<Pt> = lab3.iter().map(|&(u, v)| c.add(c.mul(u, g), c.mul(v, q))).collect();
    let ctl3 = control_record(
        "C3_duplicate_abscissa_two_pair_repeated_root",
        "vertical-pair boundary: oracle masks {0, 0b1100} both B=0 trivial; L2 result recorded as boundary, not distinct-x parity",
        &c, g, q, r, &pts3, Some(&lab3), Some(d), &lab3, Some(vec![0, 12]), "oracle_equals_expected",
    );
    all &= ctl3.pass;
    items.push(ctl3.json);

    // C4 B=0 non-vertical trivial relation: labels (1,2,3,-6) on H = G+Q, all-plus zero-sum with A=B=0.
    let h = c.add(g, q);
    let lab4 = [(1u64, 1u64), (2, 2), (3, 3), (r - 6, r - 6)];
    let pts4: Vec<Pt> = lab4.iter().map(|&(u, v)| c.add(c.mul(u, g), c.mul(v, q))).collect();
    let _ = h;
    let ctl4 = control_record(
        "C4_B0_trivial_label_relation",
        "all-plus zero-sum with (A,B)=(0,0) (uninformative); must be found by oracle and classified B0; L2 must agree",
        &c, g, q, r, &pts4, Some(&lab4), Some(d), &lab4, Some(vec![0]), "oracle_equals_expected",
    );
    all &= ctl4.pass;
    items.push(ctl4.json);

    // C5 ordinate-zero / 2-torsion control on y^2 = x^3 + x over F_101 (no labels; T=(0,0)).
    let c5 = Curve { p: 101, a: 1, b: 0 };
    let t = Pt::A(0, 0);
    let allp = all_points(&c5);
    let mut found: Option<[Pt; 4]> = None;
    'outer: for &pp in &allp {
        if pp == t || pt_xy(pp).0 == 0 {
            continue;
        }
        for &qq in &allp {
            if qq == t || qq == pp || pt_xy(qq).0 == 0 || pt_xy(qq).0 == pt_xy(pp).0 {
                continue;
            }
            let rr = c5.neg(c5.add(t, c5.add(pp, qq)));
            if rr == Pt::O {
                continue;
            }
            let xr = pt_xy(rr).0;
            if xr == 0 || xr == pt_xy(pp).0 || xr == pt_xy(qq).0 {
                continue;
            }
            found = Some([t, pp, qq, rr]);
            break 'outer;
        }
    }
    let f5 = found.expect("2-torsion control tuple");
    let or5 = oracle(&c5, Pt::O, Pt::O, 1, &f5, None, None, &[[0, 1, 2, 3]]);
    let oset5 = or5.per_subset[0].clone();
    let inv5: Vec<u64> = {
        let mut tbl = vec![0u64; 101];
        for v in 1..101u64 {
            tbl[v as usize] = finv(v, 101);
        }
        tbl
    };
    let p4_5: [(u64, u64); 4] = [pt_xy(f5[0]), pt_xy(f5[1]), pt_xy(f5[2]), pt_xy(f5[3])];
    let (acc5, st5) = membership(&c5, &p4_5, &inv5);
    let mut l2set5: BTreeSet<u8> = BTreeSet::new();
    let mut ambig5 = 0u64;
    for a in &acc5 {
        if a.eps.iter().any(|&e| e == 0) {
            ambig5 += 1;
        }
        for m in canon_masks(a.eps) {
            l2set5.insert(m);
        }
    }
    let pass5 = oset5 == l2set5 && !oset5.is_empty() && ambig5 > 0;
    all &= pass5;
    items.push(jo(vec![
        ("name", js("C5_ordinate_zero_two_torsion")),
        ("expectation", js("tuple {T=(0,0) 2-torsion, P, Q, R} with T+P+Q+R=O; ambiguous sign at T (y=0) collapses; L2 canonical set must equal oracle canonical set; ambiguous accepts >0")),
        ("tuple", J::Arr(f5.iter().map(|&p| { let (x, y) = pt_xy(p); J::Arr(vec![jn(x), jn(y)]) }).collect())),
        ("oracle_canonical_masks", J::Arr(oset5.iter().map(|&m| jn(m as u64)).collect())),
        ("L2_alpha_candidates", jn(st5.alpha_candidates)),
        ("L2_alpha_accepted", jn(st5.alpha_accepted)),
        ("L2_canonical_masks", J::Arr(l2set5.iter().map(|&m| jn(m as u64)).collect())),
        ("L2_ambiguous_accepts", jn(ambig5)),
        ("boundary_class", js("ordinate_zero_2torsion")),
        ("pass", J::Bool(pass5)),
    ]));

    // C6 non-zero-sum with duplicate-free labels on the 2-torsion curve (negative control).
    let neg5 = {
        let mut ok = true;
        // a generic non-zero-sum tuple: P, Q, R, S from the list with no zero-sum pattern
        let mut tuple = None;
        'o: for i in 0..allp.len() {
            for j in i + 1..allp.len() {
                for k in j + 1..allp.len() {
                    for l in k + 1..allp.len() {
                        let s4 = [allp[i], allp[j], allp[k], allp[l]];
                        let xs4: Vec<u64> = s4.iter().map(|&p| pt_xy(p).0).collect();
                        let mut distinct = true;
                        for a in 0..4 {
                            for b in a + 1..4 {
                                if xs4[a] == xs4[b] {
                                    distinct = false;
                                }
                            }
                        }
                        if !distinct || s4.iter().any(|&p| p == t) {
                            continue;
                        }
                        let ora = oracle(&c5, Pt::O, Pt::O, 1, &s4, None, None, &[[0, 1, 2, 3]]);
                        if ora.per_subset[0].is_empty() {
                            tuple = Some(s4);
                            break 'o;
                        }
                    }
                }
            }
        }
        if tuple.is_none() {
            ok = false;
        }
        let tp = tuple.expect("generic non-zero-sum tuple");
        let p4: [(u64, u64); 4] = [pt_xy(tp[0]), pt_xy(tp[1]), pt_xy(tp[2]), pt_xy(tp[3])];
        let (acc, _) = membership(&c5, &p4, &inv5);
        (ok && acc.is_empty(), tp)
    };
    all &= neg5.0;
    items.push(jo(vec![
        ("name", js("C6_non_zero_sum_on_2torsion_curve")),
        ("expectation", js("first generic 4-tuple with distinct x and no zero-sum pattern; L2 must accept nothing")),
        ("L2_alpha_accepted", jn(if neg5.0 { 0 } else { 1 })),
        ("pass", J::Bool(neg5.0)),
    ]));

    (J::Arr(items), all)
}

// ---------- main ----------

fn main() {
    let start_counters = snapshot();
    let seed_text = read_text(SEEDS_PATH);
    let contract_text = read_text(CONTRACT_PATH);
    let _ = contract_text;
    let protocol_text = read_text(PROTOCOL_PATH);
    let _ = protocol_text;
    let domain = json_string_field(&seed_text, "domain_namespace");
    let master_hex = json_string_field(&seed_text, "master_seed_hex");
    let master = parse_hex32(&master_hex);
    let master_derivation_string = json_string_field(&seed_text, "master_seed_derivation");
    let _ = master_derivation_string;
    let master_check = hex(&sha256(b"isogeny-labs/crypto/prime-field-amadori-leads/2026-12-14/v1"));
    assert_eq!(master_check, master_hex, "master seed derivation mismatch");
    assert_eq!(domain, "prime-field-amadori-leads/2026-12-14/v1", "unexpected domain namespace");

    let (proto_sha, proto_len) = file_sha256(PROTOCOL_PATH);
    let (contract_sha, contract_len) = file_sha256(CONTRACT_PATH);
    let (seeds_sha, seeds_len) = file_sha256(SEEDS_PATH);
    let src_hashes = vec![
        ("src/main.rs", hex(&sha256(include_bytes!("main.rs")))),
        ("src/arith.rs", hex(&sha256(include_bytes!("arith.rs")))),
        ("src/l2.rs", hex(&sha256(include_bytes!("l2.rs")))),
        ("Cargo.toml", hex(&sha256(include_bytes!("../Cargo.toml")))),
    ];
    let git_head = std::process::Command::new("git")
        .args(["-C", CRYPTO_REPO, "rev-parse", "HEAD"])
        .output()
        .ok()
        .map(|o| String::from_utf8_lossy(&o.stdout).trim().to_string())
        .unwrap_or_else(|| "unavailable".to_string());

    let fx = fixtures();
    let fixture_checks: Vec<J> = fx.iter().map(validate_fixture).collect();
    let subs = subsets4(BASE_SIZE);
    assert_eq!(subs.len(), 1820);

    let mut cells = vec![];
    let mut all_pass = true;
    for f in &fx {
        for &rep in &SEEDS {
            let enum_alpha0 = f.curve.p * f.curve.p <= 50_000;
            let (rec, pass) = run_cell(f, rep, &domain, &master, &subs, enum_alpha0);
            all_pass &= pass;
            println!("cell {} seed {} parity_pass={}", f.id, rep, pass);
            cells.push(rec);
        }
    }
    let (controls, controls_pass) = run_controls();
    all_pass &= controls_pass;
    println!("controls_pass={}", controls_pass);

    let end_counters = snapshot();
    let total = delta(&start_counters, &end_counters);
    let root = jo(vec![
        ("schema", js("amadori-l2-run/v1")),
        ("experiment_id", js("EXP-AMO-L2")),
        ("claim_status", js("[pcc:unverified] toy exactness only; no PCC/leaderboard/exponent claim")),
        ("method_note", js("enumeration-based exact representation-membership parity run; NOT the F4 solver; NOT a cost comparison to Split4/Expanded4")),
        ("provenance", jo(vec![
            ("crypto_repo_head_commit", js(&git_head)),
            ("crypto_repo_note", js("working tree has other sessions' uncommitted changes; not modified by this run")),
            ("protocol_path", js(PROTOCOL_PATH)),
            ("protocol_sha256", js(&proto_sha)),
            ("protocol_bytes", jn(proto_len as u64)),
            ("experiments_contract_path", js(CONTRACT_PATH)),
            ("experiments_contract_sha256", js(&contract_sha)),
            ("experiments_contract_bytes", jn(contract_len as u64)),
            ("seed_manifest_path", js(SEEDS_PATH)),
            ("seed_manifest_sha256", js(&seeds_sha)),
            ("seed_manifest_bytes", jn(seeds_len as u64)),
            ("master_seed_hex", js(&master_hex)),
            ("domain_namespace", js(&domain)),
            ("source_sha256", J::Obj(src_hashes.iter().map(|(k, v)| (k.to_string(), js(v))).collect())),
            ("crate_dir", js(CRATE_DIR)),
        ])),
        ("fixtures", J::Arr(fixture_checks)),
        ("cells", J::Arr(cells)),
        ("controls", controls),
        ("total_counters", jo(CTR_NAMES.iter().enumerate().map(|(i, nm)| (*nm, jn(total[i]))).collect())),
        ("all_pass", J::Bool(all_pass)),
        ("timing", js("not measured")),
    ]);
    let mut out = String::new();
    render(&root, &mut out);
    out.push('\n');
    let path = format!("{}/out/l2_raw.json", CRATE_DIR);
    std::fs::write(&path, out).expect("write raw json");
    println!("wrote {}", path);
    println!("all_pass={}", all_pass);
}
