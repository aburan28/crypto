//! X2 — batched two-list relation harvest: the amortized generic benchmark
//! for prime-field ECDLP index calculus (campaign NEXT.md item 2).
//!
//! Implements the targeted two-list harvest of the delphi batch (a3 x3):
//! factor base FB = small-x points, |FB| = n = r^{1/m}; J = r^{1/(2m)}
//! random targets folded into list A; hash-join on x-coordinates against
//! list B; each x-collision yields one m-term relation with a known
//! right-hand side; Gaussian elimination over F_r on the (e_1..e_n, k)
//! system; the recovered k is checked against the planted discrete log. The
//! scored metric is the count of group additions (the generic model's q).
//! Predicted exponent: total = r^{1/2 + 1/(2m)}, i.e. log2(adds) =
//! (1/2 + 1/(2m)) b + O(1); per-relation amortized r^{1/2 - 1/(2m)}.
//!
//! 2026-12-04 follow-up (research/harvest_streaming_20261204):
//! - Memory-bounded join (--join stream, the default): the enumeration is
//!   unchanged and still performed exactly once, but each entry is appended
//!   to an on-disk bucket chosen by its x-key; the join is then done one
//!   bucket at a time (A_k in a flat hash table, B_k streamed), so peak
//!   memory is ~(|A|+|B|)/K entries instead of |A|+|B| plus a per-key table.
//!   The addition counters (enum_adds, target_adds, verify_adds) are
//!   semantically identical to the in-memory join (--join inmem).
//! - Factor-base indices are stored as u16. The original binary stored them
//!   in a u8 array, which wraps for n > 256 (b >= 33 at m = 4) and makes every
//!   relation that touches a wrapped index fail its curve-identity check.
//!   --legacy-u8-index reproduces that failure on purpose.
//! - Instrumentation: matches vs distinct sorted-terms patterns, split-
//!   multiplicity histogram, pattern classes (full / repeated / cancelled),
//!   raw and effective column coverage, match-count z-scores against the iid
//!   estimate 2|A||B|/p, and a cluster-corrected sigma.
//! - Online (row-at-a-time) elimination, so a large-J attempt costs
//!   O(rows * n) instead of O(rows * n^2).
//!
//! Kill criteria (NEXT.md / a3, restated in the README): fitted slope outside
//! (1/2 + 1/(2m)) ± 0.03; the streaming join changing any recovered /
//! identity-failure outcome vs the in-memory join at b ≤ 31; any identity
//! failure.

#![recursion_limit = "1024"]

use std::collections::HashMap;
use std::fs::{self, File};
use std::io::{BufReader, BufWriter, Read, Write};
use std::path::PathBuf;
use std::time::Instant;

// ---------------------------------------------------------------------------
// Toy curve arithmetic in machine words (p < 2^62), shared with
// tensor-treewidth.rs.
// ---------------------------------------------------------------------------

#[derive(Clone, Copy, Debug)]
struct ToyCurve {
    p: u64,
    a: u64,
    b: u64,
    order: u64,
    generator: (u64, u64),
}

type Pt = Option<(u64, u64)>;

fn mulmod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 * b as u128) % p as u128) as u64
}
fn addmod(a: u64, b: u64, p: u64) -> u64 {
    ((a as u128 + b as u128) % p as u128) as u64
}
fn submod(a: u64, b: u64, p: u64) -> u64 {
    addmod(a, p - b % p, p)
}
fn powmod(mut a: u64, mut e: u64, p: u64) -> u64 {
    let mut r = 1 % p;
    a %= p;
    while e > 0 {
        if e & 1 == 1 {
            r = mulmod(r, a, p);
        }
        a = mulmod(a, a, p);
        e >>= 1;
    }
    r
}
fn invmod(a: u64, p: u64) -> u64 {
    powmod(a, p - 2, p)
}
fn isqrt(n: u64) -> u64 {
    let mut x = (n as f64).sqrt() as u64;
    while x * x > n {
        x -= 1;
    }
    while (x + 1) * (x + 1) <= n {
        x += 1;
    }
    x
}

fn is_prime(n: u64) -> bool {
    if n < 2 {
        return false;
    }
    for q in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        if n % q == 0 {
            return n == q;
        }
    }
    let mut d = n - 1;
    let mut s = 0;
    while d % 2 == 0 {
        d /= 2;
        s += 1;
    }
    'witness: for a in [2u64, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] {
        let mut x = powmod(a, d, n);
        if x == 1 || x == n - 1 {
            continue;
        }
        for _ in 1..s {
            x = mulmod(x, x, n);
            if x == n - 1 {
                continue 'witness;
            }
        }
        return false;
    }
    true
}

fn sqrt_mod(a: u64, p: u64) -> Option<u64> {
    // p = 3 (mod 4) only.
    let r = powmod(a, (p + 1) / 4, p);
    (mulmod(r, r, p) == a % p).then_some(r)
}

fn pt_neg(c: &ToyCurve, q: Pt) -> Pt {
    q.map(|(x, y)| (x, if y == 0 { 0 } else { c.p - y }))
}

fn pt_add_counted(c: &ToyCurve, q: Pt, r: Pt, counter: &mut u64) -> Pt {
    *counter += 1;
    let p = c.p;
    match (q, r) {
        (None, _) => r,
        (_, None) => q,
        (Some((x1, y1)), Some((x2, y2))) => {
            if x1 == x2 && addmod(y1, y2, p) == 0 {
                return None;
            }
            let lambda = if x1 == x2 {
                mulmod(
                    addmod(mulmod(3, mulmod(x1, x1, p), p), c.a, p),
                    invmod(addmod(y1, y1, p), p),
                    p,
                )
            } else {
                mulmod(submod(y2, y1, p), invmod(submod(x2, x1, p), p), p)
            };
            let x3 = submod(submod(mulmod(lambda, lambda, p), x1, p), x2, p);
            let y3 = submod(mulmod(lambda, submod(x1, x3, p), p), y1, p);
            Some((x3, y3))
        }
    }
}

fn pt_mul_counted(c: &ToyCurve, mut k: u64, mut q: Pt, counter: &mut u64) -> Pt {
    let mut acc = None;
    while k > 0 {
        if k & 1 == 1 {
            acc = pt_add_counted(c, acc, q, counter);
        }
        q = pt_add_counted(c, q, q, counter);
        k >>= 1;
    }
    acc
}

fn rhs(c: &ToyCurve, x: u64) -> u64 {
    let p = c.p;
    addmod(
        addmod(mulmod(mulmod(x, x, p), x, p), mulmod(c.a, x, p), p),
        c.b,
        p,
    )
}

fn lift(c: &ToyCurve, x: u64) -> Option<(u64, u64)> {
    sqrt_mod(rhs(c, x), c.p).map(|y| (x, y))
}

struct SplitMix(u64);
impl SplitMix {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
}

fn vanishing_multiples(c: &ToyCurve, point: Pt) -> Vec<u64> {
    let p = c.p;
    let s = isqrt(p);
    let lo = (p + 1).saturating_sub(2 * s + 2).max(1);
    let hi = p + 1 + 2 * s + 2;
    let m = isqrt(4 * s + 5) + 1;
    let mut table: HashMap<u64, (u64, u64)> = HashMap::new();
    let mut baby = point;
    for j in 1..=m {
        if let Some((x, y)) = baby {
            table.entry(x).or_insert((j, y));
        }
        baby = pt_add_counted(c, baby, point, &mut 0);
    }
    let step = pt_mul_counted(c, m, point, &mut 0);
    let mut giant = pt_mul_counted(c, lo, point, &mut 0);
    let mut found = Vec::new();
    let mut i = 0;
    while lo + i * m <= hi + m {
        let base = lo + i * m;
        match giant {
            None => found.push(base),
            Some((x, y)) => {
                if let Some(&(j, yj)) = table.get(&x) {
                    if y == yj {
                        found.push(base - j);
                    } else {
                        found.push(base + j);
                    }
                }
            }
        }
        giant = pt_add_counted(c, giant, step, &mut 0);
        i += 1;
    }
    found.sort_unstable();
    found.dedup();
    found
        .into_iter()
        .filter(|&n| n >= lo && n <= hi && pt_mul_counted(c, n, point, &mut 0).is_none())
        .collect()
}

fn find_curve(bits: u32, rng: &mut SplitMix) -> ToyCurve {
    assert!((7..=60).contains(&bits), "bits must be in 7..=60");
    loop {
        let p = (1u64 << (bits - 1)) | rng.below(1u64 << (bits - 1)) | 3;
        if p % 4 != 3 || !is_prime(p) {
            continue;
        }
        for _ in 0..4000 {
            let a = rng.below(p);
            let b = rng.below(p);
            let disc = addmod(
                mulmod(4, mulmod(mulmod(a, a, p), a, p), p),
                mulmod(27, mulmod(b, b, p), p),
                p,
            );
            if disc == 0 {
                continue;
            }
            let mut curve = ToyCurve {
                p,
                a,
                b,
                order: 0,
                generator: (0, 0),
            };
            let generator = loop {
                if let Some(point) = lift(&curve, rng.below(p)) {
                    break point;
                }
            };
            let candidates = vanishing_multiples(&curve, Some(generator));
            if candidates.len() != 1 {
                continue;
            }
            let order = candidates[0];
            if !is_prime(order) || order <= 4 * isqrt(p) + 4 {
                continue;
            }
            let other = loop {
                if let Some(point) = lift(&curve, rng.below(p)) {
                    break point;
                }
            };
            if pt_mul_counted(&curve, order, Some(other), &mut 0).is_some() {
                continue;
            }
            curve.order = order;
            curve.generator = generator;
            return curve;
        }
    }
}

// ---------------------------------------------------------------------------
// Peak resident memory (macOS reports ru_maxrss in bytes).
// ---------------------------------------------------------------------------

#[repr(C)]
#[derive(Default)]
struct Timeval {
    sec: i64,
    usec: i64,
}
#[repr(C)]
struct RUsage {
    utime: Timeval,
    stime: Timeval,
    maxrss: i64,
    ixrss: i64,
    idrss: i64,
    isrss: i64,
    minflt: i64,
    majflt: i64,
    nswap: i64,
    inblock: i64,
    oublock: i64,
    msgsnd: i64,
    msgrcv: i64,
    nsignals: i64,
    nvcsw: i64,
    nivcsw: i64,
}
extern "C" {
    fn getrusage(who: i32, usage: *mut RUsage) -> i32;
}
fn peak_rss_bytes() -> u64 {
    let mut ru = RUsage {
        utime: Timeval::default(),
        stime: Timeval::default(),
        maxrss: 0,
        ixrss: 0,
        idrss: 0,
        isrss: 0,
        minflt: 0,
        majflt: 0,
        nswap: 0,
        inblock: 0,
        oublock: 0,
        msgsnd: 0,
        msgrcv: 0,
        nsignals: 0,
        nvcsw: 0,
        nivcsw: 0,
    };
    // RUSAGE_SELF = 0
    unsafe {
        getrusage(0, &mut ru);
    }
    ru.maxrss.max(0) as u64
}

// ---------------------------------------------------------------------------
// The harvest.
// ---------------------------------------------------------------------------

/// One enumerated half-tuple: the packed (index, sign) pattern and its sum.
#[derive(Clone, Copy)]
struct Entry {
    key: u64,     // x-coordinate of the half-sum (plus the folded target)
    y: u64,       // y-coordinate, for sign resolution
    payload: u64, // packed indices and signs (16 bits per term)
    target: u32,  // which folded target index (list A) / target (list B)
}

/// On-disk record: key, y, payload, target (as u64). Fixed size, LE.
const RECORD: usize = 32;

fn encode(e: &Entry, out: &mut Vec<u8>) {
    out.extend_from_slice(&e.key.to_le_bytes());
    out.extend_from_slice(&e.y.to_le_bytes());
    out.extend_from_slice(&e.payload.to_le_bytes());
    out.extend_from_slice(&(e.target as u64).to_le_bytes());
}
fn decode(c: &[u8]) -> Entry {
    let w = |i: usize| u64::from_le_bytes(c[i..i + 8].try_into().unwrap());
    Entry {
        key: w(0),
        y: w(8),
        payload: w(16),
        target: w(24) as u32,
    }
}

fn pack(indices: &[u16], signs: &[bool]) -> u64 {
    let mut v = 0u64;
    for (&i, &s) in indices.iter().zip(signs) {
        v = (v << 16) | (i as u64) | if s { 0x8000 } else { 0 };
    }
    v
}
fn unpack(mut payload: u64, count: usize) -> Vec<(u16, bool)> {
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        let word = payload & 0xffff;
        out.push(((word & 0x7fff) as u16, word & 0x8000 != 0));
        payload >>= 16;
    }
    out.reverse();
    out
}

struct Relation {
    terms: Vec<(u16, bool)>, // FB index, sign
    // RHS = alpha_p P + beta_p Q (known).
    alpha: u64,
    beta: u64,
}

/// Pattern class, by the number of distinct FB indices d and the number of
/// indices with a nonzero net coefficient z:
/// 0 = full (d == m: every FB index distinct), 1 = repeated (d < m, z == d:
/// an index appears twice with the same sign, coefficient ±2), 2 = cancelled
/// (z < d: an index appears with both signs and drops out — a phantom term).
const CLASS_FULL: usize = 0;
const CLASS_REPEATED: usize = 1;
const CLASS_CANCELLED: usize = 2;

/// The split multiplicity predicted by the enumeration's sign quotient:
/// list A fixes its lowest-index term negative, so a relation with signed
/// pattern e is found through #{h-subsets S: e_{min S} = -1} splits and the
/// mean over the reachable patterns is C(m,h) 2^(m-1) / (2^m - 2^(h-1)),
/// independent of n (h = m/2).
fn split_multiplicity_theory(m: usize) -> f64 {
    let h = m / 2;
    let mut binom = 1.0f64;
    for i in 0..h {
        binom *= (m - i) as f64 / (i + 1) as f64;
    }
    binom * (1u64 << (m - 1)) as f64 / ((1u64 << m) - (1u64 << (h - 1))) as f64
}

/// Shared-index fraction of (A-half, B-half) pairs for m = 2h: the two
/// h-subsets overlap in exactly one index. Pairs that overlap produce the
/// repeated/cancelled classes; the fraction is O(h^2/n).
fn shared_index_fraction_theory(n: usize, m: usize) -> f64 {
    let h = m / 2;
    if n < 2 * h {
        return 1.0;
    }
    // h * C(n-h, h-1) / C(n,h)
    let mut num = 1.0f64;
    for i in 0..h - 1 {
        num *= (n - h - i) as f64 / (i + 1) as f64;
    }
    let mut den = 1.0f64;
    for i in 0..h {
        den *= (n - i) as f64 / (i + 1) as f64;
    }
    h as f64 * num / den
}

/// Per-attempt join statistics (all counters are order-independent).
struct Acc {
    matches: u64,
    identity_failures: usize,
    verify_adds: u64,
    /// sorted (index, sign) pattern -> (number of matches sharing it, class)
    patterns: HashMap<Vec<(u16, bool)>, (u32, u8)>,
    relations: Vec<Relation>,
    /// point identity (targets a, b, epsilon, LHS point) -> cluster size
    clusters: HashMap<(u32, u32, u8, u8, u64, u64), u32>,
    col_raw: Vec<u32>,
    col_eff: Vec<u32>,
    class_matches: [u64; 3],
}

struct Ctx<'a> {
    c: &'a ToyCurve,
    base: &'a [(u64, u64)],
    targets_a: &'a [(u64, u64)],
    targets_b: &'a [(u64, u64)],
    g: Pt,
    q_point: Pt,
    m: usize,
    half: usize,
}

/// Hash-join one bucket: `a` is the bucket's A entries, `b` yields its B
/// entries. Matches are emitted in chain order, which differs from the
/// in-memory join's order; the set of matches (and every counter derived
/// from it) is identical.
fn join_bucket<E: Iterator<Item = Entry>>(a: &[Entry], b: E, acc: &mut Acc, ctx: &Ctx) {
    let cap = (a.len() * 2).next_power_of_two().max(16);
    let mask = cap - 1;
    let mut slots = vec![u32::MAX; cap];
    let mut next = vec![u32::MAX; a.len()];
    for (i, e) in a.iter().enumerate() {
        let s = (e.key.wrapping_mul(0x9E37_79B9_7F4A_7C15) as usize >> 7) & mask;
        next[i] = slots[s];
        slots[s] = i as u32;
    }
    for be in b {
        let mut i = slots[(be.key.wrapping_mul(0x9E37_79B9_7F4A_7C15) as usize >> 7) & mask];
        while i != u32::MAX {
            let ae = &a[i as usize];
            if ae.key == be.key {
                emit_match(ae, &be, acc, ctx);
            }
            i = next[i as usize];
        }
    }
}

fn emit_match(a: &Entry, b: &Entry, acc: &mut Acc, ctx: &Ctx) {
    let c = ctx.c;
    let r = c.order;
    acc.matches += 1;
    // x(a) = x(b): a = +/- b. Resolve with one y comparison.
    let epsilon = if a.y == b.y { 1i64 } else { -1i64 };
    let mut terms: Vec<(u16, bool)> = unpack(a.payload, ctx.half).into_iter().collect();
    let b_terms = unpack(b.payload, ctx.half);
    for &(i, s) in &b_terms {
        // A + R_a = eps (B - R_b):
        //  eps=+1: A - B = -R_a - R_b
        //  eps=-1: A + B = R_b - R_a
        terms.push((i, s != (epsilon == 1)));
    }
    let (alpha, beta) = ctx.targets_a[a.target as usize];
    let (alpha2, beta2) = ctx.targets_b[b.target as usize];
    let (rhs_alpha, rhs_beta) = if epsilon == 1 {
        (
            submod(0, addmod(alpha, alpha2, r), r),
            submod(0, addmod(beta, beta2, r), r),
        )
    } else {
        (submod(alpha2, alpha, r), submod(beta2, beta, r))
    };

    // Curve identity check on every match.
    let mut sum: Pt = None;
    for &(i, s) in &terms {
        let term = Some(ctx.base[i as usize]);
        let term = if s { term } else { pt_neg(c, term) };
        sum = pt_add_counted(c, sum, term, &mut acc.verify_adds);
    }
    let rhs_point = pt_add_counted(
        c,
        pt_mul_counted(c, rhs_alpha, ctx.g, &mut acc.verify_adds),
        pt_mul_counted(c, rhs_beta, ctx.q_point, &mut acc.verify_adds),
        &mut acc.verify_adds,
    );
    if sum != rhs_point {
        acc.identity_failures += 1;
        return;
    }
    // Cluster = the point identity behind the match: all matches that are
    // consequences of the same identity (the several A/B splits of one
    // pattern, phantom-index variants of one cancelled relation, or two
    // patterns whose sums happen to coincide) share this key.
    let (inf, sx, sy) = match sum {
        Some((x, y)) => (0u8, x, y),
        None => (1u8, 0, 0),
    };
    *acc.clusters
        .entry((a.target, b.target, epsilon as u8, inf, sx, sy))
        .or_insert(0) += 1;
    // Rows sharing a terms vector span at most 3 dimensions (one for the
    // terms, two for the (k, constant) affine part), so the useful rank
    // comes from distinct term patterns: dedupe on terms alone.
    let mut pattern = terms.clone();
    pattern.sort_unstable();
    let class = match acc.patterns.get_mut(&pattern) {
        Some((count, class)) => {
            *count += 1;
            *class as usize
        }
        None => {
            // Net coefficient per FB index.
            let mut coeff: HashMap<u16, i8> = HashMap::new();
            for &(i, s) in &terms {
                *coeff.entry(i).or_insert(0) += if s { 1 } else { -1 };
            }
            let d = coeff.len();
            let z = coeff.values().filter(|&&v| v != 0).count();
            let class = if d == ctx.m {
                CLASS_FULL
            } else if z == d {
                CLASS_REPEATED
            } else {
                CLASS_CANCELLED
            };
            for &i in coeff.keys() {
                acc.col_raw[i as usize] += 1;
            }
            for (&i, &v) in &coeff {
                if v != 0 {
                    acc.col_eff[i as usize] += 1;
                }
            }
            acc.patterns.insert(pattern, (1, class as u8));
            acc.relations.push(Relation {
                terms,
                alpha: rhs_alpha,
                beta: rhs_beta,
            });
            class
        }
    };
    acc.class_matches[class] += 1;
}

/// Enumerate signed half-tuples by recursion over positions, carrying the
/// partial sum (one addition per node). List A: overall sign fixed by the
/// first term; list B: both overall signs. The sink receives every entry.
fn enumerate(
    c: &ToyCurve,
    base: &[(u64, u64)],
    targets: &[Pt],
    out: &mut dyn FnMut(Entry),
    half: usize,
    n: usize,
    both_overall_signs: bool,
    legacy_u8: bool,
    adds: &mut u64,
) {
    let mut indices = [0u16; 8];
    let mut signs = [false; 8];
    fn recurse(
        c: &ToyCurve,
        base: &[(u64, u64)],
        targets: &[Pt],
        out: &mut dyn FnMut(Entry),
        indices: &mut [u16; 8],
        signs: &mut [bool; 8],
        depth: usize,
        half: usize,
        start: usize,
        n: usize,
        partial: Pt,
        both_overall_signs: bool,
        legacy_u8: bool,
        adds: &mut u64,
    ) {
        if depth == half {
            let payload = pack(&indices[..half], &signs[..half]);
            for (t, point) in targets.iter().enumerate() {
                let sum = pt_add_counted(c, partial, *point, adds);
                match sum {
                    Some((sx, sy)) => out(Entry {
                        key: sx,
                        y: sy,
                        payload,
                        target: t as u32,
                    }),
                    None => out(Entry {
                        key: u64::MAX,
                        y: 0,
                        payload,
                        target: t as u32,
                    }),
                }
            }
            return;
        }
        for i in start..n {
            indices[depth] = if legacy_u8 { (i as u8) as u16 } else { i as u16 };
            for s in 0..2u64 {
                if depth == 0 && !both_overall_signs && s == 1 {
                    continue;
                }
                signs[depth] = s == 1;
                let term = Some(base[i]);
                let term = if s == 1 { term } else { pt_neg(c, term) };
                let next = pt_add_counted(c, partial, term, adds);
                recurse(
                    c, base, targets, out, indices, signs, depth + 1, half, i + 1, n, next,
                    both_overall_signs, legacy_u8, adds,
                );
            }
        }
    }
    recurse(
        c, base, targets, out, &mut indices, &mut signs, 0, half, 0, n, None, both_overall_signs,
        legacy_u8, adds,
    );
}

/// On-disk bucket store for one side of the join.
struct BucketWriter {
    buckets: usize,
    shift: u32,
    writers: Vec<BufWriter<File>>,
    bufs: Vec<Vec<u8>>,
    counts: Vec<u64>,
    bytes: u64,
    limit: usize,
}

impl BucketWriter {
    fn new(dir: &PathBuf, side: u8, buckets: usize) -> std::io::Result<Self> {
        fs::create_dir_all(dir)?;
        let shift = 64 - buckets.trailing_zeros();
        let mut writers = Vec::with_capacity(buckets);
        for b in 0..buckets {
            let f = File::create(BucketWriter::path(dir, side, b))?;
            writers.push(BufWriter::with_capacity(1 << 16, f));
        }
        Ok(BucketWriter {
            buckets,
            shift,
            writers,
            bufs: vec![Vec::with_capacity(1 << 20); buckets],
            counts: vec![0; buckets],
            bytes: 0,
            limit: 1 << 20,
        })
    }
    fn path(dir: &PathBuf, side: u8, b: usize) -> PathBuf {
        dir.join(format!("side{side}_{b:04}.bin"))
    }
    #[inline]
    fn bucket(&self, key: u64) -> usize {
        (key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> self.shift) as usize
    }
    #[inline]
    fn push(&mut self, e: &Entry) {
        let b = self.bucket(e.key);
        encode(e, &mut self.bufs[b]);
        self.counts[b] += 1;
        if self.bufs[b].len() >= self.limit {
            self.flush(b);
        }
    }
    fn flush(&mut self, b: usize) {
        if !self.bufs[b].is_empty() {
            self.bytes += self.bufs[b].len() as u64;
            let _ = self.writers[b].write_all(&self.bufs[b]);
            self.bufs[b].clear();
        }
    }
    fn finish(&mut self) {
        for b in 0..self.buckets {
            self.flush(b);
            let _ = self.writers[b].flush();
        }
    }
}

/// Read a whole A bucket into memory.
fn read_bucket(path: &PathBuf) -> std::io::Result<Vec<Entry>> {
    let bytes = fs::read(path)?;
    Ok(bytes
        .chunks_exact(RECORD)
        .map(decode)
        .collect())
}

/// Stream a B bucket in fixed-size chunks.
fn stream_bucket(path: &PathBuf, mut f: impl FnMut(&[Entry])) -> std::io::Result<()> {
    let file = File::open(path)?;
    let total = file.metadata()?.len() / RECORD as u64;
    let mut reader = BufReader::with_capacity(1 << 20, file);
    let chunk = 1usize << 20;
    let mut buf = vec![0u8; (chunk as usize) * RECORD];
    let mut done = 0u64;
    while done < total {
        let n = (chunk.min((total - done) as usize)) * RECORD;
        reader.read_exact(&mut buf[..n])?;
        let entries: Vec<Entry> = buf[..n].chunks_exact(RECORD).map(decode).collect();
        f(&entries);
        done += (n / RECORD) as u64;
    }
    Ok(())
}

/// Where the enumerated entries live until the join.
enum Store {
    Memory { a: Vec<Entry>, b: Vec<Entry> },
    Disk { a: BucketWriter, b: BucketWriter },
}

impl Store {
    fn push_a(&mut self, e: &Entry) {
        match self {
            Store::Memory { a, .. } => a.push(*e),
            Store::Disk { a, .. } => {
                if e.key != u64::MAX {
                    a.push(e)
                }
            }
        }
    }
    fn push_b(&mut self, e: &Entry) {
        match self {
            Store::Memory { b, .. } => b.push(*e),
            Store::Disk { b, .. } => {
                if e.key != u64::MAX {
                    b.push(e)
                }
            }
        }
    }
}

struct MemoryStats {
    list_a: usize,
    list_b: usize,
    max_bucket_entries: u64,
    max_bucket_a: u64,
    bucket_imbalance: f64,
    disk_bytes: u64,
}

#[derive(Clone, Copy, PartialEq)]
enum JoinMode {
    Memory,
    Stream,
}

struct Options {
    join: JoinMode,
    buckets: usize,
    bucket_dir: PathBuf,
    jmax: u64,
    legacy_u8: bool,
    batches: usize,
}

struct AttemptResult {
    acc: Acc,
    enum_adds: u64,
    target_adds: u64,
    mem: MemoryStats,
}

/// One harvest attempt at a fixed J: build the folded targets, enumerate
/// both lists once, join.
fn attempt(
    c: &ToyCurve,
    base: &[(u64, u64)],
    g: Pt,
    q_point: Pt,
    m: usize,
    j_count: u64,
    rng: &mut SplitMix,
    opts: &Options,
) -> std::io::Result<AttemptResult> {
    let half = m / 2;
    let r = c.order;
    let n = base.len();
    let mut target_adds: u64 = 0;
    let mut adds_local: u64 = 0;
    let mut targets_a: Vec<(u64, u64)> = Vec::with_capacity(j_count as usize);
    let mut targets_b: Vec<(u64, u64)> = Vec::with_capacity(j_count as usize);
    let mut points_a: Vec<Pt> = Vec::with_capacity(j_count as usize);
    let mut points_b: Vec<Pt> = Vec::with_capacity(j_count as usize);
    for _ in 0..j_count {
        let alpha = rng.below(r);
        let beta = rng.below(r);
        let pa = pt_add_counted(
            c,
            pt_mul_counted(c, alpha, g, &mut target_adds),
            pt_mul_counted(c, beta, q_point, &mut target_adds),
            &mut target_adds,
        );
        targets_a.push((alpha, beta));
        points_a.push(pa);
    }
    for _ in 0..j_count {
        let alpha = rng.below(r);
        let beta = rng.below(r);
        // S_B = B_sum - R_b: fold the NEGATED target.
        let pb = pt_neg(
            c,
            pt_add_counted(
                c,
                pt_mul_counted(c, alpha, g, &mut target_adds),
                pt_mul_counted(c, beta, q_point, &mut target_adds),
                &mut target_adds,
            ),
        );
        targets_b.push((alpha, beta));
        points_b.push(pb);
    }

    let mut store = match opts.join {
        JoinMode::Memory => Store::Memory {
            a: Vec::new(),
            b: Vec::new(),
        },
        JoinMode::Stream => Store::Disk {
            a: BucketWriter::new(&opts.bucket_dir, 0, opts.buckets)?,
            b: BucketWriter::new(&opts.bucket_dir, 1, opts.buckets)?,
        },
    };
    {
        let mut sink = |e: Entry| store.push_a(&e);
        enumerate(
            c,
            base,
            &points_a,
            &mut sink,
            half,
            n,
            false,
            opts.legacy_u8,
            &mut adds_local,
        );
    }
    {
        let mut sink = |e: Entry| store.push_b(&e);
        enumerate(
            c,
            base,
            &points_b,
            &mut sink,
            half,
            n,
            true,
            opts.legacy_u8,
            &mut adds_local,
        );
    }

    let ctx = Ctx {
        c,
        base,
        targets_a: &targets_a,
        targets_b: &targets_b,
        g,
        q_point,
        m,
        half,
    };
    let mut acc = Acc {
        matches: 0,
        identity_failures: 0,
        verify_adds: 0,
        patterns: HashMap::new(),
        relations: Vec::new(),
        clusters: HashMap::new(),
        col_raw: vec![0; n],
        col_eff: vec![0; n],
        class_matches: [0; 3],
    };
    let mem = match &mut store {
        Store::Memory { a, b } => {
            let list_a = a.len();
            let list_b = b.len();
            join_bucket(a, b.iter().copied(), &mut acc, &ctx);
            MemoryStats {
                list_a,
                list_b,
                max_bucket_entries: (list_a + list_b) as u64,
                max_bucket_a: list_a as u64,
                bucket_imbalance: 1.0,
                disk_bytes: 0,
            }
        }
        Store::Disk { a, b } => {
            a.finish();
            b.finish();
            let k = opts.buckets;
            let ca = a.counts.clone();
            let cb = b.counts.clone();
            let list_a: u64 = ca.iter().sum();
            let list_b: u64 = cb.iter().sum();
            let mut max_bucket_entries = 0u64;
            let mut max_bucket_a = 0u64;
            for i in 0..k {
                let ea = read_bucket(&BucketWriter::path(&opts.bucket_dir, 0, i))?;
                stream_bucket(&BucketWriter::path(&opts.bucket_dir, 1, i), |eb| {
                    join_bucket(&ea, eb.iter().copied(), &mut acc, &ctx)
                })?;
                max_bucket_entries = max_bucket_entries.max(ea.len() as u64 + cb[i as usize]);
                max_bucket_a = max_bucket_a.max(ea.len() as u64);
            }
            let mean_a = list_a as f64 / k as f64;
            let mean_b = list_b as f64 / k as f64;
            let disk_bytes = a.bytes + b.bytes;
            let _ = fs::remove_dir_all(&opts.bucket_dir);
            MemoryStats {
                list_a: list_a as usize,
                list_b: list_b as usize,
                max_bucket_entries,
                max_bucket_a,
                bucket_imbalance: (ca.iter().map(|&x| x as f64 / mean_a).fold(0.0, f64::max))
                    .max(cb.iter().map(|&x| x as f64 / mean_b).fold(0.0, f64::max)),
                disk_bytes,
            }
        }
    };
    Ok(AttemptResult {
        acc,
        enum_adds: adds_local,
        target_adds,
        mem,
    })
}

/// Multiplicity histogram: [[matches-per-pattern, number-of-patterns], ...]
fn mult_histogram(acc: &Acc, class: Option<usize>) -> Vec<(u32, u64)> {
    let mut hist: HashMap<u32, u64> = HashMap::new();
    for (count, cls) in acc.patterns.values() {
        if class.is_none() || class == Some(*cls as usize) {
            *hist.entry(*count).or_insert(0) += 1;
        }
    }
    let mut v: Vec<(u32, u64)> = hist.into_iter().collect();
    v.sort_unstable();
    v
}

fn covered(cols: &[u32]) -> usize {
    cols.iter().filter(|&&x| x > 0).count()
}

fn cluster_sq_sum(acc: &Acc) -> u128 {
    acc.clusters.values().map(|&w| (w as u128) * (w as u128)).sum()
}

/// Statistics of one attempt that do not depend on match order.
fn attempt_json(
    res: &AttemptResult,
    multiplier: u64,
    j_count: u64,
    p: u64,
    m: usize,
    n: usize,
) -> serde_json::Value {
    let acc = &res.acc;
    let matches = acc.matches as f64;
    let expected = 2.0 * res.mem.list_a as f64 * res.mem.list_b as f64 / p as f64;
    let patterns = acc.patterns.len();
    let full_p = acc
        .patterns
        .values()
        .filter(|(_, c)| *c == CLASS_FULL as u8)
        .count() as f64;
    serde_json::json!({
        "J_multiplier": multiplier,
        "J": j_count,
        "list_a": res.mem.list_a,
        "list_b": res.mem.list_b,
        "matches": acc.matches,
        "expected_matches": expected,
        "patterns": patterns,
        "columns_covered": covered(&acc.col_raw),
        "columns_covered_effective": covered(&acc.col_eff),
        "min_column_patterns": *acc.col_eff.iter().min().unwrap_or(&0),
        "identity_failures": acc.identity_failures,
        "split_multiplicity": if patterns > 0 { matches / patterns as f64 } else { f64::NAN },
        "split_multiplicity_full": if full_p > 0.0 { acc.class_matches[CLASS_FULL] as f64 / full_p } else { f64::NAN },
        "patterns_class": {
            "full": acc.patterns.values().filter(|(_, c)| *c == CLASS_FULL as u8).count(),
            "repeated": acc.patterns.values().filter(|(_, c)| *c == CLASS_REPEATED as u8).count(),
            "cancelled": acc.patterns.values().filter(|(_, c)| *c == CLASS_CANCELLED as u8).count(),
        },
        "matches_class": {
            "full": acc.class_matches[CLASS_FULL],
            "repeated": acc.class_matches[CLASS_REPEATED],
            "cancelled": acc.class_matches[CLASS_CANCELLED],
        },
        "mult_histogram": mult_histogram(acc, None),
        "mult_histogram_full": mult_histogram(acc, Some(CLASS_FULL)),
        "split_multiplicity_theory": split_multiplicity_theory(m),
        "shared_index_fraction_theory": shared_index_fraction_theory(n, m),
        "clusters": acc.clusters.len(),
        "cluster_sq_sum": cluster_sq_sum(acc) as u64,
        "enum_adds": res.enum_adds,
        "target_adds": res.target_adds,
        "verify_adds": acc.verify_adds,
        "max_bucket_entries": res.mem.max_bucket_entries,
        "max_bucket_a": res.mem.max_bucket_a,
        "bucket_imbalance": res.mem.bucket_imbalance,
        "disk_bytes": res.mem.disk_bytes,
        "peak_rss_bytes": peak_rss_bytes(),
    })
}

/// Run one harvest. Returns the measurement row.
fn harvest(c: &ToyCurve, m: usize, seed: u64, opts: &Options) -> serde_json::Value {
    let started = Instant::now();
    let mut rng = SplitMix(seed);
    let mut adds: u64 = 0;
    let r = c.order;
    let g = Some(c.generator);
    let half = m / 2;

    // Factor base: smallest x with a lift, until n points.
    let n = ((r as f64).powf(1.0 / m as f64).ceil() as usize).max(m);
    assert!(n < 0x8000, "factor base too large for the 15-bit payload pack");
    assert!(half <= 4, "payload pack holds at most 4 half-tuples");
    let mut base: Vec<(u64, u64)> = Vec::with_capacity(n);
    let mut x = 1u64;
    while base.len() < n {
        if let Some(point) = lift(c, x) {
            base.push(point);
        }
        x += 1;
    }

    // Planted instance.
    let secret = 1 + rng.below(r - 1);
    let q_point = pt_mul_counted(c, secret, g, &mut adds);

    // Attempt loop. Base J = r^{1/(2m)} predicts matches ~ 2^m J^2 >= n,
    // but distinct relations = matches / split multiplicity. Doubling J is a
    // slope-neutral constant, so retry with larger J until enough distinct
    // relations exist.
    let j_base = ((r as f64).powf(1.0 / (2.0 * m as f64)).ceil() as u64).max(1);
    let mut j_multiplier = 1u64;
    let mut attempts: Vec<serde_json::Value> = Vec::new();
    let mut batch_rows: Vec<serde_json::Value> = Vec::new();
    let mut final_attempt: Option<AttemptResult> = None;
    while j_multiplier <= opts.jmax {
        let j_count = j_base * j_multiplier;
        let res = attempt(c, &base, g, q_point, m, j_count, &mut rng, opts).unwrap();
        let row = attempt_json(&res, j_multiplier, j_count, c.p, m, n);
        let covered_raw = row["columns_covered"].as_u64().unwrap() as usize;
        let patterns = row["patterns"].as_u64().unwrap() as usize;
        let keep = (covered_raw >= n && patterns >= 2 * n + 8) || j_multiplier == opts.jmax;
        attempts.push(row);
        if keep {
            final_attempt = Some(res);
            break;
        }
        j_multiplier *= 2;
    }
    let final_attempt = final_attempt.unwrap();
    let last = attempts.last().unwrap().clone();
    let j_count = last["J"].as_u64().unwrap();
    let j_multiplier = j_count / j_base.max(1);
    let list_a_len = last["list_a"].as_u64().unwrap() as usize;
    let list_b_len = last["list_b"].as_u64().unwrap() as usize;
    let matches = last["matches"].as_u64().unwrap();
    let expected_matches = last["expected_matches"].as_f64().unwrap();
    let identity_failures = last["identity_failures"].as_u64().unwrap() as usize;
    let attempt_enum_adds = last["enum_adds"].as_u64().unwrap();
    let attempt_target_adds = last["target_adds"].as_u64().unwrap();
    let attempt_verify_adds = last["verify_adds"].as_u64().unwrap();
    let max_bucket_entries = last["max_bucket_entries"].as_u64().unwrap();
    let max_bucket_a = last["max_bucket_a"].as_u64().unwrap();
    let bucket_imbalance = last["bucket_imbalance"].as_f64().unwrap();
    let disk_bytes = last["disk_bytes"].as_u64().unwrap();
    let patterns = last["patterns"].as_u64().unwrap() as usize;
    let columns_covered = last["columns_covered"].as_u64().unwrap();
    let columns_covered_effective = last["columns_covered_effective"].as_u64().unwrap();
    let min_column_patterns = last["min_column_patterns"].as_u64().unwrap();
    let mult_hist = last["mult_histogram"].clone();
    let mult_hist_full = last["mult_histogram_full"].clone();
    // NaN (no patterns) round-trips through JSON as null; keep it NaN.
    let split_multiplicity = last["split_multiplicity"].as_f64().unwrap_or(f64::NAN);
    let split_multiplicity_full = last["split_multiplicity_full"].as_f64().unwrap_or(f64::NAN);
    let patterns_class = last["patterns_class"].clone();
    let matches_class = last["matches_class"].clone();
    let clusters = last["clusters"].as_u64().unwrap();
    let cluster_sq = last["cluster_sq_sum"].as_u64().unwrap();
    let relations = final_attempt.acc.relations;

    // Linear algebra over F_r: unknowns e_1..e_n, k. Online elimination:
    // each row is reduced by the existing pivot rows and either becomes a
    // new pivot (and is eliminated from the older pivot rows, keeping the
    // system reduced) or is dependent. With pivots in every column the
    // reduced row of column n reads k = rhs. Result is independent of row
    // order; cost O(rows * n + n^3) instead of O(rows * n^2).
    let unknowns = n + 1;
    let width = unknowns + 1;
    let mut pivots: Vec<(usize, Vec<u64>)> = Vec::new();
    let mut failures = String::new();
    let mut solved_k: Option<u64> = None;
    if relations.len() >= unknowns {
        for rel in &relations {
            let mut row = vec![0u64; width];
            for &(i, s) in &rel.terms {
                let col = i as usize;
                row[col] = addmod(row[col], if s { 1 } else { submod(0, 1, r) }, r);
            }
            // sum e-terms = alpha + beta k  =>  sum - beta k = alpha
            row[n] = submod(0, rel.beta % r, r);
            row[unknowns] = rel.alpha % r;
            for (pc, prow) in &pivots {
                let pc = *pc;
                let f = row[pc] % r;
                if f != 0 {
                    for j in pc..width {
                        row[j] = submod(row[j], mulmod(f, prow[j], r), r);
                    }
                }
            }
            let Some(pc) = (0..unknowns).find(|&j| row[j] != 0) else {
                continue;
            };
            let inv = invmod(row[pc], r);
            for v in row[pc..].iter_mut() {
                *v = mulmod(*v, inv, r);
            }
            // Keep the pivot rows in reduced form: the new pivot's column
            // may sit between existing pivot columns (a column skipped by the
            // early rows can be acquired later), so eliminate it from the
            // older pivot rows as well. With pivots in every column the row
            // of column n then reads k = rhs.
            for (_, qrow) in pivots.iter_mut() {
                let f = qrow[pc] % r;
                if f != 0 {
                    for j in pc..width {
                        qrow[j] = submod(qrow[j], mulmod(f, row[j], r), r);
                    }
                }
            }
            pivots.push((pc, row));
            if pivots.len() == unknowns {
                break;
            }
        }
        let rank = pivots.len();
        if rank == unknowns {
            let (_, krow) = pivots.iter().find(|&&(col, _)| col == n).unwrap();
            solved_k = Some(krow[unknowns] % r);
        } else {
            failures = format!("rank {rank} < {unknowns}");
        }
    } else if identity_failures > 0 && relations.len() < unknowns {
        failures = format!("{identity_failures} identity failures");
    } else {
        failures = format!("only {} relations for {unknowns} unknowns", relations.len());
    }
    let rank = pivots.len();

    // Final check: [k]P = Q.
    let mut recovered = false;
    if let Some(k) = solved_k {
        recovered = pt_mul_counted(c, k, g, &mut adds) == q_point && k == secret;
    }

    // Match-count dispersion: independent target batches at the final J.
    let mut batch_matches: Vec<f64> = Vec::new();
    if opts.batches > 1 {
        batch_matches.push(matches as f64);
        batch_rows.push(serde_json::json!({
            "batch": 0,
            "matches": matches,
            "patterns": patterns,
            "clusters": clusters,
            "cluster_sq_sum": cluster_sq,
            "identity_failures": identity_failures,
        }));
        for i in 1..opts.batches {
            let res = attempt(c, &base, g, q_point, m, j_count, &mut rng, opts).unwrap();
            batch_matches.push(res.acc.matches as f64);
            batch_rows.push(serde_json::json!({
                "batch": i,
                "matches": res.acc.matches,
                "patterns": res.acc.patterns.len(),
                "clusters": res.acc.clusters.len(),
                "cluster_sq_sum": cluster_sq_sum(&res.acc) as u64,
                "identity_failures": res.acc.identity_failures,
            }));
        }
    }
    let batches_json = if opts.batches > 1 {
        let nb = batch_matches.len() as f64;
        let mean = batch_matches.iter().sum::<f64>() / nb;
        let var = batch_matches.iter().map(|x| (x - mean) * (x - mean)).sum::<f64>() / (nb - 1.0);
        serde_json::json!({
            "count": batch_matches.len(),
            "mean": mean,
            "sd": var.sqrt(),
            "var_over_mean": var / mean,
            "iid_var_over_mean": expected_matches / mean,
            "rows": batch_rows,
        })
    } else {
        serde_json::Value::Null
    };

    let harvest_adds = attempt_enum_adds + attempt_target_adds;
    let total_adds = adds + attempt_enum_adds + attempt_target_adds + attempt_verify_adds;
    let bits = u64::BITS - c.p.leading_zeros();
    serde_json::json!({
        "bits": bits,
        "m": m,
        "p": c.p,
        "r": r,
        "n": n,
        "J": j_count,
        "J_multiplier": j_multiplier,
        "list_a": list_a_len,
        "list_b": list_b_len,
        "matches": matches,
        "expected_matches": expected_matches,
        "matches_sigma_iid": expected_matches.sqrt(),
        "match_z_iid": (matches as f64 - expected_matches) / expected_matches.sqrt(),
        "relations": patterns,
        "identity_failures": identity_failures,
        "adds": total_adds,
        "harvest_adds": harvest_adds,
        "enum_adds": attempt_enum_adds,
        "target_adds": attempt_target_adds,
        "verify_adds": attempt_verify_adds,
        "log2_adds": (total_adds as f64).log2(),
        "log2_harvest_adds": (harvest_adds as f64).log2(),
        "predicted_log2": (bits as f64) * (0.5 + 1.0 / (2.0 * m as f64)),
        "rho_log2": (r as f64).log2() / 2.0,
        "recovered": recovered,
        "secret": secret,
        "solved_k": solved_k,
        "failure": failures,
        "rank": rank,
        "unknowns": unknowns,
        // Multiplicity instrumentation (final attempt).
        "columns_covered": columns_covered,
        "columns_covered_effective": columns_covered_effective,
        "min_column_patterns": min_column_patterns,
        "mult_histogram": mult_hist,
        "mult_histogram_full": mult_hist_full,
        "split_multiplicity": split_multiplicity,
        "split_multiplicity_full": split_multiplicity_full,
        "split_multiplicity_theory": split_multiplicity_theory(m),
        "shared_index_fraction_theory": shared_index_fraction_theory(n, m),
        "patterns_class": patterns_class,
        "matches_class": matches_class,
        // Cluster-corrected dispersion.
        "clusters": clusters,
        "cluster_sq_sum": cluster_sq,
        "match_z_cluster": (matches as f64 - expected_matches) / (cluster_sq as f64).sqrt(),
        "batches": batches_json,
        // Memory / join.
        "join": if opts.join == JoinMode::Stream { "stream" } else { "inmem" },
        "buckets": if opts.join == JoinMode::Stream { opts.buckets } else { 1 },
        "legacy_u8_index": opts.legacy_u8,
        "total_entries": (list_a_len + list_b_len) as u64,
        "max_bucket_entries": max_bucket_entries,
        "max_bucket_a": max_bucket_a,
        "bucket_imbalance": bucket_imbalance,
        "disk_bytes": disk_bytes,
        "peak_rss_bytes": peak_rss_bytes(),
        "attempts": attempts,
        "seconds": started.elapsed().as_secs_f64(),
    })
}

fn usage() -> ! {
    eprintln!(
        "tensor-harvest --bits 16,20,24 --m 4,6 [--seeds 1,2,3] [--out rows.json]\n\
         \x20 [--join stream|inmem] [--buckets 64] [--bucket-dir PATH] [--jmax 32]\n\
         \x20 [--legacy-u8-index] [--batches 1]"
    );
    std::process::exit(1);
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut bits: Vec<u32> = Vec::new();
    let mut ms: Vec<usize> = Vec::new();
    let mut seeds: Vec<u64> = Vec::new();
    let mut out: Option<String> = None;
    let mut opts = Options {
        join: JoinMode::Stream,
        buckets: 64,
        bucket_dir: PathBuf::from(format!(
            "/Volumes/SSD990/llm/tmp/opencode/harvest-buckets-{}",
            std::process::id()
        )),
        jmax: 32,
        legacy_u8: false,
        batches: 1,
    };
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--bits" => {
                bits = args.get(i + 1).unwrap_or_else(|| usage()).split(',').filter_map(|v| v.parse().ok()).collect()
            }
            "--m" => {
                ms = args.get(i + 1).unwrap_or_else(|| usage()).split(',').filter_map(|v| v.parse().ok()).collect()
            }
            "--seeds" => {
                seeds = args.get(i + 1).unwrap_or_else(|| usage()).split(',').filter_map(|v| v.parse().ok()).collect()
            }
            "--out" => out = Some(args.get(i + 1).unwrap_or_else(|| usage()).clone()),
            "--join" => {
                opts.join = match args.get(i + 1).map(String::as_str) {
                    Some("stream") => JoinMode::Stream,
                    Some("inmem") => JoinMode::Memory,
                    _ => usage(),
                }
            }
            "--buckets" => {
                opts.buckets = args.get(i + 1).unwrap_or_else(|| usage()).parse().unwrap_or_else(|_| usage());
                assert!(opts.buckets.is_power_of_two() && opts.buckets >= 1 && opts.buckets <= 4096);
            }
            "--bucket-dir" => {
                opts.bucket_dir = PathBuf::from(args.get(i + 1).unwrap_or_else(|| usage()))
            }
            "--jmax" => {
                opts.jmax = args.get(i + 1).unwrap_or_else(|| usage()).parse().unwrap_or_else(|_| usage());
                assert!(opts.jmax.is_power_of_two());
            }
            "--legacy-u8-index" => {
                opts.legacy_u8 = true;
                i += 1;
                continue;
            }
            "--batches" => {
                opts.batches = args.get(i + 1).unwrap_or_else(|| usage()).parse().unwrap_or_else(|_| usage());
                assert!(opts.batches >= 1);
            }
            _ => usage(),
        }
        i += 2;
    }
    if bits.is_empty() || ms.is_empty() {
        usage();
    }
    if seeds.is_empty() {
        seeds = vec![1];
    }
    let mut rows = Vec::new();
    for &b in &bits {
        for &m in &ms {
            for &seed in &seeds {
                let mut rng = SplitMix(seed ^ (u64::from(b) << 32) ^ ((m as u64) << 16));
                let curve = find_curve(b, &mut rng);
                let row = harvest(&curve, m, seed ^ 0x9E37, &opts);
                println!("{row}");
                rows.push(row);
            }
        }
    }
    if let Some(path) = out {
        std::fs::write(&path, serde_json::to_string_pretty(&rows).unwrap() + "\n").unwrap();
    }
    // Slope fit per m (log2 harvest adds vs b, recovered runs only).
    for &m in &ms {
        let pts: Vec<(f64, f64)> = rows
            .iter()
            .filter(|r| r["m"].as_u64() == Some(m as u64) && r["recovered"].as_bool().unwrap_or(false))
            .map(|r| (r["bits"].as_u64().unwrap() as f64, r["log2_harvest_adds"].as_f64().unwrap()))
            .collect();
        if pts.len() >= 2 {
            let nb = pts.len() as f64;
            let sx: f64 = pts.iter().map(|p| p.0).sum();
            let sy: f64 = pts.iter().map(|p| p.1).sum();
            let sxx: f64 = pts.iter().map(|p| p.0 * p.0).sum();
            let sxy: f64 = pts.iter().map(|p| p.0 * p.1).sum();
            let slope = (nb * sxy - sx * sy) / (nb * sxx - sx * sx);
            println!(
                "m={}: fitted slope {:.4} (predicted {:.4}), points {}",
                m,
                slope,
                0.5 + 1.0 / (2.0 * m as f64),
                nb
            );
        }
    }
    // Pooled match-count dispersion (iid sigma), recovered runs only.
    let (mut dev, mut var) = (0.0f64, 0.0f64);
    let (mut cdev, mut cvar) = (0.0f64, 0.0f64);
    let mut used = 0usize;
    for r in rows.iter().filter(|r| r["recovered"].as_bool().unwrap_or(false)) {
        let e = r["expected_matches"].as_f64().unwrap();
        let o = r["matches"].as_f64().unwrap();
        dev += o - e;
        var += e;
        cdev += o - e;
        cvar += r["cluster_sq_sum"].as_f64().unwrap();
        used += 1;
    }
    if used > 0 {
        println!(
            "pooled over {used} recovered runs: matches - iid = {dev:+.0} (z_iid {:+.2}, z_cluster {:+.2}); ratio {:+.4}",
            cdev / var.sqrt(),
            cdev / cvar.sqrt(),
            dev / var
        );
    }
}
