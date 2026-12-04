//! X2 — batched two-list relation harvest: the amortized generic benchmark
//! for prime-field ECDLP index calculus (campaign NEXT.md item 2).
//!
//! Implements the targeted two-list harvest of the delphi batch (a3 x3):
//! factor base FB = small-x points, |FB| = n = r^{1/m}; J = r^{1/(2m)}
//! random targets folded into list A; hash-join on x-coordinates against
//! list B; each x-collision yields one m-term relation with a known
//! right-hand side; sparse-free Gaussian elimination over F_r on the
//! (e_1..e_n, k) system; the recovered k is checked against the planted
//! discrete log. The scored metric is the count of group additions (the
//! generic model's q). Predicted exponent: total = r^{1/2 + 1/(2m)},
//! i.e. log2(adds) = (1/2 + 1/(2m)) b + O(1); per-relation amortized
//! r^{1/2 - 1/(2m)}.
//!
//! Kill criteria (NEXT.md / a3): fitted slope outside (1/2 + 1/(2m)) ± 0.03,
//! or match count deviating from 2|A||B|/p beyond 3 sigma.

use std::collections::HashMap;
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
// The harvest.
// ---------------------------------------------------------------------------

/// One enumerated half-tuple: the packed (index, sign) pattern and its sum.
#[derive(Clone, Copy)]
struct Entry {
    key: u64,     // x-coordinate of the half-sum (plus the folded target)
    y: u64,       // y-coordinate, for sign resolution
    payload: u64, // packed indices and signs
    target: u32,  // which folded target index (list A) / target (list B)
}

fn pack(indices: &[u8], signs: &[bool]) -> u64 {
    let mut v = 0u64;
    for (&i, &s) in indices.iter().zip(signs) {
        v = (v << 16) | (i as u64) | if s { 0x8000 } else { 0 };
    }
    v
}
fn unpack(mut payload: u64, count: usize) -> Vec<(u8, bool)> {
    let mut out = Vec::with_capacity(count);
    for _ in 0..count {
        let word = payload & 0xffff;
        out.push(((word & 0x7fff) as u8, word & 0x8000 != 0));
        payload >>= 16;
    }
    out.reverse();
    out
}

struct Relation {
    terms: Vec<(u8, bool)>, // FB index, sign
    // RHS = alpha_p P + beta_p Q (known).
    alpha: u64,
    beta: u64,
}

/// One harvest attempt's outcome (J may have been scaled up).
struct Attempt {
    j_count: u64,
    list_a: usize,
    list_b: usize,
    matches: u64,
    expected_matches: f64,
    relations: Vec<Relation>,
    identity_failures: usize,
    enum_adds: u64,
    target_adds: u64,
    verify_adds: u64,
}

/// Run one harvest. Returns the measurement row.
fn harvest(c: &ToyCurve, m: usize, seed: u64) -> serde_json::Value {
    let started = Instant::now();
    let mut rng = SplitMix(seed);
    let mut adds: u64 = 0;
    let r = c.order;
    let g = Some(c.generator);
    let half = m / 2;

    // Factor base: smallest x with a lift, until n points.
    let n = ((r as f64).powf(1.0 / m as f64).ceil() as usize).max(m);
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
    // but distinct relations = matches / split multiplicity (~c_m: each true
    // m-term relation matches through several A/B half-splits of the same
    // index multiset). Doubling J is a slope-neutral constant, so retry with
    // larger J until enough distinct relations exist.
    let j_base = ((r as f64).powf(1.0 / (2.0 * m as f64)).ceil() as u64).max(1);
    let mut j_multiplier = 1u64;
    let mut attempt = Attempt {
        j_count: j_base,
        list_a: 0,
        list_b: 0,
        matches: 0,
        expected_matches: 0.0,
        relations: Vec::new(),
        identity_failures: 0,
        enum_adds: 0,
        target_adds: 0,
        verify_adds: 0,
    };
    while j_multiplier <= 32 {
        let j_count = j_base * j_multiplier;
        let mut adds_local: u64 = 0;
        let mut target_adds: u64 = 0;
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

        // Enumerate signed half-tuples by recursion over positions, carrying
        // the partial sum (one addition per node). List A: overall sign fixed
        // by the first term; list B: both overall signs.
        let mut list_a: Vec<Entry> = Vec::new();
        let mut list_b: Vec<Entry> = Vec::new();
        let mut indices = [0u8; 8];
        let mut signs = [false; 8];

        fn recurse(
            c: &ToyCurve,
            base: &[(u64, u64)],
            targets: &[Pt],
            out: &mut Vec<Entry>,
            indices: &mut [u8; 8],
            signs: &mut [bool; 8],
            depth: usize,
            half: usize,
            start: usize,
            n: usize,
            partial: Pt,
            both_overall_signs: bool,
            adds: &mut u64,
        ) {
            if depth == half {
                for (t, point) in targets.iter().enumerate() {
                    let sum = pt_add_counted(c, partial, *point, adds);
                    match sum {
                        Some((sx, sy)) => out.push(Entry {
                            key: sx,
                            y: sy,
                            payload: pack(&indices[..half], &signs[..half]),
                            target: t as u32,
                        }),
                        None => out.push(Entry {
                            key: u64::MAX,
                            y: 0,
                            payload: pack(&indices[..half], &signs[..half]),
                            target: t as u32,
                        }),
                    }
                }
                return;
            }
            for i in start..n {
                indices[depth] = i as u8;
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
                        both_overall_signs, adds,
                    );
                }
            }
        }

        recurse(
            c, &base, &points_a, &mut list_a, &mut indices, &mut signs, 0, half, 0, n, None,
            false, &mut adds_local,
        );
        recurse(
            c, &base, &points_b, &mut list_b, &mut indices, &mut signs, 0, half, 0, n, None,
            true, &mut adds_local,
        );

        // Hash-join on x-keys.
        let mut table: HashMap<u64, Vec<usize>> = HashMap::new();
        for (idx, entry) in list_a.iter().enumerate() {
            if entry.key != u64::MAX {
                table.entry(entry.key).or_default().push(idx);
            }
        }
        let mut matches: u64 = 0;
        let mut raw: Vec<Relation> = Vec::new();
        for entry in &list_b {
            if entry.key == u64::MAX {
                continue;
            }
            if let Some(bucket) = table.get(&entry.key) {
                for &a_idx in bucket {
                    let a = &list_a[a_idx];
                    // x(a) = x(b): a = +/- b. Resolve with one y comparison.
                    let epsilon = if a.y == entry.y { 1i64 } else { -1i64 };
                    let mut terms: Vec<(u8, bool)> =
                        unpack(a.payload, half).into_iter().collect();
                    let b_terms = unpack(entry.payload, half);
                    for &(i, s) in &b_terms {
                        // A + R_a = eps (B - R_b):
                        //  eps=+1: A - B = -R_a - R_b
                        //  eps=-1: A + B = R_b - R_a
                        terms.push((i, s != (epsilon == 1)));
                    }
                    let (alpha, beta) = targets_a[a.target as usize];
                    let (alpha2, beta2) = targets_b[entry.target as usize];
                    let (rhs_alpha, rhs_beta) = if epsilon == 1 {
                        (
                            submod(0, addmod(alpha, alpha2, r), r),
                            submod(0, addmod(beta, beta2, r), r),
                        )
                    } else {
                        (submod(alpha2, alpha, r), submod(beta2, beta, r))
                    };
                    matches += 1;
                    raw.push(Relation {
                        terms,
                        alpha: rhs_alpha,
                        beta: rhs_beta,
                    });
                }
            }
        }

        // Curve identity check on every match; dedupe exact rows (same terms
        // and same targets). Rows sharing terms with different targets stay:
        // they are independent (pure-k differences).
        let mut identity_failures = 0usize;
        let mut seen: std::collections::HashSet<Vec<(u8, bool)>> =
            std::collections::HashSet::new();
        let mut distinct: Vec<Relation> = Vec::new();
        let mut verify_adds: u64 = 0;
        for rel in &raw {
            let mut sum: Pt = None;
            for &(i, s) in &rel.terms {
                let term = Some(base[i as usize]);
                let term = if s { term } else { pt_neg(c, term) };
                sum = pt_add_counted(c, sum, term, &mut verify_adds);
            }
            let rhs_point = pt_add_counted(
                c,
                pt_mul_counted(c, rel.alpha, g, &mut verify_adds),
                pt_mul_counted(c, rel.beta, q_point, &mut verify_adds),
                &mut verify_adds,
            );
            if sum != rhs_point {
                identity_failures += 1;
                continue;
            }
            // Rows sharing the terms vector span at most 3 dimensions
            // (one for the terms, two for the (k, constant) affine part), so
            // the useful rank comes from distinct term patterns: dedupe on
            // terms alone and demand a large margin of patterns.
            let mut pattern = rel.terms.clone();
            pattern.sort_unstable();
            if seen.insert(pattern) {
                distinct.push(Relation {
                    terms: rel.terms.clone(),
                    alpha: rel.alpha,
                    beta: rel.beta,
                });
            }
        }
        attempt = Attempt {
            j_count,
            list_a: list_a.len(),
            list_b: list_b.len(),
            matches,
            expected_matches: 2.0 * list_a.len() as f64 * list_b.len() as f64 / c.p as f64,
            relations: distinct,
            identity_failures,
            enum_adds: adds_local,
            target_adds,
            verify_adds,
        };
        // Break when every FB column is covered and there is row margin.
        let covered: std::collections::HashSet<u8> = attempt
            .relations
            .iter()
            .flat_map(|rel| rel.terms.iter().map(|&(i, _)| i))
            .collect();
        if (covered.len() >= n && attempt.relations.len() >= 2 * n + 8) || j_multiplier == 32 {
            break;
        }
        j_multiplier *= 2;
    }
    let Attempt {
        j_count,
        list_a: list_a_len,
        list_b: list_b_len,
        matches,
        expected_matches,
        relations,
        identity_failures,
        enum_adds: attempt_enum_adds,
        target_adds: attempt_target_adds,
        verify_adds: attempt_verify_adds,
    } = attempt;

    // Linear algebra over F_r: unknowns e_1..e_n, k.
    let unknowns = n + 1;
    let mut failures = String::new();
    let mut solved_k: Option<u64> = None;
    if relations.len() >= unknowns {
        let mut mat: Vec<Vec<u64>> = relations
            .iter()
            .map(|rel| {
                let mut row = vec![0u64; unknowns + 1];
                for &(i, s) in &rel.terms {
                    let col = i as usize;
                    row[col] = addmod(
                        row[col],
                        if s { 1 } else { submod(0, 1, r) },
                        r,
                    );
                }
                // sum e-terms = alpha + beta k  =>  sum - beta k = alpha
                row[n] = submod(0, rel.beta % r, r);
                row[unknowns] = rel.alpha % r;
                row
            })
            .collect();
        // Gaussian elimination mod r.
        let mut rank = 0usize;
        for col in 0..unknowns {
            let pivot = (rank..mat.len()).find(|&row_i| mat[row_i][col] % r != 0);
            let Some(pivot) = pivot else { continue };
            mat.swap(rank, pivot);
            let inv = invmod(mat[rank][col] % r, r);
            for value in mat[rank].iter_mut() {
                *value = mulmod(*value % r, inv, r);
            }
            for row_i in 0..mat.len() {
                if row_i != rank && mat[row_i][col] % r != 0 {
                    let factor = mat[row_i][col] % r;
                    let pivot_row = mat[rank].clone();
                    for (j, value) in mat[row_i].iter_mut().enumerate() {
                        *value = submod(*value % r, mulmod(factor, pivot_row[j], r), r);
                    }
                }
            }
            rank += 1;
            if rank == mat.len() {
                break;
            }
        }
        if rank == unknowns {
            solved_k = Some(mat[unknowns - 1][unknowns] % r);
        } else {
            failures = format!("rank {rank} < {unknowns}");
        }
    } else if identity_failures > 0 && relations.len() < unknowns {
        failures = format!("{identity_failures} identity failures");
    } else {
        failures = format!("only {} relations for {unknowns} unknowns", relations.len());
    }

    // Final check: [k]P = Q.
    let mut recovered = false;
    if let Some(k) = solved_k {
        recovered = pt_mul_counted(c, k, g, &mut adds) == q_point && k == secret;
    }

    let harvest_adds = attempt_enum_adds + attempt_target_adds;
    let total_adds = adds + attempt_enum_adds + attempt_target_adds + attempt_verify_adds;
    serde_json::json!({
        "bits": u64::BITS - c.p.leading_zeros(),
        "m": m,
        "p": c.p,
        "r": r,
        "n": n,
        "J": j_count,
        "J_multiplier": j_count / j_base.max(1),
        "list_a": list_a_len,
        "list_b": list_b_len,
        "matches": matches,
        "expected_matches": expected_matches,
        "relations": relations.len(),
        "identity_failures": identity_failures,
        "adds": total_adds,
        "harvest_adds": harvest_adds,
        "enum_adds": attempt_enum_adds,
        "target_adds": attempt_target_adds,
        "verify_adds": attempt_verify_adds,
        "log2_adds": (total_adds as f64).log2(),
        "log2_harvest_adds": (harvest_adds as f64).log2(),
        "predicted_log2": ((u64::BITS - c.p.leading_zeros()) as f64) * (0.5 + 1.0 / (2.0 * m as f64)),
        "rho_log2": (r as f64).log2() / 2.0,
        "recovered": recovered,
        "secret": secret,
        "failure": failures,
        "seconds": started.elapsed().as_secs_f64(),
    })
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut bits: Vec<u32> = Vec::new();
    let mut ms: Vec<usize> = Vec::new();
    let mut seeds: Vec<u64> = Vec::new();
    let mut out: Option<String> = None;
    let mut i = 0;
    while i < args.len() {
        match args[i].as_str() {
            "--bits" => {
                bits = args[i + 1].split(',').filter_map(|v| v.parse().ok()).collect()
            }
            "--m" => ms = args[i + 1].split(',').filter_map(|v| v.parse().ok()).collect(),
            "--seeds" => {
                seeds = args[i + 1].split(',').filter_map(|v| v.parse().ok()).collect()
            }
            "--out" => out = Some(args[i + 1].clone()),
            other => {
                eprintln!("unknown option {other}");
                std::process::exit(1);
            }
        }
        i += 2;
    }
    if bits.is_empty() || ms.is_empty() {
        eprintln!("tensor-harvest --bits 16,20,24 --m 4,6 [--seeds 1,2,3] [--out rows.json]");
        std::process::exit(1);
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
                let n = ((curve.order as f64).powf(1.0 / m as f64).ceil() as usize).max(m);
                let row = harvest(&curve, m, seed ^ 0x9E37);
                println!("{row}");
                rows.push(row);
            }
        }
    }
    if let Some(path) = out {
        std::fs::write(&path, serde_json::to_string_pretty(&rows).unwrap() + "\n").unwrap();
    }
    // Slope fit per m.
    for &m in &ms {
        let pts: Vec<(f64, f64)> = rows
            .iter()
            .filter(|r| r["m"].as_u64() == Some(m as u64) && r["recovered"].as_bool().unwrap_or(false))
            .map(|r| {
                (
                    r["bits"].as_u64().unwrap() as f64,
                    r["log2_harvest_adds"].as_f64().unwrap(),
                )
            })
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
}
