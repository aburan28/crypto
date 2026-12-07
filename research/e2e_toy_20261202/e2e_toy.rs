// End-to-end toy ECDLP: input a prime-order curve from stdin as
//   bits p a b r gx gy k
// then run index calculus with the small-x factor base: MITM relation
// collection, DSU connectivity, spanning-tree dlogs as alpha + beta*k, solve
// k from one extra relation, verify every dlog and k.
use std::collections::{HashMap, VecDeque};
use std::io::{self, BufRead};

type P = Option<(u64, u64)>;

fn addm(a: u64, b: u64, p: u64) -> u64 { let s = a as u128 + b as u128; (s % p as u128) as u64 }
fn subm(a: u64, b: u64, p: u64) -> u64 { addm(a, p - b % p, p) }
fn mulm(a: u64, b: u64, p: u64) -> u64 { ((a as u128 * b as u128) % p as u128) as u64 }
fn powm(mut a: u64, mut e: u64, p: u64) -> u64 { let mut r = 1u64 % p; a %= p; while e > 0 { if e & 1 == 1 { r = mulm(r, a, p); } a = mulm(a, a, p); e >>= 1; } r }
fn invm(a: u64, p: u64) -> u64 { powm(a, p - 2, p) }
fn neg(q: &P, p: u64) -> P { q.map(|(x, y)| (x, (p - y) % p)) }
fn padd(u: &P, v: &P, a: u64, p: u64) -> P {
    match (u, v) {
        (None, _) => *v, (_, None) => *u,
        (Some((x1, y1)), Some((x2, y2))) => {
            if *x1 == *x2 && addm(*y1, *y2, p) == 0 { return None; }
            let lam = if *x1 == *x2 && *y1 == *y2 {
                    let num = addm(mulm(3, mulm(*x1, *x1, p), p), a, p);
                    mulm(num, invm(addm(mulm(2, *y1, p), 0, p), p), p)
                } else {
                    let num = subm(*y2, *y1, p);
                    mulm(num, invm(subm(*x2, *x1, p), p), p)
                };
            let x3 = subm(subm(mulm(lam, lam, p), *x1, p), *x2, p);
            let y3 = subm(mulm(lam, subm(*x1, x3, p), p), *y1, p);
            Some((x3, y3))
        }
    }
}
fn pmul(mut k: u64, pt: &P, a: u64, p: u64) -> P { let mut r: P = None; let mut q = *pt; while k > 0 { if k & 1 == 1 { r = padd(&r, &q, a, p); } q = padd(&q, &q, a, p); k >>= 1; } r }
fn pack(q: &P) -> u128 { match q { Some((x, y)) => ((*x as u128) << 64) | (*y as u128), None => u128::MAX } }
fn is_square(v: u64, p: u64) -> bool { v == 0 || powm(v, (p - 1) / 2, p) == 1 }

fn main() {
    let stdin = io::stdin();
    for line in stdin.lock().lines() {
        let line = line.unwrap();
        let t: Vec<String> = line.split_whitespace().map(|s| s.to_string()).collect();
        if t.len() != 8 { eprintln!("need: bits p a b r gx gy k"); continue; }
        let bits: u32 = t[0].parse().unwrap();
        let p: u64 = t[1].parse().unwrap();
        let a: u64 = t[2].parse().unwrap();
        let bb: u64 = t[3].parse().unwrap();
        let r: u64 = t[4].parse().unwrap();
        let gx: u64 = t[5].parse().unwrap();
        let gy: u64 = t[6].parse().unwrap();
        let k: u64 = t[7].parse().unwrap();
        let g: P = Some((gx, gy));
        let q: P = pmul(k, &g, a, p);
        let bnd = 1u64 << (bits / 2);
        // factor base
        let mut fb: Vec<P> = Vec::new();
        for x in 0..bnd {
            let v = addm(addm(mulm(mulm(x, x, p), x, p), mulm(a, x, p), p), bb, p);
            if v == 0 { fb.push(Some((x, 0))); }
            else if is_square(v, p) {
                let y = powm(v, (p + 1) / 4, p);
                fb.push(Some((x, y))); fb.push(Some((x, (p - y) % p)));
            }
        }
        let n = fb.len();
        let mut table: HashMap<u128, usize> = HashMap::new();
        for (i, q) in fb.iter().enumerate() { table.insert(pack(q), i); }
        // DSU
        let mut parent: Vec<usize> = (0..n).collect();
        fn find(par: &mut Vec<usize>, x: usize) -> usize { if par[x] != x { let r = find(par, par[x]); par[x] = r; } par[x] }
        // relations as (i, j, u, v)
        let mut rels: Vec<(usize, usize, u64, u64)> = Vec::new();
        let mut comps = n;
        let mut seed: u64 = 0x9e3779b97f4a7c15;
        let mut next = || { seed ^= seed << 13; seed ^= seed >> 7; seed ^= seed << 17; seed };
        let t0 = std::time::Instant::now();
        let max_tries = 40u64 * n as u64;
        let mut tries = 0u64;
        while comps > 1 && tries < max_tries {
            tries += 1;
            let u = next() % r; let v = next() % r;
            let rr = padd(&pmul(u, &g, a, p), &pmul(v, &q, a, p), a, p);
            if rr.is_none() { continue; }
            let mut hit: Option<(usize, usize)> = None;
            for (j, p2) in fb.iter().enumerate() {
                let p1 = padd(&rr, &neg(p2, p), a, p);
                if let Some(&i) = table.get(&pack(&p1)) { hit = Some((i, j)); break; }
            }
            if let Some((i, j)) = hit {
                rels.push((i, j, u, v));
                let (ri, rj) = (find(&mut parent, i), find(&mut parent, j));
                if ri != rj { parent[ri] = rj; comps -= 1; }
            }
        }
        let collect = t0.elapsed().as_secs_f64();
        if comps > 1 { println!("bits={bits} FAIL disconnected comps={comps} n={n} rels={}", rels.len()); continue; }
        // spanning tree over the relation graph, carrying tree parity chi.
        // d_i = alpha_i + beta_i*k + c*chi_i  (c is the parity gauge).
        let mut adj: Vec<Vec<(usize, u64, u64)>> = vec![Vec::new(); n];
        for &(i, j, u, v) in &rels { adj[i].push((j, u, v)); adj[j].push((i, u, v)); }
        let mut alpha = vec![0u64; n]; let mut beta = vec![0u64; n];
        let mut chi = vec![0i64; n];
        let mut seen = vec![false; n];
        let mut queue = VecDeque::new();
        seen[0] = true; chi[0] = 1; queue.push_back(0);
        while let Some(i) = queue.pop_front() {
            for &(j, u, v) in &adj[i] {
                if !seen[j] {
                    seen[j] = true;
                    alpha[j] = subm(u, alpha[i], r);
                    beta[j] = subm(v, beta[i], r);
                    chi[j] = -chi[i];
                    queue.push_back(j);
                }
            }
        }
        // two equations: (chi_i+chi_j) c + (beta_i+beta_j-v) k = u - alpha_i - alpha_j
        let mut eqs: Vec<(u64, u64, u64)> = Vec::new();
        for &(i, j, u, v) in &rels {
            let cc = (chi[i] + chi[j]).rem_euclid(r as i64) as u64;
            let ck = subm(addm(beta[i], beta[j], r), v, r);
            let rh = subm(subm(u, alpha[i], r), alpha[j], r);
            if cc != 0 || ck != 0 { eqs.push((cc % r, ck, rh)); }
            if eqs.len() >= 8 { break; }
        }
        let mut ck_sol: Option<(u64, u64)> = None;
        'outer: for i in 0..eqs.len() {
            for j in i+1..eqs.len() {
                let (c1, k1, r1) = eqs[i];
                let (c2, k2, r2) = eqs[j];
                let det = subm(mulm(c1, k2, r), mulm(c2, k1, r), r);
                if det == 0 { continue; }
                let dinv = invm(det, r);
                let c = mulm(subm(mulm(r1, k2, r), mulm(r2, k1, r), r), dinv, r);
                let kk = mulm(subm(mulm(c1, r2, r), mulm(c2, r1, r), r), dinv, r);
                ck_sol = Some((c, kk));
                break 'outer;
            }
        }
        let (c_g, kk) = match ck_sol { Some(x) => x, None => { println!("bits={bits} FAIL no 2x2 solve"); continue; } };
        let k_ok = pmul(kk, &g, a, p) == q && kk == k % r;
        let mut bad = 0usize; let mut first_bad: Option<(usize, u64, u64, i64)> = None;
        for i in 0..n {
            let d = {
                let base = addm(alpha[i], mulm(beta[i], kk, r), r);
                if chi[i] == 1 { addm(base, c_g, r) } else { subm(base, c_g, r) }
            };
            if pmul(d, &g, a, p) != fb[i] { bad += 1; if first_bad.is_none() { first_bad = Some((i, d, c_g, chi[i])); } }
        }
        println!("bits={bits} p={p} r={r} |FB|={n} rels={} tries={tries} collect={collect:.1}s k_ok={k_ok} bad_dlogs={bad} first_bad={first_bad:?}", rels.len());
    }
}
