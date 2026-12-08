"""quadtab: the quadratic factors of G = Im(B^2 h) read from an incidence table over F_{p^2}.

Active only with QUADTAB=1. For m = 9 (B = x + b0 + b1 t, b1 != 0) a point x = x0 + x1 s of F_{p^2} \\ F_p
(s^2 = w) is a root of G exactly when U = x + b0 = nu*b1 for a root nu of nu^2 h1(x) + 2 nu h0(x) + w h1(x).
Since b0, b1 lie in F_p, each (x, nu) fixes b1 = x1 / nu1 and b0 = nu0*b1 - x0: one B. So the irreducible
quadratic factors (X - x)(X - conj x) of every G are one table, built once per process by forward
differences in x0 for each x1 in 1..(p-1)/2 and charged then (products and additions through mm/am/sm,
two words per table read and per store).

lines_for_b_hint then factors with the quadratics known (FpRing::factor_lazy_quads):
- their product is the distinct-degree group of degree 2 that the gcd with x^{p^2} - x would find;
- what is left has no factor of degree 1 or 2, so of degree 3, 4 or 5 it is irreducible and needs no
  Frobenius; of degree 6 to 8 the Frobenius is taken modulo it (degree n - 2q instead of n);
- the degree-2 group, when it must be split, is split by edf_quads, which draws exactly the random
  polynomials edf_frob draws and decides each split from Tr(r mod q) (t mod q is that trace), so the
  factors, their order and the RNG state are the same as edf_frob's.
Every factor list, and so every line, is the same as without the flag. QUADTAB_CHECK=1 (development only)
also runs factor_lazy_hint on a clone of the RNG and asserts that the factors and the RNG state agree.
Usage: python3 -I patch_quadtab.py <mini23 dir>
"""
import sys

path = sys.argv[1] + "/src/cryptanalysis/jv_sieve.rs"
s = open(path).read()


def sub(old, new):
    global s
    assert s.count(old) == 1, old
    s = s.replace(old, new)


sub(
    "impl FpRing {\n",
    r'''/// quadtab: QUADTAB=1, read once per process.
fn quadtab() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("QUADTAB").as_deref() == Ok("1"))
}
/// quadtab: QUADTAB_CHECK=1 (development only), read once per process.
fn quadtab_check() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("QUADTAB_CHECK").as_deref() == Ok("1"))
}
/// quadtab: the irreducible quadratic factors `X² + c1·X + c0` of every `G = Im(B²h)`,
/// `B = x + b0 + b1·t`, `b1 ≠ 0`, as `[c0, c1]`, indexed by `b1·p + b0`.
pub struct QuadIndex {
    pub p: u64,
    pub h0: FpPoly,
    pub h1: FpPoly,
    pub off: Vec<u32>,
    pub ent: Vec<[u64; 2]>,
}
/// quadtab: build the table (`None` when some `x ∈ F_{p²}` is a root of both `h0` and `h1`).
pub fn quad_index(setup: &SieveSetup) -> Option<QuadIndex> {
    let p = setup.p;
    let w = setup.w % p;
    if setup.h1.is_empty() {
        return None;
    }
    let th = invtab_half(p);
    let rd = |t: &[u64], y: u64| -> u64 {
        super::jv_bitops::words(2);
        t[y as usize]
    };
    let half = (p + 1) / 2;
    let winv = setup.winv % p;
    let deg = setup.h0.len().max(setup.h1.len()).max(1) - 1;
    // F_{p^2} values of a polynomial over F_p at x = x0 + x1 s (s² = w), Horner
    let eval = |f: &FpPoly, x0: u64, x1: u64, wx1: u64| -> (u64, u64) {
        let (mut a0, mut a1) = (0u64, 0u64);
        for &c in f.iter().rev() {
            let n0 = am(mm(a0, x0, p), mm(a1, wx1, p), p);
            let n1 = am(mm(a0, x1, p), mm(a1, x0, p), p);
            a0 = am(n0, c, p);
            a1 = n1;
        }
        (a0, a1)
    };
    // forward-difference table in x0 (degree `deg`) from the values at x0 = 0..=deg
    let fd = |f: &FpPoly, x1: u64, wx1: u64| -> Vec<(u64, u64)> {
        let mut v: Vec<(u64, u64)> = (0..=deg as u64).map(|x0| eval(f, x0 % p, x1, wx1)).collect();
        for k in 1..=deg {
            for j in (k..=deg).rev() {
                v[j] = (sm(v[j].0, v[j - 1].0, p), sm(v[j].1, v[j - 1].1, p));
            }
        }
        v
    };
    let step = |v: &mut Vec<(u64, u64)>| {
        for k in 0..deg {
            v[k] = (am(v[k].0, v[k + 1].0, p), am(v[k].1, v[k + 1].1, p));
        }
    };
    let inv = |y: u64| -> u64 {
        let t = rd(&th[..], y);
        am(t, t, p)
    };
    let mut ent: Vec<(u32, u64, u64)> = Vec::new();
    for x1 in 1..=(p - 1) / 2 {
        let wx1 = mm(w, x1, p);
        let wx1sq = mm(wx1, x1, p);
        let mut f0 = fd(&setup.h0, x1, wx1);
        let mut f1 = fd(&setup.h1, x1, wx1);
        for x0 in 0..p {
            if x0 > 0 {
                step(&mut f0);
                step(&mut f1);
            }
            let (a0, a1) = f0[0];
            let (c0, c1) = f1[0];
            if c0 == 0 && c1 == 0 {
                if a0 == 0 && a1 == 0 {
                    return None;
                }
                continue;
            }
            // Δ = h0² − w·h1² = (h0 − s·h1)(h0 + s·h1), s·h1 = w·c1 + c0·s
            let sc0 = mm(w, c1, p);
            let (l0, l1) = (sm(a0, sc0, p), sm(a1, c0, p));
            let (r0, r1) = (am(a0, sc0, p), am(a1, c0, p));
            let d0 = am(mm(l0, r0, p), mm(w, mm(l1, r1, p), p), p);
            let d1 = am(mm(l0, r1, p), mm(l1, r0, p), p);
            let nn = sm(mm(d0, d0, p), mm(w, mm(d1, d1, p), p), p);
            let sn = rd(&setup.sqrt[..], nn);
            if sn == u64::MAX {
                continue;
            }
            // S = √Δ in F_{p²}
            let (s0, s1) = if d1 == 0 {
                let r = rd(&setup.sqrt[..], d0);
                if r != u64::MAX {
                    (r, 0)
                } else {
                    (0, rd(&setup.sqrt[..], mm(d0, winv, p)))
                }
            } else {
                let mut g = mm(am(d0, sn, p), half, p);
                let mut r = rd(&setup.sqrt[..], g);
                if r == u64::MAX {
                    g = mm(sm(d0, sn, p), half, p);
                    r = rd(&setup.sqrt[..], g);
                }
                debug_assert!(r != u64::MAX && r != 0);
                (r, mm(d1, rd(&th[..], r), p))
            };
            // 1/h1 = conj(h1)/N(h1)
            let nc = sm(mm(c0, c0, p), mm(w, mm(c1, c1, p), p), p);
            let ni = inv(nc);
            let (i0, i1) = (mm(c0, ni, p), sm(0, mm(c1, ni, p), p));
            let signs: &[bool] = if s0 == 0 && s1 == 0 { &[true] } else { &[true, false] };
            for &plus in signs {
                let (n0, n1) = if plus {
                    (sm(s0, a0, p), sm(s1, a1, p))
                } else {
                    (sm(sm(0, s0, p), a0, p), sm(sm(0, s1, p), a1, p))
                };
                let v0 = am(mm(n0, i0, p), mm(w, mm(n1, i1, p), p), p);
                let v1 = am(mm(n0, i1, p), mm(n1, i0, p), p);
                if v1 == 0 {
                    continue;
                }
                let b1 = mm(x1, inv(v1), p);
                let b0 = sm(mm(v0, b1, p), x0, p);
                let q1 = sm(0, am(x0, x0, p), p);
                let q0 = sm(mm(x0, x0, p), wx1sq, p);
                ent.push(((b1 * p + b0) as u32, q0, q1));
            }
        }
    }
    // counting sort by B: a count and a store per entry, a prefix sum per slot
    let slots = (p * p) as usize;
    let mut off = vec![0u32; slots + 1];
    for &(i, _, _) in &ent {
        off[i as usize + 1] += 1;
    }
    for i in 0..slots {
        off[i + 1] += off[i];
    }
    let mut pos = off.clone();
    let mut sorted = vec![[0u64; 2]; ent.len()];
    for &(i, q0, q1) in &ent {
        sorted[pos[i as usize] as usize] = [q0, q1];
        pos[i as usize] += 1;
    }
    super::jv_bitops::words(5 * ent.len() as u64 + 2 * slots as u64);
    Some(QuadIndex { p, h0: setup.h0.clone(), h1: setup.h1.clone(), off, ent: sorted })
}
/// quadtab: the known quadratic factors of `G` for `B = x + b0 + b1·t` (`None` when the table does
/// not apply: another shape of `B`, `b1 = 0`, or no table). Built on first use per thread and curve.
pub fn quads_for_b(setup: &SieveSetup, b: &[E2]) -> Option<Vec<[u64; 2]>> {
    thread_local! { static QI: std::cell::RefCell<Option<std::rc::Rc<Option<QuadIndex>>>> = std::cell::RefCell::new(None); }
    if b.len() != 2 || b[1].0 != [1, 0] || b[0].0[1] == 0 {
        return None;
    }
    let qi = QI.with(|c| {
        if let Some(t) = c.borrow().as_ref() {
            match t.as_ref() {
                Some(q) if q.p == setup.p && q.h0 == setup.h0 && q.h1 == setup.h1 => return t.clone(),
                None => return t.clone(),
                _ => {}
            }
        }
        let t = std::rc::Rc::new(quad_index(setup));
        *c.borrow_mut() = Some(t.clone());
        t
    });
    let q = qi.as_ref().as_ref()?;
    if q.p != setup.p || q.h0 != setup.h0 || q.h1 != setup.h1 {
        return None;
    }
    let i = (b[0].0[1] * setup.p + b[0].0[0]) as usize;
    let (lo, hi) = (q.off[i] as usize, q.off[i + 1] as usize);
    super::jv_bitops::words(4 + 2 * (hi - lo) as u64);
    Some(q.ent[lo..hi].to_vec())
}
impl FpRing {
''',
)

sub(
    "    /// The distinct roots in `F_p` of a non-zero `a`.\n    pub fn roots(",
    r'''    /// quadtab: [`FpRing::factor_lazy_hint`] given the roots and the irreducible quadratic factors
    /// of `a` (as `[c0, c1]` of `X² + c1·X + c0`); the same factors in the same order, and the same
    /// RNG draws.
    pub fn factor_lazy_quads(
        &self,
        a: &[u64],
        targets: &[usize],
        rng: &mut StdRng,
        roots: &[u64],
        quads: &[[u64; 2]],
        sqrt_tab: &[u64],
    ) -> Vec<(FpPoly, usize)> {
        let sq = self.squarefree(a);
        if sq.len() != 1 || sq[0].1 != 1 {
            return self.factor(a, rng);
        }
        let mut out: Vec<(FpPoly, usize)> = Vec::new();
        let mut rest = sq.into_iter().next().unwrap().0;
        for &r in roots {
            super::jv_bitops::hook_adds(self.p, 1);
            let lin = vec![(self.p - r) % self.p, 1];
            rest = self.exact_div(&rest, &lin);
            out.push((lin, 1));
        }
        let dr = fdeg(&rest);
        if dr <= 0 {
            return out;
        }
        if dr <= 3 {
            out.push((rest, 1));
            return out;
        }
        let mut z = self.monic(&rest);
        let mut groups: Vec<(FpPoly, usize)> = Vec::new();
        if !quads.is_empty() {
            let mut qp: FpPoly = vec![1];
            for q in quads {
                qp = self.mul(&qp, &[q[0], q[1], 1]);
            }
            let (zq, r) = self.divrem(&z, &qp);
            assert!(r.is_empty(), "quadtab: a listed quadratic does not divide G");
            z = zq;
            groups.push((qp, 2));
        }
        // no factor of degree 1 or 2 is left: degree 3 to 5 is irreducible
        let mut cols: Vec<FpPoly> = Vec::new();
        if fdeg(&z) >= 6 {
            let n = fdeg(&z) as usize;
            let (powers, c) = self.frobenius(&z, n / 2);
            cols = c;
            let x = vec![0u64, 1];
            for (d, xpd) in powers.iter().enumerate().map(|(i, v)| (i + 1, v)) {
                if d < 3 {
                    continue;
                }
                if fdeg(&z) < 2 * d as isize {
                    break;
                }
                let g = self.gcd(&z, &self.sub(&self.rem(xpd, &z), &x));
                if fdeg(&g) > 0 {
                    groups.push((g.clone(), d));
                    z = self.exact_div(&z, &g);
                    if fdeg(&z) <= 0 {
                        break;
                    }
                }
            }
        }
        if fdeg(&z) > 0 {
            groups.push((z.clone(), fdeg(&z) as usize));
        }
        let kmax = targets.iter().copied().max().unwrap_or(0);
        let fixed: Vec<usize> = out.iter().map(|(f, _)| fdeg(f) as usize).collect();
        for gi in 0..groups.len() {
            let (gd, d) = (&groups[gi].0, groups[gi].1);
            let count = fdeg(gd) as usize / d;
            let mut need = false;
            if count >= 2 {
                let mut atoms = fixed.clone();
                for (gj, (g2, d2)) in groups.iter().enumerate() {
                    if gj != gi {
                        for _ in 0..(fdeg(g2) as usize / d2) {
                            atoms.push(*d2);
                        }
                    }
                }
                let mut reach = vec![false; kmax + 1];
                reach[0] = true;
                for a in atoms {
                    for t in (a..=kmax).rev() {
                        if reach[t - a] {
                            reach[t] = true;
                        }
                    }
                }
                'outer: for j in 1..count {
                    for &k in targets {
                        if k >= j * d && reach[k - j * d] {
                            need = true;
                            break 'outer;
                        }
                    }
                }
            }
            if need {
                let parts = if d == 2 {
                    self.edf_quads(quads, rng, sqrt_tab)
                } else {
                    self.edf_frob(gd, d, &cols, rng)
                };
                for f in parts {
                    out.push((f, 1));
                }
            } else {
                out.push((gd.clone(), 1));
            }
        }
        out
    }
    /// quadtab: [`FpRing::edf_frob`] with `d = 2` on the product of the known quadratics `qs`. The same
    /// random `r` are drawn; `t = r + r^p mod g` is `Tr(r mod q)` modulo each `q`, so `t` is constant
    /// exactly when every trace is equal, and `gcd(g, t^((p−1)/2) − 1)` is the product of the `q`
    /// whose trace is a non-zero square.
    pub fn edf_quads(&self, qs: &[[u64; 2]], rng: &mut StdRng, sqrt_tab: &[u64]) -> Vec<FpPoly> {
        let p = self.p;
        if qs.len() == 1 {
            return vec![vec![qs[0][0], qs[0][1], 1]];
        }
        let n = 2 * qs.len();
        loop {
            let r: FpPoly = trim((0..n).map(|_| rng.gen_range(0..p)).collect());
            if fdeg(&r) < 1 {
                continue;
            }
            let tr: Vec<u64> = qs
                .iter()
                .map(|q| {
                    let rq = self.rem(&r, &[q[0], q[1], 1]);
                    let r0 = rq.first().copied().unwrap_or(0);
                    let r1 = rq.get(1).copied().unwrap_or(0);
                    self.count(1);
                    sm(am(r0, r0, p), mm(q[1], r1, p), p)
                })
                .collect();
            if tr.iter().all(|&v| v == tr[0]) {
                continue;
            }
            let inh: Vec<bool> = tr
                .iter()
                .map(|&v| {
                    super::jv_bitops::words(2);
                    v != 0 && sqrt_tab[v as usize] != u64::MAX
                })
                .collect();
            let k = inh.iter().filter(|&&b| b).count();
            if k > 0 && k < qs.len() {
                let h: Vec<[u64; 2]> = qs.iter().zip(&inh).filter(|(_, &b)| b).map(|(q, _)| *q).collect();
                let o: Vec<[u64; 2]> = qs.iter().zip(&inh).filter(|(_, &b)| !b).map(|(q, _)| *q).collect();
                let mut out = self.edf_quads(&h, rng, sqrt_tab);
                out.extend(self.edf_quads(&o, rng, sqrt_tab));
                return out;
            }
        }
    }
    /// The distinct roots in `F_p` of a non-zero `a`.
    pub fn roots(''',
)

sub(
    "        ring.factor_lazy_hint(&g, &targets, rng, roots)\n",
    r'''        let quads = if quadtab() && roots.is_some() { quads_for_b(setup, b) } else { None };
        match quads {
            Some(qs) => {
                let snap = if quadtab_check() { Some(rng.clone()) } else { None };
                let f = ring.factor_lazy_quads(&g, &targets, rng, roots.unwrap(), &qs, &setup.sqrt);
                if let Some(mut r2) = snap {
                    let f2 = ring.factor_lazy_hint(&g, &targets, &mut r2, roots);
                    assert_eq!(f, f2, "quadtab: factors differ");
                    assert_eq!(rng.clone().gen::<u64>(), r2.gen::<u64>(), "quadtab: RNG state differs");
                }
                f
            }
            None => ring.factor_lazy_hint(&g, &targets, rng, roots),
        }
''',
)
open(path, "w").write(s)
