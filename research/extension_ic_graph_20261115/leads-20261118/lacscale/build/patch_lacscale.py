#!/usr/bin/env python3
"""LACSCALE: Lanczos in the column-scaled basis (lasmall operator only).

The operator is M = C Aᵀ D A C (C = column weights, D = row weights).  The loop
tracks u = C w instead of w: t = Aᵀ D A u, s = C² t, d = u·t, alpha0 = t·s,
projection0 = (C⁻¹ b)·u, x' = C x, u_next = s − α u − β u_prev, h = x' − C shift.
Every scalar (d, α, β, projection) and h are equal to the plain loop's, so the
transcript and the kernel are identical; one column scaling per iteration is
saved.  Usage: patch_lacscale.py <src/run50/jv_sparse_kernel.rs>
"""
import sys
path = sys.argv[1]
s = open(path).read()

def once(old, new):
    global s
    if s.count(old) != 1:
        sys.exit(f"anchor count {s.count(old)} for: {old[:60]!r}")
    s = s.replace(old, new)

# 1. flag + the raw normal operator (no column weights) on SmallNormal
once("impl SmallNormal {\n", r'''fn lacscale() -> bool {
    static F: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *F.get_or_init(|| std::env::var("LACSCALE").as_deref() == Ok("1"))
}
impl SmallNormal {
    /// lacscale: t = Aᵀ D A u, the operator without its column weights.
    fn normal_raw(&self, u: &[u64], c: &mut Arithmetic) -> Vec<u64> {
        let mut tmp = vec![0; self.rows.len()];
        for (i, row) in self.rows.iter().enumerate() {
            for &(j, a) in row {
                tmp[i] = Self::acc(tmp[i], a, u[j], c.l);
            }
            tmp[i] = self.weights[i].raw(tmp[i], c.l);
        }
        c.batch(
            self.big + self.rows.len(),
            self.small_adds + self.big,
            5 * self.rows.len() + 4 * self.nonzeros,
        );
        let mut out = vec![0; self.columns];
        for (row, &v) in self.rows.iter().zip(&tmp) {
            for &(j, a) in row {
                out[j] = Self::acc(out[j], a, v, c.l);
            }
        }
        c.batch(self.big, self.small_adds + self.big, self.columns + 4 * self.nonzeros);
        out
    }
''')

# 2. the scaled loop as a function, before randomized_lanczos
once("pub fn randomized_lanczos(", r'''/// lacscale: the Lanczos loop on u = C w.  Returns the verified kernel or None
/// (with the refusal recorded exactly as the plain loop records it).
#[allow(clippy::too_many_arguments)]
fn cscaled_loop(
    sn: &SmallNormal,
    matrix: &Matrix,
    b: &[u64],
    cw: &[u64],
    shift: &[u64],
    n: usize,
    c: &mut Arithmetic,
    record: &mut Attempt,
) -> Result<Option<Vec<u64>>, String> {
    // setup, once per attempt: u = C b, C², and b' = C⁻¹ b by one batched inversion
    let mut u: Vec<u64> = b.iter().zip(&sn.columns_w).map(|(&x, f)| f.raw(x, c.l)).collect();
    c.batch(n, 0, 2 * n);
    let c2: Vec<Fixed> = cw
        .iter()
        .map(|&w| {
            let w2 = c.mul(w, w);
            Fixed::new(w2, c)
        })
        .collect();
    let mut prefix = Vec::with_capacity(n);
    let mut acc = 1u64;
    for &w in cw {
        prefix.push(acc);
        acc = c.mul(acc, w);
    }
    let mut inv = c.inv(acc)?;
    let mut bp = vec![0; n];
    for j in (0..n).rev() {
        let cinv = c.mul(inv, prefix[j]);
        inv = c.mul(inv, cw[j]);
        bp[j] = c.mul(b[j], cinv);
    }
    c.words(3 * n);
    let mut prev = vec![0; n];
    let mut prev_inverse = 1;
    let mut xs = vec![0; n];
    c.words(5 * n);
    for i in 0..n {
        c.words(n);
        if u.iter().all(|&a| a == 0) {
            record.refusal = Some("early Krylov stop lacks full-rank certificate".into());
            return Ok(None);
        }
        let t = sn.normal_raw(&u, c);
        let s: Vec<u64> = t.iter().zip(&c2).map(|(&x, f)| f.raw(x, c.l)).collect();
        c.batch(n, 0, 4 * n);
        let d = c.dot(&u, &t);
        if d == 0 {
            record.refusal = Some("self-orthogonal Lanczos direction".into());
            return Ok(None);
        }
        let inverse = c.inv(d)?;
        let projection0 = c.dot(&bp, &u);
        let projection = c.mul(projection0, inverse);
        let projection_fixed = Fixed::new(projection, c);
        for j in 0..n {
            let z = projection_fixed.raw(u[j], c.l);
            xs[j] = add_raw(xs[j], z, c.l);
        }
        c.batch(n, n, 4 * n);
        let alpha0 = c.dot(&t, &s);
        let alpha = c.mul(alpha0, inverse);
        let beta = if i == 0 { 0 } else { c.mul(d, prev_inverse) };
        let af = Fixed::new(alpha, c);
        let bf = Fixed::new(beta, c);
        let mut next = Vec::with_capacity(n);
        for j in 0..n {
            let a = af.raw(u[j], c.l);
            let z = sub_raw(s[j], a, c.l);
            let b = bf.raw(prev[j], c.l);
            next.push(sub_raw(z, b, c.l));
        }
        c.batch(2 * n, 2 * n, 8 * n);
        record.steps.push(Step {
            diagonal: d,
            alpha,
            beta,
            projection,
        });
        record.iterations = i + 1;
        if i + 1 == n {
            c.words(n);
            if next.iter().any(|&a| a != 0) {
                record.refusal = Some("Krylov basis did not close at dimension".into());
                return Ok(None);
            }
            let mut h = Vec::with_capacity(n + 1);
            for j in 0..n {
                let cs = (cw[j] as u128 * shift[j] as u128 % c.l as u128) as u64;
                h.push(sub_raw(xs[j], cs, c.l));
            }
            c.batch(n, n, 0);
            h.push(1);
            if verify(matrix, &h, c) {
                return Ok(Some(h));
            }
            record.refusal = Some("original-row residual check refused".into());
            return Ok(None);
        }
        prev = u;
        prev_inverse = inverse;
        u = next;
    }
    Ok(None)
}

pub fn randomized_lanczos(''')

# 3. dispatch after the right-hand side is built
once('''        c.batch(0, n, 0);
        let mut w = b.clone();''', '''        c.batch(0, n, 0);
        if let (true, Op::S(sn)) = (lacscale(), &op) {
            let mut record = Attempt {
                index: attempt,
                iterations: 0,
                refusal: None,
                steps: vec![],
                row_weights: rw,
                column_weights: cw.clone(),
                rhs_shift: shift.clone(),
            };
            if let Some(h) = cscaled_loop(sn, matrix, &b, &cw, &shift, n, &mut c, &mut record)? {
                out.kernel = Some(h);
                out.rank_certificate = Some(n);
            }
            out.attempts.push(record);
            if out.kernel.is_some() {
                break;
            }
            continue;
        }
        let mut w = b.clone();''')
open(path, "w").write(s)
print("lacscale patch applied")
