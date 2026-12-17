//! Diagnostics behind one measured property of the kernel: the error of the
//! complex table doubles at each doubling level, because the identity is
//! quadratic in it. All are ignored by default; run
//! `cargo test --test diagnose -- --ignored --nocapture`.
//!
//! Measured on the upstream quadratic instance (A = 5/7, a = 1/3), Apple M4
//! Pro, rustc 1.99.1:
//!
//! | depth | worst Gram residual | relative error of the linear-phase sum |
//! |---:|---:|---:|
//! | 0 | 1.9e-15 | 3.7e-15 |
//! | 1 | 9.0e-15 | 1.5e-14 |
//! | 2 | 3.8e-14 | 6.2e-14 |
//! | 3 | 1.5e-13 | 2.5e-13 |
//! | 4 | 6.1e-13 | 1.0e-12 |
//! | 5 | 2.4e-12 | 4.0e-12 |
//! | 6 | 9.7e-12 | 1.6e-11 |
//! | 10 | 2.5e-9 | (reference box too small) |
//!
//! That is a factor 4 per level of depth: B grows 4^k, which adds two active
//! doubling levels per depth, and each level doubles the relative error. On the
//! pure lattice coset the real table is exact to the last digit and the complex
//! table is off by the same relative 1.6e-11 at depth 6. The papers pay for
//! this with p0 = P + (J + 5) v fractional bits; f64 has 53.
#![allow(clippy::needless_range_loop)]

use elliptic_net_lhalf_gaussian::prelude::*;

fn r(n: i128, d: i128) -> Rat {
    Rat::new(n, d)
}

#[test]
#[ignore = "diagnostic"]
fn gram_residuals_along_the_path() {
    let mut a = Mat::from_rows(&[&[r(5, 7)]]);
    let mut center = vec![r(1, 3)];
    let mut q = Quad::new(Mat::from_rows(&[&[r(2, 9)]]), vec![r(-3, 10)], r(1, 8)).unwrap();
    for depth in 0..12 {
        let (g, rep) = gram_matrix(&a, &center, &q, 20, Scheme::Zhang2026).unwrap();
        let kids: Vec<C> = (0..2)
            .map(|e| child_direct(&a, &center, &q, &[e as i128], 18))
            .collect();
        let mut worst = 0.0f64;
        for e in 0..2 {
            for eta in 0..2 {
                worst = worst.max(g[e][eta].sub(kids[e].mul(kids[eta].conj())).abs());
            }
        }
        println!("depth {depth}: |S0|={:.12} |S1|={:.12} diag {:?} {:?} worst Gram residual {:.3e} cosets={} cand={} A={}",
            kids[0].abs(), kids[1].abs(), g[0][0].re, g[1][1].re, worst, rep.cosets, rep.closest_examined, a.get(0, 0));
        // step into the child of largest diagonal entry
        let star = if g[1][1].re > g[0][0].re { 1 } else { 0 };
        let e = r(star as i128, 1);
        let c4 = q.c.scale(Rat::int(4));
        let c4e = c4.mul_vec(&[e])[0];
        let l = c4e.add(q.l[0].mul(Rat::int(2)));
        let k = q.c.quad(&[e]).add(q.l[0].mul(e)).add(q.k);
        center = vec![center[0].sub(e).mul(Rat::half())];
        q = Quad {
            c: c4,
            l: vec![l],
            k,
        };
        a = a.scale(Rat::int(4));
    }
}

#[test]
#[ignore = "diagnostic"]
fn linear_phase_residual_along_the_path() {
    let mut a = Mat::from_rows(&[&[r(5, 7)]]);
    let mut center = vec![r(1, 3)];
    let mut q = Quad::new(Mat::from_rows(&[&[r(2, 9)]]), vec![r(-3, 10)], r(1, 8)).unwrap();
    for depth in 0..8 {
        // children
        let c4 = q.c.scale(Rat::int(4));
        let kids: Vec<(Vec<Rat>, Vec<Rat>, Rat)> = (0..2)
            .map(|e| {
                let eps = r(e as i128, 1);
                let c4e = c4.mul_vec(&[eps])[0];
                (
                    vec![center[0].sub(eps).mul(Rat::half())],
                    vec![c4e.add(q.l[0].mul(Rat::int(2)))],
                    q.c.quad(&[eps]).add(q.l[0].mul(eps)).add(q.k),
                )
            })
            .collect();
        let b = a.scale(Rat::int(2));
        let d = q.c.scale(Rat::int(4));
        let ap = kids[0].0[0].add(kids[0].0[0]);
        let bp = kids[0].0[0].sub(kids[0].0[0]);
        for rho in 0..2 {
            let f = kids[0].1[0]
                .sub(kids[0].1[0])
                .add(r(rho as i128, 1))
                .mul(Rat::half());
            let g = kids[0].1[0]
                .add(kids[0].1[0])
                .sub(r(rho as i128, 1))
                .mul(Rat::half());
            let xi = vec![f, bp.neg()];
            let l = Lattice::poisson(
                b.clone(),
                d.clone(),
                vec![ap.neg()],
                vec![g.neg()],
                xi.clone(),
            )
            .unwrap();
            let (v, rep) = lattice_sum(&l, 20, Scheme::Zhang2026).unwrap();
            let k = (60i128 << depth.min(6)).min(400);
            let dir = lattice_sum_direct(&l, k);
            let (dm, dz) = tables_direct(&l, 1, 0, 0, k).unwrap();
            let (v2, _) = tables_direct(&l, 1, 0, 0, k).unwrap();
            let _ = v2;
            println!("depth {depth} rho {rho}: doubling {v:?} direct(k={k}) {dir:?} residual {:.3e} | J={} R={:?} min c,0 = {} M1(direct)={dm:.6} Z1(direct)={dz:?}",
                v.sub(dir).abs(), rep.j, rep.params_rank, l.minimum(1, 0).unwrap());
        }
        let star = 0;
        let e = r(star as i128, 1);
        let c4e = c4.mul_vec(&[e])[0];
        let lin = c4e.add(q.l[0].mul(Rat::int(2)));
        let konst = q.c.quad(&[e]).add(q.l[0].mul(e)).add(q.k);
        center = vec![center[0].sub(e).mul(Rat::half())];
        q = Quad {
            c: c4,
            l: vec![lin],
            k: konst,
        };
        a = a.scale(Rat::int(4));
    }
}

#[test]
#[ignore = "diagnostic"]
fn doubling_tables_against_direct() {
    // The lattice coset (h=0, a=0) of a Poisson form: M_tau(0,0) is the lattice
    // theta value, and at tau = 1 it is sqrt(B) to within exp(-pi B).
    let depth = 6u32;
    let b = r(5, 7).mul(Rat::int(2)).mul(Rat::int(4).pow(depth));
    let d = r(8, 9).mul(Rat::int(4).pow(depth + 1));
    let lat = Lattice::poisson(
        Mat::from_rows(&[&[b]]),
        Mat::from_rows(&[&[d]]),
        vec![Rat::zero()],
        vec![Rat::zero()],
        vec![Rat::zero(), Rat::zero()],
    )
    .unwrap();
    println!("B = {} sqrt(B) = {:.15}", b, b.to_f64().sqrt());
    for j in [0u64, 1, 2, 3, 4, 6, 8, 10, 12, 14, 20, 40] {
        let (_, rep) = with_stop_at(Some(j), || {
            lattice_sum(&lat, 20, Scheme::Zhang2026).unwrap()
        });
        let (m, _) = last_tables().unwrap();
        let (dm, _) = tables_direct(&lat, 0, 0, j as u32, 12).unwrap();
        let m0 = m[0];
        println!(
            "tau=2^{j}: J={} doubling M={m0:.15} direct {dm:.15} relative {:.3e}",
            rep.j,
            (m0 - dm) / dm
        );
    }
    // For comparison a mild lattice: the upstream rank-one instance.
    let up = Lattice::new(
        Mat::from_rows(&[&[r(4, 3)]]),
        Mat::from_rows(&[&[r(13, 17)]]),
        vec![r(2, 3)],
        vec![r(3, 8)],
    )
    .unwrap();
    for j in [0u64, 1, 2, 4] {
        let _ = with_stop_at(Some(j), || lattice_sum(&up, 40, Scheme::Zhang2026).unwrap());
        let (m, _) = last_tables().unwrap();
        let (dm, _) = tables_direct(&up, 0, 0, j as u32, 12).unwrap();
        let m0 = m[0];
        println!(
            "upstream tau=2^{j}: doubling M={m0:.15} direct {dm:.15} relative {:.3e}",
            (m0 - dm) / dm
        );
    }
}

#[test]
#[ignore = "diagnostic"]
fn z_versus_m_on_a_zero_phase_lattice() {
    let depth = 6u32;
    let b = r(5, 7).mul(Rat::int(2)).mul(Rat::int(4).pow(depth));
    let d = r(8, 9).mul(Rat::int(4).pow(depth + 1));
    // The same lattice as above, with a coset vector and a zero phase.
    let lat = Lattice::poisson(
        Mat::from_rows(&[&[b]]),
        Mat::from_rows(&[&[d]]),
        vec![r(-1, 192)],
        vec![r(3, 10)],
        vec![Rat::zero(), Rat::zero()],
    )
    .unwrap();
    let (_, rep) = with_stop_at(Some(0), || {
        lattice_sum(&lat, 20, Scheme::Zhang2026).unwrap()
    });
    let (m, z) = last_tables().unwrap();
    println!("J = {}", rep.j);
    for idx in 0..8 {
        let (mi, zi) = (m[idx], z[idx]);
        println!(
            "h={} a={}: M={mi:.15} Z={zi:?} Z-M={:.3e} d={}",
            idx / 4,
            idx % 4,
            zi.re - mi,
            lat.minimum(idx / 4, idx % 4).unwrap()
        );
    }
}
