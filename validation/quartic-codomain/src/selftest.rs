//! Self-tests: known-answer vectors, algebraic identities, cross-checks between independent code paths,
//! and consistency of the recorded census rows. Exits non-zero on any failure.

use crate::count::*;
use crate::field::*;
use crate::theta;
use crate::util::*;
use crate::{arg, census_path, classify, label_from_val, load_census, DEFAULT_REPO};

struct T {
    pass: u32,
    fail: u32,
}
impl T {
    fn check(&mut self, name: &str, ok: bool) {
        if ok {
            self.pass += 1;
            println!("PASS  {name}");
        } else {
            self.fail += 1;
            println!("FAIL  {name}");
        }
    }
}

fn rand_quartic(p: u64, rng: &mut Rng) -> [u64; 15] {
    let mut g = [0u64; 15];
    for i in 0..15 {
        g[i] = rng.below(p);
    }
    g
}

fn field_tests<const N: usize>(t: &mut T, p: u64, rng: &mut Rng) {
    let c = Ctx::<N>::random_irreducible(p, rng);
    let mut ok_assoc = true;
    let mut ok_dist = true;
    let mut ok_inv = true;
    let mut ok_frob = true;
    let mut ok_order = true;
    let mut ok_norm = true;
    let mut ok_sqrt = true;
    let mut ok_nonres = true;
    let mut nonres_seen = 0;
    let trials = if N >= 50 { 12 } else { 60 };
    for _ in 0..trials {
        let a = c.random(rng);
        let b = c.random(rng);
        let d = c.random(rng);
        ok_assoc &= c.mul(&c.mul(&a, &b), &d) == c.mul(&a, &c.mul(&b, &d));
        ok_dist &= c.mul(&a, &c.add(&b, &d)) == c.add(&c.mul(&a, &b), &c.mul(&a, &d));
        if !c.is_zero(&a) {
            ok_inv &= c.mul(&a, &c.inv(&a)) == c.one();
            ok_order &= c.pow_big(&a, &c.qm1) == c.one();
            ok_norm &= {
                // norm computed by frob products equals a^((q-1)/(p-1)) (as an F_p scalar)
                let n1 = c.norm(&a);
                let mut e = c.qm1.clone();
                // divide qm1 by (p-1) exactly by repeated subtraction-free approach: build (p^N-1)/(p-1) = sum p^i
                let mut s: Big = vec![0];
                let mut pw: Big = vec![1];
                for _ in 0..N {
                    // s += pw
                    let mut carry = 0u128;
                    let mut ns = Vec::new();
                    let len = s.len().max(pw.len());
                    for i in 0..len {
                        let x = *s.get(i).unwrap_or(&0) as u128 + *pw.get(i).unwrap_or(&0) as u128 + carry;
                        ns.push(x as u64);
                        carry = x >> 64;
                    }
                    if carry > 0 {
                        ns.push(carry as u64);
                    }
                    s = ns;
                    pw = big_mul_small(&pw, p);
                }
                e.clear();
                e.extend(s);
                let v = c.pow_big(&a, &e);
                v[0] == n1 && v[1..].iter().all(|&x| x == 0)
            };
        }
        ok_frob &= c.frob(&a) == c.pow_u64(&a, p);
        ok_frob &= c.frob_k(&a, N) == a;
        let sq = c.sqr(&a);
        match c.sqrt(&sq) {
            Some(r) => ok_sqrt &= c.sqr(&r) == sq,
            None => ok_sqrt = false,
        }
        if !c.is_zero(&a) && !c.is_square(&a) {
            nonres_seen += 1;
            ok_nonres &= c.sqrt(&a).is_none();
        }
    }
    let tag = format!("field F_{{{p}^{N}}}");
    t.check(&format!("{tag}: associativity"), ok_assoc);
    t.check(&format!("{tag}: distributivity"), ok_dist);
    t.check(&format!("{tag}: a * a^-1 = 1 (extended Euclid)"), ok_inv);
    t.check(&format!("{tag}: Frobenius table = a^p and order N"), ok_frob);
    t.check(&format!("{tag}: a^(q-1) = 1"), ok_order);
    t.check(&format!("{tag}: norm by Frobenius product = a^((q-1)/(p-1)) in F_p"), ok_norm);
    t.check(&format!("{tag}: sqrt(a^2)^2 = a^2 (Tonelli-Shanks)"), ok_sqrt);
    t.check(&format!("{tag}: non-residues rejected ({nonres_seen} seen)"), ok_nonres);
}

pub fn run(args: &[String]) {
    let repo = arg(args, "--repo", DEFAULT_REPO);
    let mut t = T { pass: 0, fail: 0 };
    let mut rng = Rng(99);

    // --- hashes and PRNG
    t.check("sha256(\"\")", sha256_hex(b"") == "e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855");
    t.check("sha256(\"abc\")", sha256_hex(b"abc") == "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad");
    t.check("sha256(10^6 x 'a')", sha256_hex(&vec![b'a'; 1_000_000]) == "cdc76e5c9914fb9281a1c7e284d73e67f1809a48a497200e046d39ccc7112cd0");
    let mut r0 = Rng(0);
    t.check("SplitMix64 seed 0 first three outputs", r0.next() == 0xe220a8397b1dcdaf && r0.next() == 0x6e789e6aa1b965f4 && r0.next() == 0x06c45d188009454f);
    let mut r1 = Rng(1234567);
    t.check("SplitMix64 seed 1234567 first three outputs", r1.next() == 6457827717110365317 && r1.next() == 3203168211198807973 && r1.next() == 9817491932198370423);
    let mut rb = Rng(5);
    let mut cnt = [0u32; 7];
    for _ in 0..7000 {
        cnt[rb.below(7) as usize] += 1;
    }
    t.check("Rng::below(7) roughly uniform over 7000 draws", cnt.iter().all(|&c| c > 850 && c < 1150));

    // --- json
    let j = parse_json("{\"a\": [1, -2, 3.5e-3, null, true], \"b\": {\"c\": \"x\"}}");
    t.check("json parse", j.at("a").arr()[1].i64() == -2 && j.at("b").at("c").str() == "x" && j.at("a").arr()[3].is_null());
    std::panic::set_hook(Box::new(|_| {}));
    let missing = std::panic::catch_unwind(|| {
        let j = parse_json("{\"a\": 1}");
        j.at("zzz").i64()
    });
    let _ = std::panic::take_hook();
    t.check("json strict key access panics on a missing key (identity-script rule)", missing.is_err());

    // --- fields
    field_tests::<1>(&mut t, 47, &mut rng);
    field_tests::<2>(&mut t, 47, &mut rng);
    field_tests::<3>(&mut t, 53, &mut rng);
    field_tests::<56>(&mut t, 59, &mut rng);
    t.check("irreducibility test: x^2+1 irreducible over F_47", Ctx::<2>::with_modulus(47, &[1, 0]).is_irreducible_modulus());
    t.check("irreducibility test: x^2-4 reducible over F_47 rejected", !Ctx::<2>::with_modulus(47, &[43, 0]).is_irreducible_modulus());
    t.check("irreducibility test: x^3-1 reducible over F_47 rejected", !Ctx::<3>::with_modulus(47, &[46, 0, 0]).is_irreducible_modulus());

    // --- polynomial root finding in K = F_{53^56}
    {
        let k = Ctx::<56>::random_irreducible(53, &mut rng);
        let rts: Vec<El<56>> = (0..4).map(|_| k.random(&mut rng)).collect();
        let mut f: crate::polyk::Poly<56> = vec![k.one()];
        for r in &rts {
            f = crate::polyk::mul(&k, &f, &vec![k.neg(r), k.one()]);
        }
        let got = crate::polyk::find_root(&k, &f, &mut rng);
        t.check("Cantor-Zassenhaus returns a root of a split quartic over F_{53^56}", rts.contains(&got));
    }

    // --- point counting: gcd+orbit counter against brute force
    {
        let mut all = true;
        let mut ncase = 0;
        for &(p, maxn) in &[(5u64, 3usize), (7, 3), (11, 2)] {
            for _ in 0..4 {
                let g = rand_quartic(p, &mut rng);
                {
                    let c = Ctx::<1>::random_irreducible(p, &mut rng);
                    let bf = count_quartic_bruteforce(&c, &g);
                    all &= count_quartic(&c, &g, false) == bf && count_quartic(&c, &g, true) == bf;
                    // third implementation: direct F_p evaluation with integers
                    let mut n = 0u64;
                    for x in 0..p {
                        for y in 0..p {
                            n += (eval_quartic_fp(&g, p, x, y, 1) == 0) as u64;
                        }
                    }
                    for x in 0..p {
                        n += (eval_quartic_fp(&g, p, x, 1, 0) == 0) as u64;
                    }
                    n += (eval_quartic_fp(&g, p, 1, 0, 0) == 0) as u64;
                    all &= n == bf;
                    ncase += 1;
                }
                if maxn >= 2 {
                    let c = Ctx::<2>::random_irreducible(p, &mut rng);
                    let bf = count_quartic_bruteforce(&c, &g);
                    all &= count_quartic(&c, &g, false) == bf && count_quartic(&c, &g, true) == bf;
                    ncase += 1;
                }
                if maxn >= 3 {
                    let c = Ctx::<3>::random_irreducible(p, &mut rng);
                    let bf = count_quartic_bruteforce(&c, &g);
                    all &= count_quartic(&c, &g, false) == bf && count_quartic(&c, &g, true) == bf;
                    ncase += 1;
                }
            }
        }
        t.check(&format!("quartic counter (gcd, with and without Frobenius orbits) = brute force on {ncase} random cases"), all);
    }
    {
        // hyperelliptic counter against direct enumeration over F_p and F_{p^2}
        let mut all = true;
        for &p in &[7u64, 11, 13] {
            let f: Vec<u64> = (0..8).map(|i| if i == 7 { 1 } else { rng.below(p) }).collect();
            let c1 = Ctx::<1>::random_irreducible(p, &mut rng);
            let mut n = 1u64;
            for x in 0..p {
                let mut v = 0u64;
                for &cf in f.iter().rev() {
                    v = (v * x + cf) % p;
                }
                for y in 0..p {
                    n += (y * y % p == v) as u64;
                }
            }
            all &= count_hyper(&c1, &f) == n;
            let c2 = Ctx::<2>::random_irreducible(p, &mut rng);
            let mut n2 = 1u64;
            let mut x = c2.zero();
            loop {
                let v = crate::polyk::eval_fp_poly(&c2, &f, &x);
                let mut y = c2.zero();
                loop {
                    n2 += (c2.sqr(&y) == v) as u64;
                    let mut i = 0;
                    loop {
                        if i == 2 {
                            y = [u64::MAX; 2];
                            break;
                        }
                        y[i] += 1;
                        if y[i] < p {
                            break;
                        }
                        y[i] = 0;
                        i += 1;
                    }
                    if y[0] == u64::MAX {
                        break;
                    }
                }
                let mut i = 0;
                let mut done = false;
                loop {
                    if i == 2 {
                        done = true;
                        break;
                    }
                    x[i] += 1;
                    if x[i] < p {
                        break;
                    }
                    x[i] = 0;
                    i += 1;
                }
                if done {
                    break;
                }
            }
            all &= count_hyper(&c2, &f) == n2;
        }
        t.check("hyperelliptic counter = direct enumeration over F_p and F_{p^2} (p = 7, 11, 13)", all);
    }

    // --- recorded known answers (hard-coded from research/g3_affine_isogeny_20261123/RESULTS.md, p = 47, kernel 0)
    {
        // z^4 + 32 y z^3 + 21 y^2 z^2 + 10 y^3 z + 8 y^4 + 42 x z^3 + 24 x y z^2 + 22 x y^2 z + 25 x y^3
        //   + 6 x^2 z^2 + 14 x^2 y z + 5 x^2 y^2 + 31 x^3 z + 41 x^3 y + 42 x^4
        let terms: [([usize; 3], u64); 15] = [
            ([0, 0, 4], 1),
            ([0, 1, 3], 32),
            ([0, 2, 2], 21),
            ([0, 3, 1], 10),
            ([0, 4, 0], 8),
            ([1, 0, 3], 42),
            ([1, 1, 2], 24),
            ([1, 2, 1], 22),
            ([1, 3, 0], 25),
            ([2, 0, 2], 6),
            ([2, 1, 1], 14),
            ([2, 2, 0], 5),
            ([3, 0, 1], 31),
            ([3, 1, 0], 41),
            ([4, 0, 0], 42),
        ];
        let mut g = [0u64; 15];
        for (e, c) in terms {
            g[idx4(e)] = c;
        }
        let p = 47u64;
        let n = [count_quartic(&Ctx::<1>::random_irreducible(p, &mut rng), &g, true), count_quartic(&Ctx::<2>::random_irreducible(p, &mut rng), &g, true), count_quartic(&Ctx::<3>::random_irreducible(p, &mut rng), &g, true)];
        t.check("known answer: RESULTS.md quartic over F_47 has N1,N2,N3 = 41, 2267, 103469", n == [41, 2267, 103469]);
        let (pp, integral) = charpoly_from_counts(47, [n[0] as i128, n[1] as i128, n[2] as i128]);
        t.check("known answer: charpoly = [103823, -15463, 2491, -375, 53, -7, 1], integral", integral && pp == [103823, -15463, 2491, -375, 53, -7, 1]);
        t.check("known answer: #Jac(X)(F_47) = P(1) = 90523", order_of(&pp) == 90523 && is_prime(90523));
        t.check("Weil-bound check accepts this charpoly", weil_ok(47, &pp));
        let mut bad = pp;
        bad[5] -= 40; // e1 += 40: |x_i| exceeds 2 sqrt(47)
        t.check("Weil-bound check rejects a perturbed charpoly", !weil_ok(47, &bad));
        // negative control for the counter: a perturbed coefficient changes the counts
        let mut gp = g;
        gp[3] = (gp[3] + 1) % p;
        let np = [count_quartic(&Ctx::<1>::random_irreducible(p, &mut rng), &gp, true), count_quartic(&Ctx::<2>::random_irreducible(p, &mut rng), &gp, true)];
        t.check("negative control: perturbed quartic gives different (N1,N2)", np != [n[0], n[1]]);
        // hyperelliptic curve of the same example
        let f: Vec<u64> = vec![33, 20, 21, 5, 29, 38, 16, 1];
        let nc = [count_hyper(&Ctx::<1>::random_irreducible(p, &mut rng), &f), count_hyper(&Ctx::<2>::random_irreducible(p, &mut rng), &f), count_hyper(&Ctx::<3>::random_irreducible(p, &mut rng), &f)];
        let (pj, ji) = charpoly_from_counts(47, [nc[0] as i128, nc[1] as i128, nc[2] as i128]);
        t.check("known answer: C: y^2 = f(x) over F_47 has N1(C) = 41 and charpoly P_J = P_X above", ji && nc[0] == 41 && pj == pp);
        t.check("classification: label +1 passes against P_J, label -1 does not", classify("jac", &pp, &pj).2 && !classify("twist", &pp, &pj).2);
        let tw = twist_poly(&pj);
        t.check("classification: swapped label on the twist polynomial is rejected", classify("twist", &tw, &pj).2 && !classify("jac", &tw, &pj).2);
        t.check("twist polynomial P_J(-T) differs from P_J for this curve (informative)", tw != pj);
    }

    // --- tables and sigma
    {
        let tb = theta::load_tables(&format!("{repo}/research/g3_affine_isogeny_20261123/formulas"));
        t.check("tables: 288 Aronhold sets, 2016 Jacobi triples, 315 Riemann relations, 106 products, 28 pairs", tb.aronhold.len() == 288 && tb.jac.len() == 2016 && tb.rels.len() == 315 && tb.prods.len() == 106 && tb.pairs.len() == 28);
        t.check("tables: 36 even and 28 odd characteristics", tb.even.len() == 36 && tb.odd.len() == 28);
        let want = [
            ("prod_001000.json", "c04edb72263194f1b358f1c243530754a800f485897df1ba50e075e20ef928ac"),
            ("jacobi.json", "cf2ed9fc7fdce5595e09b2048e73c6180cb610295f5312eeaeb100e871deb937"),
            ("riemann_rel.json", "ee5b7ccb42f2c278a6cbb8d6c3b1ee3b57cfce13f9cd3b584c843fcbecc55734"),
        ];
        for (n, h) in want {
            let got = file_sha256(&format!("{repo}/research/g3_affine_isogeny_20261123/formulas/{n}"));
            t.check(&format!("formula table {n} hashes to the lab's frozen.sha256 value"), got == h);
        }
        let got = file_sha256(&format!("{repo}/research/g3_affine_twist_20261121/formulas/f_001000.json"));
        t.check("f_001000.json hashes to the value in the census manifest", got == "548ddebb57813fc4f5ce589e9581a3e4cb3df669b60941f57246c73e0c4e0f62");
        let sg = theta::load_sigma(&format!("{repo}/research/g3_affine_twist_20261121/formulas/f_001000.json"));
        t.check("sigma table: 30 affine Lagrangians, 2 Frobenius-stable, first sigma of every key is the lexicographically first", sg.table.len() == 30 && sg.stable.len() == 2 && sg.table.values().all(|v| v.windows(2).all(|w| w[0] < w[1])));
        let all_a = sg.table.values().map(|v| v.len()).collect::<Vec<_>>();
        t.check("sigma table: 40320 = 30 x 1344 permutations", all_a.iter().all(|&n| n == 1344));
    }

    // --- census record consistency (recomputed from raw fields; keys indexed strictly)
    {
        let cen = load_census(&census_path(&repo, args));
        let mut nk = 0u32;
        let mut ok_lab = 0u32;
        let mut ok_c = 0u32;
        let mut ok_nj = 0u32;
        let mut ok_prime = 0u32;
        for r in &cen.rows {
            let p = r.at("p").u64();
            let f: Vec<u64> = r.at("f").arr().iter().map(|x| x.u64()).collect();
            let tt = r.at("t").u64();
            let c = r.at("c").i64();
            let mut acc = 0u64;
            for &cf in f.iter().rev() {
                acc = (acc * tt + cf) % p;
            }
            ok_c += (acc as i64 == c) as u32;
            let n: Vec<i128> = r.at("N").arr().iter().map(|x| x.i64() as i128).collect();
            let (pp, integral) = charpoly_from_counts(p as i128, [n[0], n[1], n[2]]);
            let nj = r.at("nJ").i64() as i128;
            ok_nj += (integral && order_of(&pp) == nj) as u32;
            ok_prime += is_prime(nj as u64) as u32;
            for kn in r.at("kernels").arr() {
                nk += 1;
                let val = kn.at("val").i64();
                ok_lab += (label_from_val(p, c, val) == kn.at("label").str()) as u32;
            }
        }
        let nr = cen.rows.len() as u32;
        println!("INFO  census rows {nr}, kernels {nk}");
        t.check(&format!("census: c = f(t) mod p recomputed on {ok_c}/{nr} rows"), ok_c == nr);
        t.check(&format!("census: nJ = P(1) from recorded N and charpoly integral on {ok_nj}/{nr} rows"), ok_nj == nr);
        t.check(&format!("census: nJ prime on {ok_prime}/{nr} rows"), ok_prime == nr);
        t.check(&format!("census: label = chi(-1) chi(c) chi(val) recomputed on {ok_lab}/{nk} kernels"), ok_lab == nk);
    }
    println!("selftest: {} passed, {} failed", t.pass, t.fail);
    if t.fail > 0 {
        std::process::exit(1);
    }
}
