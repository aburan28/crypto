//! Runs the round-3 toy panel and dumps one JSON record.
//! Usage: cargo run --release [--out runs/raw-result.json]

use fast_decomp_r3_toy::*;

fn main() {
    let mut out = String::from("{\"schema\":\"fast-decomp-r3/v1\",\"note\":\"[SCRATCH-UNCERTIFIED] toy panel, group-addition counted by probe/add counters\"");
    out.push_str(",\"fixtures\":[");
    for (fi, f) in FIXTURES.iter().enumerate() {
        if fi > 0 {
            out.push(',');
        }
        let c = Curve::new(f.p, f.a, f.b);
        let n = c.order();
        let mut rng = Rng::new(f.seed);
        let v = random_base(&c, f.b_base, &mut rng);
        let (sz_rand, tuples_rand) = sumset4_size(&c, &v);
        let spectrum = pair_spectrum(&c, &v);
        // generic oracle probes
        let mut oracle = GenericOracle::build(&c, &v);
        let _ = &spectrum;
        // planted hits and refusal probe counts
        let mut hit_probes = Vec::new();
        let mut refused = 0;
        for t in 0..20u64 {
            let mut r2 = Rng::new(f.seed ^ 0x77 ^ (t as u64).wrapping_mul(0x1000193));
            let idx: Vec<usize> = (0..4)
                .map(|_| (r2.below(f.b_base as u64)) as usize)
                .collect();
            if idx[0] == idx[1] || idx[2] == idx[3] {
                continue;
            }
            let r = c.add(c.add(v[idx[0]], v[idx[1]]), c.add(v[idx[2]], v[idx[3]]));
            let before = oracle.probes;
            if oracle.decide(&c, r).is_some() {
                hit_probes.push(oracle.probes - before);
            }
        }
        for t in 0..20u64 {
            let mut r2 = Rng::new(f.seed ^ 0x99 ^ (t as u64).wrapping_mul(0x1000193));
            let w = random_base(&c, 1, &mut r2);
            let before = oracle.probes;
            if oracle.decide(&c, w[0]).is_none() {
                refused += 1;
            }
        }
        // AP corner
        let mut rng_ap = Rng::new(f.seed ^ 0xA5A5);
        let v3 = random_base(&c, 3, &mut rng_ap);
        let (w, q) = (v3[0], v3[1]);
        let ap_same = key(w) == key(q);
        let (ap_sz, ap_oracle_points) = if ap_same {
            (0, 0)
        } else {
            let base = ap_base(&c, w, q, f.b_base);
            let (sz, _) = sumset4_size(&c, &base);
            (sz, 4 * f.b_base - 3)
        };
        // C2 character balance on a fresh base
        let mut rng_x = Rng::new(f.seed ^ 0x9B);
        let vx = random_base(&c, f.b_base, &mut rng_x);
        let t = vx[f.b_base / 2].0;
        let (mut plus, mut minus) = (0i64, 0i64);
        for pt in &vx {
            let x1 = pt.0;
            let s = c.addf(x1, t);
            let cc = c.m(x1.into(), t.into());
            let a0 = c.subf(cc, c.a.rem_euclid(c.p as i64) as u64);
            let ca = s as i128 * s as i128 - 4 * cc as i128;
            let cb = 2 * s as i128 * a0 as i128 - 4 * (cc as i128 * s as i128 + c.b as i128);
            let cc3 = a0 as i128 * a0 as i128 - 4 * c.b as i128 * s as i128;
            let aa = c.m(ca, 1);
            let bb = c.m(cb, 1);
            let cc2 = c.m(cc3, 1);
            let delta = c.subf(c.m(bb as i128, bb as i128), c.m(4i128, c.m(aa.into(), cc2.into()).into()));
            match c.legendre(delta) {
                1 => plus += 1,
                -1 => minus += 1,
                _ => {}
            }
        }
        let b = f.b_base;
        out.push_str(&format!(
            concat!(
                "{{\"p\":{p},\"a\":{a},\"bcur\":{bcur},\"group_order\":{n},\"B\":{b},",
                "\"random_sumset4\":{szr},\"random_tuples4\":{tr},",
                "\"pair_spectrum_size\":{ps},",
                "\"planted_hit_probe_counts\":[{hits}],\"non_member_refused\":{refused},\"non_member_trials\":20,",
                "\"ap_sumset4\":{apsz},\"ap_oracle_points\":{appts},\"ap_same_wq\":{apsame},",
                "",
                "\"char_plus\":{plus},\"char_minus\":{minus}}}"
            ),
            p = f.p,
            a = f.a,
            bcur = f.b,
            n = n,
            b = b,
            szr = sz_rand,
            tr = tuples_rand,
            ps = spectrum.len(),
            hits = hit_probes.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","),
            refused = refused,
            apsz = ap_sz,
            appts = ap_oracle_points,
            apsame = ap_same,
            plus = plus,
            minus = minus,
        ));
    }
    out.push_str("]");
    // GP (scalar-progression) corner on prime-order toy curves: the scalar
    // regime needs Z_r a field, which the composite-order #7867 fixtures lack.
    out.push_str(",\"gp_prime_order_panel\":[");
    let mut first_gp = true;
    for &p in &[251u64, 1019, 4093] {
        let c2 = find_prime_order_curve(p, 16).expect("prime-order toy curve");
        let r_ord = c2.order();
        let mut rng_gp = Rng::new(p ^ 0x0F17);
        let v1 = random_base(&c2, 1, &mut rng_gp);
        let (gp, ord, lambda) = gp_base_random(&c2, v1[0], f_b_for(p), &mut rng_gp);
        let (gp_sz, gp_tuples) = sumset4_size(&c2, &gp);
        if !first_gp {
            out.push(',');
        }
        first_gp = false;
        out.push_str(&format!(
            "{{\"p\":{},\"a\":{},\"b\":{},\"r\":{},\"B\":{},\"gp_sumset4\":{},\"gp_tuples4\":{},\"gp_ord\":{},\"gp_lambda\":{}}}",
            p, c2.a, c2.b, r_ord, f_b_for(p), gp_sz, gp_tuples, ord, lambda
        ));
    }
    out.push_str("]");
    out.push_str("}");

    let mut path = String::from("runs/raw-result.json");
    let args: Vec<String> = std::env::args().collect();
    if let Some(i) = args.iter().position(|a| a == "--out") {
        if let Some(p) = args.get(i + 1) {
            path = p.clone();
        }
    }
    if let Some(parent) = std::path::Path::new(&path).parent() {
        std::fs::create_dir_all(parent).expect("mkdir");
    }
    std::fs::write(&path, out).expect("write");
    println!("wrote {}", path);
}
