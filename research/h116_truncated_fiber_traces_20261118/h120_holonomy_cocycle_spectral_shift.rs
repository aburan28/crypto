#[allow(dead_code)]
mod inherited {
    include!("h117_quadratic_trace_holonomy.rs");

    use std::collections::BTreeMap;

    const H120_PROTOCOL: &str = "H120-HOLONOMY-COCYCLE-SPECTRAL-SHIFT-OOS-001";
    const H120_SEEDS_SHA256: &str =
        "e9f7b656cd4673ac5e4d71c45b9d0502a8d07b7c441ebf3d3ad78a36370eca50";
    const H120_MASTER_HEX: &str =
        "59fa9b6468e456c62ccf624c45023c2c62867519c072ce95e8bf846f1b037d7c";
    const H120_REPLICATES: u64 = 4096;

    #[derive(Clone, Copy)]
    struct Projection {
        q: u64,
        e: u64,
        eligible: bool,
        vx: u64,
        vy: u64,
    }

    #[derive(Clone, Copy)]
    struct H120Spec {
        arm: &'static str,
        slug: &'static str,
        p: u64,
        a: u64,
        b: u64,
        r: u64,
        trace: u64,
        m: u64,
        j: u64,
        nu: u64,
        gx: u64,
        gy: u64,
        primary_q: u64,
        projections: &'static [Projection],
    }

    const H120_PANEL: [H120Spec; 8] = [
        H120Spec {
            arm: "control",
            slug: "h120-control-463-1-5",
            p: 463,
            a: 1,
            b: 5,
            r: 457,
            trace: 7,
            m: 471,
            j: 32,
            nu: 3,
            gx: 2,
            gy: 101,
            primary_q: 157,
            projections: &[
                Projection {
                    q: 157,
                    e: 114,
                    eligible: false,
                    vx: 6,
                    vy: 34,
                },
                Projection {
                    q: 3,
                    e: 228,
                    eligible: false,
                    vx: 255,
                    vy: 171,
                },
            ],
        },
        H120Spec {
            arm: "control",
            slug: "h120-control-467-1-1",
            p: 467,
            a: 1,
            b: 1,
            r: 443,
            trace: 25,
            m: 493,
            j: 464,
            nu: 2,
            gx: 0,
            gy: 1,
            primary_q: 17,
            projections: &[
                Projection {
                    q: 17,
                    e: 221,
                    eligible: false,
                    vx: 143,
                    vy: 184,
                },
                Projection {
                    q: 29,
                    e: 442,
                    eligible: false,
                    vx: 30,
                    vy: 109,
                },
            ],
        },
        H120Spec {
            arm: "control",
            slug: "h120-control-479-1-88",
            p: 479,
            a: 1,
            b: 88,
            r: 467,
            trace: 13,
            m: 493,
            j: 306,
            nu: 13,
            gx: 0,
            gy: 137,
            primary_q: 17,
            projections: &[
                Projection {
                    q: 17,
                    e: 233,
                    eligible: false,
                    vx: 35,
                    vy: 199,
                },
                Projection {
                    q: 29,
                    e: 466,
                    eligible: false,
                    vx: 6,
                    vy: 150,
                },
            ],
        },
        H120Spec {
            arm: "control",
            slug: "h120-control-487-1-28",
            p: 487,
            a: 1,
            b: 28,
            r: 467,
            trace: 21,
            m: 509,
            j: 460,
            nu: 3,
            gx: 1,
            gy: 70,
            primary_q: 509,
            projections: &[Projection {
                q: 509,
                e: 466,
                eligible: false,
                vx: 0,
                vy: 114,
            }],
        },
        H120Spec {
            arm: "stress",
            slug: "h120-stress-491-2-217",
            p: 491,
            a: 2,
            b: 217,
            r: 449,
            trace: 43,
            m: 535,
            j: 459,
            nu: 2,
            gx: 1,
            gy: 165,
            primary_q: 5,
            projections: &[
                Projection {
                    q: 5,
                    e: 14,
                    eligible: true,
                    vx: 56,
                    vy: 136,
                },
                Projection {
                    q: 107,
                    e: 448,
                    eligible: false,
                    vx: 5,
                    vy: 118,
                },
            ],
        },
        H120Spec {
            arm: "stress",
            slug: "h120-stress-547-1-8",
            p: 547,
            a: 1,
            b: 8,
            r: 521,
            trace: 27,
            m: 575,
            j: 100,
            nu: 2,
            gx: 1,
            gy: 253,
            primary_q: 5,
            projections: &[
                Projection {
                    q: 5,
                    e: 10,
                    eligible: true,
                    vx: 361,
                    vy: 22,
                },
                Projection {
                    q: 23,
                    e: 520,
                    eligible: false,
                    vx: 29,
                    vy: 267,
                },
            ],
        },
        H120Spec {
            arm: "stress",
            slug: "h120-stress-571-1-43",
            p: 571,
            a: 1,
            b: 43,
            r: 547,
            trace: 25,
            m: 597,
            j: 320,
            nu: 2,
            gx: 0,
            gy: 155,
            primary_q: 3,
            projections: &[
                Projection {
                    q: 3,
                    e: 14,
                    eligible: true,
                    vx: 264,
                    vy: 66,
                },
                Projection {
                    q: 199,
                    e: 39,
                    eligible: false,
                    vx: 2,
                    vy: 45,
                },
            ],
        },
        H120Spec {
            arm: "stress",
            slug: "h120-stress-607-1-43",
            p: 607,
            a: 1,
            b: 43,
            r: 601,
            trace: 7,
            m: 615,
            j: 188,
            nu: 3,
            gx: 0,
            gy: 154,
            primary_q: 5,
            projections: &[
                Projection {
                    q: 5,
                    e: 12,
                    eligible: true,
                    vx: 149,
                    vy: 186,
                },
                Projection {
                    q: 3,
                    e: 75,
                    eligible: false,
                    vx: 107,
                    vy: 99,
                },
                Projection {
                    q: 41,
                    e: 600,
                    eligible: false,
                    vx: 6,
                    vy: 257,
                },
            ],
        },
    ];

    #[derive(Clone, Copy, Default)]
    struct Stats {
        inserts: u64,
        lookups: u64,
        bm_mul: u64,
        bm_add: u64,
        bm_inv: u64,
        pred_mul: u64,
        pred_add: u64,
        pair_swaps: u64,
        orientation_flips: u64,
        seed_derivations: u64,
        basis_checks: u64,
    }
    impl Stats {
        fn json(self) -> String {
            format!("{{\"index_insertions\":{},\"index_lookups\":{},\"bm_mul\":{},\"bm_add\":{},\"bm_inv\":{},\"prediction_mul\":{},\"prediction_add\":{},\"pair_swaps\":{},\"orientation_flips\":{},\"seed_derivations\":{},\"basis_checks\":{}}}",self.inserts,self.lookups,self.bm_mul,self.bm_add,self.bm_inv,self.pred_mul,self.pred_add,self.pair_swaps,self.orientation_flips,self.seed_derivations,self.basis_checks)
        }
    }

    #[derive(Clone)]
    struct Sequence {
        spec: H120Spec,
        projection: Projection,
        values: Vec<u64>,
        b: u64,
        prefix_order: usize,
        cyclic_order: usize,
        matches: u64,
        heldout: u64,
        exact: bool,
        recurrence: Vec<u64>,
    }

    struct Output {
        result: String,
        ledger: String,
        streams: String,
    }

    fn mod_add(x: u64, y: u64, q: u64, stats: &mut Stats) -> u64 {
        stats.bm_add += 1;
        (x + y) % q
    }
    fn mod_sub(x: u64, y: u64, q: u64, stats: &mut Stats) -> u64 {
        stats.bm_add += 1;
        (x + q - y) % q
    }
    fn mod_mul(x: u64, y: u64, q: u64, stats: &mut Stats) -> u64 {
        stats.bm_mul += 1;
        ((x as u128 * y as u128) % q as u128) as u64
    }
    fn mod_pow(mut x: u64, mut n: u64, q: u64, stats: &mut Stats) -> u64 {
        let mut z = 1;
        while n > 0 {
            if n & 1 == 1 {
                z = mod_mul(z, x, q, stats)
            }
            n >>= 1;
            if n > 0 {
                x = mod_mul(x, x, q, stats)
            }
        }
        z
    }
    fn mod_inv(x: u64, q: u64, stats: &mut Stats) -> Result<u64, String> {
        if x == 0 {
            return Err("H120 zero recurrence denominator".into());
        }
        stats.bm_inv += 1;
        Ok(mod_pow(x, q - 2, q, stats))
    }

    fn bm(sequence: &[u64], q: u64, stats: &mut Stats) -> Result<Vec<u64>, String> {
        let mut c = vec![1_u64];
        let mut old = vec![1_u64];
        let mut l = 0_usize;
        let mut shift = 1_usize;
        let mut discrepancy_old = 1_u64;
        for n in 0..sequence.len() {
            let mut discrepancy = sequence[n] % q;
            for i in 1..=l {
                discrepancy = mod_add(
                    discrepancy,
                    mod_mul(c[i], sequence[n - i], q, stats),
                    q,
                    stats,
                )
            }
            if discrepancy == 0 {
                shift += 1;
                continue;
            }
            let saved = c.clone();
            let scale = mod_mul(discrepancy, mod_inv(discrepancy_old, q, stats)?, q, stats);
            if c.len() < old.len() + shift {
                c.resize(old.len() + shift, 0)
            }
            for (i, &coefficient) in old.iter().enumerate() {
                let index = i + shift;
                c[index] = mod_sub(c[index], mod_mul(scale, coefficient, q, stats), q, stats)
            }
            if 2 * l <= n {
                l = n + 1 - l;
                old = saved;
                discrepancy_old = discrepancy;
                shift = 1
            } else {
                shift += 1
            }
        }
        c.resize(l + 1, 0);
        Ok(c)
    }

    fn predict(
        sequence: &[u64],
        prefix: usize,
        recurrence: &[u64],
        q: u64,
        stats: &mut Stats,
    ) -> (u64, u64) {
        let order = recurrence.len() - 1;
        let mut generated = sequence[..prefix].to_vec();
        let mut matches = 0;
        let mut total = 0;
        for n in prefix..sequence.len() {
            let value = if order == 0 {
                0
            } else {
                let mut sum = 0;
                for i in 1..=order {
                    stats.pred_mul += 1;
                    stats.pred_add += 1;
                    sum = (sum + (recurrence[i] as u128 * generated[n - i] as u128) as u64) % q
                }
                if sum == 0 {
                    0
                } else {
                    q - sum
                }
            };
            matches += u64::from(value == sequence[n]);
            total += 1;
            generated.push(value);
        }
        (matches, total)
    }

    fn floor_sqrt(n: u64) -> u64 {
        let mut z = 0;
        while (z + 1) * (z + 1) <= n {
            z += 1
        }
        z
    }
    fn spectrally_eligible(q: u64, e: u64, r: u64) -> bool {
        if e > floor_sqrt(r - 1) {
            return false;
        }
        let limit = (r as u128).pow(4);
        let mut power = 1_u128;
        for _ in 0..e {
            power *= q as u128;
            if power > limit {
                return false;
            }
        }
        true
    }
    fn master() -> Result<[u8; 32], String> {
        let mut out = [0; 32];
        for (i, x) in out.iter_mut().enumerate() {
            *x = u8::from_str_radix(&H120_MASTER_HEX[2 * i..2 * i + 2], 16)
                .map_err(|e| e.to_string())?
        }
        Ok(out)
    }
    fn child(domain: &str, master: &[u8; 32], replicate: u64, slug: &str, q: u64) -> u64 {
        let mut bytes = Vec::new();
        bytes.extend_from_slice(domain.as_bytes());
        bytes.push(0);
        bytes.extend_from_slice(master);
        bytes.extend_from_slice(&replicate.to_be_bytes());
        bytes.extend_from_slice(&(slug.len() as u16).to_be_bytes());
        bytes.extend_from_slice(slug.as_bytes());
        bytes.extend_from_slice(&q.to_be_bytes());
        u64::from_be_bytes(
            sha256_impl::sha256(&bytes)[..8]
                .try_into()
                .expect("eight bytes"),
        )
    }
    fn h120_splitmix(state: &mut u64) -> u64 {
        *state = state.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = *state;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    fn index_table(
        curve: Curve,
        generator: Pt,
        order: u64,
        ops: &mut Ops,
        stats: &mut Stats,
    ) -> Result<BTreeMap<Pt, u64>, String> {
        let mut table = BTreeMap::new();
        let mut point = Pt::O;
        for i in 0..order {
            if table.insert(point, i).is_some() {
                return Err("H120 index repeats early".into());
            }
            stats.inserts += 1;
            point = curve.add(point, generator, ops)?
        }
        if point != Pt::O {
            return Err("H120 index wrong order".into());
        }
        Ok(table)
    }

    fn h120_select(
        curve: Curve,
        target: Pt,
        r: u64,
        anti: &[Pt],
        ops: &mut Ops,
    ) -> Result<(Pt, Pt, String), String> {
        let rational = curve.mul((r + 1) / 2, target, ops)?;
        let mut best: Option<([u64; 4], Pt, Pt)> = None;
        let mut rational_count = 0;
        let mut spectrum = Vec::with_capacity(anti.len());
        for &t in anti {
            let point = curve.add(rational, t, ops)?;
            if curve.add(point, curve.frob(point), ops)? != target {
                return Err("H120 trace identity".into());
            }
            let h = curve.sub(curve.frob(point), point, ops)?;
            spectrum.push(point_text(h));
            if point == rational {
                rational_count += 1;
                continue;
            }
            let key = tuple(point)?;
            if best.map_or(true, |old| key < old.0) {
                best = Some((key, point, h))
            }
        }
        if rational_count != 1 {
            return Err("H120 rational section count".into());
        }
        spectrum.sort();
        let digest = sha_hex(spectrum.join("\n").as_bytes());
        let (_, point, h) = best.ok_or("H120 empty nonrational fiber")?;
        Ok((point, h, digest))
    }

    fn j(curve: Curve, ops: &mut Ops) -> Result<u64, String> {
        let a3 = curve.fp_mul(curve.fp_mul(curve.a, curve.a, ops), curve.a, ops);
        let four = curve.fp_mul(4 % curve.p, a3, ops);
        let b2 = curve.fp_mul(curve.b, curve.b, ops);
        let denominator = curve.fp_add(four, curve.fp_mul(27 % curve.p, b2, ops), ops);
        Ok(curve.fp_mul(
            curve.fp_mul(1728 % curve.p, four, ops),
            curve.fp_inv(denominator, ops)?,
            ops,
        ))
    }
    fn alt_basis(curve: Curve, ops: &mut Ops) -> Result<u64, String> {
        for nu2 in 2..curve.p {
            if nu2 == curve.nu || curve.legendre(nu2, ops) != -1 {
                continue;
            }
            let ratio = curve.fp_mul(nu2, curve.fp_inv(curve.nu, ops)?, ops);
            for lambda in 1..curve.p {
                if curve.fp_mul(lambda, lambda, ops) == ratio {
                    return Ok(lambda);
                }
            }
        }
        Err("H120 no alternate basis".into())
    }

    fn null_values(
        sequence: &Sequence,
        master: &[u8; 32],
        replicate: u64,
        stats: &mut Stats,
        streams: &mut String,
    ) -> Vec<u64> {
        let pairs = ((sequence.spec.r - 1) / 2) as usize;
        let pseed = child(
            "h120-holonomy-cocycle-spectral-shift/pair-null-permutation/v1",
            master,
            replicate,
            sequence.spec.slug,
            sequence.projection.q,
        );
        let oseed = child(
            "h120-holonomy-cocycle-spectral-shift/pair-null-orientation/v1",
            master,
            replicate,
            sequence.spec.slug,
            sequence.projection.q,
        );
        stats.seed_derivations += 2;
        streams.push_str(&format!(
            "pair-null-permutation\t{replicate}\t{}\t{}\t{pseed}\n",
            sequence.spec.slug, sequence.projection.q
        ));
        streams.push_str(&format!(
            "pair-null-orientation\t{replicate}\t{}\t{}\t{oseed}\n",
            sequence.spec.slug, sequence.projection.q
        ));
        let mut source: (Vec<u64>, Vec<usize>) = (
            (1..=pairs).map(|d| sequence.values[d]).collect(),
            (0..pairs).collect(),
        );
        let mut state = pseed;
        for i in (1..pairs).rev() {
            let j = (h120_splitmix(&mut state) as usize) % (i + 1);
            source.1.swap(i, j);
            stats.pair_swaps += u64::from(i != j)
        }
        let mut out = vec![0; sequence.spec.r as usize];
        let mut orientation = oseed;
        for destination in 1..=pairs {
            let value = source.0[source.1[destination - 1]];
            let flip = h120_splitmix(&mut orientation) & 1 == 1;
            let chosen = if flip && (value != 0) {
                sequence.projection.q - value
            } else {
                value
            };
            stats.orientation_flips += u64::from(flip);
            out[destination] = chosen;
            out[sequence.spec.r as usize - destination] = if chosen == 0 {
                0
            } else {
                sequence.projection.q - chosen
            }
        }
        out
    }

    fn h120_execute(seeds_path: &Path) -> Result<Output, String> {
        if file_hash(seeds_path)? != H120_SEEDS_SHA256 {
            return Err("H120 seed hash mismatch".into());
        }
        let master = master()?;
        let mut setup_ops = Ops::default();
        let mut input_ops = Ops::default();
        let mut query_ops = Ops::default();
        let mut stats = Stats::default();
        let mut ledger=String::from("arm\tslug\tq\te\teligible\tprimary\td\tqx\tqy\tsx0\tsx1\tsy0\tsy1\tholonomy\tprojected\tz\n");
        let mut streams = String::from("kind\treplicate\tslug\tq\tseed\n");
        let mut sequences = Vec::new();
        let mut basis_mismatches = 0_u64;
        let mut negation_mismatches = 0_u64;
        let mut spectrum_checks = 0_u64;
        for spec in H120_PANEL {
            let curve = Curve {
                p: spec.p,
                a: spec.a,
                b: spec.b,
                nu: spec.nu,
            };
            if least_nonsquare(spec.p)? != spec.nu
                || j(curve, &mut setup_ops)? != spec.j
                || spec.m != spec.p + 1 + spec.trace
            {
                return Err(format!("{} frozen identity", spec.slug));
            }
            let base = curve.base_points(&mut setup_ops);
            let generator = Pt::A {
                x: F2 { a: spec.gx, b: 0 },
                y: F2 { a: spec.gy, b: 0 },
            };
            if base.len() as u64 != spec.r || !base.contains(&generator) {
                return Err(format!("{} base", spec.slug));
            }
            let anti = curve.anti_fixed(&mut setup_ops)?;
            if anti.len() as u64 != spec.m {
                return Err(format!("{} anti cardinality", spec.slug));
            }
            let lambda = alt_basis(curve, &mut setup_ops)?;
            let lambda_inv = curve.fp_inv(lambda, &mut setup_ops)?;
            let mut rows = Vec::new();
            let mut spectrum_digest: Option<String> = None;
            for d in 1..spec.r {
                let target = curve.mul(d, generator, &mut input_ops)?;
                let (selected, h, digest) =
                    h120_select(curve, target, spec.r, &anti, &mut query_ops)?;
                if let Some(expected) = &spectrum_digest {
                    if expected != &digest {
                        return Err("H120 target-dependent spectrum".into());
                    }
                } else {
                    spectrum_digest = Some(digest)
                }
                spectrum_checks += 1;
                let Pt::A { y: hy, .. } = h else {
                    return Err("H120 zero holonomy".into());
                };
                let coefficient = curve.fp_mul(hy.b, lambda_inv, &mut query_ops);
                let reconstructed = curve.fp_mul(coefficient, lambda, &mut query_ops);
                basis_mismatches += u64::from(reconstructed != hy.b);
                stats.basis_checks += 1;
                rows.push((d, target, selected, h))
            }
            for projection in spec.projections {
                if projection.eligible != spectrally_eligible(projection.q, projection.e, spec.r) {
                    return Err("H120 frozen spectral eligibility".into());
                }
                let v = Pt::A {
                    x: F2 {
                        a: projection.vx,
                        b: 0,
                    },
                    y: F2 {
                        a: 0,
                        b: projection.vy,
                    },
                };
                let table = index_table(curve, v, projection.q, &mut setup_ops, &mut stats)?;
                let mut values = vec![0_u64; spec.r as usize];
                for &(d, target, selected, h) in &rows {
                    let projected = curve.mul(spec.m / projection.q, h, &mut query_ops)?;
                    let z = *table.get(&projected).ok_or("H120 projection absent")?;
                    stats.lookups += 1;
                    values[d as usize] = z;
                    let Pt::A { x: qx, y: qy } = target else {
                        return Err("H120 target infinity".into());
                    };
                    let Pt::A { x: sx, y: sy } = selected else {
                        return Err("H120 selected infinity".into());
                    };
                    ledger.push_str(&format!(
                        "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                        spec.arm,
                        spec.slug,
                        projection.q,
                        projection.e,
                        u8::from(projection.eligible),
                        u8::from(projection.q == spec.primary_q),
                        d,
                        qx.a,
                        qy.a,
                        sx.a,
                        sx.b,
                        sy.a,
                        sy.b,
                        point_text(h),
                        point_text(projected),
                        z
                    ))
                }
                for d in 1..=(spec.r - 1) / 2 {
                    let left = values[d as usize];
                    let right = values[(spec.r - d) as usize];
                    negation_mismatches +=
                        u64::from(right != if left == 0 { 0 } else { projection.q - left })
                }
                let b = floor_sqrt(spec.r - 1);
                let prefix = (2 * b) as usize;
                let recurrence = bm(&values[..prefix], projection.q, &mut stats)?;
                let (matches, heldout) =
                    predict(&values, prefix, &recurrence, projection.q, &mut stats);
                let mut doubled = values.clone();
                doubled.extend_from_slice(&values);
                let cyclic = bm(&doubled, projection.q, &mut stats)?.len() - 1;
                let order = recurrence.len() - 1;
                let exact =
                    order > 0 && order == cyclic && order <= b as usize && matches == heldout;
                sequences.push(Sequence {
                    spec,
                    projection: *projection,
                    values,
                    b,
                    prefix_order: order,
                    cyclic_order: cyclic,
                    matches,
                    heldout,
                    exact,
                    recurrence,
                });
            }
        }
        if basis_mismatches + negation_mismatches != 0 {
            return Err("H120 semantic mismatch".into());
        }
        let primaries: Vec<usize> = sequences
            .iter()
            .enumerate()
            .filter(|(_, s)| s.spec.arm == "stress" && s.projection.q == s.spec.primary_q)
            .map(|(i, _)| i)
            .collect();
        if primaries.len() != 4 {
            return Err("H120 primary count".into());
        }
        let observed: u64 = primaries.iter().map(|&i| sequences[i].matches).sum();
        let mut exceedances = 0_u64;
        for replicate in 0..H120_REPLICATES {
            let mut statistic = 0;
            for &i in &primaries {
                let null = null_values(&sequences[i], &master, replicate, &mut stats, &mut streams);
                let prefix = (2 * sequences[i].b) as usize;
                let recurrence = bm(&null[..prefix], sequences[i].projection.q, &mut stats)?;
                statistic += predict(
                    &null,
                    prefix,
                    &recurrence,
                    sequences[i].projection.q,
                    &mut stats,
                )
                .0
            }
            exceedances += u64::from(statistic >= observed)
        }
        let mut planted_failures = 0;
        let mut rational_zero_failures = 0;
        for sequence in &sequences {
            let q = sequence.projection.q;
            let mut planted = vec![0_u64, 1];
            while planted.len() < sequence.spec.r as usize {
                let n = planted.len();
                planted.push((planted[n - 1] + planted[n - 2]) % q)
            }
            let prefix = (2 * sequence.b) as usize;
            let recurrence = bm(&planted[..prefix], q, &mut stats)?;
            let (matches, total) = predict(&planted, prefix, &recurrence, q, &mut stats);
            planted_failures += u64::from(recurrence.len() - 1 != 2 || matches != total);
            let zero = vec![0_u64; sequence.spec.r as usize];
            let zero_recurrence = bm(&zero[..prefix], q, &mut stats)?;
            let (zero_matches, zero_total) =
                predict(&zero, prefix, &zero_recurrence, q, &mut stats);
            let mut doubled = zero.clone();
            doubled.extend_from_slice(&zero);
            rational_zero_failures += u64::from(
                zero_recurrence.len() != 1
                    || zero_matches != zero_total
                    || bm(&doubled, q, &mut stats)?.len() != 1,
            )
        }
        let exact_primaries = primaries.iter().filter(|&&i| sequences[i].exact).count();
        let association = (exceedances + 1) * 20 <= 4097;
        let verdict = if exact_primaries == 4 {
            "EXACT_SHORT_RECURRENCES_REQUIRE_SPECTRAL_RECOVERY"
        } else if association {
            "PREFIX_ASSOCIATED_NONEXACT"
        } else {
            "NO_SHORT_RECURRENCE"
        };
        let sequence_json=sequences.iter().map(|s|{let delta=(0..s.values.len()).map(|d|(s.values[(d+1)%s.values.len()]+s.projection.q-s.values[d])%s.projection.q).map(|x|x.to_string()).collect::<Vec<_>>().join(",");format!("{{\"arm\":\"{}\",\"slug\":\"{}\",\"q\":{},\"e\":{},\"eligible\":{},\"primary\":{},\"projection_generator\":\"{},{},{},{}\",\"B\":{},\"prefix_order\":{},\"cyclic_order\":{},\"cyclic_multiple_of_e\":{},\"heldout_matches\":{},\"heldout_total\":{},\"exact_short\":{},\"difference_sha256\":\"{}\",\"recurrence\":[{}]}}",s.spec.arm,s.spec.slug,s.projection.q,s.projection.e,s.projection.eligible,s.projection.q==s.spec.primary_q,s.projection.vx,0,0,s.projection.vy,s.b,s.prefix_order,s.cyclic_order,s.cyclic_order as u64%s.projection.e==0,s.matches,s.heldout,s.exact,sha_hex(delta.as_bytes()),s.recurrence.iter().map(u64::to_string).collect::<Vec<_>>().join(","))}).collect::<Vec<_>>().join(",");
        let result=format!("{{\"schema\":\"isogeny-labs/h120-holonomy-cocycle-spectral-shift-result/v1\",\"protocol_id\":\"{}\",\"verdict\":\"{}\",\"curves\":8,\"sequences\":{},\"stress_primaries\":4,\"observed_heldout_matches\":{},\"null_exceedances\":{},\"empirical_p_num\":{},\"empirical_p_den\":4097,\"association_pass\":{},\"exact_primary_count\":{},\"spectral_recoveries\":0,\"basis_mismatches\":{},\"negation_mismatches\":{},\"spectrum_checks\":{},\"planted_failures\":{},\"rational_zero_failures\":{},\"setup_ops\":{},\"input_ops\":{},\"query_ops\":{},\"statistics_ops\":{},\"spectral_ops\":{{\"field_operations\":0}},\"exponent_recovery_ops\":{{\"candidate_exponents\":0}},\"ledger_sha256\":\"{}\",\"seed_streams_sha256\":\"{}\",\"sequence_results\":[{}]}}\n",H120_PROTOCOL,verdict,sequences.len(),observed,exceedances,exceedances+1,association,exact_primaries,basis_mismatches,negation_mismatches,spectrum_checks,planted_failures,rational_zero_failures,setup_ops.json(),input_ops.json(),query_ops.json(),stats.json(),sha_hex(ledger.as_bytes()),sha_hex(streams.as_bytes()),sequence_json);
        Ok(Output {
            result,
            ledger,
            streams,
        })
    }

    fn h120_selftest() -> Result<(), String> {
        let mut stats = Stats::default();
        let fibonacci = [0, 1, 1, 2, 3, 5, 8, 13, 21, 34, 55, 89].map(|x| x % 101);
        let recurrence = bm(&fibonacci[..8], 101, &mut stats)?;
        let (matches, total) = predict(&fibonacci, 8, &recurrence, 101, &mut stats);
        if recurrence.len() != 3 || matches != total {
            return Err("H120 recurrence selftest".into());
        }
        let zero = vec![0; 20];
        if bm(&zero, 5, &mut stats)?.len() != 1 {
            return Err("H120 zero selftest".into());
        }
        println!("h120 holonomy cocycle spectral-shift selftest: pass recurrence_order=2");
        Ok(())
    }

    pub fn entry() -> Result<(), String> {
        let args: Vec<String> = std::env::args().collect();
        match args.get(1).map(String::as_str){Some("--selftest")if args.len()==2=>h120_selftest(),Some("run")if args.len()==6=>{let output=h120_execute(Path::new(&args[2]))?;fs::write(&args[3],output.result).map_err(|e|e.to_string())?;fs::write(&args[4],output.ledger).map_err(|e|e.to_string())?;fs::write(&args[5],output.streams).map_err(|e|e.to_string())?;Ok(())},_=>Err("usage: h120_holonomy_cocycle_spectral_shift --selftest | run SEEDS RESULT LEDGER STREAMS".into())}
    }
}

fn main() {
    if let Err(error) = inherited::entry() {
        eprintln!("h120 holonomy cocycle spectral-shift error: {error}");
        std::process::exit(1)
    }
}
