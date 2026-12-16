const N: usize = 31792;
fn cases() -> Vec<Vec<[usize; 2]>> {
    std::fs::read_to_string("top/support-4.tsv")
        .unwrap()
        .lines()
        .skip(1)
        .map(|l| {
            l.split('\t')
                .nth(2)
                .unwrap()
                .split(';')
                .map(|w| {
                    let mut a = w.split(',').map(|x| x.parse().unwrap());
                    let x = a.next().unwrap();
                    [x, a.next().unwrap_or(x)]
                })
                .collect()
        })
        .collect()
}
fn main() {
    let cs = cases();
    let mut seed = 15398u64;
    let mode = 10usize;
    let mut rand = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed as usize
    };
    // Fixed candidate bank from earlier searches. Used only to find examples.
    let lets = std::fs::read_to_string("moves")
        .unwrap()
        .lines()
        .map(|l| {
            l.split_whitespace()
                .map(|s| s.parse::<usize>().unwrap())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let (split, m1, m2) = (340, 436, 501);
    assert_eq!(lets.len(), 566);
    for (j, v) in lets.iter().enumerate() {
        assert_eq!(
            v.len(),
            if j < split {
                1
            } else if j < m1 {
                2
            } else {
                4
            }
        );
        assert!(v.iter().all(|s| (15504..N).contains(s)));
    }
    let n = lets.len();
    let mut cand = vec![];
    let mut seen = vec![false; N];
    for (i, r) in cs.iter().enumerate() {
        if i == 276 || i == 933 {
            continue;
        }
        for &[x, y] in r {
            if x == y {
                seen[x] = true;
            }
        }
        let row = lets
            .iter()
            .enumerate()
            .filter_map(|(j, a)| a.iter().any(|&x| seen[x]).then_some(j))
            .collect::<Vec<_>>();
        assert!(!row.is_empty(), "{i}");
        cand.push(row);
        for &[x, y] in r {
            seen[x] = false;
            seen[y] = false;
        }
    }
    let lookup = std::mem::take(&mut cand);
    let mut original = std::collections::BTreeMap::new();
    let mut ix = 0;
    for i in 0..cs.len() {
        if i == 276 || i == 933 {
            continue;
        }
        original.entry(lookup[ix].clone()).or_insert(vec![]).push(i);
        ix += 1;
    }
    let rows = original.values().cloned().collect::<Vec<_>>();
    let cand = original.into_keys().collect::<Vec<_>>();
    let shared = [
        15856, 15985, 15987, 16013, 16125, 19659, 20269, 20292, 21801, 23958, 24298, 25203, 25245,
        26323, 29861, 30144, 30781,
    ];
    let mut overlap = lets
        .iter()
        .map(|r| r.iter().filter(|x| shared.contains(x)).count())
        .collect::<Vec<_>>();
    overlap.push(0);
    let mut activeclass = vec![false; N];
    let mut total = 0;
    let mut limit = 15;
    let mem = cand;
    let mut col = vec![vec![]; n + 1];
    for (i, r) in mem.iter().enumerate() {
        for &j in r {
            col[j].push(i);
        }
    }
    eprintln!("slots {n} rows {}", mem.len());
    let mut a = [n; 26];
    let mut occ = vec![0u32; mem.len()];
    let mut best = 9999;
    let mut record = vec![];
    let mut weights = vec![1i32; mem.len()];
    let mut ban = vec![0; n + 1];
    let mut active = vec![false; n + 1];
    let mut unc = vec![];
    let mut loss = [0i32; 26];
    let mut gain = vec![0i32; n];
    let mut extra = vec![[0i32; 26]; n];
    let mut runbest = 10000;
    let mut last = 0;
    let mut starts = 0;
    let mut once = vec![vec![]; 26];
    let mut twice = vec![vec![]; 26 * 26];
    let mut masks = vec![0u64; n];
    let mut opts = vec![];
    let typ = |j: usize| {
        if j < split {
            3
        } else if j < m1 {
            0
        } else if j < m2 {
            1
        } else {
            2
        }
    };
    for step in 1..=1300000 {
        for v in &mut once {
            v.clear();
        }
        for v in &mut twice {
            v.clear();
        }
        if step == 1 || step - last > if mode & 2 == 0 { 600 } else { 4800 } {
            limit = 15 - rand() % (1 + mode % 5);
            starts += 1;
            last = step;
            runbest = 10000;
            weights.fill(1);
            ban.fill(0);
            for &j in &a {
                active[j] = false;
            }
            a = [n; 26];
            a[0] = split + rand() % (m1 - split);
            a[1] = m1 + rand() % (m2 - m1);
            a[2] = m2 + rand() % (n - m2);
            total = a.iter().map(|&j| overlap[j]).sum::<usize>();
            occ.fill(0);
            for (p, &j) in a.iter().enumerate() {
                active[j] = true;
                for &i in &col[j] {
                    occ[i] |= 1 << p;
                }
            }
        }
        unc.clear();
        loss.fill(0);
        gain.fill(0);
        extra.fill([0; 26]);
        for (i, &b) in occ.iter().enumerate() {
            let w = weights[i];
            if b == 0 {
                unc.push(i);
                for &j in &mem[i] {
                    gain[j] += w;
                }
            } else if b.is_power_of_two() {
                let z = b.trailing_zeros() as usize;
                once[z].push(i);
                loss[z] += w;
                for &j in &mem[i] {
                    extra[j][z] += w;
                }
            } else if b.count_ones() == 2 {
                twice[b.trailing_zeros() as usize * 26 + 31 - b.leading_zeros() as usize].push(i);
            }
        }
        if unc.len() < runbest {
            runbest = unc.len();
            last = step;
        }
        if unc.len() <= 6 || unc.len() < best {
            let mut misses = 0;
            for &j in &a {
                if j != n {
                    for &x in &lets[j] {
                        activeclass[x] = true;
                    }
                }
            }
            for &r in &unc {
                for &i in &rows[r] {
                    if !cs[i].iter().any(|&[x, y]| activeclass[x] && activeclass[y]) {
                        misses += 1;
                        if misses > 4 {
                            break;
                        }
                    }
                }
                if misses > 4 {
                    break;
                }
            }
            for &j in &a {
                if j != n {
                    for &x in &lets[j] {
                        activeclass[x] = false;
                    }
                }
            }
            if misses <= 2 || misses < best {
                best = misses;
                let mut ans = Vec::<usize>::new();
                for &j in &a {
                    if j != n {
                        ans.extend(&lets[j]);
                    }
                }
                println!("{step} {best} {ans:?}");
                record = ans;
                if best == 0 {
                    return;
                }
            }
        }
        let free = a.iter().position(|&j| j == n);
        if unc.is_empty() {
            break;
        }
        let targ = unc[rand() % unc.len()];
        let full = free.is_some() || rand() % 10 < if mode & 1 == 0 { 2 } else { 8 };
        let mut mv = (i32::MIN, 0usize, 0, 0);
        let mut run = |j: usize| {
            if active[j] || ban[j] > step {
                return;
            }
            for p in if j >= m2 {
                2..3
            } else if j >= m1 {
                1..2
            } else if j >= split {
                0..1
            } else if let Some(q) = free {
                q..q + 1
            } else {
                3..26
            } {
                if total + overlap[j] > limit + overlap[a[p]] {
                    continue;
                }
                let value = gain[j] + extra[j][p] - loss[p];
                if value >= mv.0 {
                    mv = mv.max((value, rand(), p, j));
                }
            }
        };
        if full {
            for j in 0..n {
                run(j);
            }
        } else {
            for &j in &mem[targ] {
                run(j);
            }
        }

        let mut bestmove = (mv.0, 0usize, mv.2, mv.3, 26, n);
        if free.is_none() && unc.len() <= 16 && (mv.0 <= 1 || rand() % 5 == 0) {
            let mut h = [(0i32, 0usize); 26];
            for k in 0..26 {
                h[k] = (loss[k] + (rand() % 8) as i32, k);
            }
            h.sort_unstable();
            for turn in 0..7 {
                let p = if turn < 3 {
                    turn
                } else if turn == 3 {
                    mv.2
                } else {
                    h[rand() % 13].1
                };
                let q = if rand() % 3 == 0 {
                    rand() % 26
                } else {
                    h[rand() % 15].1
                };
                if p == q {
                    continue;
                }
                let (p, q) = (p.min(q), p.max(q));
                let (u, v) = (p.min(3), q.min(3));
                let common = &twice[p * 26 + q];
                let sz = unc.len() + once[p].len() + once[q].len() + common.len();
                if sz > 64 {
                    continue;
                }
                let mut costs = [0u64; 7];
                let mut width = 0;
                let mut penalty = 0;
                opts.clear();
                for (k, &i) in unc
                    .iter()
                    .chain(&once[p])
                    .chain(&once[q])
                    .chain(common)
                    .enumerate()
                {
                    let mut w = weights[i];
                    if k >= unc.len() {
                        penalty += w;
                    }
                    let mut t = 0;
                    while w > 0 {
                        if w & 1 != 0 {
                            costs[t] |= 1 << k;
                        }
                        w >>= 1;
                        t += 1;
                    }
                    width = width.max(t);
                    for &j in &mem[i] {
                        if active[j] || ban[j] > step || typ(j) != u && typ(j) != v {
                            continue;
                        }
                        if masks[j] == 0 {
                            opts.push((0, j));
                        }
                        masks[j] |= 1 << k;
                    }
                }
                let score = |mask: u64| {
                    (0..width)
                        .map(|t| ((costs[t] & mask).count_ones() as i32) << t)
                        .sum::<i32>()
                };
                for opt in &mut opts {
                    opt.0 = score(masks[opt.1]);
                }
                opts.sort_unstable_by(|a, b| b.cmp(a));
                for (ix, &(s, j)) in opts.iter().enumerate() {
                    if 2 * s < penalty + bestmove.0 {
                        break;
                    }
                    for &(b, k) in &opts[ix + 1..] {
                        if s + b < penalty + bestmove.0 {
                            break;
                        }
                        if u != v && typ(k) == typ(j) {
                            continue;
                        }
                        if overlap[k] + overlap[j] + total > limit + overlap[a[p]] + overlap[a[q]] {
                            continue;
                        }
                        let change = s + b - penalty - score(masks[j] & masks[k]);
                        if change >= bestmove.0 {
                            let (j, k) = if typ(j) == u { (j, k) } else { (k, j) };
                            bestmove = bestmove.max((change, rand(), p, j, q, k));
                        }
                    }
                }
                for &(_, j) in &opts {
                    masks[j] = 0;
                }
            }
        }
        if bestmove.0 <= 0 {
            for &i in &unc {
                weights[i] = (weights[i] + 1).min(100);
            }
        }
        if mode & 4 != 0 && rand() % 60 == 0 {
            for v in &mut weights {
                *v = (*v + 1) / 2;
            }
        }
        if bestmove.0 == i32::MIN {
            ban.fill(0);
            continue;
        }
        let (_, _, p, j, q, k) = bestmove;
        for (p, j) in [(p, j), (q, k)] {
            if p == 26 {
                continue;
            }
            let old = a[p];
            total = total + overlap[j] - overlap[old];
            for &i in &col[old] {
                occ[i] &= !(1 << p);
            }
            for &i in &col[j] {
                occ[i] |= 1 << p;
            }
            active[old] = false;
            active[j] = true;
            ban[old] = step
                + if mode & 8 != 0 {
                    1 + rand() % 6
                } else {
                    4 + rand() % 16
                };
            a[p] = j;
        }
    }
    eprintln!("starts={starts}");
    assert_eq!(best, 3);
    std::fs::write(
        "candidate",
        record
            .iter()
            .map(|s| s.to_string())
            .collect::<Vec<_>>()
            .join(" ")
            + "\n",
    )
    .unwrap();
}
