//! Deterministic weighted tabu search. Feasibility is checked separately.
const N: usize = 31792;
fn cases() -> Vec<Vec<[usize; 2]>> {
    std::fs::read_to_string(format!(
        "{}/top/support-4.tsv",
        std::env::args().nth(1).unwrap()
    ))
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
    let c = cs
        .iter()
        .map(|r| {
            r.iter()
                .filter(|e| e[0] == e[1])
                .map(|e| e[0])
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    let mut edges = vec![Vec::new(); N];
    for (i, r) in cs.iter().enumerate() {
        for &[x, y] in r {
            if x != y {
                edges[x].push((i, y));
                edges[y].push((i, x));
            }
        }
    }
    assert_eq!(usize::BITS, 64);
    assert_eq!(cs[276].len(), 176);
    let mut rng = 42usize;
    let mut rand = || {
        rng ^= rng << 13;
        rng ^= rng >> 7;
        rng ^= rng << 17;
        rng
    };
    let n = 34;
    let mut best = 2137;
    let mut starts = 0;
    let mut moves = 0u64;
    let mut visits = 0u64;
    let mut weights = vec![1; 2137];
    let mut keep = vec![0; n];
    let mut taboo = vec![0; N];
    let mut seen = vec![0; N];
    let mut clock = 0;
    let mut score = vec![0; N];
    let mut active = vec![];
    let mut ok = vec![0u64; 2137];
    let mut masks = vec![0u64; N];
    let mut pairs = vec![vec![]; 2137];
    let mut base = vec![vec![]; N];
    for (i, r) in c.iter().enumerate() {
        for &j in r {
            base[j].push(i);
        }
    }
    for step in 1..=50000 {
        if step % 1200 == 1 {
            starts += 1;
            weights.fill(1);
            keep.fill(0);
            let e = cs[276][rand() % 176];
            keep[0] = e[0];
            keep[1] = e[1];
        }
        ok.fill(0);
        for (p, &j) in keep.iter().enumerate() {
            masks[j] = 1 << p;
            for &i in &base[j] {
                ok[i] |= 1 << p;
            }
        }
        for r in &mut pairs {
            r.clear()
        }
        for (p, &j) in keep.iter().enumerate() {
            for &(i, k) in &edges[j] {
                if masks[k] != 0 {
                    ok[i] |= (1 << p) | masks[k];
                }
                pairs[i].push((1u64 << p, k));
            }
        }
        let miss = ok.iter().filter(|&&x| x == 0).count();
        if miss < best {
            best = miss;
            if best == 0 {
                keep.sort_unstable();
                let expected = std::fs::read_to_string("records/witness").unwrap();
                assert!(keep
                    .iter()
                    .copied()
                    .eq(expected.lines().map(|x| x.parse::<usize>().unwrap())));
                println!("SEARCH starts={starts} moves={moves} visits={visits} steps={step}");
                return;
            }
        }
        let mut bestmove = (i64::MIN, 0, 0, 0);
        for (p, &j) in keep.iter().enumerate() {
            if p < 2 {
                continue;
            }
            let mut cost = 0;
            for i in 0..2137 {
                if ok[i] & (1 << p) != 0 || ok[i] == 0 {
                    if keep.iter().enumerate().any(|(q, &k)| {
                        q != p
                            && ok[i] & (1 << q) != 0
                            && (base[k].binary_search(&i).is_ok()
                                || pairs[i].iter().any(|&(t, r)| r == k && t != (1 << p)))
                    }) {
                        continue;
                    }
                    cost += weights[i];
                    clock += 1;
                    for &k in c[i].iter().chain(
                        pairs[i]
                            .iter()
                            .filter(|&&(t, _)| t != (1 << p))
                            .map(|(_, k)| k),
                    ) {
                        visits += 1;
                        if taboo[k] < step && masks[k] == 0 && seen[k] != clock {
                            seen[k] = clock;
                            if score[k] == 0 {
                                active.push(k);
                            }
                            score[k] += weights[i];
                        }
                    }
                }
            }
            for k in active.drain(..) {
                let v = score[k] - cost;
                score[k] = 0;
                if v >= bestmove.0 {
                    bestmove = bestmove.max((v, rand(), p, k));
                }
            }
            if j == 0 {
                break;
            }
        }
        for &j in &keep {
            masks[j] = 0;
        }
        if bestmove.0
            <= -(weights
                .iter()
                .enumerate()
                .filter(|(i, _)| ok[*i] == 0)
                .map(|(_, w)| w)
                .sum::<i64>())
            || step % 9 == 0
        {
            for i in 0..2137 {
                if ok[i] == 0 {
                    weights[i] += 1;
                }
            }
        }
        moves += 1;
        let (_, _, p, k) = bestmove;
        taboo[keep[p]] = step + 5 + rand() % 20;
        keep[p] = k;
    }
    panic!("no cover found");
}
