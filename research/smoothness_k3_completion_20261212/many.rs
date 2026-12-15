use super::*;
// Enumerate each connected outsider set from its least vertex.
// A linked row may use ANY of the 26 seed zeros, including deletions.
fn connected(
    v: &mut Vec<usize>,
    adj: &[Vec<(usize, u32)>],
    link: &[u32],
    p: u32,
    pats: &mut [BTreeSet<u32>],
) {
    pats[v.len()].insert(p);
    if v.len() == 5 {
        return;
    }
    let mut ns = BTreeMap::new();
    for &x in v.iter() {
        for &(y, e) in &adj[x] {
            if y > v[0] && !v.contains(&y) {
                *ns.entry(y).or_insert(0) |= e;
            }
        }
    }
    for (y, e) in ns {
        v.push(y);
        connected(v, adj, link, p | e | link[y], pats);
        v.pop();
    }
}
pub(super) fn run(m: &Model, seeds: &[Vec<usize>]) {
    let mut out = String::from(
        "seed\tadded\tmasks\tmax_rows\teligible_masks\tpairs\toptimistic_pass\trefinements\n",
    );
    let mut best = vec![BTreeSet::from([0u32])];
    for d in 1..=3 {
        let mut next = BTreeSet::new();
        for &s in &best[d - 1] {
            for &(_, h) in &m.singles {
                next.insert(s | h);
            }
        }
        assert_eq!(
            next.iter().map(|v| v.count_ones()).max().unwrap(),
            [0, 10, 16, 20][d]
        );
        best.push(next);
    }
    for (id, st) in seeds.iter().enumerate() {
        let mut link = vec![0; N];
        let mut adj = vec![vec![]; N];
        for &(x, y, e) in &m.edges {
            if st.contains(&x) {
                link[y] |= e;
            } else if st.contains(&y) {
                link[x] |= e;
            } else {
                adj[x].push((y, e));
                adj[y].push((x, e));
            }
        }
        let mut pats = vec![BTreeSet::new(); 6];
        for j in FIRST..N {
            if m.g[j] == 0 && !st.contains(&j) {
                connected(&mut vec![j], &adj, &link, link[j], &mut pats);
            }
        }
        for d in 2..=5 {
            let mut all = pats[d].clone();
            for e in 1..d {
                for &x in &pats[e] {
                    for &y in &pats[d - e] {
                        all.insert(x | y);
                    }
                }
            }
            pats[d] = all;

            // The union is an overestimate. Components can overlap and use all seed links.
            // An isolate with mask zero also allows fewer than d outsiders.
            assert!(pats[1].contains(&0));
            let max = pats[d].iter().map(|x| x.count_ones()).max().unwrap();
            let k = 5 - d;
            // Buying both rare endpoints leaves room for at most k-2 singletons.
            if k >= 2 {
                assert!(max + 2 + [0, 10][k - 2] < 24);
            }
            let pass = pats[d]
                .iter()
                .copied()
                .filter(|&x| best[k].iter().any(|&s| x | s == FULL))
                .collect::<Vec<_>>();
            let mut pairs = 0;
            let mut optimistic = 0;
            let mut refine = 0;
            if d > 2 {
                assert!(pass.is_empty());
            } else {
                // Zero or one outsider cannot cover enough. Check each distinct
                // two-outsider pair against a superset retaining all 26 seed slots.
                assert!(pats[1].iter().all(|p| !pass.contains(p)));
                let pool = (FIRST..N)
                    .filter(|&x| m.g[x] == 0 && !st.contains(&x))
                    .collect::<Vec<_>>();
                let mut hits = vec![vec![]; pass.len()];
                let mut extra = vec![0; N];
                for (i, &x) in pool.iter().enumerate() {
                    for &(y, e) in &adj[x] {
                        extra[y] = e;
                    }
                    for &y in &pool[..i] {
                        let p = link[x] | link[y] | extra[y];
                        if let Some(t) = pass.iter().position(|&v| v == p) {
                            hits[t].push([x, y]);
                        }
                    }
                    for &(y, _) in &adj[x] {
                        extra[y] = 0;
                    }
                }
                for (p, arrivals) in pass.iter().zip(hits) {
                    if arrivals.is_empty() {
                        continue;
                    }
                    let b = bank(m, *p, 3);
                    let solver = Solver::new(m, &b);
                    for xy in arrivals {
                        pairs += 1;
                        let mut z = st.clone();
                        z.extend(xy);
                        if solver.solve(m, &z, &mut 0).is_none() {
                            continue;
                        }
                        optimistic += 1;
                        for i in 0..26 {
                            for j in 0..i {
                                refine += 1;
                                let mut v = z.clone();
                                v.remove(i);
                                v.remove(j);
                                assert!(
                                    solver.solve(m, &v, &mut 0).is_none(),
                                    "candidate needs signed replay {v:?}"
                                );
                            }
                        }
                    }
                }
            }
            writeln!(
                out,
                "{id}\t{d}\t{}\t{max}\t{}\t{pairs}\t{optimistic}\t{refine}",
                pats[d].len(),
                pass.len()
            )
            .unwrap();
        }
    }
    std::fs::write("components.tsv", out).unwrap();
}
