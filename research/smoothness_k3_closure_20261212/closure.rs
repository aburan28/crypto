// Build with the definition and test sections of #7954 exchange.rs.
// A simultaneous exit needs an edge, even if its two profiles never
// occur together. The later pass requires both in the exact same state.
fn has_edge(mask: ClassSet, graph: &[ClassSet]) -> bool {
    let mut m = mask;
    for k in 0..5 {
        while m[k] != 0 {
            let v = k * 64 + m[k].trailing_zeros() as usize;
            m[k] &= m[k] - 1;
            if (k..5).any(|j| m[j] & graph[v][j] != 0) {
                return true;
            }
        }
    }
    false
}

// Singleton bitsets plus a sparse list of joints indexed only at the
// smaller endpoint. This test uses neither profiles nor repair masks.
fn coverage(s: &Supports) -> impl FnMut(&State) -> bool {
    let mut bitsets = vec![[0u64; 34]; END];
    for (i, row) in s.singleton.iter().enumerate() {
        for &j in row {
            bitsets[j as usize][i / 64] |= 1 << (i % 64);
        }
    }
    let mut joint = HashMap::<Pair, Vec<usize>>::new();
    for (i, row) in s.joint.iter().enumerate() {
        for &p in row {
            joint.entry(p).or_default().push(i);
        }
    }
    let mut joint_hit = vec![vec![]; END];
    for ([x, y], v) in joint {
        for i in v {
            joint_hit[x as usize].push((y as usize, i));
        }
    }
    let mut flagged = vec![false; END];

    move |next| {
        let mut bits = [0u64; 34];
        for &k in next {
            flagged[k as usize] = true;
            let row = &bitsets[k as usize];
            for t in 0..34 {
                bits[t] |= row[t];
            }
        }
        for &k in next {
            for &(r, i) in &joint_hit[k as usize] {
                if flagged[r] {
                    bits[i / 64] |= 1 << (i % 64);
                }
            }
        }
        for &k in next {
            flagged[k as usize] = false;
        }
        bits.iter().map(|x| x.count_ones()).sum::<u32>() == ROWS as u32
    }
}

// The prior one-swap breadth-first traversal, now seeded by all exits
// from the preceding layer. The global set contains only feasible states.
fn layer(
    s: &Supports,
    seen: &mut HashSet<State>,
    mut queue: Vec<State>,
    depth: usize,
    valid: &mut impl FnMut(&State) -> bool,
    table: &mut String,
) -> Vec<State> {
    let mut workspace = Workspace::new();
    let initial = queue.len();
    let mut configs = vec![];
    let mut cache = HashMap::<Profile, u32>::new();
    let mut options = Vec::<Options>::new();
    let mut signature = vec![0u64; END];
    let mut critical = vec![!0u64; ROWS];
    let mut active = vec![vec![]; ROWS];
    let mut privs = vec![vec![]; SIZE];
    let mut ranks = vec![usize::MAX; END];
    let mut graph = Vec::<ClassSet>::new();
    let mut cursor = 0;
    let mut swaps = 0u64;
    let mut max_rows = 0;
    while cursor < queue.len() {
        let state = queue[cursor];
        cursor += 1;
        critical.fill(!0);
        for v in &mut active {
            v.clear();
        }
        for v in &mut privs {
            v.clear();
        }
        let mut tags = [0u64; 5];
        for (p, &j) in state.iter().enumerate() {
            let index = j as usize;
            signature[index] = 1 << p;
            if ranks[index] == usize::MAX {
                ranks[index] = graph.len();
                graph.push([0; 5]);
            }
            assert!(ranks[index] < 320);
            add_bit(&mut tags, ranks[index]);
        }
        for (p, &j) in state.iter().enumerate() {
            let r = ranks[j as usize];
            for k in 0..5 {
                graph[r][k] |= tags[k];
            }
            graph[r][r / 64] &= !(1 << (r % 64));
            for &(i, k) in &s.incident[j as usize] {
                let mask = signature[k as usize];
                if mask != 0 {
                    critical[i] &= (1 << p) | mask;
                } else {
                    active[i].push(j);
                }
            }
        }
        for (i, &row) in critical.iter().enumerate() {
            assert_ne!(row, !0, "invalid vertex");
            let mut bits = row;
            while bits != 0 {
                privs[bits.trailing_zeros() as usize].push(i);
                bits &= bits - 1;
            }
        }
        let mut ids = [0u32; SIZE];
        for (p, &j) in state.iter().enumerate() {
            let rows = &privs[p];
            assert!(!rows.is_empty(), "removable class {j} in {state:?}");
            max_rows = max_rows.max(rows.len());
            let mut partners = vec![];
            for &i in rows {
                for &k in &active[i] {
                    if k != j {
                        partners.push(k);
                    }
                }
            }
            partners.sort_unstable();
            partners.dedup();
            let key = Profile {
                removed: j,
                rows: rows.clone(),
                partners,
            };
            let id = *cache.entry(key).or_insert_with_key(|profile| {
                let idx = u32::try_from(options.len()).unwrap();
                options.push(workspace.price(s, profile));
                idx
            });
            ids[p] = id;
            for &x in &options[id as usize].one {
                assert_eq!(signature[x as usize], 0);
                let mut next = state;
                next[p] = x;
                next.sort_unstable();
                swaps += 1;
                if seen.insert(next) {
                    queue.push(next);
                }
            }
        }
        configs.push(ids);
        for &j in &state {
            signature[j as usize] = 0;
        }
    }

    assert_eq!(cursor, queue.len());
    println!("LAYER depth={depth} starts={initial} states={cursor} directed={swaps} classes={} max_rows={max_rows}",graph.len());
    let mut pairs = HashMap::<Pair, ClassSet>::new();
    let mut singles = 0;
    let mut joint = 0;
    let mut total = 0;
    for (profile, &idx) in &cache {
        let a = &options[idx as usize];
        singles += a.one.len();
        joint += a.joint_only;
        total += a.two.len();
        for &pair in &a.two {
            add_bit(
                pairs.entry(pair).or_default(),
                ranks[profile.removed as usize],
            );
        }
    }
    println!("PROFILES distinct={} max_rows={max_rows} single_options={singles} pair_options={total} joint_only={joint} distinct_pairs={}",cache.len(),pairs.len());

    let mut relevant = pairs
        .into_iter()
        .filter_map(|(pair, mask)| has_edge(mask, &graph).then_some(pair))
        .collect::<Vec<_>>();
    relevant.sort_unstable();
    let lookup = relevant
        .iter()
        .enumerate()
        .map(|(i, &p)| (p, i))
        .collect::<HashMap<_, _>>();
    let lists = options
        .iter()
        .map(|a| {
            a.two
                .iter()
                .filter_map(|p| lookup.get(p).copied())
                .collect::<Vec<_>>()
        })
        .collect::<Vec<_>>();
    println!(
        "edge survivors {} refs {}",
        relevant.len(),
        lists.iter().map(Vec::len).sum::<usize>()
    );
    // Store the first matching deletion in this state. A third match
    // would leave a possible improvement and must stop the exclusion.
    let mut prev = vec![usize::MAX; relevant.len()];
    let mut twice = prev.clone();
    let mut hits = 0u64;
    let mut examined = 0u64;
    let mut outside = 0u64;
    let mut outside_pairs = std::collections::BTreeMap::<Pair, u64>::new();
    let mut new_states = HashSet::new();
    for (id, (ids, state)) in configs.iter().zip(&queue).enumerate() {
        for (p, &idx) in ids.iter().enumerate() {
            for &j in &lists[idx as usize] {
                examined += 1;
                let last = std::mem::replace(&mut prev[j], id * SIZE + p);
                if last / SIZE != id {
                    continue;
                }
                assert!(
                    twice[j] != id,
                    "possible triple in {state:?} using {:?}",
                    relevant[j]
                );
                twice[j] = id;
                hits += 1;
                let q = last % SIZE;
                let [x, y] = relevant[j];
                assert!(state.binary_search(&x).is_err() && state.binary_search(&y).is_err());
                let mut next = *state;
                next[p] = x;
                next[q] = y;
                next.sort_unstable();
                if seen.contains(&next) {
                    continue;
                }
                outside += 1;

                if valid(&next) {
                    *outside_pairs.entry([x, y]).or_default() += 1;
                    new_states.insert(next);
                }
            }
        }
    }
    println!(
        "FINAL examined={examined} hits={hits} outside={outside} new={} pairs={} edges={}",
        new_states.len(),
        outside_pairs.len(),
        outside_pairs.values().sum::<u64>()
    );

    *table+=&format!("{depth}\t{initial}\t{cursor}\t{swaps}\t{}\t{}\t{total}\t{}\t{examined}\t{hits}\t{outside}\t{}\t{}\n",graph.len(),cache.len(),relevant.len(),outside_pairs.values().sum::<u64>(),new_states.len());
    let mut out = new_states.into_iter().collect::<Vec<_>>();
    out.sort_unstable();
    for st in &out {
        assert!(seen.insert(*st));
    }
    out
}
fn main() {
    let s = Supports::read();
    let mut next = vec![seed(0)];
    let mut seen = HashSet::from([next[0]]);
    let mut depth = 0;
    let mut valid = coverage(&s);
    let mut table=String::from("depth\tstarts\tstates\tdirected_single_swaps\tclasses\tprofiles\tpair_options\tcandidate_pairs\tvisits\tdouble_hits\tchecked\texit_edges\tdistinct_exits\n");
    while !next.is_empty() {
        next = layer(&s, &mut seen, next, depth, &mut valid, &mut table);
        depth += 1;
        assert!(seen.len() <= 8_000_000);
    }
    assert!((0..4).all(|i| seen.contains(&seed(i))));
    let mut common = seed(0).to_vec();
    let mut used = vec![false; END];
    for state in &seen {
        common.retain(|x| state.binary_search(x).is_ok());
        for &j in state {
            used[j as usize] = true;
        }
    }
    println!(
        "CLOSED layers={depth} vertices={} classes={} common={common:?}",
        seen.len(),
        used.into_iter().filter(|&b| b).count()
    );
    std::fs::write("layers.tsv", table).unwrap();
    let mut out = seen.into_iter().collect::<Vec<_>>();
    out.sort_unstable();
    let mut bytes = vec![];
    for st in out {
        for j in st {
            bytes.extend(j.to_le_bytes());
        }
    }
    std::fs::write("closed.bin", bytes).unwrap();
}
#[test]
fn cross_boundary_edge() {
    let mut graph = vec![[0u64; 5]; 300];
    add_bit(&mut graph[63], 299);
    add_bit(&mut graph[299], 63);
    let mut mask = [0u64; 5];
    add_bit(&mut mask, 64);
    add_bit(&mut mask, 299);
    assert!(!has_edge(mask, &graph));
    add_bit(&mut mask, 63);
    assert!(has_edge(mask, &graph));
}
#[test]
fn require_both_insertions() {
    let mut s = Supports {
        singleton: vec![vec![1]; ROWS],
        joint: vec![vec![]; ROWS],
        incident: vec![],
    };
    s.singleton[2000].clear();
    s.joint[2000].push([35, 36]);
    let mut covers = coverage(&s);
    let mut st: State = std::array::from_fn(|i| i as u16 + 1);
    assert!(!covers(&st));
    st[32] = 35;
    assert!(!covers(&st));
    st[33] = 36;
    assert!(covers(&st));
    st[32] = 33;
    assert!(!covers(&st));
}
