//! Decide whether any 33-cover can use up to three classes outside a given
//! signed witness. Only the final full-table check can accept a candidate.
use std::collections::HashMap;
const FIRST: usize = 15504;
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

#[derive(Default)]
struct Cost {
    drops: usize,
    peak: usize,
    truncated: usize,
    single_tests: u64,
    pair_tests: u64,
    third_tests: u64,
    full: usize,
}

fn removals(k: usize) -> Vec<u64> {
    // Lexicographic enumeration of increasing slot indices.
    fn visit(mask: u64, start: usize, left: usize, out: &mut Vec<u64>) {
        if left == 0 {
            out.push(mask);
            return;
        }
        for i in start..=34 - left {
            visit(mask | (1 << i), i + 1, left - 1, out);
        }
    }
    let mut out = vec![];
    visit(0, 0, k, &mut out);
    out
}

fn verify(cs: &[Vec<[usize; 2]>], st: &[usize], id: usize) -> String {
    assert_eq!(st.len(), 34);
    assert!(st.windows(2).all(|x| x[0] < x[1]));
    assert!(st.iter().all(|&x| (FIRST..N).contains(&x)));

    let mut ptr = vec![0u64; N];
    for (i, &j) in st.iter().enumerate() {
        ptr[j] = 1 << i;
    }
    let mut real = vec![vec![]; cs.len()];
    let mut single = vec![vec![]; cs.len()];
    let mut joint = vec![vec![]; cs.len()];
    let mut pairs = vec![];
    let mut pairid = HashMap::new();
    for (i, r) in cs.iter().enumerate() {
        for &[x, y] in r {
            if ptr[x] != 0 && ptr[y] != 0 {
                real[i].push(ptr[x] | ptr[y]);
            } else if ptr[x] != 0 {
                single[i].push((y, ptr[x]));
            } else if ptr[y] != 0 {
                single[i].push((x, ptr[y]));
            } else if x == y {
                single[i].push((x, 0));
            } else {
                let id = *pairid.entry((x, y)).or_insert_with(|| {
                    let k = pairs.len();
                    pairs.push((x, y));
                    k
                });
                joint[i].push(id);
            }
        }
        assert!(!real[i].is_empty());
    }
    let mut order = (0..cs.len()).collect::<Vec<_>>();
    order.sort_by_key(|&i| single[i].len() + joint[i].len());
    let mut slots = vec![0u64; N];
    let mut can = vec![0u64; N];
    let mut edges = vec![0u64; pairs.len()];
    let mut touched = vec![];
    let mut marked = vec![];
    let mut incident = vec![vec![]; N];
    let mut list = vec![];
    let mut lost = vec![];

    let mut ledger = String::new();
    let mut seen = vec![false; N];
    for k in 0..=3 {
        let mut cost = Cost::default();
        for gone in removals(k + 1) {
            cost.drops += 1;
            lost.clear();
            lost.extend(
                order
                    .iter()
                    .copied()
                    .filter(|&i| real[i].iter().all(|e| e & gone != 0)),
            );
            assert!(!lost.is_empty(), "a deletion is feasible");
            cost.peak = cost.peak.max(lost.len());
            if k == 0 {
                continue;
            }
            if lost.len() > 64 {
                cost.truncated += 1;
                lost.truncate(64);
            }
            let all = u64::MAX >> (64 - lost.len());
            // Individual masks include a joint support with a surviving old class.
            // Each wholly new edge also carries its own mask.

            for (k, &i) in lost.iter().enumerate() {
                let bit = 1u64 << k;
                for &(x, m) in &single[i] {
                    if m & gone != 0 {
                        continue;
                    }
                    if slots[x] == 0 {
                        touched.push(x);
                    }
                    slots[x] |= bit;
                }
                for &h in &joint[i] {
                    let (x, y) = pairs[h];
                    if edges[h] == 0 {
                        incident[x].push((y, h));
                        incident[y].push((x, h));
                        marked.push(h);
                    }
                    edges[h] |= bit;
                    can[x] |= bit;
                    can[y] |= bit;
                }
            }
            list.clear();
            let max = touched
                .iter()
                .map(|&x| slots[x].count_ones())
                .max()
                .unwrap_or(0);

            let mut check = |added: &[usize]| {
                assert_eq!(added.len(), k);
                cost.full += 1;
                let mut candidate = st
                    .iter()
                    .copied()
                    .filter(|&j| ptr[j] & gone == 0)
                    .collect::<Vec<_>>();
                for (p, &x) in added.iter().enumerate() {
                    assert_eq!(ptr[x], 0);
                    assert!(!added[..p].contains(&x));
                    candidate.push(x);
                }
                assert_eq!(candidate.len(), 33);
                for &j in &candidate {
                    seen[j] = true;
                }
                let ok = cs
                    .iter()
                    .all(|r| r.iter().any(|&[x, y]| seen[x] && seen[y]));
                assert!(
                    !ok,
                    "size 33 candidate requires signed replay {candidate:?}"
                );
                for &j in &candidate {
                    seen[j] = false;
                }
            };
            if k == 1 {
                for &x in &touched {
                    if slots[x] == all {
                        check(&[x]);
                    }
                }
            } else {
                // The finite screen must force both (or all three) newcomers.
                // Fail closed on a mask that can already be covered by fewer.
                assert!(max < all.count_ones(), "one class covers the screen");
                let count = all.count_ones();
                if max * (k as u32) >= count {
                    list.extend(touched.iter().copied().map(|x| (slots[x].count_ones(), x)));
                    list.sort_unstable_by(|a, b| b.cmp(a));
                    // Rank by decreasing mask size. Every later mask is no larger.
                    for (i, &(nx, x)) in list.iter().enumerate() {
                        if nx * (k as u32) < count {
                            break;
                        }
                        for (j, &(ny, y)) in list.iter().enumerate().skip(i + 1) {
                            if nx + (k as u32 - 1) * ny < count {
                                break;
                            }
                            let rem = all & !(slots[x] | slots[y]);
                            if k == 2 {
                                cost.single_tests += 1;
                                if rem == 0 {
                                    check(&[x, y]);
                                }
                                continue;
                            }
                            assert_ne!(rem, 0, "two individual masks cover the screen");
                            let need = rem.count_ones();
                            if need > ny {
                                continue;
                            }
                            for &(nz, z) in &list[j + 1..] {
                                if nz < need {
                                    break;
                                }
                                cost.single_tests += 1;
                                if slots[z] & rem == rem {
                                    check(&[x, y, z]);
                                }
                            }
                        }
                    }
                }
                // If the individual masks fall short there must be a joint edge
                // among the newcomers on a screen row. Test every such pair.
                for &h in &marked {
                    let (x, y) = pairs[h];
                    let rem = all & !(slots[x] | slots[y] | edges[h]);
                    cost.pair_tests += 1;
                    if k == 2 {
                        if rem == 0 {
                            check(&[x, y]);
                        }
                        continue;
                    }
                    assert_ne!(rem, 0, "one joint pair covers the screen");
                    // Any missing bit not incident to x or y needs an individual z hit.
                    if (rem & !can[x] & !can[y]).count_ones() > max {
                        continue;
                    }
                    let row = lost[rem.trailing_zeros() as usize];
                    let own = single[row]
                        .iter()
                        .filter_map(|&(v, m)| (m & gone == 0).then_some(v));
                    let partners = incident[x].iter().chain(&incident[y]).map(|&(v, _)| v);
                    for z in own.chain(partners) {
                        if x == z || y == z {
                            continue;
                        }
                        let missing = rem & !slots[z];
                        if missing & !(can[x] | can[y]) != 0 {
                            continue;
                        }
                        let mut both = 0;
                        for &(v, e) in &incident[z] {
                            if v == x || v == y {
                                both |= edges[e];
                            }
                        }
                        cost.third_tests += 1;
                        if missing & !both == 0 {
                            check(&[x, y, z]);
                        }
                    }
                }
            }
            for h in marked.drain(..) {
                edges[h] = 0;
                let (x, y) = pairs[h];
                can[x] = 0;
                can[y] = 0;
                incident[x].clear();
                incident[y].clear();
            }
            for x in touched.drain(..) {
                slots[x] = 0;
            }
        }
        let Cost {
            drops,
            peak,
            truncated,
            single_tests,
            pair_tests,
            third_tests,
            full,
        } = cost;
        assert_eq!(drops, [34, 561, 5984, 46376][k]);
        let line=format!("{id}\t{k}\t{drops}\t{peak}\t{truncated}\t{single_tests}\t{pair_tests}\t{third_tests}\t{full}\n");
        print!("{line}");
        ledger += &line;
    }
    ledger
}

fn main() {
    let cs = cases();
    assert_eq!(cs.len(), 2137);
    let mut tally = [0; 2];
    for row in &cs {
        for &[x, y] in row {
            assert!(FIRST <= x && x <= y && y < N);
            tally[usize::from(x != y)] += 1;
        }
    }
    assert_eq!(tally, [386926, 356240]);
    let mut table=String::from("seed\tnew\tdrops\tpeak_loss\ttruncated\tindividual_tests\tedges\tthird_tests\tfull_checks\n");
    for id in 0..11 {
        let mut st = std::fs::read_to_string(format!("seeds/{id}"))
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse::<usize>().unwrap())
            .collect::<Vec<_>>();
        st.sort_unstable();
        table += &verify(&cs, &st, id);
    }
    std::fs::write("counts.tsv", table).unwrap();
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn exhaustive_subsets() {
        for (i, n) in [34, 561, 5984, 46376].into_iter().enumerate() {
            let masks = removals(i + 1)
                .into_iter()
                .collect::<std::collections::BTreeSet<_>>();
            assert_eq!(masks.len(), n);
            assert!(masks
                .iter()
                .all(|v| v.count_ones() as usize == i + 1 && *v < 1 << 34));
        }
    }
    fn control(singles: bool, tail: bool) -> String {
        let st = (FIRST..FIRST + 34).collect::<Vec<_>>();
        let [x, y, z] = [FIRST + 34, FIRST + 35, FIRST + 36];
        let mut rows = st[4..].iter().map(|&j| vec![[j, j]]).collect::<Vec<_>>();
        // Any three of the four departures already require x, y and z.
        // Each earlier budget therefore fails. All four work at cost three.
        for _ in 0..16 {
            for (&j, [a, b]) in st.iter().zip([[x, y], [x, z], [y, z], [x, y]]) {
                if singles {
                    rows.push(vec![[j, j], [a, a]]);
                    rows.push(vec![[j, j], [b, b]]);
                } else {
                    rows.push(vec![[j, j], [a, b]]);
                }
            }
        }
        if tail {
            // This lost row is ordered after the 64 screened rows and
            // invalidates the only possible triple.
            rows.push(vec![[FIRST, FIRST], [z + 1, z + 1], [z + 2, z + 2]]);
        }
        verify(&rows, &st, 0)
    }
    #[test]
    #[should_panic(expected = "size 33 candidate requires signed replay")]
    fn three_individual_hits() {
        control(true, false);
    }
    #[test]
    #[should_panic(expected = "size 33 candidate requires signed replay")]
    fn joint_only_triangle() {
        control(false, false);
    }
    #[test]
    fn tail_rejects_screen_survivor() {
        let ledger = control(false, true);
        let row = ledger
            .lines()
            .last()
            .unwrap()
            .split_whitespace()
            .collect::<Vec<_>>();
        assert_eq!(&row[3..5], &["65", "1"]);
        assert!(row[8].parse::<usize>().unwrap() > 0);
    }
}
