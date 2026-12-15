//! POST-HOC exploratory diagnostic (added after the primary and confirm panels were seen; not used in the
//! frozen decision rule). For m = 2 the matrix is a signed graph (rows = edges): over F_n (n odd prime)
//! rank = n_cols - (#balanced connected components, isolated columns counting as balanced).
use crate::ec::{generator, Curve};
use crate::json::J;
use crate::rows::{build_fb, er_null, harvest, Row};
use crate::run::Manifest;
use crate::sha256::child_seed;
use crate::stats::{mean_sd, std_diff};

pub struct Comp {
    pub isolated: usize,
    pub components: usize,
    pub balanced: usize,
    pub tree_components: usize,
    pub giant: usize,
}

/// Union-find with parity. Edge (i,si)-(k,sk) means si*x_i + sk*x_k = 0, i.e. x_i = -(sk/si) x_k;
/// parity flip f = 1 when si*sk = +1. A component is balanced iff no cycle has odd total flip.
pub fn components(rows: &[Row], n: usize) -> Comp {
    let mut parent: Vec<usize> = (0..n).collect();
    let mut par = vec![0u8; n]; // parity to parent
    fn find(parent: &mut [usize], par: &mut [u8], v: usize) -> (usize, u8) {
        let mut path = vec![];
        let mut x = v;
        while parent[x] != x {
            path.push(x);
            x = parent[x];
        }
        let root = x;
        // compress with accumulated parity
        let mut acc = 0u8;
        for &u in path.iter().rev() {
            acc ^= par[u];
            par[u] = acc;
            parent[u] = root;
        }
        (root, if v == root { 0 } else { par[v] })
    }
    let mut unbalanced = vec![false; n];
    let mut edges = vec![0usize; n];
    let mut deg = vec![0usize; n];
    for r in rows {
        assert_eq!(r.len(), 2);
        let ((a, sa), (b, sb)) = (r[0], r[1]);
        let f = if sa * sb == 1 { 1u8 } else { 0u8 };
        deg[a] += 1;
        deg[b] += 1;
        let (ra, pa) = find(&mut parent, &mut par, a);
        let (rb, pb) = find(&mut parent, &mut par, b);
        if ra == rb {
            if pa ^ pb != f {
                unbalanced[ra] = true;
            }
            edges[ra] += 1;
        } else {
            parent[ra] = rb;
            par[ra] = pa ^ pb ^ f;
            unbalanced[rb] = unbalanced[rb] || unbalanced[ra];
            edges[rb] += edges[ra] + 1;
        }
    }
    let mut size = vec![0usize; n];
    for v in 0..n {
        let (r, _) = find(&mut parent, &mut par, v);
        size[r] += 1;
    }
    let mut c = Comp { isolated: 0, components: 0, balanced: 0, tree_components: 0, giant: 0 };
    for v in 0..n {
        if parent[v] == v {
            c.components += 1;
            if !unbalanced[v] {
                c.balanced += 1;
            }
            if edges[v] + 1 == size[v] {
                c.tree_components += 1;
            }
            c.giant = c.giant.max(size[v]);
        }
        if deg[v] == 0 {
            c.isolated += 1;
        }
    }
    c
}

pub fn run(man: &Manifest, panel: &str) -> String {
    let (_, offset, reps) = man.panels.iter().find(|(n, _, _)| n == panel).expect("panel").clone();
    let names = ["isolated", "components", "balanced", "tree_components", "giant", "probes"];
    let arms = ["iid", "ap_chain", "doubling", "ER_null"];
    let mut out = vec![];
    for spec in man.cells.iter().filter(|c| c.m == 2) {
        let curve = Curve::new(spec.p, 3, spec.b, spec.r);
        let g = generator(&curve);
        let fb = build_fb(&curve, spec.n_cols);
        let mut data: Vec<Vec<Vec<f64>>> = vec![vec![vec![]; names.len()]; arms.len()];
        for k in 0..reps {
            let rep = offset + k;
            let tseed = child_seed(&format!("targets|p={}|m=2|rep={}", spec.p, rep), &man.root);
            for (ai, arm) in arms.iter().enumerate() {
                let (rows, probes) = if *arm == "ER_null" {
                    let es = child_seed(&format!("er_null|p={}|m=2|rep={}", spec.p, rep), &man.root);
                    (er_null(spec.rows, spec.n_cols, 2, es), 0)
                } else {
                    let h = harvest(&curve, g, &fb, 2, arm, spec.rows, tseed);
                    (h.rows, h.probes)
                };
                let c = components(&rows, spec.n_cols);
                for (i, v) in [c.isolated, c.components, c.balanced, c.tree_components, c.giant, probes].iter().enumerate() {
                    data[ai][i].push(*v as f64);
                }
            }
        }
        let mut arms_j = vec![];
        for (ai, arm) in arms.iter().enumerate() {
            let mut st = vec![];
            for (i, nme) in names.iter().enumerate() {
                let (m, s) = mean_sd(&data[ai][i]);
                st.push((nme.to_string(), J::obj(vec![("mean", J::Num(m)), ("sd", J::Num(s))])));
            }
            arms_j.push(J::obj(vec![("arm", J::s(arm)), ("stats", J::Obj(st))]));
        }
        let mut cmp = vec![];
        for (i, nme) in names.iter().enumerate() {
            for (ai, other) in [(0usize, "iid"), (3, "ER_null")] {
                let (ma, sa) = mean_sd(&data[1][i]);
                let (mb, sb) = mean_sd(&data[ai][i]);
                let (d, _) = std_diff(ma, sa, mb, sb);
                cmp.push(J::obj(vec![("a", J::s("ap_chain")), ("b", J::s(other)), ("stat", J::s(nme)), ("d", J::Num(d))]));
            }
        }
        out.push(J::obj(vec![("p", J::num(spec.p as f64)), ("n_cols", J::num(spec.n_cols as f64)), ("arms", J::Arr(arms_j)), ("ap_chain_comparisons", J::Arr(cmp))]));
    }
    J::obj(vec![
        ("schema", J::s("correlated-la/diag-components/v1")),
        ("status", J::s("POST-HOC exploratory; added after the primary and confirm panels were read; not part of the frozen decision rule [pcc:unverified]")),
        ("panel", J::s(panel)),
        ("cells", J::Arr(out)),
    ])
    .to_string()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::analysis::dense_rank;

    #[test]
    fn rank_equals_n_minus_balanced_components() {
        let n_mod = 16411u64;
        for seed in 0..20u64 {
            let rows = er_null(30 + seed as usize, 40, 2, seed + 7);
            let c = components(&rows, 40);
            assert_eq!(dense_rank(&rows, 40, n_mod), 40 - c.balanced, "seed {}", seed);
        }
    }
    #[test]
    fn hand_cases() {
        // triangle with signs forming an unbalanced cycle: x0+x1=0, x1+x2=0, x0+x2=0 -> rank 3 -> balanced 0 comps in that block
        let rows: Vec<Row> = vec![vec![(0, 1), (1, 1)], vec![(1, 1), (2, 1)], vec![(0, 1), (2, 1)]];
        let c = components(&rows, 4);
        assert_eq!((c.components, c.balanced, c.isolated, c.giant), (2, 1, 1, 3));
        // balanced triangle: x0-x1=0,x1-x2=0,x0-x2=0
        let rows: Vec<Row> = vec![vec![(0, 1), (1, -1)], vec![(1, 1), (2, -1)], vec![(0, 1), (2, -1)]];
        assert_eq!(components(&rows, 3).balanced, 1);
    }
}
