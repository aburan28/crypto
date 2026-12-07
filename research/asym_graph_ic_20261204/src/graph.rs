//! Deterministic short-cycle (low-diameter) partition of a two-large-prime graph.
//!
//! This is the one oracle-INDEPENDENT idea salvaged from the audited SqDH note
//! ("Enough short cycles in any observed graph"). Given a multigraph with `E`
//! edges on `V` vertices, a sequential BFS-ball decomposition on the residual
//! graph yields:
//!
//!   * cut (discarded boundary) edges `<= E/4`                 -- ALWAYS,
//!   * `>= E/2` kept non-tree edges, each closing a fundamental
//!     cycle of length `O(log E)`                              -- WHEN `V <= E/4`.
//!
//! The `V <= E/4` (dense) regime is exactly what the asymmetric `B = L^2`
//! balance manufactures (`N = 16B` edges on `<= 4B` vertices). It does NOT hold
//! in the existing line's sparse regime (few partials vs. many large-prime
//! classes), where the lemma correctly promises nothing. This module builds the
//! decomposition and CHECKS these invariants; it makes no speedup or ECDLP claim.

/// Simple undirected multigraph: vertices `0..n`, parallel edges allowed, no
/// self-loops (slot labels rule them out in the application).
#[derive(Clone, Debug)]
pub struct MultiGraph {
    pub n: usize,
    pub edges: Vec<(u32, u32)>,
}

/// Outcome of the decomposition with everything needed to check the invariants.
#[derive(Clone, Debug)]
pub struct Decomposition {
    pub n_edges: usize,
    pub n_vertices_nonisolated: usize,
    pub cut: usize,
    pub tree: usize,
    pub kept_nontree: usize,
    pub max_radius: usize,
    /// Upper bound on the longest fundamental cycle produced (`<= 2*max_radius+1`).
    pub max_cycle_len: usize,
    pub balls: usize,
}

impl MultiGraph {
    pub fn new(n: usize, edges: Vec<(u32, u32)>) -> Self {
        for &(a, b) in &edges {
            assert!(
                (a as usize) < n && (b as usize) < n,
                "edge endpoint out of range"
            );
            assert!(a != b, "self-loops are not allowed");
        }
        MultiGraph { n, edges }
    }

    /// Run the deterministic low-diameter decomposition and return the counts.
    pub fn decompose(&self) -> Decomposition {
        let n = self.n;
        let e = self.edges.len();

        // Adjacency: incident edge indices per vertex.
        let mut adj: Vec<Vec<usize>> = vec![Vec::new(); n];
        for (idx, &(a, b)) in self.edges.iter().enumerate() {
            adj[a as usize].push(idx);
            adj[b as usize].push(idx);
        }

        let mut edge_alive = vec![true; e];
        let mut deleted = vec![false; n];
        let mut deg: Vec<usize> = adj.iter().map(Vec::len).collect();
        let nonisolated = deg.iter().filter(|&&d| d > 0).count();

        let mut cut = 0usize;
        let mut tree = 0usize;
        let mut kept_nontree = 0usize;
        let mut max_radius = 0usize;
        let mut max_cycle_len = 0usize;
        let mut balls = 0usize;

        // Per-vertex / per-edge scratch, reused across balls.
        let mut in_ball = vec![false; n];
        let mut depth = vec![0usize; n];
        let mut tree_edge = vec![false; e];
        let mut touched_tree: Vec<usize> = Vec::new();

        let other = |ei: usize, v: usize| -> usize {
            let (a, b) = self.edges[ei];
            if a as usize == v {
                b as usize
            } else {
                a as usize
            }
        };

        for seed in 0..n {
            if deleted[seed] {
                continue;
            }
            if deg[seed] == 0 {
                deleted[seed] = true; // isolated vertex, processed alone
                continue;
            }

            // Grow the ball by BFS on the residual (alive) graph.
            let mut ball: Vec<usize> = vec![seed];
            in_ball[seed] = true;
            depth[seed] = 0;
            let mut frontier: Vec<usize> = vec![seed];
            let mut radius = 0usize;
            touched_tree.clear();

            loop {
                // vol = sum of residual degrees over the ball;
                // boundary = alive edges with exactly one endpoint in the ball.
                let mut vol = 0usize;
                let mut boundary = 0usize;
                for &v in &ball {
                    vol += deg[v];
                    for &ei in &adj[v] {
                        if edge_alive[ei] && !in_ball[other(ei, v)] {
                            boundary += 1;
                        }
                    }
                }
                if boundary * 8 <= vol {
                    break; // stopping rule: boundary <= vol/8
                }
                // Expand to the next BFS layer.
                let mut next: Vec<usize> = Vec::new();
                for &v in &frontier {
                    for &ei in &adj[v] {
                        if !edge_alive[ei] {
                            continue;
                        }
                        let w = other(ei, v);
                        if !in_ball[w] && !deleted[w] {
                            in_ball[w] = true;
                            depth[w] = radius + 1;
                            tree_edge[ei] = true; // discovery (tree) edge
                            touched_tree.push(ei);
                            ball.push(w);
                            next.push(w);
                        }
                    }
                }
                if next.is_empty() {
                    break; // whole residual component absorbed
                }
                frontier = next;
                radius += 1;
            }

            // Classify every alive edge incident to the ball exactly once,
            // consuming it (edge_alive=false) so internal edges are not double
            // counted. Boundary edges lower the surviving endpoint's degree.
            for &v in &ball {
                for &ei in &adj[v] {
                    if !edge_alive[ei] {
                        continue;
                    }
                    let a = self.edges[ei].0 as usize;
                    let b = self.edges[ei].1 as usize;
                    if in_ball[a] && in_ball[b] {
                        if tree_edge[ei] {
                            tree += 1;
                        } else {
                            kept_nontree += 1;
                            let clen = depth[a] + depth[b] + 1; // >= true cycle length
                            max_cycle_len = max_cycle_len.max(clen);
                        }
                    } else {
                        cut += 1;
                        let w = if in_ball[a] { b } else { a }; // surviving endpoint
                        deg[w] = deg[w].saturating_sub(1);
                    }
                    edge_alive[ei] = false;
                }
            }

            for &v in &ball {
                deleted[v] = true;
                in_ball[v] = false;
                deg[v] = 0;
            }
            for &ei in &touched_tree {
                tree_edge[ei] = false;
            }

            max_radius = max_radius.max(radius);
            balls += 1;
        }

        Decomposition {
            n_edges: e,
            n_vertices_nonisolated: nonisolated,
            cut,
            tree,
            kept_nontree,
            max_radius,
            max_cycle_len,
            balls,
        }
    }
}

/// Invariant report for a decomposition. `ok` is the conjunction of all checks.
#[derive(Clone, Debug)]
pub struct Invariants {
    pub cut_le_quarter: bool,
    pub dense_regime: bool,
    pub cycles_ge_half: bool,
    pub conservation: bool,
    pub radius_log_bound: bool,
    pub radius_bound: usize,
    pub ok: bool,
}

pub fn check(d: &Decomposition) -> Invariants {
    let e = d.n_edges;
    let v = d.n_vertices_nonisolated;

    // (1) cut edges <= E/4, always.
    let cut_le_quarter = 4 * d.cut <= e;
    // (2) dense regime V <= E/4.
    let dense_regime = 4 * v <= e;
    // (3) in the dense regime, #short cycles (= kept non-tree) >= E/2.
    let cycles_ge_half = !dense_regime || 2 * d.kept_nontree >= e;
    // (4) conservation: every edge is cut, tree, or kept-nontree exactly once.
    let conservation = d.cut + d.tree + d.kept_nontree == e;
    // (5) radius O(log E): each failing BFS layer grows the ball volume by > 9/8,
    //     capped at 2E, so max_radius <= log_{9/8}(2E) + 1.
    let radius_bound = if e == 0 {
        0
    } else {
        ((2.0 * e as f64).ln() / (9.0f64 / 8.0).ln()).floor() as usize + 1
    };
    let radius_log_bound = d.max_radius <= radius_bound;

    let ok = cut_le_quarter && cycles_ge_half && conservation && radius_log_bound;
    Invariants {
        cut_le_quarter,
        dense_regime,
        cycles_ge_half,
        conservation,
        radius_log_bound,
        radius_bound,
        ok,
    }
}

/// Deterministic SplitMix64 PRNG, so every generated instance is replayable from
/// its seed (experiment-seeds policy: freeze the stream).
pub struct SplitMix64 {
    state: u64,
}

impl SplitMix64 {
    pub fn new(seed: u64) -> Self {
        SplitMix64 { state: seed }
    }
    pub fn next_u64(&mut self) -> u64 {
        self.state = self.state.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.state;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    pub fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % (n as u64)) as usize
    }
}

/// Random bipartite multigraph: `na` left vertices, `nb` right, `m` edges,
/// parallel edges allowed. Models the two large-base slots.
pub fn random_bipartite(na: usize, nb: usize, m: usize, seed: u64) -> MultiGraph {
    let mut rng = SplitMix64::new(seed);
    let mut edges = Vec::with_capacity(m);
    for _ in 0..m {
        let a = rng.below(na) as u32;
        let b = (na + rng.below(nb)) as u32;
        edges.push((a, b));
    }
    MultiGraph::new(na + nb, edges)
}

/// A simple path on `n` vertices (sparse: `E = n-1 < 4V`; no cycles).
pub fn path(n: usize) -> MultiGraph {
    let edges = (0..n.saturating_sub(1))
        .map(|i| (i as u32, (i + 1) as u32))
        .collect();
    MultiGraph::new(n, edges)
}

/// A single cycle on `n` vertices.
pub fn cycle(n: usize) -> MultiGraph {
    let mut edges: Vec<(u32, u32)> = (0..n.saturating_sub(1))
        .map(|i| (i as u32, (i + 1) as u32))
        .collect();
    if n >= 2 {
        edges.push(((n - 1) as u32, 0));
    }
    MultiGraph::new(n, edges)
}

/// A star: centre 0 joined to `n-1` leaves (sparse, no cycles).
pub fn star(n: usize) -> MultiGraph {
    let edges = (1..n).map(|i| (0u32, i as u32)).collect();
    MultiGraph::new(n, edges)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn conservation_and_cut_always_hold() {
        let graphs = vec![
            path(50),
            cycle(50),
            star(40),
            random_bipartite(10, 10, 100, 1),
            random_bipartite(25, 25, 50, 2),   // sparse: E=50, V<=50
            random_bipartite(50, 50, 800, 3),  // dense: E=800, V=100
        ];
        for g in graphs {
            let d = g.decompose();
            let inv = check(&d);
            assert!(inv.conservation, "conservation failed: {d:?}");
            assert!(inv.cut_le_quarter, "cut>E/4: {d:?}");
            assert!(
                inv.radius_log_bound,
                "radius bound: {d:?} bound={}",
                inv.radius_bound
            );
        }
    }

    #[test]
    fn dense_regime_yields_half_edges_in_cycles() {
        for seed in 0..40u64 {
            let g = random_bipartite(32, 32, 64 * 8, seed); // V=64, E=512 => E/V=8
            let d = g.decompose();
            let inv = check(&d);
            assert!(inv.dense_regime, "should be dense: {d:?}");
            assert!(inv.ok, "invariants failed at seed {seed}: {d:?} {inv:?}");
            assert!(2 * d.kept_nontree >= d.n_edges, "cycles<E/2: {d:?}");
        }
    }

    #[test]
    fn sparse_regime_gives_no_false_promise() {
        let d = path(100).decompose();
        let inv = check(&d);
        assert!(!inv.dense_regime);
        assert_eq!(d.kept_nontree, 0);
        assert!(inv.ok); // ok does not require cycles outside the dense regime
    }

    #[test]
    fn short_cycles_are_logarithmic() {
        let g = random_bipartite(64, 64, 128 * 8, 7);
        let d = g.decompose();
        let inv = check(&d);
        assert!(d.max_cycle_len <= 2 * inv.radius_bound + 1);
    }
}
