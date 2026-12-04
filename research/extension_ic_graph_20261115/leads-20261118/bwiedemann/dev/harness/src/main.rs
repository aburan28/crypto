//! Dev harness for nagao-nof4 REDTEAM F5: measure the matrix Berlekamp-Massey
//! (sigma-basis) cost of block Wiedemann at the nagao linear-stage parameters,
//! using the CANONICAL block_wiedemann.rs (pinned in ../../SOURCES.sha256).
//!
//! The nagao zero-dim linear stage is a transposed Krylov pass with n=1 random
//! right vector w and m read functionals (NF(1), NF(x_i)); the current pipeline
//! uses m=1 (scalar Berlekamp-Massey on NF(1)). REDTEAM F5 asks whether the
//! m=6 block ("6 read functionals") with a matrix-BM is a net reduction. We
//! measure, at the real quotient dimension delta (N) and representative matrix
//! density, the per-schedule op counts and print them as JSON lines. We compute
//! NOTHING here: analyze.py does the ratios and verdict.
//!
//! generator_mults == field muls in the sigma-basis (the matrix-BM / "matrix
//! BM" of F5). sequence_spmv == number of sparse matvecs (n per round x L).
//! projection_mults == X.(A^i Z) functional reads (m*n*N per round). Each is a
//! mul paired with an add/sub in the source, so all three are mul+add macs.

#[path = "../../../../../../../src/cryptanalysis/large_prime_graph/block_wiedemann.rs"]
mod block_wiedemann;

use block_wiedemann::{kernel_vector, BwParams, SparseMatrix};

/// Deterministic SplitMix64 for matrix generation (independent of the solver's
/// own RNG seed, so the matrix is fixed per (N,k,mat_seed)).
struct Sm(u64);
impl Sm {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    fn below(&mut self, p: u64) -> u64 {
        self.next() % p
    }
}

/// Representative singular multiplication matrix: N x N over F_p, about `k`
/// random off-diagonal nonzeros per row plus a diagonal balancer so every row
/// sums to 0 mod p (=> the all-ones vector is in the kernel, so kernel_vector
/// terminates and returns the BwStats we read). Entry values are generic, so
/// the sigma-basis op count is the generic/cyclic one that the nagao system
/// (full-degree minpoly, functionals_tried succeeds) also incurs.
fn gen_matrix(n: usize, k: usize, p: u64, mat_seed: u64) -> SparseMatrix {
    let mut rng = Sm(mat_seed ^ 0xdead_beef_0000_0001);
    let mut rows: Vec<Vec<(usize, u64)>> = Vec::with_capacity(n);
    for i in 0..n {
        let mut cols: Vec<usize> = Vec::with_capacity(k + 1);
        let mut row: Vec<(usize, u64)> = Vec::with_capacity(k + 1);
        let mut sum: u64 = 0;
        let mut tries = 0;
        while cols.len() < k.min(n.saturating_sub(1)) && tries < 50 * (k + 1) {
            tries += 1;
            let c = (rng.below(n as u64)) as usize;
            if c == i || cols.contains(&c) {
                continue;
            }
            let val = 1 + rng.below(p - 1); // nonzero
            cols.push(c);
            row.push((c, val));
            sum = (sum + val) % p;
        }
        // diagonal balancer so the row sums to 0 mod p
        let bal = (p - sum % p) % p;
        let diag = if bal == 0 { 1 } else { bal }; // keep diagonal nonzero
        // if diag != bal we perturb one off-diag to preserve zero row-sum
        if diag != bal {
            if let Some(first) = row.first_mut() {
                first.1 = (first.1 + (p + bal - diag) % p) % p;
            }
        }
        row.push((i, diag));
        rows.push(row);
    }
    SparseMatrix::new(n, rows, p).expect("valid sparse matrix")
}

fn main() {
    let p: u64 = 1009; // nagao-nof4 dev prime (b=10)
    // Primary N = 70 (recorded quotient dimension delta); 64 and 76 for the
    // scaling/robustness of the verdict.
    let ns = [64usize, 70, 76];
    // nnz per row: primary 17 (total ~ record's ~1161 at N=70); 12 and 24 for
    // density sensitivity of the matvec-weighted ratio.
    let ks = [12usize, 17, 24];
    let schedules: [(usize, usize); 5] = [(1, 1), (2, 1), (3, 1), (4, 1), (6, 1)];
    let mat_seeds = 0u64..8; // independent matrices -> bootstrap CI
    let extra = 8usize;

    println!("{{\"schema\":\"bwiedemann.f5/dev\",\"p\":{p},\"extra\":{extra}}}");
    for n in ns {
        for k in ks {
            for mat_seed in mat_seeds.clone() {
                let a = gen_matrix(n, k, p, mat_seed);
                let nnz = a.nnz();
                for (m, nn) in schedules {
                    let params = BwParams {
                        m,
                        n: nn,
                        seed: 1,
                        extra,
                    };
                    match kernel_vector(&a, p, params) {
                        Ok((_w, st)) => {
                            let kb_macs = st.sequence_spmv * (nnz as u64)
                                + st.projection_mults
                                + st.generator_mults;
                            println!(
                                "{{\"n\":{n},\"k\":{k},\"nnz\":{nnz},\"mat_seed\":{mat_seed},\
                                 \"m\":{m},\"nn\":{nn},\"ok\":true,\
                                 \"sequence_spmv\":{},\"projection_mults\":{},\
                                 \"generator_mults\":{},\"generator_degree\":{},\
                                 \"sequence_length\":{},\"kb_macs\":{kb_macs}}}",
                                st.sequence_spmv,
                                st.projection_mults,
                                st.generator_mults,
                                st.generator_degree,
                                st.sequence_length,
                            );
                        }
                        Err(e) => {
                            println!(
                                "{{\"n\":{n},\"k\":{k},\"nnz\":{nnz},\"mat_seed\":{mat_seed},\
                                 \"m\":{m},\"nn\":{nn},\"ok\":false,\"err\":\"{e:?}\"}}"
                            );
                        }
                    }
                }
            }
        }
    }
}
