// Iteration 32: native (Rust) node-count counter for the Kaarelson counting
// network — the computable-engine-extraction step count (T3 obligation 1).
//
// Reproduces netlib.topology(sp).nodes count (the mirror's "gates held")
// natively from (L, m, D), without running the reference arithmetic:
//
//   p = 2^L - 3 (the mirror's build prime); B = least b with b^m >= p;
//   ell = bit_length(B - 1)  [computed here as ceil(L/m), validated against
//   the reference at the mirror sizes by crosscheck_nodes.py];
//   d = cdiv(L+2, D); T = 2D; lg = log2(T); A1 = 2^cdiv(lg,2); A2 = T/A1.
//
//   |G| = 6m - 4            (2m point gadgets sq/curve + 4(m-1) chain gadgets)
//   |V| = 12m - 10          (4m point vars + 8(m-2)+6 chain vars)
//   FA nodes = sum_v min(A1, nd_v),  nd_v = cdiv(bits_v, d)
//   MID nodes = |G|*A2;  IB nodes = |G|*A1;  CAR nodes = |G|*T
//   CH nodes = sum over chain vars ('B'/'p' rng) of nd_v
//   len(nodes) = FA + MID + IB + CAR + CH
//
// The node count is the mirror's step proxy: each node is one FA/MID/IB/CAR/CH
// gate unit; Sim.accept runs |G| gadget_accepts (FA->MID->IB->CAR) plus the
// chain checks, so len(nodes) is the evaluation work per accept up to a
// constant — the quantity to compare against the Lean-stated C_k*2^{L/k}.
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 node_count.rs -o node_count && ./node_count

fn cdiv(a: u64, b: u64) -> u64 { (a + b - 1) / b }

pub fn node_count(l: u64, m: u64, digit_count: u64) -> u64 {
    // ell = bit_length(B - 1), B = least b with b^m >= 2^L - 3.
    // Validated as ceil(L/m) against the reference at the mirror sizes.
    let ell = cdiv(l, m);
    let d = cdiv(l + 2, digit_count);
    let t = 2 * digit_count;
    let lg = t.trailing_zeros() as u64; // T = 2D, D a power of two
    let a1_width = 1u64 << cdiv(lg, 2);
    let a2_width = t / a1_width;
    let gadget_count = 6 * m - 4;

    let nd = |bits: u64| cdiv(bits, d);
    let a1 = a1_width;

    // FA nodes: per variable, min(A1, nd_v)
    let mut fa = 0u64;
    for _ in 0..m {
        fa += a1.min(nd(ell));      // x_i  (ell bits)
        fa += a1.min(nd(l));        // y_i  (L bits)
        fa += a1.min(nd(2 * ell));  // u_i  (2*ell bits)
        fa += a1.min(nd(l + 2));    // qc_i (L+2 bits)
    }
    for k in 1..m {
        fa += a1.min(nd(l));        // w_k
        fa += a1.min(nd(l));        // lam_k
        for _ in 0..4 { fa += a1.min(nd(l + 2)); } // q0..q3_k
        if k < m - 1 {
            fa += a1.min(nd(l));    // sx_k
            fa += a1.min(nd(l));    // sy_k
        }
    }

    let mid = gadget_count * a2_width;
    let ib = gadget_count * a1_width;
    let car = gadget_count * t;

    // CH nodes: chain vars are x_i ('B'), y_i ('p'), w_k, lam_k ('p'),
    // sx_k, sy_k ('p', k = 1..m-2); each contributes nd_v nodes.
    let mut ch = 0u64;
    for _ in 0..m { ch += nd(ell); }            // x_i
    for _ in 0..m { ch += nd(l); }              // y_i
    for _ in 1..m { ch += 2 * nd(l); }          // w_k, lam_k (k=1..m-1)
    for _ in 1..m.saturating_sub(1) { ch += 2 * nd(l); } // sx_k, sy_k (k=1..m-2)

    fa + mid + ib + car + ch
}

fn main() {
    // mirror sizes: L in {64, 256, 1024, 4096, 16384}, m in {2, 3},
    // D in the mirror's best_for set {2,4,...,256}
    for &l in &[64u64, 256, 1024, 4096, 16384] {
        for &m in &[2u64, 3] {
            for &digit_count in &[2u64, 4, 8, 16, 32, 64, 128, 256] {
                if digit_count > l + 2 { continue; }
                println!("{} {} {} {}", l, m, digit_count,
                         node_count(l, m, digit_count));
            }
        }
    }
}
