//! Bounded coined walk on exact E(F_1009) signed-point relation masks.
//! This is a classical state-vector simulation, not a quantum-device run.
use std::f64::consts::PI;
use std::time::Instant;

const P: i64 = 1009;
const N: usize = 16;
const DEG: usize = 4;
const STEPS: usize = 12;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Pt { O, A(i64, i64) }

fn m(x: i64) -> i64 { x.rem_euclid(P) }
fn inv(x: i64) -> i64 {
    let (mut a, mut b, mut u, mut v) = (m(x), P, 1, 0);
    while b != 0 { let q = a / b; (a, b) = (b, a - q * b); (u, v) = (v, u - q * v); }
    assert_eq!(a, 1); m(u)
}
fn neg(p: Pt) -> Pt { match p { Pt::O => p, Pt::A(x, y) => Pt::A(x, m(-y)) } }
fn on_curve(p: Pt) -> bool {
    match p { Pt::O => true, Pt::A(x, y) => m(y * y) == m(x * x * x + x + 14) }
}
fn add(a: Pt, b: Pt) -> Pt {
    match (a, b) {
        (Pt::O, q) | (q, Pt::O) => q,
        (Pt::A(x, y), Pt::A(u, v)) => {
            if x == u && m(y + v) == 0 { return Pt::O; }
            let slope = if x == u { m((3 * x * x + 1) * inv(2 * y)) }
                        else { m((v - y) * inv(u - x)) };
            let xx = m(slope * slope - x - u);
            Pt::A(xx, m(slope * (x - xx) - y))
        }
    }
}
fn signsum(i: usize) -> Pt {
    let t0 = [Pt::A(4, 456), Pt::A(10, 32), Pt::A(29, 35)];
    let t1 = [Pt::A(5, 12), Pt::A(10, 32), Pt::A(25, 23)];
    let triple = if i < 8 { t0 } else { t1 };
    let mut sum = Pt::O;
    for (j, point) in triple.into_iter().enumerate() {
        sum = add(sum, if i & (1 << j) != 0 { neg(point) } else { point });
    }
    sum
}
fn marked(i: usize) -> bool { signsum(i) == Pt::A(0, 425) }

fn probability(state: &[f64; N * DEG], marks: &[bool; N]) -> f64 {
    let mut out = 0.0;
    for x in 0..N { if marks[x] { for d in 0..DEG { out += state[x * DEG + d].powi(2); } } }
    out
}
fn norm(state: &[f64; N * DEG]) -> f64 { state.iter().map(|a| a * a).sum() }

// SKW-type coin: -I on marked vertices, Grover diffusion on the other vertices;
// shift sends (x,d) to (x xor 2^d,d). Predicate is evaluated per vertex per step.
fn walk_step(state: &[f64; N * DEG], use_oracle: bool, marks: &[bool; N]) -> [f64; N * DEG] {
    let mut next = [0.0; N * DEG];
    for x in 0..N {
        let is_marked = use_oracle && marked(x);
        if use_oracle { assert_eq!(is_marked, marks[x]); }
        let mean = (0..DEG).map(|d| state[x * DEG + d]).sum::<f64>() / DEG as f64;
        for d in 0..DEG {
            let amp = state[x * DEG + d];
            next[(x ^ (1 << d)) * DEG + d] = if is_marked { -amp } else { 2.0 * mean - amp };
        }
    }
    next
}
fn without_replacement(queries: usize, marks: usize) -> f64 {
    let mut miss = 1.0;
    for i in 0..queries.min(N - marks) { miss *= (N - marks - i) as f64 / (N - i) as f64; }
    1.0 - miss
}

fn main() {
    let cold_start = Instant::now();
    let points = [Pt::A(4,456),Pt::A(10,32),Pt::A(29,35),Pt::A(5,12),Pt::A(25,23),Pt::A(0,425)];
    assert!(points.into_iter().all(on_curve));
    let marks: [bool; N] = std::array::from_fn(marked);
    let positions: Vec<_> = (0..N).filter(|&i| marks[i]).collect();
    assert_eq!(positions, vec![5, 14]);
    let setup_ns = cold_start.elapsed().as_nanos();
    println!("input curve=F1009:y2=x3+x+14 target=(0,425) triples=[[(4,456),(10,32),(29,35)],[(5,12),(10,32),(25,23)]] masks={positions:?} truth_table={:?} setup_ns={setup_ns}", marks.map(u8::from));
    let theta = ((positions.len() as f64 / N as f64).sqrt()).asin();
    let mut state = [1.0 / 8.0; N * DEG];
    let mut unmarked_control = state;
    let mut alive = [1.0 / N as f64; N];
    let mut classical_walk_success = 0.0;
    for x in 0..N { if marks[x] { classical_walk_success += alive[x]; alive[x] = 0.0; } }
    for t in 0..=STEPS {
        if t > 0 {
            let mut next_alive = [0.0; N];
            for x in 0..N { for d in 0..DEG { next_alive[x ^ (1 << d)] += alive[x] / DEG as f64; } }
            for x in 0..N { if marks[x] { classical_walk_success += next_alive[x]; next_alive[x] = 0.0; } }
            alive = next_alive;
        }
        assert!((norm(&state) - 1.0).abs() < 1e-12);
        assert!((norm(&unmarked_control) - 1.0).abs() < 1e-12);
        assert!(unmarked_control.iter().all(|&a| (a - 1.0 / 8.0).abs() < 1e-12));
        let p = probability(&state, &marks);
        let grover = (((2 * t + 1) as f64) * theta).sin().powi(2);
        println!("step={t} walk_success={p:.12} classical_walk_checked={classical_walk_success:.12} classical_without_replacement={:.12} grover_success={grover:.12} logical_marked_coin_oracles={t} simulator_ec_add_calls={} post_measure_ec_verify=1 norm={:.12}", without_replacement(t + 1, positions.len()), 48 * (t + 1), norm(&state));
        if t != STEPS {
            state = walk_step(&state, true, &marks);
            unmarked_control = walk_step(&unmarked_control, false, &marks);
        }
    }
    assert!((PI - 3.141592653589793).abs() < 1e-15);
    println!("complete EC #41 coined-walk simulation total_cold_ns={}; no synthesized quantum circuit or hardware result", cold_start.elapsed().as_nanos());
}
