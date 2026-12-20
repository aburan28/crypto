// engine_cmd.rs — iteration 55: H1 foundation — the native Cmd interpreter
// (Rudich's source language, PlibCore.lean) validated against the formal
// Cmd.run semantics.
//
// The Cmd language (lean/vendor/rudich-factoring/FactoringAux/Copied/
// PlibCore.lean): skip, seq, setK, copy, incr, decr (truncated), rd, wr,
// ifLt, ifZero, loop (b read on entry, c = turn index), call (Program.run —
// NOT modeled here; the TM2 simulation is the `call` leaf and is exercised
// separately in iterations 35-44's gate machinery).
//
// The interpreter implements Cmd.run's semantics exactly (final state +
// source cost). St is modeled as fixed-size scalar/array tables (registers
// used by the engine commands are small: scalars 0..~111, arrays 0..~8).
//
// Validation: (1) self-checks against hand-computed spec values below;
// (2) the Lean binding (binding_cmd.lean + binding_cmd.txt): small synthetic
// Cmds run by Lean's Cmd.run (#eval) and by this interpreter on the same
// states — final registers + cost must agree.
//
// Toy/development tier: [pcc:unverified][SCRATCH-UNCERTIFIED].
// Build/run: rustc -O --edition 2021 engine_cmd.rs -o engine_cmd && ./engine_cmd

const N_SC: usize = 256;
const N_ARR: usize = 16;
const N_CELL: usize = 1024;

#[derive(Clone, Debug)]
struct St {
    sc: [u64; N_SC],
    ar: [[u64; N_CELL]; N_ARR],
}

impl St {
    fn zero() -> St {
        St { sc: [0; N_SC], ar: [[0; N_CELL]; N_ARR] }
    }
}

#[derive(Clone, Debug)]
enum Cmd {
    Skip,
    Seq(Box<Cmd>, Box<Cmd>),
    SetK(usize, u64),
    Copy(usize, usize),
    Incr(usize),
    Decr(usize),
    Rd(usize, usize, usize, u64), // x, a, i, o  (x := a[sc i + o])
    Wr(usize, usize, u64, usize), // a, i, o, y  (a[sc i + o] := sc y)
    IfLt(usize, usize, Box<Cmd>, Box<Cmd>),
    IfZero(usize, Box<Cmd>, Box<Cmd>),
    Loop(usize, usize, Box<Cmd>), // b, c, body (b read on entry, c = turn index)
}

use Cmd::*;

/// Cmd.run: returns the source cost; mutates the state.
fn cmd_run(p: &Cmd, st: &mut St) -> u64 {
    match p {
        Skip => 1,
        Seq(s, t) => {
            let a = cmd_run(s, st);
            let b = cmd_run(t, st);
            a + b + 1
        }
        SetK(x, k) => { st.sc[*x] = *k; 1 }
        Copy(x, y) => { st.sc[*x] = st.sc[*y]; 1 }
        Incr(x) => { st.sc[*x] = st.sc[*x].wrapping_add(1); 1 }
        Decr(x) => { st.sc[*x] = st.sc[*x].saturating_sub(1); 1 }
        Rd(x, a, i, o) => {
            let idx = (st.sc[*i] + o) as usize;
            st.sc[*x] = st.ar[*a][idx % N_CELL as u64 as usize];
            1
        }
        Wr(a, i, o, y) => {
            let idx = (st.sc[*i] + o) as usize;
            st.ar[*a][idx % N_CELL as u64 as usize] = st.sc[*y];
            1
        }
        IfLt(x, y, s, t) => {
            let r = if st.sc[*x] < st.sc[*y] { cmd_run(s, st) } else { cmd_run(t, st) };
            r + 1
        }
        IfZero(x, s, t) => {
            let r = if st.sc[*x] == 0 { cmd_run(s, st) } else { cmd_run(t, st) };
            r + 1
        }
        Loop(b, c, body) => {
            let nb = st.sc[*b]; // read on entry
            let mut cost = 1u64;
            for i in 0..nb {
                st.sc[*c] = i;
                let r = cmd_run(body, st);
                cost += r + 1;
            }
            cost
        }
    }
}

fn main() {
    println!("# engine_cmd: native Cmd interpreter (H1 foundation) — self-checks");

    // 1. seq + setK + incr: sc 0 = 6, cost = 1 + 1 + 1 = 3.
    let c1 = Seq(Box::new(SetK(0, 5)), Box::new(Incr(0)));
    let mut st = St::zero();
    let cost = cmd_run(&c1, &mut st);
    println!("seq(setK 0 5, incr 0): sc0={} cost={} (want 6, 3)", st.sc[0], cost);
    assert_eq!((st.sc[0], cost), (6, 3));

    // 2. ifZero on zero: sc 1 = 0 -> true branch, sc 0 = 10, cost = 1 + 1 = 2.
    let c2 = IfZero(1, Box::new(SetK(0, 10)), Box::new(SetK(0, 20)));
    let mut st = St::zero();
    let cost = cmd_run(&c2, &mut st);
    println!("ifZero 1 (setK 0 10) (setK 0 20) on zero: sc0={} cost={} (want 10, 2)", st.sc[0], cost);
    assert_eq!((st.sc[0], cost), (10, 2));

    // 3. loop 3 20 (incr 21): turns i=0,1,2; final sc20=2, sc21=3;
    //    cost = 1 + 3*(1+1) = 7. b register = 3 -> reads sc[3] = 3.
    let c3 = Loop(3, 20, Box::new(Incr(21)));
    let mut st = St::zero();
    st.sc[3] = 3;
    let cost = cmd_run(&c3, &mut st);
    println!("loop 3 20 (incr 21) with sc3=3: sc20={} sc21={} cost={} (want 2, 3, 7)",
             st.sc[20], st.sc[21], cost);
    assert_eq!((st.sc[20], st.sc[21], cost), (2, 3, 7));

    // 4. decr truncated: sc 5 = 0 -> decr -> 0.
    let c4 = Decr(5);
    let mut st = St::zero();
    let cost = cmd_run(&c4, &mut st);
    println!("decr 5 on zero: sc5={} cost={} (want 0, 1)", st.sc[5], cost);
    assert_eq!((st.sc[5], cost), (0, 1));

    // 5. rd/wr: wr 2 0 0 7 (ar 2 [sc 0 + 0] := sc 7); sc 7 = 7; then rd 4 2 0 0.
    let c5 = Seq(Box::new(Seq(Box::new(SetK(7, 7)), Box::new(Wr(2, 0, 0, 7)))),
                 Box::new(Rd(4, 2, 0, 0)));
    let mut st = St::zero();
    let cost = cmd_run(&c5, &mut st);
    println!("wr/rd roundtrip: ar2[0]={} sc4={} cost={} (want 7, 7, 1+1+1+1+1=... )",
             st.ar[2][0], st.sc[4], cost);
    assert_eq!((st.ar[2][0], st.sc[4]), (7, 7));
    // cost: Seq(A, B) = A + B + 1; A = Seq(setK, wr) = 1 + 1 + 1 = 3; B = rd = 1; total 3 + 1 + 1 = 5.
    assert_eq!(cost, 5);

    // 6. dtree-shaped probe (the L92 dtree step): setK 20 0; rd 21 a 20 i;
    //    ifZero 21 (setK 3 100) (setK 3 200) — with ar 0 0 = 1 -> sc 3 = 200.
    let c6 = Seq(Box::new(SetK(20, 0)),
                 Box::new(Seq(Box::new(Rd(21, 0, 20, 0)),
                              Box::new(IfZero(21, Box::new(SetK(3, 100)), Box::new(SetK(3, 200)))))));
    let mut st = St::zero();
    st.ar[0][0] = 1;
    let cost = cmd_run(&c6, &mut st);
    println!("dtree-shaped probe (ar0[0]=1): sc21={} sc3={} cost={} (want 1, 200, 6)",
             st.sc[21], st.sc[3], cost);
    assert_eq!((st.sc[21], st.sc[3], cost), (1, 200, 6));

    // 7. dispatch-shaped (the L92 dispatch step at k=2): setK 22 2; ifLt 0 22
    //    (recurse...) (leaf) — with sc 0 = 0 < 2 -> the leaf side: sc 3 = 8.
    let c7 = Seq(Box::new(SetK(22, 2)),
                 Box::new(IfLt(0, 22, Box::new(SetK(3, 7)), Box::new(SetK(3, 8)))));
    let mut st = St::zero();
    let cost = cmd_run(&c7, &mut st);
    println!("dispatch-shaped (sc0=0 < 2): sc3={} cost={} (want 7, 4)", st.sc[3], cost);
    assert_eq!((st.sc[3], cost), (7, 4));

    println!("\nAll self-checks passed.");
    println!("# next: the Lean binding (binding_cmd.lean) — Lean Cmd.run #eval vs this");
    println!("# interpreter on the same synthetic Cmds; then lookCnt execution (iter 56).");
}
