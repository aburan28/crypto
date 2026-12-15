//! Operation ledger of `EXPERIMENTS.md` §0: phases `setup`, `base`,
//! `solver`, `verify`; primitives kept apart (field add/mul/sq/inv, group
//! add/double/scalar-mul/combine, hash probes, rank ops, other).

use std::cell::{Cell, RefCell};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Ops {
    pub f_add: u64,
    pub f_mul: u64,
    pub f_sq: u64,
    pub f_inv: u64,
    pub g_add: u64,
    pub g_double: u64,
    pub g_mul: u64,
    pub g_combine: u64,
    pub hash_probes: u64,
    pub rank_ops: u64,
    pub other: u64,
}

impl Ops {
    pub fn field_mul_sq(&self) -> u64 {
        self.f_mul + self.f_sq
    }
    /// Group operations. A scalar multiplication is charged by the additions
    /// and doublings `prime_fast::combine_ops` documents for the same
    /// operand widths (`bits-1` doublings, `popcount-1` additions).
    pub fn group_ops(&self) -> u64 {
        self.g_add + self.g_double + self.g_mul + self.g_combine
    }
    pub fn total(&self) -> u64 {
        self.f_add
            + self.f_mul
            + self.f_sq
            + self.f_inv
            + self.g_add
            + self.g_double
            + self.g_mul
            + self.g_combine
            + self.hash_probes
            + self.rank_ops
            + self.other
    }
}

impl std::ops::AddAssign for Ops {
    fn add_assign(&mut self, o: Ops) {
        self.f_add += o.f_add;
        self.f_mul += o.f_mul;
        self.f_sq += o.f_sq;
        self.f_inv += o.f_inv;
        self.g_add += o.g_add;
        self.g_double += o.g_double;
        self.g_mul += o.g_mul;
        self.g_combine += o.g_combine;
        self.hash_probes += o.hash_probes;
        self.rank_ops += o.rank_ops;
        self.other += o.other;
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Phase {
    Setup,
    Base,
    Solver,
    Verify,
}

pub const PHASES: [Phase; 4] = [Phase::Setup, Phase::Base, Phase::Solver, Phase::Verify];

thread_local! {
    static PHASE: Cell<Phase> = const { Cell::new(Phase::Setup) };
    static LEDGER: RefCell<[Ops; 4]> = RefCell::new([Ops::default(); 4]);
}

fn idx(p: Phase) -> usize {
    match p {
        Phase::Setup => 0,
        Phase::Base => 1,
        Phase::Solver => 2,
        Phase::Verify => 3,
    }
}

pub fn reset() {
    LEDGER.with(|l| *l.borrow_mut() = [Ops::default(); 4]);
    PHASE.with(|p| p.set(Phase::Setup));
}
pub fn set_phase(p: Phase) {
    PHASE.with(|c| c.set(p));
}
pub fn bump(f: impl FnOnce(&mut Ops)) {
    let i = idx(PHASE.with(Cell::get));
    LEDGER.with(|l| f(&mut l.borrow_mut()[i]));
}
pub fn snapshot() -> [Ops; 4] {
    LEDGER.with(|l| *l.borrow())
}
pub fn sum() -> Ops {
    let mut s = Ops::default();
    for o in snapshot() {
        s += o;
    }
    s
}
pub fn name(p: Phase) -> &'static str {
    match p {
        Phase::Setup => "setup",
        Phase::Base => "base",
        Phase::Solver => "solver",
        Phase::Verify => "verify",
    }
}
