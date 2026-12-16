use std::collections::BTreeMap;

use crate::curve::{inv_mod, Ledger};

/// Echelon route: incremental basis keyed by leading (lowest) column; reduction by lowest nonzero column.
#[derive(Clone, Debug)]
pub struct Echelon {
    s: usize,
    r: u64,
    rows: BTreeMap<usize, Vec<u64>>,
}

impl Echelon {
    pub fn new(s: usize, r: u64) -> Self {
        Echelon { s, r, rows: BTreeMap::new() }
    }

    pub fn rank(&self) -> usize {
        self.rows.len()
    }

    fn reduce(&self, v: &[u64], l: &mut Ledger) -> Vec<u64> {
        let r = self.r;
        let mut w = v.to_vec();
        loop {
            let c = match w.iter().position(|&x| x != 0) {
                Some(c) => c,
                None => return w,
            };
            let row = match self.rows.get(&c) {
                Some(row) => row,
                None => return w,
            };
            let f = w[c];
            for k in c..self.s {
                if row[k] != 0 {
                    w[k] = (w[k] + (r - f) * row[k]) % r;
                    l.rank_op += 1;
                }
            }
        }
    }

    pub fn in_span(&self, v: &[u64], l: &mut Ledger) -> bool {
        self.reduce(v, l).iter().all(|&x| x == 0)
    }

    /// Returns true iff rank increased.
    pub fn insert(&mut self, v: &[u64], l: &mut Ledger) -> bool {
        let w = self.reduce(v, l);
        let c = match w.iter().position(|&x| x != 0) {
            Some(c) => c,
            None => return false,
        };
        let inv = inv_mod(w[c], self.r);
        l.field_inv += 1;
        let row: Vec<u64> = w.iter().map(|&x| x * inv % self.r).collect();
        l.rank_op += self.s as u64;
        self.rows.insert(c, row);
        true
    }
}

/// Second route: full Gauss-Jordan rank recomputed from scratch.
pub fn rank_full(rows: &[Vec<u64>], s: usize, r: u64, l: &mut Ledger) -> usize {
    let mut m: Vec<Vec<u64>> = rows.to_vec();
    let mut rank = 0;
    for col in 0..s {
        let piv = match (rank..m.len()).find(|&i| m[i][col] != 0) {
            Some(p) => p,
            None => continue,
        };
        m.swap(rank, piv);
        let inv = inv_mod(m[rank][col], r);
        l.field_inv += 1;
        for k in 0..s {
            m[rank][k] = m[rank][k] * inv % r;
        }
        l.rank_op += s as u64;
        let pr = m[rank].clone();
        for i in 0..m.len() {
            if i != rank && m[i][col] != 0 {
                let f = m[i][col];
                for k in 0..s {
                    m[i][k] = (m[i][k] + (r - f) * pr[k]) % r;
                }
                l.rank_op += s as u64;
            }
        }
        rank += 1;
    }
    rank
}

pub fn in_span_full(rows: &[Vec<u64>], v: &[u64], s: usize, r: u64, l: &mut Ledger) -> bool {
    let base = rank_full(rows, s, r, l);
    let mut all = rows.to_vec();
    all.push(v.to_vec());
    rank_full(&all, s, r, l) == base
}
