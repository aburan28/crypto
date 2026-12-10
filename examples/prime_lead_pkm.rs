//! Exact special-j PKM/automorphism controls from the additional-lead protocol.
use crypto_lib::cryptanalysis::f4_fp_tower::{
    f4_tower, staircase_at_most, Mono, TowerF4Options, TowerWeights,
};
use crypto_lib::cryptanalysis::glv_invariant_base::{
    addm, generate_cm_instance, j0_automorphism, j1728_automorphism, mulm, CmFamily,
    J0SlotTypedKummer,
};
use crypto_lib::cryptanalysis::ic_boundary::{CountedGroup, GroupOps, PrimePoint};
use serde::Serialize;
use std::collections::HashMap;

#[derive(Default, Debug, Serialize)]
struct RowSpace {
    r: u64,
    pivots: Vec<usize>,
    rows: Vec<Vec<u64>>,
}

impl RowSpace {
    fn new(r: u64) -> Self {
        Self {
            r,
            ..Self::default()
        }
    }

    fn insert(&mut self, mut row: Vec<u64>) -> bool {
        for (pivot, basis) in self.pivots.iter().zip(self.rows.iter()) {
            let c = row[*pivot];
            if c == 0 {
                continue;
            }
            for i in 0..row.len() {
                row[i] = (row[i] + self.r - mulm(c, basis[i], self.r)) % self.r;
            }
        }
        let Some(pivot) = row.iter().position(|&x| x != 0) else {
            return false;
        };
        let inverse = crypto_lib::cryptanalysis::residual_walk::inv_mod(row[pivot], self.r);
        for x in &mut row {
            *x = mulm(*x, inverse, self.r);
        }
        self.pivots.push(pivot);
        self.rows.push(row);
        true
    }

    fn rank(&self) -> usize {
        self.rows.len()
    }
}

#[derive(Debug, Serialize)]
struct J0Report {
    p: u64,
    r: u64,
    qdim_homogeneous: usize,
    qdim_slot_typed: usize,
    independent_rows: usize,
    shared_column_relation_holds: bool,
    scalar_duplicate_holds: bool,
    vacuity_unexpected_cases: Vec<u64>,
}

#[derive(Debug, Serialize)]
struct J1728Report {
    p: u64,
    r: u64,
    automorphism_order: u64,
    independent_rows: usize,
    scalar_duplicate_holds: bool,
    vacuity_unexpected_cases: Vec<u64>,
}

#[derive(Debug, Serialize)]
struct PkmReport {
    schema: &'static str,
    status: &'static str,
    j0: J0Report,
    j1728: J1728Report,
}

fn dlog_table(inst: &crypto_lib::cryptanalysis::ic_boundary::PrimeInstance) -> HashMap<u64, u64> {
    let mut ops = GroupOps::default();
    let curve = &inst.curve;
    let g = inst.generator_point();
    let mut table = HashMap::new();
    let mut current = PrimePoint::INFINITY;
    for k in 0..inst.r {
        table.insert(curve.key(&current), k);
        current = curve.add(&mut ops, current, g);
    }
    table
}

fn j0_run() -> Result<J0Report, String> {
    let inst = (1..64u64)
        .filter_map(|seed| generate_cm_instance(CmFamily::J0, 10, 900 + seed, 4).ok())
        .find(|ins| (ins.curve.p - 1).is_multiple_of(12) && ins.curve.p >= 97)
        .ok_or("no j=0 fixture with 12 | p-1")?;
    let slot = J0SlotTypedKummer::build(&inst, 2, 3)?;
    let curve = &inst.curve;
    let mut ops = GroupOps::default();
    let dlog = dlog_table(&inst);
    let mut f0 = Vec::new();
    let mut seen = std::collections::HashSet::new();
    for &point in &slot.base_f0.points {
        if seen.insert(point.x) {
            f0.push(point);
        }
    }
    if f0.len() < 3 {
        return Err("fewer than three lifted F_0 points".into());
    }
    let (p0, p1, p2) = (f0[0], f0[1], f0[2]);
    let p01_hom = curve.add(&mut ops, p0, p1);
    let q_hom = curve.add(&mut ops, p01_hom, p2);
    let (ring_hom, sys_hom) = slot.homogeneous_f4_system(q_hom.x);
    let rep_hom = f4_tower(
        &sys_hom,
        &ring_hom,
        &TowerF4Options::new(64).with_weights(TowerWeights::wp_full(3, 2)),
    );
    if rep_hom.inconsistent {
        return Err("homogeneous system inconsistent".into());
    }
    let lms_hom: Vec<Mono> = rep_hom.basis.iter().map(|b| b.lm().unwrap()).collect();
    let qdim_homogeneous = staircase_at_most(&lms_hom, ring_hom.n_tower(), 1, 256)
        .ok_or("homogeneous quotient is not zero-dimensional")?;

    let aut = j0_automorphism(&inst)?;
    let psi_p1 = PrimePoint::affine(mulm(slot.zeta, p1.x, slot.p), p1.y);
    let zeta2 = mulm(slot.zeta, slot.zeta, slot.p);
    let psi2_p2 = PrimePoint::affine(mulm(zeta2, p2.x, slot.p), p2.y);
    let p01_slot = curve.add(&mut ops, p0, psi_p1);
    let q_slot = curve.add(&mut ops, p01_slot, psi2_p2);
    let (ring_slot, sys_slot) = slot.slot_typed_f4_system(q_slot.x);
    let rep_slot = f4_tower(
        &sys_slot,
        &ring_slot,
        &TowerF4Options::new(64).with_weights(TowerWeights::wp_full(3, 2)),
    );
    if rep_slot.inconsistent {
        return Err("slot-typed system inconsistent".into());
    }
    let lms_slot: Vec<Mono> = rep_slot.basis.iter().map(|b| b.lm().unwrap()).collect();
    let qdim_slot_typed = staircase_at_most(&lms_slot, ring_slot.n_tower(), 1, 256)
        .ok_or("slot-typed quotient is not zero-dimensional")?;

    let mut col_logs = vec![0; slot.base_f0.columns];
    for (idx, &rep) in slot.base_f0.points.iter().enumerate() {
        if slot.base_f0.coef_of[idx] == 1 {
            let h_rep = curve.mul(&mut ops, rep, inst.cofactor);
            col_logs[slot.base_f0.col_of[idx]] = dlog[&curve.key(&h_rep)];
        }
    }
    let entries = [
        slot.slot_relation_entry(curve, 0, p0)?,
        slot.slot_relation_entry(curve, 1, psi_p1)?,
        slot.slot_relation_entry(curve, 2, psi2_p2)?,
    ];
    let mut lhs = 0;
    let mut row = vec![0; slot.base_f0.columns];
    for (col, weight) in entries {
        lhs = addm(lhs, mulm(weight, col_logs[col], inst.r), inst.r);
        row[col] = addm(row[col], weight, inst.r);
    }
    let h_q = curve.mul(&mut ops, q_slot, inst.cofactor);
    let shared_column_relation_holds = lhs == dlog[&curve.key(&h_q)];

    let mut image_row = row.clone();
    for x in &mut image_row {
        *x = mulm(*x, aut.eigenvalue, inst.r);
    }
    let mut space = RowSpace::new(inst.r);
    space.insert(row.clone());
    let independent_rows = space.rank();
    let scalar_duplicate_holds = !space.insert(image_row);

    let g = inst.generator_point();
    let mut vacuity_unexpected_cases = Vec::new();
    for k in 2..inst.r - 1 {
        let multiple = curve.mul(&mut ops, g, k);
        if multiple.x == g.x {
            vacuity_unexpected_cases.push(k);
        }
    }
    Ok(J0Report {
        p: inst.curve.p,
        r: inst.r,
        qdim_homogeneous,
        qdim_slot_typed,
        independent_rows,
        shared_column_relation_holds,
        scalar_duplicate_holds,
        vacuity_unexpected_cases,
    })
}

fn j1728_run() -> Result<J1728Report, String> {
    let inst = (1..64u64)
        .filter_map(|seed| generate_cm_instance(CmFamily::J1728, 10, 900 + seed, 4).ok())
        .find(|ins| (ins.curve.p - 1).is_multiple_of(4))
        .ok_or("no j=1728 fixture")?;
    let curve = &inst.curve;
    let aut = j1728_automorphism(&inst)?;
    let mut ops = GroupOps::default();
    let g = inst.generator_point();
    let dlog = dlog_table(&inst);
    let points: Vec<_> = (1..4).map(|k| curve.mul(&mut ops, g, k)).collect();
    let original: Vec<u64> = points.iter().map(|p| dlog[&curve.key(p)]).collect();
    let images: Vec<u64> = points
        .iter()
        .map(|p| {
            let image = PrimePoint::affine(mulm(aut.cx, p.x, curve.p), mulm(aut.cy, p.y, curve.p));
            dlog[&curve.key(&image)]
        })
        .collect();
    let scalar_duplicate_holds = images
        .iter()
        .zip(original.iter())
        .all(|(image, original)| *image == mulm(aut.eigenvalue, *original, inst.r));
    let mut space = RowSpace::new(inst.r);
    space.insert(original.clone());
    let independent_rows = space.rank();
    let scalar_rows_hold = !space.insert(images);
    let mut vacuity_unexpected_cases = Vec::new();
    for k in 2..inst.r - 1 {
        let multiple = curve.mul(&mut ops, g, k);
        if multiple.x == g.x {
            vacuity_unexpected_cases.push(k);
        }
    }
    Ok(J1728Report {
        p: inst.curve.p,
        r: inst.r,
        automorphism_order: u64::from(aut.order),
        independent_rows,
        scalar_duplicate_holds: scalar_duplicate_holds && scalar_rows_hold,
        vacuity_unexpected_cases,
    })
}

fn main() -> Result<(), String> {
    let output = std::env::args()
        .nth(1)
        .unwrap_or_else(|| "pkm-report.json".into());
    let j0 = j0_run()?;
    let j1728 = j1728_run()?;
    let status = if j0.qdim_slot_typed == 1
        && j0.qdim_homogeneous >= 6
        && j0.independent_rows == 1
        && j1728.independent_rows == 1
        && j0.shared_column_relation_holds
        && j0.scalar_duplicate_holds
        && j1728.scalar_duplicate_holds
        && j0.vacuity_unexpected_cases.is_empty()
        && j1728.vacuity_unexpected_cases.is_empty()
    {
        "guards_passed"
    } else {
        "guards_failed"
    };
    let report = PkmReport {
        schema: "special-j-pkm-controls/v1",
        status,
        j0,
        j1728,
    };
    std::fs::write(
        &output,
        serde_json::to_string_pretty(&report).map_err(|e| e.to_string())?,
    )
    .map_err(|e| e.to_string())?;
    println!("wrote {output}: {status}");
    if status == "guards_failed" {
        return Err("one or more PKM controls failed".into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn special_j_scalar_duplicate_controls() {
        let j0 = j0_run().unwrap();
        assert_eq!(j0.qdim_slot_typed, 1);
        assert!(j0.qdim_homogeneous >= 6);
        assert_eq!(j0.independent_rows, 1);
        assert!(j0.shared_column_relation_holds);
        assert!(j0.scalar_duplicate_holds);
        assert!(j0.vacuity_unexpected_cases.is_empty());

        let j1728 = j1728_run().unwrap();
        assert_eq!(j1728.automorphism_order, 4);
        assert_eq!(j1728.independent_rows, 1);
        assert!(j1728.scalar_duplicate_holds);
        assert!(j1728.vacuity_unexpected_cases.is_empty());
    }
}
