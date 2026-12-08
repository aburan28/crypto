# dev lever patch for f4_fp.rs (descent round): the rref-echelon lever —
# port the wide rref's sparse elimination (sparse_tail + eliminate_sparse,
# :2942-2944) into the NARROW rref32, which the descent runs (p < 2^32).
# The wide path already sparse-eliminates; the narrow path used the dense
# eliminate32 at both its sites (forward + back-substitution).
#
# Identity: eliminate_sparse "updates the same entries, in the same order"
# — a pivot zero contributes neg*0 = 0, which reduce() leaves unchanged, so
# skipping it is a no-op; the resulting rows are bit-identical. The charge
# follows the work: the sparse variant returns nz.len() (the pivot's nonzero
# count), the dense one row.len() - col, and eliminate_rows counts what the
# rows actually did.
#
# Also disables the (measured net-negative) reducer-interreduction call so
# the rref measurement runs on the baseline reducers.
import sys

fn = sys.argv[1]
s = open(fn).read()


def rep(a, b, cnt=1):
    global s
    assert s.count(a) == cnt, (a[:60], s.count(a))
    s = s.replace(a, b)


# L0: disable the interreduction experiment call (the lever is dead).
rep("""        interreduce_reducers_dev(reducers, p);""",
    """        // dev: the interreduction experiment is disabled (measured
        // net-negative); the rref lever runs on the baseline reducers.
        // interreduce_reducers_dev(reducers, p);""")

# L1: the narrow sparse_tail + eliminate_sparse, after the wide pair.
rep("""/// [`eliminate`] by a pivot given as its non-zero entries
/// ([`sparse_tail`]): the same entries are updated, in the same order, and
/// the same row operations are returned.
#[inline]
fn eliminate_sparse(row: &mut [u64], nz: &[(u32, u64)], col: usize, fp: Barrett) -> usize {""",
    """/// The narrow ([u32]) twin of [`sparse_tail`]: `Some` when the pivot's tail
/// is sparse enough to be worth listing (the wide path's own threshold).
fn sparse_tail32(pivot: &[u32], col: usize) -> Option<Vec<(u32, u32)>> {
    let tail = &pivot[col..];
    if tail.len() < 32 || pivot.len() > u32::MAX as usize {
        return None;
    }
    let nnz = tail.iter().filter(|&&y| y != 0).count();
    if nnz * 4 > tail.len() {
        return None;
    }
    Some(
        tail.iter()
            .enumerate()
            .filter(|&(_, &y)| y != 0)
            .map(|(j, &y)| ((col + j) as u32, y))
            .collect(),
    )
}

/// The narrow twin of [`eliminate_sparse`]: update the row only at the
/// pivot's non-zero entries — a pivot zero contributes nothing (reduce of
/// x + neg*0 is x), so the rows are bit-identical to the dense form.
#[inline]
fn eliminate32_sparse(row: &mut [u32], nz: &[(u32, u32)], col: usize, fp: Barrett32) -> usize {
    let f = row[col];
    if f == 0 {
        return 0;
    }
    let neg = fp.p - f;
    for &(j, y) in nz {
        let x = &mut row[j as usize];
        *x = fp.reduce(*x + neg * y);
    }
    nz.len()
}

/// [`eliminate`] by a pivot given as its non-zero entries
/// ([`sparse_tail`]): the same entries are updated, in the same order, and
/// the same row operations are returned.
#[inline]
fn eliminate_sparse(row: &mut [u64], nz: &[(u32, u64)], col: usize, fp: Barrett) -> usize {""")

# L2: the forward elimination site in rref32.
rep("""        let (head, tail) = rows.split_at_mut(pr + 1);
        let prow = &head[pr];
        let parallel = tail.len() * (n_cols - c) > PAR_WORK;
        eliminate_rows(tail, parallel, |row| eliminate32(row, prow, c, fp));
        pivots.push(c);
        pr += 1;""",
    """        let (head, tail) = rows.split_at_mut(pr + 1);
        let prow = &head[pr];
        let parallel = tail.len() * (n_cols - c) > PAR_WORK;
        // the rref lever: sparse-eliminate when the pivot's tail is sparse
        match sparse_tail32(prow, c) {
            Some(nz) => eliminate_rows(tail, parallel, |row| eliminate32_sparse(row, &nz, c, fp)),
            None => eliminate_rows(tail, parallel, |row| eliminate32(row, prow, c, fp)),
        }
        pivots.push(c);
        pr += 1;""")

# L3: the back-substitution site in rref32.
rep("""        let c = pivots[i];
        let (head, tail) = rows.split_at_mut(i);
        let prow = &tail[0];
        let parallel = head.len() * (n_cols - c) > PAR_WORK;
        eliminate_rows(head, parallel, |row| eliminate32(row, prow, c, fp));
    }
    Some(pivots)
}""",
    """        let c = pivots[i];
        let (head, tail) = rows.split_at_mut(i);
        let prow = &tail[0];
        let parallel = head.len() * (n_cols - c) > PAR_WORK;
        // the rref lever: sparse-eliminate when the pivot's tail is sparse
        match sparse_tail32(prow, c) {
            Some(nz) => eliminate_rows(head, parallel, |row| eliminate32_sparse(row, &nz, c, fp)),
            None => eliminate_rows(head, parallel, |row| eliminate32(row, prow, c, fp)),
        }
    }
    Some(pivots)
}""")

open(fn, "w").write(s)
print("ok")