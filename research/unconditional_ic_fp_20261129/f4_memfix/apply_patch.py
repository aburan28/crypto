#!/usr/bin/env python3
"""Apply the f4_fp memory-traffic fixes to src/cryptanalysis/f4_fp.rs (idempotence-checked, exact anchors).

Fix 1+2  reduce_pairs_fl: reducer accumulators come from a per-thread pool of all-zero buffers instead of
         `vec![0u64; n_free]` (calloc + full memset per reducer). On return only the touched range
         `[bstart[k]..]` is cleared: every write into reducer k's accumulator lies at or right of
         bstart[k] (direct entries are right of k's lead; a dependency j has bstart[j] >= bstart[k];
         any SIMD lane left of that adds zero). Opt out with F4_FP_ACC_POOL=0.
Fix 3    Packed::symbolic: the interning table starts at the previous step's column count instead of
         256, so it no longer grows and rehashes several times per step. Ids are assigned in insertion
         order whatever the capacity, so the output is unchanged. Opt out with F4_FP_MONO_HINT=0.
"""
import sys
P = "src/cryptanalysis/f4_fp.rs"
s = open(P).read()

def sub(old, new, count=1):
    global s
    n = s.count(old)
    if n != count:
        sys.exit(f"anchor found {n} times (want {count}): {old[:80]!r}")
    s = s.replace(old, new)

# --- helpers, placed just before reduce_pairs_fl ---
sub("""fn reduce_pairs_fl(
    pair_rows: &[Vec<(u32, u64)>],""", """thread_local! {
    /// All-zero `u64` accumulators reused by [`reduce_pairs_fl`]'s reducer rows.
    static ACC_POOL: std::cell::RefCell<Vec<Vec<u64>>> = const { std::cell::RefCell::new(Vec::new()) };
}

/// `F4_FP_ACC_POOL=0` turns the accumulator pool off (every reducer row allocates a zeroed buffer).
fn acc_pool_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_ACC_POOL").as_deref() != Ok("0"))
}

/// A zeroed accumulator of length `n`, from this thread's pool when one is there.  Pooled buffers
/// are all zero (see [`acc_give`]), so shrinking or growing keeps them zero.
fn acc_take(n: usize) -> Vec<u64> {
    if !acc_pool_on() {
        return vec![0u64; n];
    }
    let mut v = ACC_POOL.with(|p| p.borrow_mut().pop()).unwrap_or_default();
    if v.len() > n {
        v.truncate(n);
    } else {
        v.resize(n, 0);
    }
    debug_assert!(v.iter().all(|&x| x == 0));
    v
}

/// Return a reducer accumulator to the pool.  Every nonzero entry lies at or right of `from`
/// (the reducer's first free column past its lead), so clearing `[from..]` restores an all-zero
/// buffer without touching the prefix.
fn acc_give(mut v: Vec<u64>, from: usize) {
    if !acc_pool_on() {
        return;
    }
    let from = from.min(v.len());
    debug_assert!(v[..from].iter().all(|&x| x == 0), "accumulator written left of its start");
    v[from..].fill(0);
    ACC_POOL.with(|p| {
        let mut p = p.borrow_mut();
        if p.len() < 64 {
            p.push(v);
        }
    });
}

fn reduce_pairs_fl(
    pair_rows: &[Vec<(u32, u64)>],""")

# --- take from the pool in against_finished (first occurrence = reduce_pairs_fl; 7108 is the _mem variant) ---
old = """    let against_finished = |k: usize, block_start: usize, bprime: &Vec<Vec<u32>>| {
        let mut acc = vec![0u64; n_free];"""
assert s.count(old) == 2
i = s.index(old)
s = s[:i] + old.replace("let mut acc = vec![0u64; n_free];", "let mut acc = acc_take(n_free);") + s[i + len(old):]

# --- give back after the row is stored: tiled in-block finish ---
sub("""            for (bi, &k) in block.iter().enumerate() {
                let mut row = Vec::with_capacity(n_free);
                for ((a, b), seg) in &segs {
                    let w = *b - *a;
                    row.extend_from_slice(&seg[bi * w..(bi + 1) * w]);
                }
                bprime[k] = row;
            }
            pp_add(PP_FLB_INBLOCK_PAR, pp_ops() - o1);
            continue;""", """            for (bi, &k) in block.iter().enumerate() {
                let mut row = Vec::with_capacity(n_free);
                for ((a, b), seg) in &segs {
                    let w = *b - *a;
                    row.extend_from_slice(&seg[bi * w..(bi + 1) * w]);
                }
                bprime[k] = row;
            }
            for (&k, (acc, _, _)) in block.iter().zip(partial.iter_mut()) {
                acc_give(std::mem::take(acc), bstart[k]);
            }
            pp_add(PP_FLB_INBLOCK_PAR, pp_ops() - o1);
            continue;""")

# --- give back: fused and unfused row finish (only the reduce_pairs_fl copies, which use `partial.iter_mut()`) ---
sub("""                count_ops(ops);
                mem_stat(1, ops as u64, st.0, st.1);
                bprime[k] = acc.iter().map(|&x| fp.reduce(x) as u32).collect();
                continue;
            }""", """                count_ops(ops);
                mem_stat(1, ops as u64, st.0, st.1);
                bprime[k] = acc.iter().map(|&x| fp.reduce(x) as u32).collect();
                acc_give(std::mem::take(acc), bstart[k]);
                continue;
            }""")
sub("""                    normalize_lazy(acc, fp);
                    *pending = 0;
                }
            }
            bprime[k] = acc.iter().map(|&x| fp.reduce(x) as u32).collect();
        }
        pp_add(PP_FLB_OLD_INBLOCK, pp_ops() - o1);""", """                    normalize_lazy(acc, fp);
                    *pending = 0;
                }
            }
            bprime[k] = acc.iter().map(|&x| fp.reduce(x) as u32).collect();
            acc_give(std::mem::take(acc), bstart[k]);
        }
        pp_add(PP_FLB_OLD_INBLOCK, pp_ops() - o1);""")

# --- fix 3: interning table sized from the previous step ---
sub("""        let hint = 256;
        let mut t = Interned {""", """        let hint = if mono_hint_on() {
            SYMBOLIC_COLS_HINT.with(|h| h.get()).max(256)
        } else {
            256
        };
        let mut t = Interned {""")
sub("""        let cols = order
            .into_iter()
            .map(|(_, id)| t.monos[id as usize])
            .collect();
        (extra, cols, rows)
    }
}""", """        if mono_hint_on() {
            SYMBOLIC_COLS_HINT.with(|h| h.set(t.monos.len()));
        }
        let cols = order
            .into_iter()
            .map(|(_, id)| t.monos[id as usize])
            .collect();
        (extra, cols, rows)
    }
}

thread_local! {
    /// The column count of this thread's last [`Packed::symbolic`] step: consecutive F4 steps have
    /// similar widths, so the next step's interning table starts at this size instead of growing
    /// (and rehashing) from 256.  Capacity never changes the ids, so the matrix is unchanged.
    static SYMBOLIC_COLS_HINT: std::cell::Cell<usize> = const { std::cell::Cell::new(256) };
}

/// `F4_FP_MONO_HINT=0` restores the fixed 256-slot starting table.
fn mono_hint_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_MONO_HINT").as_deref() != Ok("0"))
}""")


# --- fix 4: new basis elements of a plain packed run stay packed (no Vec<u32> per term) ---
sub("""    let mut lm_packed: Option<Vec<u128>> = packed.as_ref().map(|_| Vec::new());
""", """    let mut lm_packed: Option<Vec<u128>> = packed.as_ref().map(|_| Vec::new());
    // New basis elements of a plain packed run stay packed (`F4_FP_LAZY_POLY=0` opts out):
    // `basis` holds a one-term stub (the leading term), and the packed terms and coefficients
    // live here and in `packed`.  During a packed run only the leading term of a basis element is
    // read (pairs, criteria, divisibility); its matrix rows take the coefficients from this map,
    // and `report` expands the alive elements.  Elements that die are never expanded.
    let lazy_polys: std::cell::RefCell<FxMap<usize, (Vec<u128>, Vec<u64>)>> =
        std::cell::RefCell::new(FxMap::default());
""")
sub("""        let b: Vec<Poly> = if inconsistent {
            vec![vec![(vec![0; n_vars], 1)]]
        } else {
            basis
                .iter()
                .zip(alive)
                .filter(|(_, &a)| a)
                .map(|(f, _)| f.clone())
                .collect()
        };""", """        let b: Vec<Poly> = if inconsistent {
            vec![vec![(vec![0; n_vars], 1)]]
        } else {
            let lazy = lazy_polys.borrow();
            basis
                .iter()
                .enumerate()
                .zip(alive)
                .filter(|(_, &a)| a)
                .map(|((k, f), _)| match lazy.get(&k) {
                    Some((t, c)) => t
                        .iter()
                        .zip(c)
                        .map(|(&m, &v)| (unpack(m, n_vars), v))
                        .collect(),
                    None => f.clone(),
                })
                .collect()
        };""")
sub("""            let to_sparse = |(rc, &idx): (Vec<u32>, &usize)| -> Vec<(u32, u64)> {
                rc.into_iter()
                    .zip(&basis[idx])
                    .map(|(c, (_, v))| (c, *v))
                    .collect()
            };""", """            let lazy_guard = lazy_polys.borrow();
            let lazy_map: &FxMap<usize, (Vec<u128>, Vec<u64>)> = &lazy_guard;
            let to_sparse = |(rc, &idx): (Vec<u32>, &usize)| -> Vec<(u32, u64)> {
                match lazy_map.get(&idx) {
                    Some((_, coef)) => rc.into_iter().zip(coef).map(|(c, &v)| (c, v)).collect(),
                    None => rc
                        .into_iter()
                        .zip(&basis[idx])
                        .map(|(c, (_, v))| (c, *v))
                        .collect(),
                }
            };""")
sub("""        // Monomials of free columns once: each `cols.get` unpacks/clones.
        let free_mons: Vec<Vec<u32>> = if free_cols.len() * rows.len() > PAR_WORK {""", """        let lazy_now = lazy_poly_on()
            && matches!(account, VisitAccount::Off)
            && opts.resource_limits.is_none()
            && opts.checkpoint.is_none()
            && opts.checkpoint_stop_after.is_none()
            && opts.checkpoint_in_step.is_none()
            && opts.checkpoint_stop_in_rref.is_none()
            && matches!(trace, TraceMode::Off)
            && matches!(cols, Cols::Packed(..))
            && packed.as_ref().is_some_and(|p| p.terms.len() == basis.len());
        let mut new_full: Vec<(Vec<u128>, Vec<u64>)> = Vec::new();
        // Monomials of free columns once: each `cols.get` unpacks/clones.
        let free_mons: Vec<Vec<u32>> = if lazy_now {
            Vec::new()
        } else if free_cols.len() * rows.len() > PAR_WORK {""")
sub("""            new_terms += terms;
            let mut poly: Poly = Vec::with_capacity(terms);
            poly.extend(
                row.iter()
                    .enumerate()
                    .filter(|(_, &v)| v != 0)
                    .map(|(j, &v)| (free_mons[j].clone(), v)),
            );""", """            new_terms += terms;
            let poly: Poly = if lazy_now {
                let Cols::Packed(cp, _) = &cols else {
                    unreachable!("lazy polys need packed columns")
                };
                let mut t: Vec<u128> = Vec::with_capacity(terms);
                let mut cf: Vec<u64> = Vec::with_capacity(terms);
                for (j, &v) in row.iter().enumerate() {
                    if v != 0 {
                        t.push(cp[free_cols[j]]);
                        cf.push(v);
                    }
                }
                let stub = vec![(unpack(t[0], n_vars), cf[0])];
                new_full.push((t, cf));
                stub
            } else {
                let mut poly: Poly = Vec::with_capacity(terms);
                poly.extend(
                    row.iter()
                        .enumerate()
                        .filter(|(_, &v)| v != 0)
                        .map(|(j, &v)| (free_mons[j].clone(), v)),
                );
                poly
            };""")
sub("""                let n = new_polys[0][0].0.len();
                for f in new_polys {
                    basis_terms += f.len();
                    let k = basis.len();""", """                let n = new_polys[0][0].0.len();
                let mut new_full = new_full.into_iter();
                for f in new_polys {
                    let full = if lazy_now { new_full.next() } else { None };
                    basis_terms += full.as_ref().map_or(f.len(), |(t, _)| t.len());
                    let k = basis.len();""")
sub("""                    pairs_above_bound = above.len();
                    basis.push(f);
                    alive.push(true);
                }
            } else {""", """                    pairs_above_bound = above.len();
                    basis.push(f);
                    alive.push(true);
                    if let Some((t, cf)) = full {
                        let pk = packed.as_mut().expect("lazy polys need the packed basis");
                        pk.lms.push(t[0]);
                        pk.terms.push(t.clone());
                        lazy_polys.borrow_mut().insert(k, (t, cf));
                    }
                }
            } else {
                debug_assert!(!lazy_now, "lazy polys only on the batched packed path");""")
# opt-out switch next to mono_hint_on
sub("""/// `F4_FP_MONO_HINT=0` restores the fixed 256-slot starting table.""", """/// `F4_FP_LAZY_POLY=0` builds every new basis element as a full `Poly` again.
fn lazy_poly_on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var("F4_FP_LAZY_POLY").as_deref() != Ok("0"))
}

/// `F4_FP_MONO_HINT=0` restores the fixed 256-slot starting table.""")

open(P, "w").write(s)
print("patched")

# --- fix 4, part 2 (found by the identity check): the normal exit moves `basis` into the final
# interreduction without going through `report`, so alive stubs must be expanded there too ---
s = open(P).read()
sub("""    let mut reduced: Vec<Poly> = std::mem::take(&mut basis)
        .into_iter()
        .zip(&alive)
        .filter(|(_, &a)| a)
        .map(|(f, _)| f)
        .collect();""", """    let mut lazy = std::mem::take(&mut *lazy_polys.borrow_mut());
    let mut reduced: Vec<Poly> = std::mem::take(&mut basis)
        .into_iter()
        .enumerate()
        .zip(&alive)
        .filter(|(_, &a)| a)
        .map(|((k, f), _)| match lazy.remove(&k) {
            Some((t, c)) => t
                .into_iter()
                .zip(c)
                .map(|(m, v)| (unpack(m, n_vars), v))
                .collect(),
            None => f,
        })
        .collect();""")
open(P, "w").write(s)
print("patched part 2")
