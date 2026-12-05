"""fdsq: advance the forward-difference table of A1' (degree d) instead of P2 = w*A1'^2 (degree 2d)
in the line sieve, and read 1/(2a) = 1/(2*w*u^2) from a table indexed by u = A1'(x).

Applied after patch_invtab.py. Active only with FDSQ=1 (and then the invtab flush path is used with the
new table). Outputs are unchanged: the same s = (Re +- r)/(2a) is computed for every base step.
Usage: python3 -I patch_fdsq.py <mini23 dir>
"""
import sys

path = sys.argv[1] + "/src/cryptanalysis/jv_sieve.rs"
s = open(path).read()


def sub(old, new):
    global s
    assert s.count(old) == 1, old
    s = s.replace(old, new)


# 1. the table T[u] = (2 w u^2)^{-1}, built once per (p, w) and charged then
sub(
    "/// Forward-difference table of `P` at `x = 0`",
    '''/// fdsq: `t[u] = (2ωu²)^{-1}` for `u ∈ F_p^×` (`t[0] = 0`), built on first use per `(p, ω)` by one
/// batch inversion and charged then: the products through `mm`, one inversion, two words per store.
pub fn invtab_sq(p: u64, w: u64) -> std::rc::Rc<Vec<u64>> {
    thread_local! { static RC: std::cell::RefCell<Option<(u64, u64, std::rc::Rc<Vec<u64>>)>> = std::cell::RefCell::new(None); }
    RC.with(|c| {
        if let Some((q, v, t)) = c.borrow().as_ref() {
            if *q == p && *v == w { return t.clone(); }
        }
        let w2 = am(w, w, p);
        let n = (p - 1) as usize;
        let mut den = Vec::with_capacity(n);
        for u in 1..p {
            den.push(mm(w2, mm(u, u, p), p));
        }
        let mut pre = Vec::with_capacity(n);
        let mut acc = 1u64;
        for &d in den.iter() {
            pre.push(acc);
            acc = mm(acc, d, p);
        }
        let mut inv = inv_mod(acc, p);
        let mut t = vec![0u64; p as usize];
        for i in (0..n).rev() {
            t[i + 1] = mm(inv, pre[i], p);
            inv = mm(inv, den[i], p);
        }
        super::jv_bitops::words(2 * (p - 1));
        let rc = std::rc::Rc::new(t);
        *c.borrow_mut() = Some((p, w, rc.clone()));
        rc
    })
}

/// Forward-difference table of `P` at `x = 0`''',
)

# 2. under FDSQ the first table is A1' and the inverse table is indexed by u = A1'(x)
sub(
    "    let mut t2 = difference_table(ring, &line.p2, &mut cost.adds);",
    '''    let fdsq = std::env::var("FDSQ").as_deref() == Ok("1");
    // fdsq: t2 advances A₁′ (degree d) rather than P₂ = ωA₁′² (degree 2d); t2[0] is then u = A₁′(x),
    // a = ωu² is zero exactly when u is, and 1/(2a) is read from invtab_sq at u
    let mut t2 = if fdsq {
        difference_table(ring, &line.a1, &mut cost.adds)
    } else {
        difference_table(ring, &line.p2, &mut cost.adds)
    };''',
)
sub(
    '    let invtab = if std::env::var("INVTAB").as_deref() == Ok("1") { Some(invtab_half(p)) } else { None };',
    '    let invtab = if fdsq { Some(invtab_sq(p, setup.w % p)) } else if std::env::var("INVTAB").as_deref() == Ok("1") { Some(invtab_half(p)) } else { None };',
)
sub(
    "                        mm(4 % p, mm(a, ring.eval(&line.p1, x), p), p),",
    "                        mm(4 % p, mm(if fdsq { mm(setup.w % p, mm(a, a, p), p) } else { a }, ring.eval(&line.p1, x), p), p),",
)
open(path, "w").write(s)
print("fdsq patch applied")
