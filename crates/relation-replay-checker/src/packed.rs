//! Independent exact whole-certificate replay with bounded packed monomials.
//! Wire schema and obligations match the legacy consumer; no producer calls.
use super::{Checked, Input, Member, Multiplier, Result, Stats, Term, Witness};
use std::cmp::{Ordering, Reverse};
use std::collections::{BTreeMap, BTreeSet, BinaryHeap};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct M {
    bits: u128,
    degree: u8,
}
impl Ord for M {
    fn cmp(&self, other: &Self) -> Ordering {
        self.degree
            .cmp(&other.degree)
            .then_with(|| other.bits.cmp(&self.bits))
    }
}
impl PartialOrd for M {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl M {
    fn read(exponents: &[usize], n: usize, cap: usize) -> Result<Self> {
        if exponents.len() != n {
            return Err("packed monomial dimension".into());
        }
        let mut bits = 0u128;
        let mut degree = 0usize;
        for (i, e) in exponents.iter().enumerate() {
            degree = degree.checked_add(*e).ok_or("packed degree overflow")?;
            if degree > cap || *e > 64 {
                return Err("packed degree budget".into());
            }
            bits |= (*e as u128) << (7 * i);
        }
        Ok(Self {
            bits,
            degree: degree as u8,
        })
    }
    fn product(self, rhs: Self) -> Result<Self> {
        let degree = u16::from(self.degree) + u16::from(rhs.degree);
        if degree > 64 {
            return Err("packed product degree".into());
        }
        // Total degree <=64 proves every seven-bit lane is carry-free.
        Ok(Self {
            bits: self.bits + rhs.bits,
            degree: degree as u8,
        })
    }
    fn vector(self, n: usize) -> Vec<usize> {
        (0..n)
            .map(|i| ((self.bits >> (7 * i)) & 127) as usize)
            .collect()
    }
    fn divides(self, rhs: Self, n: usize) -> bool {
        (0..n).all(|i| ((self.bits >> (7 * i)) & 127) <= ((rhs.bits >> (7 * i)) & 127))
    }
    fn coprime(self, rhs: Self, n: usize) -> bool {
        (0..n).all(|i| ((self.bits >> (7 * i)) & 127) == 0 || ((rhs.bits >> (7 * i)) & 127) == 0)
    }
    fn lcm(self, rhs: Self, n: usize) -> Result<Self> {
        Self::read(
            &(0..n)
                .map(|i| ((self.bits >> (7 * i)) & 127).max((rhs.bits >> (7 * i)) & 127) as usize)
                .collect::<Vec<_>>(),
            n,
            64,
        )
    }
    fn quotient(self, rhs: Self) -> Self {
        Self {
            bits: self.bits - rhs.bits,
            degree: self.degree - rhs.degree,
        }
    }
}
type Poly = BTreeMap<M, u64>;
fn put<const P: u64>(out: &mut Poly, m: M, c: u64) {
    let old = out.get(&m).copied().unwrap_or(0);
    #[cfg(feature = "phase-ledger")]
    crate::phase_work::charge(2);
    let sum = old + c;
    let value = if sum >= P { sum - P } else { sum };
    if value == 0 {
        out.remove(&m);
    } else {
        out.insert(m, value);
    }
}
fn decode<const P: u64>(terms: &[Term], n: usize) -> Result<Poly> {
    if terms.is_empty() || terms.len() > 5000 {
        return Err("packed polynomial term budget".into());
    }
    let mut result = Poly::new();
    for t in terms {
        let m = M::read(&t.exponents, n, 64)?;
        if t.coefficient == 0 || t.coefficient >= P || result.insert(m, t.coefficient).is_some() {
            return Err("packed noncanonical/duplicate term".into());
        }
    }
    Ok(result)
}
struct Arithmetic<
    const P: u64,
    const HEAP: bool = false,
    const LAZY: bool = false,
    const TRACE: bool = false,
> {
    n: usize,
    stats: Stats,
}
impl<const P: u64, const HEAP: bool, const LAZY: bool, const TRACE: bool>
    Arithmetic<P, HEAP, LAZY, TRACE>
{
    fn combination_lazy(
        &mut self,
        terms: &[Multiplier],
        generators: &[Poly],
        bound: Option<M>,
    ) -> Result<Poly> {
        if terms.len() > 50_000 {
            return Err("packed cofactor budget".into());
        }
        self.stats.cofactor_terms = self
            .stats
            .cofactor_terms
            .checked_add(terms.len())
            .ok_or("packed count overflow")?;
        if self.stats.cofactor_terms > 100_000 {
            return Err("packed total cofactor budget".into());
        }
        let mut seen = BTreeSet::new();
        let mut local = 0usize;
        let mut streams = Vec::with_capacity(terms.len());
        let mut heap = BinaryHeap::with_capacity(terms.len());
        for (index, t) in terms.iter().enumerate() {
            let g = generators
                .get(t.generator)
                .ok_or("packed future/out-of-range reference")?;
            let shift = M::read(&t.exponents, self.n, 64)?;
            if t.coefficient == 0 || t.coefficient >= P || !seen.insert((t.generator, shift)) {
                return Err("packed noncanonical/duplicate cofactor".into());
            }
            let lm = *g.last_key_value().ok_or("packed zero generator")?.0;
            let shifted_lead = lm.product(shift)?;
            if bound.is_some_and(|limit| shifted_lead >= limit) {
                return Err("packed nonstandard S-pair representation".into());
            }
            local = local.checked_add(g.len()).ok_or("packed work overflow")?;
            self.stats.referenced_term_products = self
                .stats
                .referenced_term_products
                .checked_add(g.len())
                .ok_or("packed work overflow")?;
            if local > 1_000_000 || self.stats.referenced_term_products > 5_000_000 {
                return Err("packed product work budget".into());
            }
            let mut stream = g.iter();
            if let Some((m, c)) = stream.next() {
                #[cfg(feature = "phase-ledger")]
                crate::phase_work::charge(0);
                let product = u128::from(*c) * u128::from(t.coefficient);
                heap.push(Reverse((m.product(shift)?, index, product)));
            }
            streams.push((stream, shift, t.coefficient));
        }
        // Fixed shifts preserve total degree order and reverse packed-bit order:
        // every lane/product is bounded, so adding the same bits cannot carry or
        // overflow. Thus each generator iterator remains sorted. One heap head
        // per cofactor permits exact aggregation before final map insertion.
        let mut out = Poly::new();
        let mut pending: Option<(M, u128)> = None;
        // Validated local products <=1_000_000, P<2^53: every raw sum <2^126.
        // No product, work charge or standardness check is omitted.
        while let Some(Reverse((m, index, c))) = heap.pop() {
            if TRACE {
                LAZY_WORK.with(|v| {
                    let mut w = v.get();
                    w.products += 1;
                    v.set(w);
                });
            }
            match pending.as_mut() {
                Some((last, sum)) if *last == m => {
                    #[cfg(feature = "phase-ledger")]
                    crate::phase_work::charge(3);
                    *sum = sum.checked_add(c).ok_or("lazy accumulation overflow")?;
                }
                _ => {
                    if let Some((last, sum)) = pending.take() {
                        let reduced = lazy_reduce::<P, TRACE>(sum);
                        if reduced != 0 {
                            out.insert(last, reduced);
                        }
                    }
                    pending = Some((m, c));
                }
            }
            let (stream, shift, coefficient) = &mut streams[index];
            if let Some((next, value)) = stream.next() {
                #[cfg(feature = "phase-ledger")]
                crate::phase_work::charge(0);
                let product = u128::from(*value) * u128::from(*coefficient);
                heap.push(Reverse((next.product(*shift)?, index, product)));
            }
        }
        if let Some((m, c)) = pending {
            let reduced = lazy_reduce::<P, TRACE>(c);
            if reduced != 0 {
                out.insert(m, reduced);
            }
        }
        Ok(out)
    }
    fn combination_heap(
        &mut self,
        terms: &[Multiplier],
        generators: &[Poly],
        bound: Option<M>,
    ) -> Result<Poly> {
        if terms.len() > 50_000 {
            return Err("packed cofactor budget".into());
        }
        self.stats.cofactor_terms = self
            .stats
            .cofactor_terms
            .checked_add(terms.len())
            .ok_or("packed count overflow")?;
        if self.stats.cofactor_terms > 100_000 {
            return Err("packed total cofactor budget".into());
        }
        let mut seen = BTreeSet::new();
        let mut local = 0usize;
        let mut streams = Vec::with_capacity(terms.len());
        let mut heap = BinaryHeap::with_capacity(terms.len());
        for (index, t) in terms.iter().enumerate() {
            let g = generators
                .get(t.generator)
                .ok_or("packed future/out-of-range reference")?;
            let shift = M::read(&t.exponents, self.n, 64)?;
            if t.coefficient == 0 || t.coefficient >= P || !seen.insert((t.generator, shift)) {
                return Err("packed noncanonical/duplicate cofactor".into());
            }
            let lm = *g.last_key_value().ok_or("packed zero generator")?.0;
            let shifted_lead = lm.product(shift)?;
            if bound.is_some_and(|limit| shifted_lead >= limit) {
                return Err("packed nonstandard S-pair representation".into());
            }
            local = local.checked_add(g.len()).ok_or("packed work overflow")?;
            self.stats.referenced_term_products = self
                .stats
                .referenced_term_products
                .checked_add(g.len())
                .ok_or("packed work overflow")?;
            if local > 1_000_000 || self.stats.referenced_term_products > 5_000_000 {
                return Err("packed product work budget".into());
            }
            let mut stream = g.iter();
            if let Some((m, c)) = stream.next() {
                #[cfg(feature = "phase-ledger")]
                crate::phase_work::charge(0);
                #[cfg(feature = "phase-ledger")]
                crate::phase_work::charge(1);
                let product = ((u128::from(*c) * u128::from(t.coefficient)) % u128::from(P)) as u64;
                heap.push(Reverse((m.product(shift)?, index, product)));
            }
            streams.push((stream, shift, t.coefficient));
        }
        // Fixed shifts preserve total degree order and reverse packed-bit order:
        // every lane/product is bounded, so adding the same bits cannot carry or
        // overflow. Thus each generator iterator remains sorted. One heap head
        // per cofactor permits exact aggregation before final map insertion.
        let mut out = Poly::new();
        let mut pending: Option<(M, u64)> = None;
        while let Some(Reverse((m, index, c))) = heap.pop() {
            match pending.as_mut() {
                Some((last, sum)) if *last == m => {
                    #[cfg(feature = "phase-ledger")]
                    crate::phase_work::charge(3);
                    let value = *sum + c;
                    *sum = if value >= P { value - P } else { value };
                }
                _ => {
                    if let Some((last, sum)) = pending.take() {
                        if sum != 0 {
                            out.insert(last, sum);
                        }
                    }
                    pending = Some((m, c));
                }
            }
            let (stream, shift, coefficient) = &mut streams[index];
            if let Some((next, value)) = stream.next() {
                #[cfg(feature = "phase-ledger")]
                crate::phase_work::charge(0);
                #[cfg(feature = "phase-ledger")]
                crate::phase_work::charge(1);
                let product =
                    ((u128::from(*value) * u128::from(*coefficient)) % u128::from(P)) as u64;
                heap.push(Reverse((next.product(*shift)?, index, product)));
            }
        }
        if let Some((m, c)) = pending {
            if c != 0 {
                out.insert(m, c);
            }
        }
        Ok(out)
    }
    fn combination(
        &mut self,
        terms: &[Multiplier],
        generators: &[Poly],
        bound: Option<M>,
    ) -> Result<Poly> {
        if terms.len() > 50_000 {
            return Err("packed cofactor budget".into());
        }
        self.stats.cofactor_terms = self
            .stats
            .cofactor_terms
            .checked_add(terms.len())
            .ok_or("packed count overflow")?;
        if self.stats.cofactor_terms > 100_000 {
            return Err("packed total cofactor budget".into());
        }
        let mut seen = BTreeSet::new();
        let mut local = 0usize;
        let mut out = Poly::new();
        for t in terms {
            let g = generators
                .get(t.generator)
                .ok_or("packed future/out-of-range reference")?;
            let shift = M::read(&t.exponents, self.n, 64)?;
            if t.coefficient == 0 || t.coefficient >= P || !seen.insert((t.generator, shift)) {
                return Err("packed noncanonical/duplicate cofactor".into());
            }
            let lm = *g.last_key_value().ok_or("packed zero generator")?.0;
            let shifted_lead = lm.product(shift)?;
            if bound.is_some_and(|limit| shifted_lead >= limit) {
                return Err("packed nonstandard S-pair representation".into());
            }
            local = local.checked_add(g.len()).ok_or("packed work overflow")?;
            self.stats.referenced_term_products = self
                .stats
                .referenced_term_products
                .checked_add(g.len())
                .ok_or("packed work overflow")?;
            if local > 1_000_000 || self.stats.referenced_term_products > 5_000_000 {
                return Err("packed product work budget".into());
            }
            for (m, c) in g {
                #[cfg(feature = "phase-ledger")]
                crate::phase_work::charge(0);
                #[cfg(feature = "phase-ledger")]
                crate::phase_work::charge(1);
                let product = ((u128::from(*c) * u128::from(t.coefficient)) % u128::from(P)) as u64;
                put::<P>(&mut out, m.product(shift)?, product);
            }
        }
        Ok(out)
    }
    fn identity(
        &mut self,
        target: &Poly,
        terms: &[Multiplier],
        generators: &[Poly],
        bound: Option<M>,
    ) -> Result<()> {
        let actual = if LAZY {
            self.combination_lazy(terms, generators, bound)?
        } else if HEAP {
            self.combination_heap(terms, generators, bound)?
        } else {
            self.combination(terms, generators, bound)?
        };
        if actual != *target {
            return Err("packed polynomial identity mismatch".into());
        }
        self.stats.identities += 1;
        Ok(())
    }
    fn member(&mut self, row: &Member, generators: &[Poly]) -> Result<Poly> {
        let f = decode::<P>(&row.polynomial, self.n)?;
        self.identity(&f, &row.proof, generators, None)?;
        Ok(f)
    }
}
fn verify<const P: u64, const HEAP: bool>(input: Input, w: Witness, dag: bool) -> Result<Checked> {
    let n = input.variables.len();
    if input.prime != P
        || !(3..=16).contains(&n)
        || input.variables.iter().any(String::is_empty)
        || input.variables.iter().collect::<BTreeSet<_>>().len() != n
        || input.polynomials.is_empty()
        || input.polynomials.len() > 32
    {
        return Err("packed original field/shape".into());
    }
    #[cfg(feature = "phase-ledger")]
    let _phase_originals = crate::phase_ledger::enter("original_decode");
    let mut originals = Vec::new();
    for f in input.polynomials {
        if f.len() > 32 {
            return Err("packed original term budget".into());
        }
        let mut out = Poly::new();
        for t in f {
            put::<P>(
                &mut out,
                M::read(&t.exponents, n, 4)?,
                t.coefficient.rem_euclid(P as i64) as u64,
            );
        }
        if !out.is_empty() {
            originals.push(out);
        }
    }
    #[cfg(feature = "phase-ledger")]
    drop(_phase_originals);
    if originals.is_empty()
        || w.version != if dag { 2 } else { 1 }
        || w.definitions.len() > if dag { 512 } else { n }
        || w.basis.is_empty()
        || w.basis.len() > 256
    {
        return Err("packed wire shape/version".into());
    }
    if w.input_reductions.len() != originals.len()
        || w.pair_reductions.len() != w.basis.len() * (w.basis.len() - 1) / 2
    {
        return Err("packed missing input/S-pair coverage".into());
    }
    let mut math = Arithmetic::<P, HEAP> {
        n,
        stats: Stats::default(),
    };
    let mut generators = originals.clone();
    #[cfg(feature = "phase-ledger")]
    let _phase_definitions = crate::phase_ledger::enter("definition_identities");
    for row in w.definitions {
        let f = math.member(&row, &generators)?;
        generators.push(f);
        math.stats.definitions += 1;
    }
    #[cfg(feature = "phase-ledger")]
    drop(_phase_definitions);
    #[cfg(feature = "phase-ledger")]
    let _phase_basis = crate::phase_ledger::enter("basis_identities");
    let mut basis = Vec::new();
    let mut leads = Vec::new();
    for row in w.basis {
        let f = math.member(&row, &generators)?;
        let (lm, c) = f.last_key_value().ok_or("packed zero basis")?;
        if *c != 1 {
            return Err("packed nonmonic basis".into());
        }
        leads.push(*lm);
        basis.push(f);
    }
    #[cfg(feature = "phase-ledger")]
    drop(_phase_basis);
    #[cfg(feature = "phase-ledger")]
    let _phase_reduced = crate::phase_ledger::enter("reducedness");
    for (i, f) in basis.iter().enumerate() {
        if f.keys().any(|m| {
            leads
                .iter()
                .enumerate()
                .any(|(j, lm)| i != j && lm.divides(*m, n))
        }) {
            return Err("packed nonreduced basis".into());
        }
    }
    #[cfg(feature = "phase-ledger")]
    drop(_phase_reduced);
    #[cfg(feature = "phase-ledger")]
    let _phase_inputs = crate::phase_ledger::enter("input_identities");
    for (f, proof) in originals.iter().zip(&w.input_reductions) {
        math.identity(f, proof, &basis, None)?;
    }
    #[cfg(feature = "phase-ledger")]
    drop(_phase_inputs);
    #[cfg(feature = "phase-ledger")]
    let _phase_pairs = crate::phase_ledger::enter("spair_identities");
    let mut next = 0;
    for right in 0..basis.len() {
        for left in 0..right {
            let pair = &w.pair_reductions[next];
            next += 1;
            if pair.left != left || pair.right != right {
                return Err("packed missing/duplicate/out-of-order pair".into());
            }
            math.stats.pairs += 1;
            let a = leads[left];
            let b = leads[right];
            if pair.product_criterion {
                if !pair.proof.is_empty() || !a.coprime(b, n) {
                    return Err("packed invalid product criterion".into());
                }
                math.stats.product_pairs += 1;
                continue;
            }
            let lcm = a.lcm(b, n)?;
            let af = lcm.quotient(a);
            let bf = lcm.quotient(b);
            let mut s = Poly::new();
            for (m, c) in &basis[left] {
                put::<P>(&mut s, m.product(af)?, *c);
            }
            for (m, c) in &basis[right] {
                put::<P>(&mut s, m.product(bf)?, P - c);
            }
            math.identity(&s, &pair.proof, &basis, Some(lcm))?;
        }
    }
    #[cfg(feature = "phase-ledger")]
    drop(_phase_pairs);
    #[cfg(feature = "phase-ledger")]
    let _phase_output = crate::phase_ledger::enter("output_conversion");
    math.stats.basis_rows = basis.len();
    Ok(Checked {
        basis: basis
            .into_iter()
            .map(|f| {
                let mut terms: Vec<_> = f.into_iter().map(|(m, c)| (m.vector(n), c)).collect();
                terms.sort();
                terms
            })
            .collect(),
        stats: math.stats,
    })
}
/// Full exact replay on either fixed prime. This is a GB receipt, not row-only.
pub fn verify_json(input: &[u8], wire: &[u8]) -> Result<Checked> {
    verify_wire::<false>(input, wire, false)
}
/// Explicit version2 API. Every one of at most512 acyclic nodes is checked;
/// all prior polynomial/byte/cofactor/work budgets and full basis checks remain.
pub fn verify_dag_json(input: &[u8], wire: &[u8]) -> Result<Checked> {
    verify_wire::<false>(input, wire, true)
}
/// Full exact version1 replay using a heap merge of shifted generator streams.
/// This changes identity accumulation only. Every original budget, membership,
/// reduced-basis, input-reduction and standard S-pair obligation remains checked.
pub fn verify_json_heap(input: &[u8], wire: &[u8]) -> Result<Checked> {
    verify_wire::<true>(input, wire, false)
}
/// Explicit version2 heap replay, including every acyclic definition and the
/// same complete basis obligations and resource budgets as `verify_dag_json`.
pub fn verify_dag_json_heap(input: &[u8], wire: &[u8]) -> Result<Checked> {
    verify_wire::<true>(input, wire, true)
}
fn verify_wire<const HEAP: bool>(input: &[u8], wire: &[u8], dag: bool) -> Result<Checked> {
    #[cfg(feature = "phase-ledger")]
    let _phase_decode = crate::phase_ledger::enter("decode_schema");
    if input.len() > 4 * 1024 * 1024 || wire.len() > 16 * 1024 * 1024 {
        return Err("packed input/wire byte cap".into());
    }
    let input: Input =
        serde_json::from_slice(input).map_err(|e| format!("packed input JSON:{e}"))?;
    let witness: Witness =
        serde_json::from_slice(wire).map_err(|e| format!("packed witness JSON:{e}"))?;
    #[cfg(feature = "phase-ledger")]
    drop(_phase_decode);
    match input.prime {
        2147483647 => verify::<2147483647, HEAP>(input, witness, dag),
        9007199254740881 => verify::<9007199254740881, HEAP>(input, witness, dag),
        _ => Err("packed unsupported prime".into()),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn whole_certificate_large_products_and_nonstandard_zero_pair() {
        use serde_json::{json, Value};
        for p in [2147483647u64, 9007199254740881] {
            let input = json!({"prime":p,"variables":["x","y","z"],"polynomials":[[{"exponents":[1,0,0],"coefficient":p-1}],[{"exponents":[0,1,0],"coefficient":p-1}]]});
            let member = |m: Vec<usize>, i| json!({"polynomial":[{"exponents":m,"coefficient":1}],"proof":[{"generator":i,"exponents":[0,0,0],"coefficient":p-1}]});
            let mut wire = json!({"version":1,"definitions":[],"basis":[member(vec![1,0,0],0),member(vec![0,1,0],1)],"input_reductions":[[{"generator":0,"exponents":[0,0,0],"coefficient":p-1}],[{"generator":1,"exponents":[0,0,0],"coefficient":p-1}]],"pair_reductions":[{"left":0,"right":1,"product_criterion":true,"proof":[]}]});
            let ib = serde_json::to_vec(&input).unwrap();
            let check = |w: &Value| verify_json(&ib, &serde_json::to_vec(w).unwrap());
            assert_eq!(check(&wire).unwrap().stats.identities, 4);
            // This representation equals the zero S-polynomial exactly but is
            // invalid because both summands attain the pair LCM.
            wire["pair_reductions"][0]["product_criterion"] = json!(false);
            wire["pair_reductions"][0]["proof"] = json!([{"generator":0,"exponents":[0,1,0],"coefficient":1},{"generator":1,"exponents":[1,0,0],"coefficient":p-1}]);
            assert!(check(&wire).unwrap_err().contains("nonstandard"));
            if p == 2147483647 {
                assert!(
                    super::super::verify_json(&ib, &serde_json::to_vec(&wire).unwrap()).is_err()
                );
            }
        }
    }
    #[test]
    fn packed_order_and_products_match_vector_definition() {
        for n in [3, 4, 6, 16] {
            for i in 0..n {
                for j in 0..n {
                    let mut a = vec![0; n];
                    a[i] = 2;
                    let mut b = vec![0; n];
                    b[j] = 3;
                    let x = M::read(&a, n, 64).unwrap();
                    let y = M::read(&b, n, 64).unwrap();
                    assert_eq!(x.cmp(&y), super::super::order(&a, &b));
                    let sum: Vec<_> = a.iter().zip(&b).map(|(a, b)| a + b).collect();
                    assert_eq!(x.product(y).unwrap().vector(n), sum);
                    let l = x.lcm(y, n).unwrap();
                    assert!(x.divides(l, n));
                    assert_eq!(l.quotient(x).product(x).unwrap(), l);
                }
            }
        }
        assert!(M::read(&[usize::MAX, 1, 0], 3, 64).is_err());
        assert!(M::read(&[64, 0, 0], 3, 64)
            .unwrap()
            .product(M::read(&[1, 0, 0], 3, 64).unwrap())
            .is_err());
    }
    #[test]
    fn same_degree_reverse_lex_order_is_exact() {
        let mut vectors = Vec::new();
        for a in 0..5 {
            for b in 0..5 {
                for c in 0..5 {
                    vectors.push(vec![a, b, c]);
                }
            }
        }
        for a in &vectors {
            for b in &vectors {
                assert_eq!(
                    M::read(a, 3, 64).unwrap().cmp(&M::read(b, 3, 64).unwrap()),
                    super::super::order(a, b)
                );
            }
        }
    }
    #[test]
    fn explicit_dag_version_and_acyclic_node_budget() {
        use serde_json::json;
        let input = json!({"prime":2147483647,"variables":["x","y","z"],"polynomials":[[{"exponents":[1,0,0],"coefficient":1}]]});
        let row = |i| json!({"polynomial":[{"exponents":[1,0,0],"coefficient":1}],"proof":[{"generator":i,"exponents":[0,0,0],"coefficient":1}]});
        let mut wire = json!({"version":2,"definitions":[row(0),row(1)],"basis":[row(2)],"input_reductions":[[{"generator":0,"exponents":[0,0,0],"coefficient":1}]],"pair_reductions":[]});
        let ib = serde_json::to_vec(&input).unwrap();
        let check = |v: &serde_json::Value| verify_dag_json(&ib, &serde_json::to_vec(v).unwrap());
        assert_eq!(check(&wire).unwrap().stats.definitions, 2);
        assert!(verify_json(&ib, &serde_json::to_vec(&wire).unwrap()).is_err());
        let original = wire.clone();
        wire["definitions"][0]["proof"][0]["generator"] = json!(1);
        assert!(check(&wire).is_err());
        wire = original.clone();
        wire["definitions"][1]["proof"][0]["generator"] = json!(2);
        assert!(check(&wire).is_err());
        wire = original.clone();
        wire["definitions"] = json!(vec![row(0); 512]);
        assert_eq!(check(&wire).unwrap().stats.definitions, 512);
        wire["definitions"].as_array_mut().unwrap().push(row(0));
        assert!(check(&wire).is_err());
        wire = original;
        wire["version"] = json!(1);
        assert!(check(&wire).is_err());
    }
}

#[cfg(test)]
mod heap_tests {
    use super::*;
    use serde_json::json;
    fn arithmetic<const P: u64>(n: usize) -> Arithmetic<P, true> {
        Arithmetic {
            n,
            stats: Stats::default(),
        }
    }
    fn term(i: usize, m: Vec<usize>, c: u64) -> Multiplier {
        Multiplier {
            generator: i,
            exponents: m,
            coefficient: c,
        }
    }
    fn differential<const P: u64>(n: usize, g: &[Poly], terms: &[Multiplier], bound: Option<M>) {
        let mut a = arithmetic::<P>(n);
        let mut b = arithmetic::<P>(n);
        assert_eq!(
            a.combination(terms, g, bound),
            b.combination_heap(terms, g, bound)
        );
        assert_eq!(
            serde_json::to_value(&a.stats).unwrap(),
            serde_json::to_value(&b.stats).unwrap()
        );
    }
    fn cancellation<const P: u64>() {
        let g = Poly::from([
            (M::read(&[0, 0, 0], 3, 64).unwrap(), P - 1),
            (M::read(&[2, 0, 0], 3, 64).unwrap(), 7),
        ]);
        let terms = [term(0, vec![0, 1, 0], 1), term(1, vec![0, 1, 0], P - 1)];
        let mut a = arithmetic::<P>(3);
        let result = a
            .combination_heap(&terms, &[g.clone(), g.clone()], None)
            .unwrap();
        assert!(result.is_empty());
        differential::<P>(3, &[g.clone(), g], &terms, None);
    }
    #[test]
    fn cancellation_large_products_and_empty_combination() {
        cancellation::<2147483647>();
        cancellation::<9007199254740881>();
        differential::<2147483647>(3, &[], &[], None);
    }
    fn orders<const P: u64>() {
        for n in [3, 4, 6, 16] {
            for axis in 0..n {
                let mut m = vec![0; n];
                m[axis] = 63;
                let mut shift = vec![0; n];
                shift[axis] = 1;
                let g = Poly::from([
                    (M::read(&vec![0; n], n, 64).unwrap(), P - 1),
                    (M::read(&m, n, 64).unwrap(), P - 2),
                ]);
                differential::<P>(
                    n,
                    &[g.clone(), g],
                    &[term(0, shift, 2), term(1, vec![0; n], P - 1)],
                    None,
                );
            }
        }
    }
    #[test]
    fn fixed_shifts_preserve_order_through_degree64_and_dimension16() {
        orders::<2147483647>();
        orders::<9007199254740881>();
    }
    #[test]
    fn rejects_exact_same_shape_reference_duplicate_and_standardness_errors() {
        let g = Poly::from([(M::read(&[1, 0, 0], 3, 64).unwrap(), 1)]);
        for terms in [
            vec![term(9, vec![0, 0, 0], 1)],
            vec![term(0, vec![0, 0, 0], 0)],
            vec![term(0, vec![0], 1)],
            vec![term(0, vec![64, 0, 0], 1)],
            vec![term(0, vec![0, 0, 0], 1), term(0, vec![0, 0, 0], 1)],
        ] {
            let mut a = arithmetic::<2147483647>(3);
            let mut b = arithmetic::<2147483647>(3);
            assert_eq!(
                a.combination(&terms, &[g.clone()], None).unwrap_err(),
                b.combination_heap(&terms, &[g.clone()], None).unwrap_err()
            );
        }
        let terms = [term(0, vec![0, 0, 0], 1)];
        let bound = Some(M::read(&[1, 0, 0], 3, 64).unwrap());
        differential::<2147483647>(3, &[g], &terms, bound);
    }
    #[test]
    fn all_work_and_cofactor_budgets_fail_closed() {
        let g = Poly::from([(M::read(&[1, 0, 0], 3, 64).unwrap(), 1)]);
        let terms = [term(0, vec![0, 0, 0], 1)];
        for (cofactors, products) in [(100000, 0), (0, 5000000)] {
            let mut a = arithmetic::<2147483647>(3);
            let mut b = arithmetic::<2147483647>(3);
            a.stats.cofactor_terms = cofactors;
            b.stats.cofactor_terms = cofactors;
            a.stats.referenced_term_products = products;
            b.stats.referenced_term_products = products;
            assert_eq!(
                a.combination(&terms, &[g.clone()], None).unwrap_err(),
                b.combination_heap(&terms, &[g.clone()], None).unwrap_err()
            );
        }
        let many: Vec<_> = (0..50001).map(|_| term(0, vec![0, 0, 0], 1)).collect();
        let mut a = arithmetic::<2147483647>(3);
        let mut b = arithmetic::<2147483647>(3);
        assert_eq!(
            a.combination(&many, &[g.clone()], None).unwrap_err(),
            b.combination_heap(&many, &[g], None).unwrap_err()
        );
    }
    #[test]
    fn full_both_field_replay_and_nonstandard_zero_pair() {
        for p in [2147483647u64, 9007199254740881] {
            let input = json!({"prime":p,"variables":["x","y","z"],"polynomials":[[{"exponents":[1,0,0],"coefficient":p-1}],[{"exponents":[0,1,0],"coefficient":p-1}]]});
            let row = |m: Vec<usize>, i| json!({"polynomial":[{"exponents":m,"coefficient":1}],"proof":[{"generator":i,"exponents":[0,0,0],"coefficient":p-1}]});
            let mut w = json!({"version":1,"definitions":[],"basis":[row(vec![1,0,0],0),row(vec![0,1,0],1)],"input_reductions":[[{"generator":0,"exponents":[0,0,0],"coefficient":p-1}],[{"generator":1,"exponents":[0,0,0],"coefficient":p-1}]],"pair_reductions":[{"left":0,"right":1,"product_criterion":true,"proof":[]}]});
            let ib = serde_json::to_vec(&input).unwrap();
            let wb = serde_json::to_vec(&w).unwrap();
            assert_eq!(
                serde_json::to_value(verify_json(&ib, &wb).unwrap()).unwrap(),
                serde_json::to_value(verify_json_heap(&ib, &wb).unwrap()).unwrap()
            );
            w["pair_reductions"][0]["product_criterion"] = json!(false);
            w["pair_reductions"][0]["proof"] = json!([{"generator":0,"exponents":[0,1,0],"coefficient":1},{"generator":1,"exponents":[1,0,0],"coefficient":p-1}]);
            let wb = serde_json::to_vec(&w).unwrap();
            assert!(verify_json_heap(&ib, &wb)
                .unwrap_err()
                .contains("nonstandard"));
        }
    }
    #[test]
    fn dag512_coverage_and_future_reference_boundaries() {
        let ib=serde_json::to_vec(&json!({"prime":2147483647,"variables":["x","y","z"],"polynomials":[[{"exponents":[1,0,0],"coefficient":1}]]})).unwrap();
        let row = |i| json!({"polynomial":[{"exponents":[1,0,0],"coefficient":1}],"proof":[{"generator":i,"exponents":[0,0,0],"coefficient":1}]});
        let mut w = json!({"version":2,"definitions":(0..512).map(row).collect::<Vec<_>>(),"basis":[row(512)],"input_reductions":[[{"generator":0,"exponents":[0,0,0],"coefficient":1}]],"pair_reductions":[]});
        let wb = serde_json::to_vec(&w).unwrap();
        assert_eq!(
            serde_json::to_value(verify_dag_json(&ib, &wb).unwrap()).unwrap(),
            serde_json::to_value(verify_dag_json_heap(&ib, &wb).unwrap()).unwrap()
        );
        w["definitions"][1]["proof"][0]["generator"] = json!(2);
        assert!(verify_dag_json_heap(&ib, &serde_json::to_vec(&w).unwrap()).is_err());
        w["definitions"][1] = row(1);
        w["definitions"].as_array_mut().unwrap().push(row(512));
        assert!(verify_dag_json_heap(&ib, &serde_json::to_vec(&w).unwrap()).is_err());
    }
}

/// Actual structural counts for this thread's most recent explicitly traced lazy replay only.
#[derive(Clone, Copy, Default, serde::Serialize)]
pub struct LazyWork {
    pub products: usize,
    pub modular_reductions: usize,
    pub zero_groups: usize,
    #[serde(serialize_with = "raw_sum_decimal")]
    pub maximum_raw_sum: u128,
}
thread_local! { static LAZY_WORK: std::cell::Cell<LazyWork> = const { std::cell::Cell::new(LazyWork{products:0,modular_reductions:0,zero_groups:0,maximum_raw_sum:0}) }; }
pub fn lazy_work() -> LazyWork {
    LAZY_WORK.with(|v| v.get())
}
fn lazy_reduce<const P: u64, const TRACE: bool>(sum: u128) -> u64 {
    #[cfg(feature = "phase-ledger")]
    crate::phase_work::charge(1);
    let result = (sum % u128::from(P)) as u64;
    if TRACE {
        LAZY_WORK.with(|v| {
            let mut w = v.get();
            w.modular_reductions += 1;
            w.zero_groups += usize::from(result == 0);
            w.maximum_raw_sum = w.maximum_raw_sum.max(sum);
            v.set(w);
        });
    }
    result
}
pub fn lazy_entry_sizes() -> (usize, usize) {
    (
        std::mem::size_of::<Reverse<(M, usize, u64)>>(),
        std::mem::size_of::<Reverse<(M, usize, u128)>>(),
    )
}
/// Full version1 lazy Heap replay without observation-counter access.
pub fn verify_json_lazy(input: &[u8], wire: &[u8]) -> Result<Checked> {
    verify_lazy_wire::<false>(input, wire, false)
}
/// Full version2 lazy Heap replay without observation-counter access.
pub fn verify_dag_json_lazy(input: &[u8], wire: &[u8]) -> Result<Checked> {
    verify_lazy_wire::<false>(input, wire, true)
}
/// Explicit structural observation path; full checks and returned schema unchanged.
pub fn verify_json_lazy_traced(input: &[u8], wire: &[u8]) -> Result<Checked> {
    LAZY_WORK.with(|v| v.set(LazyWork::default()));
    verify_lazy_wire::<true>(input, wire, false)
}
/// Explicit DAG structural observation path; not a performance mode.
pub fn verify_dag_json_lazy_traced(input: &[u8], wire: &[u8]) -> Result<Checked> {
    LAZY_WORK.with(|v| v.set(LazyWork::default()));
    verify_lazy_wire::<true>(input, wire, true)
}
fn verify_lazy<const P: u64, const TRACE: bool>(
    input: Input,
    w: Witness,
    dag: bool,
) -> Result<Checked> {
    let n = input.variables.len();
    if input.prime != P
        || !(3..=16).contains(&n)
        || input.variables.iter().any(String::is_empty)
        || input.variables.iter().collect::<BTreeSet<_>>().len() != n
        || input.polynomials.is_empty()
        || input.polynomials.len() > 32
    {
        return Err("packed original field/shape".into());
    }
    #[cfg(feature = "phase-ledger")]
    let _phase_originals = crate::phase_ledger::enter("original_decode");
    let mut originals = Vec::new();
    for f in input.polynomials {
        if f.len() > 32 {
            return Err("packed original term budget".into());
        }
        let mut out = Poly::new();
        for t in f {
            put::<P>(
                &mut out,
                M::read(&t.exponents, n, 4)?,
                t.coefficient.rem_euclid(P as i64) as u64,
            );
        }
        if !out.is_empty() {
            originals.push(out);
        }
    }
    #[cfg(feature = "phase-ledger")]
    drop(_phase_originals);
    if originals.is_empty()
        || w.version != if dag { 2 } else { 1 }
        || w.definitions.len() > if dag { 512 } else { n }
        || w.basis.is_empty()
        || w.basis.len() > 256
    {
        return Err("packed wire shape/version".into());
    }
    if w.input_reductions.len() != originals.len()
        || w.pair_reductions.len() != w.basis.len() * (w.basis.len() - 1) / 2
    {
        return Err("packed missing input/S-pair coverage".into());
    }
    let mut math = Arithmetic::<P, true, true, TRACE> {
        n,
        stats: Stats::default(),
    };
    let mut generators = originals.clone();
    #[cfg(feature = "phase-ledger")]
    let _phase_definitions = crate::phase_ledger::enter("definition_identities");
    for row in w.definitions {
        let f = math.member(&row, &generators)?;
        generators.push(f);
        math.stats.definitions += 1;
    }
    #[cfg(feature = "phase-ledger")]
    drop(_phase_definitions);
    #[cfg(feature = "phase-ledger")]
    let _phase_basis = crate::phase_ledger::enter("basis_identities");
    let mut basis = Vec::new();
    let mut leads = Vec::new();
    for row in w.basis {
        let f = math.member(&row, &generators)?;
        let (lm, c) = f.last_key_value().ok_or("packed zero basis")?;
        if *c != 1 {
            return Err("packed nonmonic basis".into());
        }
        leads.push(*lm);
        basis.push(f);
    }
    #[cfg(feature = "phase-ledger")]
    drop(_phase_basis);
    #[cfg(feature = "phase-ledger")]
    let _phase_reduced = crate::phase_ledger::enter("reducedness");
    for (i, f) in basis.iter().enumerate() {
        if f.keys().any(|m| {
            leads
                .iter()
                .enumerate()
                .any(|(j, lm)| i != j && lm.divides(*m, n))
        }) {
            return Err("packed nonreduced basis".into());
        }
    }
    #[cfg(feature = "phase-ledger")]
    drop(_phase_reduced);
    #[cfg(feature = "phase-ledger")]
    let _phase_inputs = crate::phase_ledger::enter("input_identities");
    for (f, proof) in originals.iter().zip(&w.input_reductions) {
        math.identity(f, proof, &basis, None)?;
    }
    #[cfg(feature = "phase-ledger")]
    drop(_phase_inputs);
    #[cfg(feature = "phase-ledger")]
    let _phase_pairs = crate::phase_ledger::enter("spair_identities");
    let mut next = 0;
    for right in 0..basis.len() {
        for left in 0..right {
            let pair = &w.pair_reductions[next];
            next += 1;
            if pair.left != left || pair.right != right {
                return Err("packed missing/duplicate/out-of-order pair".into());
            }
            math.stats.pairs += 1;
            let a = leads[left];
            let b = leads[right];
            if pair.product_criterion {
                if !pair.proof.is_empty() || !a.coprime(b, n) {
                    return Err("packed invalid product criterion".into());
                }
                math.stats.product_pairs += 1;
                continue;
            }
            let lcm = a.lcm(b, n)?;
            let af = lcm.quotient(a);
            let bf = lcm.quotient(b);
            let mut s = Poly::new();
            for (m, c) in &basis[left] {
                put::<P>(&mut s, m.product(af)?, *c);
            }
            for (m, c) in &basis[right] {
                put::<P>(&mut s, m.product(bf)?, P - c);
            }
            math.identity(&s, &pair.proof, &basis, Some(lcm))?;
        }
    }
    #[cfg(feature = "phase-ledger")]
    drop(_phase_pairs);
    #[cfg(feature = "phase-ledger")]
    let _phase_output = crate::phase_ledger::enter("output_conversion");
    math.stats.basis_rows = basis.len();
    Ok(Checked {
        basis: basis
            .into_iter()
            .map(|f| {
                let mut terms: Vec<_> = f.into_iter().map(|(m, c)| (m.vector(n), c)).collect();
                terms.sort();
                terms
            })
            .collect(),
        stats: math.stats,
    })
}
fn verify_lazy_wire<const TRACE: bool>(input: &[u8], wire: &[u8], dag: bool) -> Result<Checked> {
    #[cfg(feature = "phase-ledger")]
    let _phase_decode = crate::phase_ledger::enter("decode_schema");
    if input.len() > 4 * 1024 * 1024 || wire.len() > 16 * 1024 * 1024 {
        return Err("packed input/wire byte cap".into());
    }
    let input: Input =
        serde_json::from_slice(input).map_err(|e| format!("packed input JSON:{e}"))?;
    let witness: Witness =
        serde_json::from_slice(wire).map_err(|e| format!("packed witness JSON:{e}"))?;
    #[cfg(feature = "phase-ledger")]
    drop(_phase_decode);
    match input.prime {
        2147483647 => verify_lazy::<2147483647, TRACE>(input, witness, dag),
        9007199254740881 => verify_lazy::<9007199254740881, TRACE>(input, witness, dag),
        _ => Err("packed unsupported prime".into()),
    }
}

fn raw_sum_decimal<S: serde::Serializer>(v: &u128, s: S) -> std::result::Result<S::Ok, S::Error> {
    s.serialize_str(&v.to_string())
}

#[cfg(test)]
mod lazy_tests {
    use super::*;

    #[test]
    fn plain_replay_leaves_trace_untouched_and_matches_all_checked_fields() {
        use serde_json::{json, Value};
        for p in [2147483647u64, 9007199254740881] {
            let input=serde_json::to_vec(&json!({"prime":p,"variables":["x","y","z"],"polynomials":[[{"exponents":[1,0,0],"coefficient":p-1}],[{"exponents":[0,1,0],"coefficient":p-1}]]})).unwrap();
            let member = |m: Vec<usize>, i| json!({"polynomial":[{"exponents":m,"coefficient":1}],"proof":[{"generator":i,"exponents":[0,0,0],"coefficient":p-1}]});
            let mut wire = json!({"version":1,"definitions":[],"basis":[member(vec![1,0,0],0),member(vec![0,1,0],1)],"input_reductions":[[{"generator":0,"exponents":[0,0,0],"coefficient":p-1}],[{"generator":1,"exponents":[0,0,0],"coefficient":p-1}]],"pair_reductions":[{"left":0,"right":1,"product_criterion":true,"proof":[]}]});
            for dag in [false, true] {
                wire["version"] = json!(if dag { 2 } else { 1 });
                let bytes = serde_json::to_vec(&wire).unwrap();
                let traced = if dag {
                    verify_dag_json_lazy_traced(&input, &bytes)
                } else {
                    verify_json_lazy_traced(&input, &bytes)
                }
                .unwrap();
                let before: Value = serde_json::to_value(lazy_work()).unwrap();
                assert!(before["products"].as_u64().unwrap() > 0);
                let plain = if dag {
                    verify_dag_json_lazy(&input, &bytes)
                } else {
                    verify_json_lazy(&input, &bytes)
                }
                .unwrap();
                assert_eq!(before, serde_json::to_value(lazy_work()).unwrap());
                let tree = if dag {
                    verify_dag_json(&input, &bytes)
                } else {
                    verify_json(&input, &bytes)
                }
                .unwrap();
                let heap = if dag {
                    verify_dag_json_heap(&input, &bytes)
                } else {
                    verify_json_heap(&input, &bytes)
                }
                .unwrap();
                let expected = serde_json::to_value(tree).unwrap();
                for checked in [plain, traced, heap] {
                    assert_eq!(expected, serde_json::to_value(checked).unwrap());
                }
            }
        }
    }
    fn exercise<const P: u64>() {
        let maximum = u128::from(P - 1)
            .checked_mul(u128::from(P - 1))
            .unwrap()
            .checked_mul(1_000_000)
            .unwrap();
        assert!(maximum < (1u128 << 126));
        let m = M::read(&[0, 0, 0], 3, 64).unwrap();
        let generators = vec![Poly::from([(m, P - 1)]), Poly::from([(m, P - 1)])];
        let terms = vec![
            Multiplier {
                generator: 0,
                exponents: vec![0; 3],
                coefficient: P - 1,
            },
            Multiplier {
                generator: 1,
                exponents: vec![0; 3],
                coefficient: 1,
            },
        ];
        let mut control = Arithmetic::<P, true> {
            n: 3,
            stats: Stats::default(),
        };
        let mut lazy = Arithmetic::<P, true, true, true> {
            n: 3,
            stats: Stats::default(),
        };
        LAZY_WORK.with(|v| v.set(LazyWork::default()));
        assert_eq!(
            control.combination_heap(&terms, &generators, None).unwrap(),
            lazy.combination_lazy(&terms, &generators, None).unwrap()
        );
        let work = lazy_work();
        assert_eq!(work.products, 2);
        assert_eq!(work.modular_reductions, 1);
        assert_eq!(work.zero_groups, 1);
        assert_eq!(work.maximum_raw_sum, u128::from(P - 1) * u128::from(P));
        if P > u64::from(u32::MAX) {
            assert!(work.maximum_raw_sum > u128::from(u64::MAX));
        }
        assert_eq!(
            serde_json::to_value(control.stats).unwrap(),
            serde_json::to_value(lazy.stats).unwrap()
        );
    }
    #[test]
    fn wide_cancellation_and_actual_zero_group_count_both_fields() {
        exercise::<2147483647>();
        exercise::<9007199254740881>();
    }
    #[test]
    fn unchanged_refusal_order_and_all_work_budgets() {
        const P: u64 = 9007199254740881;
        let m = M::read(&[0, 0, 0], 3, 64).unwrap();
        let generators = vec![Poly::from([(m, P - 1)])];
        let term = || Multiplier {
            generator: 0,
            exponents: vec![0; 3],
            coefficient: 1,
        };
        for (terms, bound, products, cofactors) in [
            (vec![term(), term()], None, 0, 0),
            (vec![term()], Some(m), 0, 0),
            (vec![term()], None, 5_000_000, 0),
            (vec![term()], None, 0, 100_000),
            ((0..50_001).map(|_| term()).collect(), None, 0, 0),
        ] {
            let mut a = Arithmetic::<P, true> {
                n: 3,
                stats: Stats {
                    referenced_term_products: products,
                    cofactor_terms: cofactors,
                    ..Stats::default()
                },
            };
            let mut b = Arithmetic::<P, true, true, true> {
                n: 3,
                stats: Stats {
                    referenced_term_products: products,
                    cofactor_terms: cofactors,
                    ..Stats::default()
                },
            };
            assert_eq!(
                a.combination_heap(&terms, &generators, bound).unwrap_err(),
                b.combination_lazy(&terms, &generators, bound).unwrap_err()
            );
            assert_eq!(
                serde_json::to_value(a.stats).unwrap(),
                serde_json::to_value(b.stats).unwrap()
            );
        }
    }

    #[test]
    fn local_product_budget_rejects_before_accumulation() {
        const P: u64 = 9007199254740881;
        let g: Poly = (0..5000usize)
            .map(|i| {
                let mut e = vec![0; 16];
                for (j, x) in e.iter_mut().take(5).enumerate() {
                    *x = (i >> (3 * j)) & 7;
                }
                (M::read(&e, 16, 64).unwrap(), P - 1)
            })
            .collect();
        assert_eq!(g.len(), 5000);
        let terms: Vec<_> = (0..201usize)
            .map(|i| {
                let mut e = vec![0; 16];
                e[0] = i % 16;
                e[1] = i / 16;
                Multiplier {
                    generator: 0,
                    exponents: e,
                    coefficient: P - 1,
                }
            })
            .collect();
        let mut a = Arithmetic::<P, true> {
            n: 16,
            stats: Stats::default(),
        };
        let mut b = Arithmetic::<P, true, true, true> {
            n: 16,
            stats: Stats::default(),
        };
        LAZY_WORK.with(|v| v.set(LazyWork::default()));
        let e = a
            .combination_heap(&terms, &[g.clone()], None)
            .err()
            .expect("local budget must reject before merging");
        assert_eq!(e, "packed product work budget");
        assert_eq!(e, b.combination_lazy(&terms, &[g], None).unwrap_err());
        assert_eq!(lazy_work().products, 0);
        assert_eq!(
            serde_json::to_value(a.stats).unwrap(),
            serde_json::to_value(b.stats).unwrap()
        );
    }

    #[test]
    fn wire_byte_caps_and_unsupported_prime_still_fail_closed() {
        let input = br#"{"prime":17,"variables":["x","y","z"],"polynomials":[]}"#;
        let wire=br#"{"version":1,"definitions":[],"basis":[],"input_reductions":[],"pair_reductions":[]}"#;
        for (i, w) in [
            (input.to_vec(), wire.to_vec()),
            (vec![b' '; 4 * 1024 * 1024 + 1], wire.to_vec()),
            (input.to_vec(), vec![b' '; 16 * 1024 * 1024 + 1]),
        ] {
            assert_eq!(
                verify_json_heap(&i, &w).unwrap_err(),
                verify_json_lazy(&i, &w).unwrap_err()
            );
            assert_eq!(
                verify_dag_json_heap(&i, &w).unwrap_err(),
                verify_dag_json_lazy(&i, &w).unwrap_err()
            );
        }
    }
}
