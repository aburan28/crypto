//! Loader for the frozen theta tables (increment 4a): the model builder's
//! identities, copied byte-identical into `../formulas/` with SHA-256
//! custody (see that directory's README). Typed extraction of the Riemann
//! relations and Jacobi triples happens in the pieces that consume them
//! (`individual_thetas`, `aronhold_matrix`); for now they are carried as
//! parsed JSON.

use crate::json::{parse, Json};
use std::path::Path;

#[derive(Clone, Debug)]
pub struct Product {
    /// Theta characteristic (a | b1 | b2 halves as 3-vectors over F_2).
    pub a: [usize; 3],
    pub b1: [usize; 3],
    pub b2: [usize; 3],
    /// Terms of the product identity: (z8 power, exponent vector over the 28
    /// rho indices).
    pub terms: Vec<(usize, Vec<usize>)>,
}

#[derive(Clone, Debug)]
pub struct ThetaTables {
    pub products: Vec<Product>,
    /// The 28 (i, j) index pairs for rho_ij = (e_j - e_i)^{1/4}.
    pub pairs: Vec<(usize, usize)>,
    /// Riemann relation checks (typed extraction pending: consumed by
    /// `individual_thetas`).
    pub riemann_raw: Json,
    /// Jacobi-formula triples (typed extraction pending: consumed by
    /// `aronhold_matrix`).
    pub jacobi_raw: Json,
}

fn triple(v: &[Json]) -> Option<[usize; 3]> {
    let n: Option<Vec<i64>> = v.iter().map(|x| x.as_num()).collect();
    let n = n?;
    if n.len() != 3 {
        return None;
    }
    Some([n[0] as usize, n[1] as usize, n[2] as usize])
}

pub fn load(dir: &Path) -> Result<ThetaTables, String> {
    let prod_txt = std::fs::read_to_string(dir.join("prod_001000.json"))
        .map_err(|e| format!("read prod_001000.json: {e}"))?;
    let rel_txt = std::fs::read_to_string(dir.join("riemann_rel.json"))
        .map_err(|e| format!("read riemann_rel.json: {e}"))?;
    let jac_txt = std::fs::read_to_string(dir.join("jacobi.json"))
        .map_err(|e| format!("read jacobi.json: {e}"))?;

    let prod = parse(&prod_txt)?;
    let products_json = prod.get("products").and_then(|v| v.as_arr()).ok_or("products")?;
    let mut products = Vec::with_capacity(products_json.len());
    for p in products_json {
        let a = triple(p.get("a").and_then(|v| v.as_arr()).ok_or("product.a")?).ok_or("a")?;
        let b1 = triple(p.get("b1").and_then(|v| v.as_arr()).ok_or("product.b1")?).ok_or("b1")?;
        let b2 = triple(p.get("b2").and_then(|v| v.as_arr()).ok_or("product.b2")?).ok_or("b2")?;
        let terms_json = p.get("terms").and_then(|v| v.as_arr()).ok_or("product.terms")?;
        let mut terms = Vec::with_capacity(terms_json.len());
        for t in terms_json {
            let tv = t.as_arr().ok_or("term")?;
            if tv.len() != 2 {
                return Err("term arity".into());
            }
            let k = tv[0].as_num().ok_or("term k")? as usize;
            let exps: Option<Vec<usize>> = tv[1].nums().map(|v| v.into_iter().map(|x| x as usize).collect());
            terms.push((k, exps.ok_or("term exps")?));
        }
        products.push(Product { a, b1, b2, terms });
    }
    let pairs_json = prod.get("pairs").and_then(|v| v.as_arr()).ok_or("pairs")?;
    let mut pairs = Vec::with_capacity(pairs_json.len());
    for pr in pairs_json {
        let n = pr.nums().ok_or("pair")?;
        if n.len() != 2 {
            return Err("pair arity".into());
        }
        pairs.push((n[0] as usize, n[1] as usize));
    }

    let riemann_raw = parse(&rel_txt)?;
    let jacobi_raw = parse(&jac_txt)?;

    Ok(ThetaTables { products, pairs, riemann_raw, jacobi_raw })
}

/// The formulas directory relative to the crate manifest.
pub fn formulas_dir() -> std::path::PathBuf {
    Path::new(env!("CARGO_MANIFEST_DIR")).join("../formulas")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn loads_and_counts() {
        let t = load(&formulas_dir()).expect("load tables");
        // Frozen counts (formulas/README.md): 106 products, 28 rho pairs,
        // 315 Riemann relations, 2016 Jacobi triples.
        assert_eq!(t.products.len(), 106);
        assert_eq!(t.pairs.len(), 28);
        let rels = t.riemann_raw.as_arr().expect("riemann array");
        assert_eq!(rels.len(), 315);
        let jac = t.jacobi_raw.as_arr().expect("jacobi array");
        assert_eq!(jac.len(), 2016);
    }

    #[test]
    fn product_structure_spot_check() {
        let t = load(&formulas_dir()).expect("load tables");
        let p = &t.products[0];
        // First product of the frozen file: all-zero characteristic.
        assert_eq!(p.a, [0, 0, 0]);
        assert_eq!(p.b1, [0, 0, 0]);
        assert_eq!(p.b2, [0, 0, 0]);
        assert!(!p.terms.is_empty());
        // Every exponent vector runs over the 28 rho indices.
        for (k, exps) in &p.terms {
            let _ = k;
            assert_eq!(exps.len(), t.pairs.len(), "exponent vector length");
        }
        // Pairs are index pairs in range.
        for &(i, j) in &t.pairs {
            assert!(i < 8 && j < 8, "pair ({i},{j}) out of range");
        }
    }
}
