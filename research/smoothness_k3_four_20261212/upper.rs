//! The alphabet and integer height formulas follow the #7864 verifier.
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};
#[path = "../smoothness_k3_two_20261211/geometry.rs"]
mod geometry;
use geometry::*;
type V = [i32; 10];
type Letters = BTreeMap<i32, (V, u8)>;
fn inv(v: V) -> V {
    v.map(|x| -x)
}
fn pos(v: V) -> V {
    v.max(inv(v))
}
fn add(a: V, b: V) -> V {
    std::array::from_fn(|i| a[i] + b[i])
}
fn nums(s: &str) -> Vec<i32> {
    s.split(',')
        .filter(|x| !x.is_empty())
        .map(|x| x.parse().unwrap())
        .collect()
}
fn label(s: &str) -> V {
    nums(s).try_into().unwrap()
}
fn tsv(dir: &str, prefix: &str, id: usize) -> String {
    std::fs::read_to_string(format!("{dir}/{prefix}-{id}.tsv")).unwrap()
}
fn height(v: V) -> u8 {
    let r = v[8];
    let t = v[9];
    let x = &v[..8];
    let s = x.iter().sum::<i32>();
    let q = 2 * (s * s + x.iter().map(|u| u * u).sum::<i32>())
        + 6 * ((2 * s - x[0]) * r - (x[0] + x[6] + x[7]) * t);
    assert_eq!(q % 9, 0);
    (q / 9 + 4 * r * r + 8 * t * t + 2 * r * t)
        .try_into()
        .unwrap()
}
fn alphabet(id: usize) -> Letters {
    let mut a = Letters::from([(0, ([0; 10], 0))]);
    let atoms =
        std::fs::read_to_string("../smoothness_k3_dictionary_20261211/records/atoms.tsv").unwrap();
    for (k, row) in atoms.lines().enumerate() {
        let v = label(row);
        assert_eq!(height(v), 4);
        a.insert(k as i32 + 1, (v, 0));
    }
    assert_eq!(a.len(), 273);
    if id == 7 {
        for j in [1, -1] {
            let mut v = [0; 10];
            v[9] = j;
            a.insert(j * 1000, (v, 0));
        }
    }
    let base = a.values().map(|x| x.0).collect::<HashSet<_>>();
    let mut pool = BTreeSet::new();
    for &x in &base {
        assert!(base.contains(&inv(x)));
        for &y in &base {
            let z = pos(add(x, y));
            if !base.contains(&z) {
                pool.insert((height(z), z));
            }
        }
    }
    for (i, (h, v)) in pool.into_iter().enumerate() {
        let k = i as i32 + 1001;
        a.insert(k, (v, h));
        a.insert(-k, (inv(v), h));
    }
    a
}

// Verify both orientations by evaluating their signed polynomials separately.
fn main() {
    let d = std::env::args().nth(1).unwrap();
    let dir = format!("{d}/top");
    let witness = std::fs::read_to_string("records/witness")
        .unwrap()
        .lines()
        .map(|j| j.parse::<i32>().unwrap())
        .collect::<BTreeSet<_>>();
    assert!(witness.len() == 34 && witness.iter().all(|j| (15504..=31791).contains(j)));
    let a = alphabet(4);
    let model = Model::new(&format!("{dir}/free/triples/two"), 4, &a);
    let f = &model.f;
    let mut cat = HashMap::<i32, (V, [Vec<i32>; 3])>::new();
    for line in tsv(&dir, "catalog", 4).lines().skip(1) {
        let r = line.split('\t').collect::<Vec<_>>();
        let j = r[0].parse::<i32>().unwrap();
        let v = label(r[4]);
        assert_eq!(height(v).to_string(), r[2]);
        if j >= 15504 {
            assert_eq!(r[1], "16");
        }
        assert!(cat
            .insert(j, (v, std::array::from_fn(|k| nums(r[k + 5]))))
            .is_none());
    }
    let mut out = String::from("s\tx\ty\th\told\ta\tb\n");
    let mut seen = HashSet::new();
    let mut private = BTreeMap::new();
    let mut incidence = BTreeMap::<i32, [usize; 2]>::new();
    let mut fixed = 0;
    let mut attempts = 0;
    let mut selected = 0;
    let mut repeats = 0;
    for (i, line) in tsv(&dir, "cases", 4).lines().skip(1).enumerate() {
        let r = line.split('\t').collect::<Vec<_>>();
        let [s, x, y, h, old] = std::array::from_fn(|i| r[i].parse::<i64>().unwrap());
        assert!(s < 8191 && (0..=4095).contains(&y));
        let fibre = model.fibre(s);
        let coef = f.coefficient(&(0..=272).map(|j| fibre.word(&[j])).collect::<Vec<_>>());
        let mut chosen = None;
        let mut joint = None;
        let mut common = witness.clone();
        for w in r[6].split(';') {
            attempts += 1;
            let word: [i32; 2] = nums(w).try_into().unwrap();
            assert!(word.iter().all(|j| matches!(j.abs(),0..=272|10000..=31791)));
            let high = word
                .map(i32::abs)
                .into_iter()
                .filter(|&j| j >= 15504)
                .collect::<BTreeSet<_>>();
            assert!(!high.is_empty());
            if high.is_subset(&witness) {
                selected += 1;
                joint.get_or_insert(word);
                common.retain(|j| high.contains(j));
                if high.len() == 1 {
                    chosen.get_or_insert(word);
                }
            }
        }
        for j in common {
            private.entry(j).or_insert(i + 1);
            incidence.entry(j).or_default()[1] += 1 + usize::from(y != 0);
        }
        let word = chosen.or(joint).unwrap();
        for slot in word
            .map(i32::abs)
            .into_iter()
            .filter(|&j| j >= 15504)
            .collect::<BTreeSet<_>>()
        {
            incidence.entry(slot).or_default()[0] += 1 + usize::from(y != 0);
        }
        if word.iter().all(|j| j.abs() >= 15504) {
            repeats += 1;
        }
        if y == 0 {
            fixed += 1;
        }
        for sign in 0..=usize::from(y != 0) {
            let target = if sign == 0 { y } else { 8191 - y };
            let [a, b] = word.map(|j| {
                if sign == 0 {
                    j
                } else if (1..=272).contains(&j) {
                    273 - j
                } else {
                    -j
                }
            });
            let mut v = [0; 10];
            let [p, q] = [a, b].map(|j| {
                if j == 0 {
                    return O;
                }
                let (u, poly) = &cat[&j.abs()];
                let u = if j < 0 { inv(*u) } else { *u };
                v = add(v, u);
                let mut signed = poly.clone();
                for c in &mut signed[1] {
                    *c = (*c * j.signum()).rem_euclid(8191);
                }
                let pt = f.value(s, &signed);
                assert_eq!(pt, fibre.at(u));
                pt
            });
            assert_eq!(f.plus(coef, p, q), (x, target));
            assert_eq!(i64::from(height(v)), h);
            assert!(r[5]
                .split(';')
                .map(label)
                .any(|l| l == if sign == 0 { v } else { inv(v) }));
            assert!(seen.insert((s, x, target)));
            out += &format!("{s}\t{x}\t{target}\t{h}\t{old}\t{a}\t{b}\n");
        }
    }
    assert_eq!(
        (attempts, seen.len(), fixed, private.len()),
        (765428, 4274, 0, 34)
    );
    std::fs::write(format!("{d}/selected.tsv"), out).unwrap();
    println!("UPPER slots=34 signed={} fixed={fixed} inspected={attempts} admissible={selected} two_top_orbits={repeats}",seen.len());
    let mut counts = String::from("slot\tassigned_signed\tlost_signed\tfirst_lost_orbit\n");
    for (j, [n, lost]) in incidence {
        assert!(lost <= n);
        counts += &format!("{j}\t{n}\t{lost}\t{}\n", private[&j]);
    }
    std::fs::write(format!("{d}/impact.tsv"), counts).unwrap();
    println!("PRIVATE {private:?}");
}
