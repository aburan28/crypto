//! Lagrangian bookkeeping of `fpeval.py` (normset, lag_key, sigma_table), ported.
//! A subset of the 8 Weierstrass labels is a u8 bitmask; a Lagrangian key is the
//! sorted vector of its normalised subsets (the smaller of S and its complement,
//! ties broken by the sorted element list, exactly as `normset`).

use std::collections::BTreeMap;

pub type Key = Vec<u8>;

fn elems(m: u8) -> Vec<u8> {
    (0..8u8).filter(|i| m >> i & 1 == 1).collect()
}

fn cmp_subset(a: u8, b: u8) -> std::cmp::Ordering {
    let (ea, eb) = (elems(a), elems(b));
    (ea.len(), ea).cmp(&(eb.len(), eb))
}

pub fn normset(m: u8) -> u8 {
    let c = !m;
    if cmp_subset(m, c) == std::cmp::Ordering::Greater {
        c
    } else {
        m
    }
}

pub fn mask(s: &[usize]) -> u8 {
    s.iter().fold(0u8, |a, &i| a | (1u8 << i))
}

pub fn lag_key(subsets: &[u8]) -> Key {
    let mut v: Vec<u8> = subsets.iter().map(|&m| normset(m)).collect();
    v.sort();
    v.dedup();
    v
}

pub fn apply(sig: &[usize; 8], m: u8) -> u8 {
    (0..8).filter(|&i| m >> i & 1 == 1).fold(0u8, |a, i| a | (1u8 << sig[i]))
}

/// All permutations of 0..8 in lexicographic order (as itertools.permutations).
pub fn permutations8() -> Vec<[usize; 8]> {
    let mut out = Vec::with_capacity(40320);
    let mut a = [0usize, 1, 2, 3, 4, 5, 6, 7];
    loop {
        out.push(a);
        // next lexicographic permutation
        let mut i = 7;
        while i > 0 && a[i - 1] >= a[i] {
            i -= 1;
        }
        if i == 0 {
            break;
        }
        let mut j = 7;
        while a[j] <= a[i - 1] {
            j -= 1;
        }
        a.swap(i - 1, j);
        a[i..].reverse();
    }
    out
}

/// key -> list of sigma (template label i -> real label sigma[i]) in lexicographic order.
pub fn sigma_table(template: &[u8]) -> BTreeMap<Key, Vec<[usize; 8]>> {
    let mut tab: BTreeMap<Key, Vec<[usize; 8]>> = BTreeMap::new();
    for sig in permutations8() {
        let img: Vec<u8> = template.iter().map(|&m| apply(&sig, m)).collect();
        tab.entry(lag_key(&img)).or_default().push(sig);
    }
    tab
}

/// Keys fixed by the permutation `perm` of the labels.
pub fn stable_keys(tab: &BTreeMap<Key, Vec<[usize; 8]>>, perm: &[usize; 8]) -> Vec<Key> {
    let mut out: Vec<Key> = tab
        .keys()
        .filter(|k| {
            let img: Vec<u8> = k.iter().map(|&m| apply(perm, m)).collect();
            lag_key(&img) == **k
        })
        .cloned()
        .collect();
    // order of run.py: sorted by sorted(sorted(s) for s in k)
    out.sort_by_key(|k| {
        let mut v: Vec<Vec<u8>> = k.iter().map(|&m| elems(m)).collect();
        v.sort();
        v
    });
    out
}

/// sorted(sorted(s) for s in key), as recorded in data rows (`L_subsets`).
pub fn key_lists(k: &Key) -> Vec<Vec<u8>> {
    let mut v: Vec<Vec<u8>> = k.iter().map(|&m| elems(m)).collect();
    v.sort();
    v
}

pub fn pairs_of(k: &Key) -> Vec<(u8, u8)> {
    let mut v: Vec<(u8, u8)> = k
        .iter()
        .filter(|&&m| m.count_ones() == 2)
        .map(|&m| {
            let e = elems(m);
            (e[0], e[1])
        })
        .collect();
    v.sort();
    v
}
