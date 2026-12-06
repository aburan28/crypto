// Red-team check: for each cycle type of Frobenius sigma in S_8 acting on the 8 Weierstrass points,
// count J[2]^sigma, sigma-stable Lagrangians (3-dim isotropic subspaces of J[2] = even subsets mod complement,
// Weil pairing |S cap T| mod 2), and how many are Smith pair-type (span of a perfect matching) vs affine-type.
use std::collections::BTreeSet;

fn norm(s: u8) -> u8 { if s & 0x80 != 0 { !s } else { s } } // representative with point 7 absent
fn pairing(a: u8, b: u8) -> u32 { (a & b).count_ones() & 1 }
fn apply(perm: &[usize;8], s: u8) -> u8 {
    let mut r = 0u8;
    for i in 0..8 { if s >> i & 1 == 1 { r |= 1 << perm[i]; } }
    norm(r)
}
fn partitions(n: usize, max: usize, cur: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
    if n == 0 { out.push(cur.clone()); return; }
    for k in (1..=max.min(n)).rev() { cur.push(k); partitions(n-k, k, cur, out); cur.pop(); }
}
fn factorial(n: u64) -> u64 { (1..=n).product() }
fn main() {
    // elements of J[2]: even popcount subsets of {0..6} (bit 7 absent), 64 of them
    let elems: Vec<u8> = (0u16..128).map(|x| x as u8).filter(|x| x.count_ones() % 2 == 0).collect();
    assert_eq!(elems.len(), 64);
    // all 3-dim subspaces: sets of 8 elements closed under symmetric difference, containing 0
    let mut subspaces: BTreeSet<Vec<u8>> = BTreeSet::new();
    for &a in &elems { if a == 0 { continue; }
      for &b in &elems { if b == 0 || b == a { continue; }
        for &c in &elems { if c == 0 || c == a || c == b { continue; }
            let mut v = vec![0u8, a, b, c, norm(a ^ b), norm(a ^ c), norm(b ^ c), norm(a ^ b ^ c)];
            v.sort(); v.dedup();
            if v.len() == 8 { subspaces.insert(v); }
        } } }
    println!("3-dim subspaces of F_2^6: {} (expect 1395)", subspaces.len());
    let lag: Vec<Vec<u8>> = subspaces.into_iter().filter(|v| v.iter().all(|&x| v.iter().all(|&y| pairing(x,y) == 0))).collect();
    println!("Lagrangians: {} (expect 135)", lag.len());
    // pair-type: span of 4 pairs of a perfect matching
    let mut pair_type: BTreeSet<Vec<u8>> = BTreeSet::new();
    fn matchings(rem: Vec<usize>, cur: &mut Vec<(usize,usize)>, out: &mut Vec<Vec<(usize,usize)>>) {
        if rem.is_empty() { out.push(cur.clone()); return; }
        let a = rem[0];
        for i in 1..rem.len() { let b = rem[i];
            let mut r2 = rem.clone(); r2.remove(i); r2.remove(0);
            cur.push((a,b)); matchings(r2, cur, out); cur.pop(); }
    }
    let mut ms = Vec::new(); matchings((0..8).collect(), &mut Vec::new(), &mut ms);
    println!("perfect matchings: {} (expect 105)", ms.len());
    for m in &ms {
        let gens: Vec<u8> = m.iter().map(|&(a,b)| norm((1u8<<a)|(1u8<<b))).collect();
        let mut span: BTreeSet<u8> = BTreeSet::new(); span.insert(0);
        for &g in &gens { let cur: Vec<u8> = span.iter().cloned().collect(); for x in cur { span.insert(norm(x ^ g)); } }
        pair_type.insert(span.into_iter().collect());
    }
    println!("distinct pair-type Lagrangians: {} ; affine-type = {}", pair_type.len(), lag.len() - pair_type.len());
    assert!(pair_type.iter().all(|v| lag.contains(v)));
    let mut parts = Vec::new(); partitions(8, 8, &mut Vec::new(), &mut parts);
    println!("\ncycle type | class size/8! | |J[2]^s| | #stable Lagr | pair-type | affine-type | odd #J possible?");
    for part in parts {
        // representative permutation
        let mut perm = [0usize;8]; let mut pos = 0;
        for &len in &part { for j in 0..len { perm[pos + j] = pos + (j+1) % len; } pos += len; }
        // class size = 8! / prod (len^mult * mult!)
        let mut denom = 1u64; let mut i = 0;
        while i < part.len() { let l = part[i]; let mut m = 0; while i < part.len() && part[i] == l { m += 1; i += 1; }
            denom *= (l as u64).pow(m as u32) * factorial(m as u64); }
        let size = factorial(8) / denom;
        let fixed = elems.iter().filter(|&&e| apply(&perm, e) == e).count();
        let stable: Vec<&Vec<u8>> = lag.iter().filter(|v| v.iter().all(|&x| v.contains(&apply(&perm, x)))).collect();
        let np = stable.iter().filter(|v| pair_type.contains(**v)).count();
        println!("{:?} | {}/{} = {:.4} | {} | {} | {} | {} | {}", part, size, 40320, size as f64/40320.0, fixed, stable.len(), np, stable.len()-np, if fixed == 1 {"YES"} else {"no"});
    }
}
