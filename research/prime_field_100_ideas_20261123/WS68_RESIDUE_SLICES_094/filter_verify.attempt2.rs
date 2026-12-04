// Independent native replay of the frozen larger-curve S4 producer output.
// The producer's phase-0 gate remains censored; any solve here is diagnostic.
use std::fs;
use std::collections::BTreeMap;
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Pt {
    x: i64,
    y: i64,
}
type Point = Option<Pt>;
fn m(x: i64, n: i64) -> i64 {
    x.rem_euclid(n)
}
fn pow(mut a: i64, mut e: i64, p: i64) -> i64 {
    let mut z = 1;
    while e > 0 {
        if e & 1 != 0 {
            z = m(z * a, p)
        }
        a = m(a * a, p);
        e >>= 1
    }
    z
}
fn inv(a: i64, p: i64) -> i64 {
    assert_ne!(m(a, p), 0);
    pow(m(a, p), p - 2, p)
}
fn neg(q: Point, p: i64) -> Point {
    q.map(|v| Pt {
        x: v.x,
        y: m(-v.y, p),
    })
}
fn add(s: Point, t: Point, p: i64, a: i64) -> Point {
    match (s, t) {
        (None, q) | (q, None) => q,
        (Some(u), Some(v)) => {
            if u.x == v.x && m(u.y + v.y, p) == 0 {
                return None;
            }
            let k = if u == v {
                m((3 * u.x * u.x + a) * inv(2 * u.y, p), p)
            } else {
                m((v.y - u.y) * inv(v.x - u.x, p), p)
            };
            let x = m(k * k - u.x - v.x, p);
            Some(Pt {
                x,
                y: m(k * (u.x - x) - u.y, p),
            })
        }
    }
}
fn mul(mut q: Point, mut k: i64, p: i64, a: i64) -> Point {
    let mut out = None;
    while k > 0 {
        if k & 1 != 0 {
            out = add(out, q, p, a)
        }
        q = add(q, q, p, a);
        k >>= 1
    }
    out
}
fn on(q: Pt, p: i64, a: i64, b: i64) -> bool {
    m(q.y * q.y - q.x * q.x * q.x - a * q.x - b, p) == 0
}
fn lift_min(x: i64, p: i64, a: i64, b: i64) -> Option<Pt> {
    let y2 = m(x * x * x + a * x + b, p);
    (0..p).find(|&y| m(y * y, p) == y2).map(|y| Pt { x, y })
}
fn key(line: &str, k: &str) -> i64 {
    line.split_whitespace()
        .find_map(|w| w.strip_prefix(k))
        .unwrap_or_else(|| panic!("missing key {k}: {line}"))
        .trim_end_matches(',')
        .parse()
        .unwrap()
}
fn bracket(line: &str, k: &str) -> Vec<i64> {
    let start = format!("{k}=[");
    line.split(&start)
        .nth(1)
        .unwrap()
        .split(']')
        .next()
        .unwrap()
        .split(',')
        .map(|x| x.trim().parse().unwrap())
        .collect()
}
fn point(line: &str, k: &str) -> Pt {
    let start = format!("{k}=[Mod(");
    let q = line.split(&start).nth(1).unwrap();
    let x = q.split(',').next().unwrap().parse().unwrap();
    let y = q
        .split("), Mod(")
        .nth(1)
        .unwrap()
        .split(',')
        .next()
        .unwrap()
        .parse()
        .unwrap();
    Pt { x, y }
}
#[derive(Clone)]
fn residue(q: Point, modulus: i64) -> usize {
    q.map(|v| (v.x % modulus + modulus * (v.y % modulus)) as usize)
        .unwrap_or((modulus * modulus) as usize)
}
fn main() {
    let raw = fs::read_to_string("research/prime_field_100_ideas_20261123/WS68_RESIDUE_SLICES_094/nested.stdout").unwrap();
    let summary = raw.lines().find(|l| l.starts_with("nested_summary ")).unwrap();
    let (p,a,b) = (40009,1,12);
    let g = lift_min(0,p,a,b).unwrap();
    let mut pool = Vec::new();
    let mut x = 1;
    while pool.len() < 32 {
        if let Some(q) = lift_min(x,p,a,b) { pool.push(q); }
        x += 1;
    }
    while lift_min(x,p,a,b).is_none() { x += 1; }
    let q = lift_min(x,p,a,b).unwrap();
    assert_eq!(q, Pt{x:69,y:12205});
    let fb = &pool[..16];
    let mut buckets: Vec<Vec<(Point,usize)>> = vec![Vec::new();65];
    let (mut build, mut mods) = (0,0);
    for i in 0..16 { for j in 0..16 { for mask in 0..4 {
        let u = if mask & 1 == 0 {Some(fb[i])} else {neg(Some(fb[i]),p)};
        let v = if mask & 2 == 0 {Some(fb[j])} else {neg(Some(fb[j]),p)};
        let z = add(u,v,p,a);
        build += 1;
        if z.is_some() { mods += 4; }
        buckets[residue(z,8)].push((z,residue(z,64)));
    }}}
    assert_eq!(build,1024);
    let (mut lookups,mut scans,mut medium,mut full) = (0,0,0,0);
    let mut targets = 0;
    for line in raw.lines().filter(|l| l.starts_with("target ")) {
        let aa = key(line,"a=");
        let bb = key(line,"b=");
        let target = add(mul(Some(g),aa,p,a),mul(Some(q),bb,p,a),p,a);
        assert!(target.is_some());
        targets += 1;
        let mut target_matches = 0;
        for k in 0..16 { for sign in 0..2 {
            let f = if sign==0 {Some(fb[k])} else {neg(Some(fb[k]),p)};
            let need = add(target,neg(f,p),p,a);
            lookups += 1;
            if need.is_some() { mods += 4; }
            let med = residue(need,64);
            for &(sum,sum_med) in &buckets[residue(need,8)] {
                scans += 1;
                if sum_med == med {
                    medium += 1;
                    if sum == need { full += 1; target_matches += 1; }
                }
            }
        }}
        assert_eq!(target_matches as i64,key(line,"signed_witnesses="));
    }
    for (name,value) in [("residue_mods=",mods),("bucket_scans=",scans),("medium_pass=",medium),("full_pass=",full)] {
        assert_eq!(key(summary,name) as usize,value);
    }
    assert_eq!((targets,lookups,full),(208,6656,162));
    assert_eq!(build+lookups+2*full,8004);
    println!("FILTER_VERIFY_OK targets={targets} pairs={build} lookups={lookups} residue_mods={mods} bucket_scans={scans} medium_pass={medium} full_pass={full} group_adds={} exact_no_false_negative=true",build+lookups+2*full);
}
