// Independent native replay of the frozen larger-curve S4 producer output.
// The producer's phase-0 gate remains censored; any solve here is diagnostic.
use std::fs;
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
struct Target {
    u: i64,
    v: i64,
    x: i64,
    zeros: usize,
    witness: usize,
    rank_before: usize,
    rank_after: usize,
}
#[derive(Clone)]
struct Rel {
    u: i64,
    v: i64,
    i: usize,
    j: usize,
    k: usize,
    mask: usize,
}
struct Case {
    p: i64,
    a: i64,
    b: i64,
    r: i64,
    g: Pt,
    q: Pt,
    bx: Vec<i64>,
    targets: Vec<Target>,
    rels: Vec<Rel>,
    phase0: i64,
    final_rank: i64,
    rho_log: i64,
    rho_iter: i64,
    reported_targets: i64,
}
fn parse(path: &str) -> Vec<Case> {
    let raw = fs::read_to_string(path).unwrap();
    let mut cases: Vec<Case> = Vec::new();
    for line in raw.lines() {
        if line.starts_with("header ") {
            cases.push(Case {
                p: key(line, "p="),
                a: key(line, "a="),
                b: key(line, "b="),
                r: key(line, "order="),
                g: point(line, "G"),
                q: point(line, "Q"),
                bx: bracket(line, "base_x"),
                targets: Vec::new(),
                rels: Vec::new(),
                phase0: -1,
                final_rank: -1,
                rho_log: -1,
                rho_iter: -1,
                reported_targets: -1,
            })
        } else if line.starts_with("target a=") {
            let c = cases.last_mut().unwrap();
            c.targets.push(Target {
                u: key(line, "a="),
                v: key(line, "b="),
                x: key(line, "x="),
                zeros: key(line, "S4_zero_triples=") as usize,
                witness: key(line, "signed_witnesses=") as usize,
                rank_before: key(line, "rank_before=") as usize,
                rank_after: key(line, "rank_after=") as usize,
            })
        } else if line.starts_with("rel=") {
            let nums: Vec<i64> = line
                .strip_prefix("rel=[")
                .unwrap()
                .trim_end_matches(']')
                .split(',')
                .map(|x| x.trim().parse().unwrap())
                .collect();
            let c = cases.last_mut().unwrap();
            c.rels.push(Rel {
                u: nums[0],
                v: nums[1],
                i: nums[2] as usize,
                j: nums[3] as usize,
                k: nums[4] as usize,
                mask: nums[5] as usize,
            })
        } else if line.starts_with("ic_summary ") {
            let c = cases.last_mut().unwrap();
            c.phase0 = key(line, "phase0_rank=");
            c.final_rank = key(line, "final_rank=");
            c.reported_targets = key(line, "targets=")
        } else if line.starts_with("rho_summary ") {
            let c = cases.last_mut().unwrap();
            c.rho_log = key(line, "target_log=");
            c.rho_iter = key(line, "iterations=")
        }
    }
    assert_eq!(cases.len(), 1);
    cases
}
fn s4zero(x: i64, y: i64, w: i64, z: i64, p: i64, a: i64, b: i64) -> bool {
    let aa = m((x - y) * (x - y), p);
    let bb = m(-2 * ((x + y) * (x * y + a) + 2 * b), p);
    let cc = m((x * y - a) * (x * y - a) - 4 * b * (x + y), p);
    let dd = m((z - w) * (z - w), p);
    let ee = m(-2 * w * z * z - 2 * (w * w + a) * z - 2 * a * w - 4 * b, p);
    let ff = m(
        w * w * z * z - 2 * (a * w + 2 * b) * z + a * a - 4 * b * w,
        p,
    );
    m(
        m(aa * ff - cc * dd, p).pow(2) - m(aa * ee - bb * dd, p) * m(bb * ff - cc * ee, p),
        p,
    ) == 0
}
fn rank(mut a: Vec<Vec<i64>>, r: i64, solve: bool) -> (usize, Vec<i64>) {
    let mut h = 0;
    let n = 17;
    for col in 0..n {
        if h == a.len() {
            break;
        }
        let found = (h..a.len()).find(|&i| a[i][col] != 0);
        if let Some(i) = found {
            a.swap(h, i);
            let z = inv(a[h][col], r);
            for j in col..a[h].len() {
                a[h][j] = m(a[h][j] * z, r)
            }
            let row = a[h].clone();
            for i in 0..a.len() {
                if i != h {
                    let t = a[i][col];
                    if t != 0 {
                        for j in col..a[i].len() {
                            a[i][j] = m(a[i][j] - t * row[j], r)
                        }
                    }
                }
            }
            h += 1
        }
    }
    let mut logs = Vec::new();
    if solve {
        assert_eq!(h, n);
        assert!(a.iter().skip(n).all(|row| row.iter().all(|&v| v == 0)));
        logs = (0..n).map(|i| a[i][n]).collect()
    }
    (h, logs)
}
fn rho(c: &Case) -> (i64, i64) {
    let p = c.p;
    let a = c.a;
    let r = c.r;
    let g = Some(c.g);
    let q = Some(c.q);
    let step = |s: (Point, i64, i64)| {
        let bucket = s.0.map(|x| x.x % 3).unwrap_or(0);
        if bucket == 0 {
            (add(s.0, g, p, a), m(s.1 + 1, r), s.2)
        } else if bucket == 1 {
            (add(s.0, q, p, a), s.1, m(s.2 + 1, r))
        } else {
            (add(s.0, s.0, p, a), m(2 * s.1, r), m(2 * s.2, r))
        }
    };
    let start = (add(g, q, p, a), 1, 1);
    let (mut slow, mut fast) = (start, start);
    for iter in 1..=10000 {
        slow = step(slow);
        fast = step(step(fast));
        if slow.0 == fast.0 {
            let den = m(slow.2 - fast.2, r);
            assert_ne!(den, 0, "degenerate rho diagnostic");
            let d = m((fast.1 - slow.1) * inv(den, r), r);
            assert_eq!(mul(g, d, p, a), q);
            return (iter, d);
        }
    }
    panic!("rho cap diagnostic")
}
fn rankn(mut rows: Vec<Vec<i64>>, n: usize, r: i64, solve: bool) -> (usize, Vec<i64>) {
    let mut h = 0;
    for col in 0..n {
        if h == rows.len() { break; }
        if let Some(i) = (h..rows.len()).find(|&i| m(rows[i][col],r)!=0) {
            rows.swap(h,i);
            let z = inv(rows[h][col],r);
            for j in col..rows[h].len() { rows[h][j]=m(rows[h][j]*z,r); }
            let pivot = rows[h].clone();
            for i in 0..rows.len() { if i!=h {
                let t=rows[i][col];
                for j in col..rows[i].len() { rows[i][j]=m(rows[i][j]-t*pivot[j],r); }
            }}
            h+=1;
        }
    }
    let ans=if solve {assert_eq!(h,n);(0..n).map(|i|rows[i][n]).collect()} else {Vec::new()};
    (h,ans)
}
fn coeff_rank(rows: &[Vec<i64>], n: usize, r:i64) -> usize {
    rankn(rows.iter().map(|v|v[..n].to_vec()).collect(),n,r,false).0
}
fn sums(base:&[Point],p:i64,a:i64)->Vec<Point> {
    let n=base.len();let mut out=Vec::with_capacity(n*n*n*8);
    for i in 0..n {for j in 0..n {for k in 0..n {for mask in 0..8 {
        let u=if mask&1==0 {base[i]} else {neg(base[i],p)};
        let v=if mask&2==0 {base[j]} else {neg(base[j],p)};
        let w=if mask&4==0 {base[k]} else {neg(base[k],p)};
        out.push(add(add(u,v,p,a),w,p,a));
    }}}}out
}
fn verify_prune(c:&Case,path:&str) {
    let (p,a,b,r)=(c.p,c.a,c.b,c.r);
    assert_eq!((p,a,b,r),(40009,1,12,39901));
    let mut card=1;for x in 0..p {let y2=m(x*x*x+a*x+b,p);card+=if y2==0 {1} else if pow(y2,(p-1)/2,p)==1 {2} else {0};}
    assert_eq!(card,r);
    let mut pool=Vec::new();let mut xx=1;
    while pool.len()<32 {if let Some(v)=lift_min(xx,p,a,b){pool.push(v)}xx+=1;}
    while lift_min(xx,p,a,b).is_none(){xx+=1;}
    assert_eq!(Some(c.q),lift_min(xx,p,a,b));assert_eq!(c.q.x,69);
    assert_eq!(c.g,lift_min(0,p,a,b).unwrap());
    let oldbase:Vec<Point>=pool[..16].iter().copied().map(Some).collect();
    assert_eq!(c.bx,pool[..16].iter().map(|v|v.x).collect::<Vec<_>>());
    let raw=fs::read_to_string(path).unwrap();
    let pline=raw.lines().find(|l|l.starts_with("prune ")).expect("prune receipt");
    assert_eq!(key(pline,"checkpoint="),64);
    let drop=(key(pline,"dropped_old_index=")-1) as usize;
    assert!(drop<16);assert_eq!(key(pline,"dropped_x="),pool[drop].x);
    let newbase:Vec<Point>=oldbase.iter().enumerate().filter_map(|(i,v)|if i==drop {None}else{Some(*v)}).collect();
    let newx:Vec<i64>=newbase.iter().map(|v|v.unwrap().x).collect();
    assert_eq!(bracket(pline,"new_base_x"),newx);
    assert_eq!(key(pline,"rebuild_pair_adds="),900);
    let oldsum=sums(&oldbase,p,a);let newsum=sums(&newbase,p,a);
    let mut rows:Vec<Vec<i64>>=Vec::new();let mut cursor=0;let mut rank64=0;let mut rank256=0;
    let mut zeros=0;let mut witnesses=0;
    for (ti,t) in c.targets.iter().enumerate() {
        let before=ti<64;let n=if before {16} else {15};
        let base=if before {&oldbase} else {&newbase};
        let bsums=if before {&oldsum} else {&newsum};
        if ti==64 {
            let oldrank=coeff_rank(&rows,17,r);assert_eq!(oldrank,rank64);
            let mut counts=vec![0;16];for row in &rows {for i in 0..16 {if row[i]!=0 {counts[i]+=1;}}}
            let max=counts.iter().copied().max().unwrap();let chosen=counts.iter().position(|&v|v==max).unwrap();
            assert_eq!(chosen,drop);assert_eq!(key(pline,"incidence="),max);
            assert_eq!(bracket(pline,"counts"),counts);
            assert_eq!(key(pline,"old_rows="),rows.len() as i64);
            let oldlen=rows.len();
            rows.retain(|v|v[drop]==0);
            assert_eq!(key(pline,"kept_rows="),rows.len() as i64);
            assert_eq!(key(pline,"lost_rows="),(oldlen-rows.len()) as i64);
            for row in &mut rows {row.remove(drop);}
            assert_eq!(key(pline,"old_rank="),oldrank as i64);
            assert_eq!(key(pline,"new_rank="),coeff_rank(&rows,16,r) as i64);
        }
        if ti<256 {assert_eq!((t.u,t.v),((ti+1) as i64,0));}
        else {assert_eq!((t.u,t.v),((ti-256) as i64,1));}
        assert_eq!(coeff_rank(&rows,n+1,r),t.rank_before);
        let target=add(mul(Some(c.g),t.u,p,a),mul(Some(c.q),t.v,p,a),p,a).unwrap();
        assert_eq!(target.x,t.x);
        let mut z=0;let mut w=0;
        for i in 0..n {for j in 0..n {for k in 0..n {
            let off=((i*n+j)*n+k)*8;
            let found=(0..8).filter(|&mask|bsums[off+mask]==Some(target)).count();
            let zero=s4zero(base[i].unwrap().x,base[j].unwrap().x,base[k].unwrap().x,t.x,p,a,b);
            assert_eq!(found>0,zero,"S4 mismatch t={ti} i={i} j={j} k={k}");
            z+=usize::from(zero);w+=found;
        }}}
        assert_eq!((z,w),(t.zeros,t.witness));zeros+=z;witnesses+=w;
        while cursor<c.rels.len() && (c.rels[cursor].u,c.rels[cursor].v)==(t.u,t.v) {
            let rel=&c.rels[cursor];assert!((1..=n).contains(&rel.i));assert!((1..=n).contains(&rel.j));assert!((1..=n).contains(&rel.k));assert!(rel.mask<8);
            let off=(((rel.i-1)*n+rel.j-1)*n+rel.k-1)*8+rel.mask;
            assert_eq!(bsums[off],Some(target));
            let mut row=vec![0;n+2];for (idx,bit) in [(rel.i,0),(rel.j,1),(rel.k,2)] {
                row[idx-1]=m(row[idx-1]+if rel.mask&(1<<bit)==0 {1}else{-1},r);
            }
            row[n]=m(-rel.v,r);row[n+1]=m(rel.u,r);rows.push(row);cursor+=1;
        }
        assert_eq!(coeff_rank(&rows,n+1,r),t.rank_after);
        if ti==63 {rank64=t.rank_after;}
        if ti==255 {rank256=t.rank_after;}
    }
    assert_eq!(cursor,c.rels.len());assert_eq!(rank256,c.phase0 as usize);
    assert_eq!(coeff_rank(&rows,16,r),c.final_rank as usize);
    assert_eq!(c.reported_targets as usize,c.targets.len());
    assert_eq!((c.targets.len(),zeros,witnesses),(321,189,189));
    if c.final_rank==16 {
        let logs=rankn(rows.clone(),16,r,true).1;
        for i in 0..15 {assert_eq!(mul(Some(c.g),logs[i],p,a),newbase[i]);}
        assert_eq!(mul(Some(c.g),logs[15],p,a),Some(c.q));
    }
    let (iter,d)=rho(c);assert_eq!((iter,d),(c.rho_iter,c.rho_log));
    let target=mul(Some(c.g),d,p,a);assert_eq!(target,Some(c.q));
    println!("verify_prune curve_order={r} drop_index={} drop_x={} old_rank={} new_rank={} lost_rows={} final_base_rank={} final_aug_rank={} targets={} S4_cells={} signed_patterns={} zeros={} witnesses={} rho_iterations={iter} rho_log={d} exact_point_rows=true exact_rank_trace=true",drop+1,pool[drop].x,rank64,key(pline,"new_rank="),key(pline,"lost_rows="),rank256,c.final_rank,c.targets.len(),64*4096+(c.targets.len()-64)*3375,64*32768+(c.targets.len()-64)*27000,zeros,witnesses);
}
fn main(){let path=std::env::args().nth(1).expect("prune stdout path");let c=parse(&path);verify_prune(&c[0],&path);}
