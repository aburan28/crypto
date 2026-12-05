//! Native, deterministic *supplied-section* control for five Dickson columns.
//!
//! This program exhaustively enumerates toy signed five-tuples to establish
//! truth, then reconstructs a section from one planted witness. It is not a
//! coordinate-input section search and its enumeration is charged separately.
//!
//! Compile: rustc -O -D warnings producer.rs -o m5-section-producer
//! Run:     m5-section-producer --case p8191_b8_pos
//!          m5-section-producer --controls

use std::cell::Cell;
use std::collections::BTreeSet;
use std::env;

const HEADER: &str = "schema\tid\tp\tB\tr\ts\tverdict\tL\ttruth_count\ttuples_checked\torder\tseed_a\tseed_trials\troot_add\troot_mul\troot_inv\ttruth_add\ttruth_mul\ttruth_inv\ttruth_group_calls\tsection_add\tsection_mul\tsection_inv\tquotient_add\tquotient_mul\tquotient_inv\tb\tc\td\tu\tv\tq0\tq1\tq2\tq3\tq4\tq5\tleaves";

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Point { x: u64, y: u64 }

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct Complex { a: u64, b: u64 }

#[derive(Clone, Copy, Debug, Default)]
struct Ops { add: u128, mul: u128, inv: u128 }
impl Ops {
    fn since(self, before: Self) -> Self {
        Self { add: self.add - before.add, mul: self.mul - before.mul, inv: self.inv - before.inv }
    }
}

struct Field { p: u64, ops: Cell<Ops> }
impl Field {
    fn new(p: u64) -> Self { Self { p, ops: Cell::new(Ops::default()) } }
    fn count_add(&self) { let mut o=self.ops.get(); o.add+=1; self.ops.set(o); }
    fn count_mul(&self) { let mut o=self.ops.get(); o.mul+=1; self.ops.set(o); }
    fn add(&self,a:u64,b:u64)->u64 { self.count_add(); ((a as u128+b as u128)%self.p as u128) as u64 }
    fn sub(&self,a:u64,b:u64)->u64 { self.count_add(); if a>=b {a-b} else {self.p-(b-a)} }
    fn mul(&self,a:u64,b:u64)->u64 { self.count_mul(); ((a as u128*b as u128)%self.p as u128) as u64 }
    fn pow(&self,mut a:u64,mut e:u64)->u64 {
        let mut z=1;
        while e>0 { if e&1==1 {z=self.mul(z,a)} e>>=1; if e>0 {a=self.mul(a,a)} }
        z
    }
    fn inv(&self,a:u64)->u64 {
        assert_ne!(a,0,"inverse of zero");
        let mut o=self.ops.get(); o.inv+=1; self.ops.set(o);
        self.pow(a,self.p-2)
    }
    fn neg(&self,a:u64)->u64 {self.sub(0,a)}
    fn rhs(&self,x:u64)->u64 {
        let x2=self.mul(x,x);
        let x3=self.mul(x2,x);
        self.add(self.sub(x3,self.mul(3,x)),40%self.p)
    }
    fn on_curve(&self,q:Point)->bool {q.x<self.p && q.y<self.p && self.mul(q.y,q.y)==self.rhs(q.x)}
    fn sqrt(&self,a:u64)->Option<u64> {
        assert_eq!(self.p%4,3);
        if a==0 {return Some(0)}
        let y=self.pow(a,(self.p+1)/4);
        if self.mul(y,y)==a {Some(y)} else {None}
    }
    fn c_mul(&self,z:Complex,w:Complex)->Complex {
        Complex {a:self.sub(self.mul(z.a,w.a),self.mul(z.b,w.b)),
                 b:self.add(self.mul(z.a,w.b),self.mul(z.b,w.a))}
    }
    fn c_pow(&self,mut z:Complex,mut e:u64)->Complex {
        let mut out=Complex{a:1,b:0};
        while e>0 {if e&1==1 {out=self.c_mul(out,z)} e>>=1; if e>0 {z=self.c_mul(z,z)}}
        out
    }
    fn dickson(&self,x:u64,b:u64)->u64 {
        assert!(b.is_power_of_two());
        let mut z=x;
        for _ in 0..b.trailing_zeros() {z=self.sub(self.mul(z,z),2)}
        z
    }
    fn point_add(&self,a:Option<Point>,b:Option<Point>,calls:&mut u128)->Option<Point> {
        *calls+=1;
        let (Some(a),Some(b))=(a,b) else {return a.or(b)};
        if a.x==b.x && self.add(a.y,b.y)==0 {return None}
        let slope=if a.x==b.x {
            let x2=self.mul(a.x,a.x);
            let num=self.sub(self.mul(3,x2),3);
            self.mul(num,self.inv(self.mul(2,a.y)))
        } else {
            self.mul(self.sub(b.y,a.y),self.inv(self.sub(b.x,a.x)))
        };
        let x=self.sub(self.sub(self.mul(slope,slope),a.x),b.x);
        let y=self.sub(self.mul(slope,self.sub(a.x,x)),a.y);
        let q=Point{x,y};
        assert!(self.on_curve(q),"group law left E40");
        Some(q)
    }
    fn sum(&self,points:&[Point],calls:&mut u128)->Option<Point> {
        points.iter().copied().fold(None,|acc,p|self.point_add(acc,Some(p),calls))
    }
}

#[derive(Clone, Copy)]
struct Fixture {id:&'static str,p:u64,b:u64,r:u64,s:u64,l:usize,order:u64,positive:bool}
const CASES:[Fixture;8]=[
    Fixture{id:"p8191_b8_pos",p:8191,b:8,r:7706,s:1806,l:5,order:8024,positive:true},
    Fixture{id:"p8191_b8_miss",p:8191,b:8,r:0,s:2791,l:5,order:8024,positive:false},
    Fixture{id:"p8191_b16_pos",p:8191,b:16,r:1283,s:3333,l:9,order:8024,positive:true},
    Fixture{id:"p8191_b16_miss",p:8191,b:16,r:1,s:1857,l:9,order:8024,positive:false},
    Fixture{id:"p131071_b16_pos",p:131071,b:16,r:79498,s:55590,l:8,order:131017,positive:true},
    Fixture{id:"p131071_b16_miss",p:131071,b:16,r:0,s:81538,l:8,order:131017,positive:false},
    Fixture{id:"p131071_b32_pos",p:131071,b:32,r:48707,s:113968,l:11,order:131017,positive:true},
    Fixture{id:"p131071_b32_miss",p:131071,b:32,r:0,s:81538,l:11,order:131017,positive:false},
];

fn frozen_seed(p:u64)->u64 {match p {8191=>4,131071=>5,_=>panic!("unsupported toy prime")}}
fn torus_base(f:&Field,b:u64)->(u64,Vec<Point>) {
    assert!(b.is_power_of_two() && 4*b<=f.p+1 && (f.p+1)%(4*b)==0);
    assert!((f.p+1).is_power_of_two());
    let a=frozen_seed(f.p);
    let a2=f.mul(a,a);
    let denom=f.inv(f.add(a2,1));
    let g=Complex{a:f.mul(f.sub(a2,1),denom),b:f.mul(f.mul(2,a),denom)};
    assert_eq!(f.c_pow(g,f.p+1),Complex{a:1,b:0});
    assert_eq!(f.c_pow(g,(f.p+1)/2),Complex{a:f.p-1,b:0});
    let mut z=f.c_pow(g,(f.p+1)/(4*b));
    assert_eq!(f.c_pow(z,4*b),Complex{a:1,b:0});
    assert_eq!(f.c_pow(z,2*b),Complex{a:f.p-1,b:0});
    let step=f.c_mul(z,z);
    let mut roots=BTreeSet::new();
    for _ in 0..b {
        let x=f.add(z.a,z.a);
        assert_eq!(f.dickson(x,b),0,"torus x is not a Dickson root");
        assert!(roots.insert(x),"duplicate torus x-root");
        z=f.c_mul(z,step);
    }
    assert_eq!(roots.len(),b as usize);
    let mut columns=Vec::new();
    for x in roots {
        if let Some(y)=f.sqrt(f.rhs(x)) {
            assert_ne!(y,0,"frozen cells have no zero-ordinate base point");
            let y=y.min(f.p-y);
            let point=Point{x,y};
            assert!(f.on_curve(point));
            columns.push(point);
        }
    }
    (a,columns)
}

fn distinct_x(points:&[Point])->bool {
    let mut xs=BTreeSet::new();
    points.iter().all(|p|xs.insert(p.x))
}
fn direct_base_lookup(f:&Field,base:&[Point],target:Point)->bool {
    base.iter().any(|p|p.x==target.x && (p.y==target.y || f.neg(p.y)==target.y))
}
fn truth(f:&Field,base:&[Point],target:Point)->(u128,u128,Option<[Point;5]>,u128) {
    let l=base.len();
    let mut matches=0; let mut checked=0;let mut first=None;let mut group_calls=0;
    for i in 0..l.saturating_sub(4) {
        for j in i+1..l.saturating_sub(3) {
            for k in j+1..l.saturating_sub(2) {
                for m in k+1..l.saturating_sub(1) {
                    for n in m+1..l {
                        let ids=[i,j,k,m,n];
                        for mask in 0..32 {
                            let mut points=[Point{x:0,y:0};5];
                            for t in 0..5 {
                                let q=base[ids[t]];
                                points[t]=Point{x:q.x,y:if mask&(1<<t)!=0 {f.neg(q.y)} else {q.y}};
                            }
                            checked+=1;
                            if f.sum(&points,&mut group_calls)==Some(target) {
                                matches+=1;
                                if first.is_none() {first=Some(points)}
                            }
                        }
                    }
                }
            }
        }
    }
    (matches,checked,first,group_calls)
}

fn section(f:&Field,points:&[Point;5],target:Point)->[u64;5] {
    assert!(distinct_x(points));
    let mut mat=[[0u64;6];6];
    let minus_target=Point{x:target.x,y:f.neg(target.y)};
    for (row,q) in points.iter().copied().chain([minus_target]).enumerate() {
        let x2=f.mul(q.x,q.x);let x3=f.mul(x2,q.x);
        mat[row]=[x2,q.x,1,f.mul(q.x,q.y),q.y,f.neg(x3)];
    }
    for col in 0..5 {
        let pivot=(col..6).find(|&row|mat[row][col]!=0).expect("section rank below five");
        mat.swap(col,pivot);
        let inv=f.inv(mat[col][col]);
        for j in col..6 {mat[col][j]=f.mul(mat[col][j],inv)}
        for row in 0..6 {
            if row==col {continue}
            let factor=mat[row][col];
            if factor==0 {continue}
            for j in col..6 {mat[row][j]=f.sub(mat[row][j],f.mul(factor,mat[col][j]))}
        }
    }
    assert_eq!(mat[5],[0;6],"six section rows inconsistent");
    let result=[mat[0][5],mat[1][5],mat[2][5],mat[3][5],mat[4][5]];
    let [b,c,d,u,v]=result;
    let r=target.x;let s=target.y;
    let expected_d=f.sub(f.sub(f.mul(s,f.add(f.mul(u,r),v)),f.mul(r,f.mul(r,r))),
                         f.add(f.mul(b,f.mul(r,r)),f.mul(c,r)));
    assert_eq!(d,expected_d,"section not through -target");
    result
}

fn poly_mul<const A:usize,const B:usize,const C:usize>(f:&Field,a:&[u64;A],b:&[u64;B])->[u64;C] {
    assert_eq!(C,A+B-1);
    let mut out=[0;C];
    for i in 0..A {for j in 0..B {out[i+j]=f.add(out[i+j],f.mul(a[i],b[j]))}}
    out
}
fn eval_poly(f:&Field,coeff:&[u64],x:u64)->u64 {
    coeff.iter().rev().fold(0,|v,&c|f.add(f.mul(v,x),c))
}
fn quintic(f:&Field,target:Point,params:[u64;5])->[u64;6] {
    let [b,c,d,u,v]=params;
    let a=[d,c,b,1];let lin=[v,u];let curve=[40%f.p,f.neg(3%f.p),0,1];
    let aa=poly_mul::<4,4,7>(f,&a,&a);
    let ll=poly_mul::<2,2,3>(f,&lin,&lin);
    let fl=poly_mul::<4,3,6>(f,&curve,&ll);
    let mut w=[0;7];
    for i in 0..7 {w[i]=f.sub(aa[i],if i<6 {fl[i]} else {0})}
    assert_eq!(w[6],1);
    let mut q=[0;6];q[5]=1;
    for i in (1..=5).rev() {q[i-1]=f.add(w[i],f.mul(target.x,q[i]))}
    assert_eq!(w[0],f.neg(f.mul(target.x,q[0])),"bad target division");
    q
}
fn remainder(f:&Field,b:u64,q:&[u64;6])->[u64;5] {
    let mut x=[0,1,0,0,0];
    for _ in 0..b.trailing_zeros() {
        let mut prod=[0;9];
        for i in 0..5 {for j in 0..5 {prod[i+j]=f.add(prod[i+j],f.mul(x[i],x[j]))}}
        for k in (5..=8).rev() {
            let z=prod[k];
            for j in 0..5 {prod[k-5+j]=f.sub(prod[k-5+j],f.mul(z,q[j]))}
        }
        x.copy_from_slice(&prod[..5]);
        x[0]=f.sub(x[0],2);
    }
    x
}
fn section_replay(f:&Field,points:&[Point;5],target:Point,params:[u64;5],q:&[u64;6],b:u64) {
    let [bb,cc,dd,u,v]=params;
    let mut calls=0;
    assert_eq!(f.sum(points,&mut calls),Some(target));
    assert!(distinct_x(points));
    for &pt in points {
        assert!(f.on_curve(pt) && f.dickson(pt.x,b)==0);
        assert_eq!(eval_poly(f,q,pt.x),0);
        let denom=f.add(f.mul(u,pt.x),v);
        assert_ne!(denom,0);
        let x2=f.mul(pt.x,pt.x);
        let ax=f.add(f.add(f.add(f.mul(x2,pt.x),f.mul(bb,x2)),f.mul(cc,pt.x)),dd);
        assert_eq!(f.add(ax,f.mul(denom,pt.y)),0);
    }
}

fn push_ops(v:&mut Vec<String>,ops:Ops) {
    v.push(ops.add.to_string());v.push(ops.mul.to_string());v.push(ops.inv.to_string());
}
fn row(fixture:Fixture)->String {
    let field=Field::new(fixture.p);
    let before=field.ops.get();
    let (seed,base)=torus_base(&field,fixture.b);
    let root=field.ops.get().since(before);
    assert_eq!(base.len(),fixture.l);
    let target=Point{x:fixture.r,y:fixture.s};
    // Target validation is query-dependent, so include it in truth work.
    let before_truth=field.ops.get();
    assert!(field.on_curve(target));
    assert!(!direct_base_lookup(&field,&base,target),"direct-base target needs its own branch");
    let (count,checked,witness,group_calls)=truth(&field,&base,target);
    let truth_ops=field.ops.get().since(before_truth);
    assert_eq!(count,if fixture.positive {1} else {0},"frozen truth mismatch");
    assert_eq!(checked,32*choose5(base.len()));
    let mut section_ops=Ops::default();let mut quotient_ops=Ops::default();
    let mut params=None;let mut q=None;
    if let Some(leaves)=witness {
        let before_section=field.ops.get();
        let derived=section(&field,&leaves,target);
        let quint=quintic(&field,target,derived);
        section_replay(&field,&leaves,target,derived,&quint,fixture.b);
        section_ops=field.ops.get().since(before_section);
        let before_quotient=field.ops.get();
        assert_eq!(remainder(&field,fixture.b,&quint),[0;5]);
        quotient_ops=field.ops.get().since(before_quotient);
        params=Some((derived,leaves));q=Some(quint);
    }
    let mut v=vec!["m5-section/v1".to_string(),fixture.id.to_string(),fixture.p.to_string(),fixture.b.to_string(),
        fixture.r.to_string(),fixture.s.to_string(),if fixture.positive {"planted"} else {"absent"}.to_string(),
        base.len().to_string(),count.to_string(),checked.to_string(),fixture.order.to_string(),
        seed.to_string(),"1".to_string()];
    push_ops(&mut v,root);push_ops(&mut v,truth_ops);v.push(group_calls.to_string());
    push_ops(&mut v,section_ops);push_ops(&mut v,quotient_ops);
    if let Some((p,leaves))=params {
        v.extend(p.iter().map(ToString::to_string));
        v.extend(q.expect("planted quintic").iter().map(ToString::to_string));
        v.push(leaves.iter().map(|pt|format!("{}:{}",pt.x,pt.y)).collect::<Vec<_>>().join(","));
    } else {
        v.extend((0..12).map(|_|"-".to_string()));
    }
    assert_eq!(v.len(),38);
    v.join("\t")
}
fn choose5(n:usize)->u128 {
    if n<5 {0} else {(n as u128)*(n as u128-1)*(n as u128-2)*(n as u128-3)*(n as u128-4)/120}
}
fn controls() {
    let f=Field::new(8191);
    let (_,base)=torus_base(&f,8);
    assert_eq!(base[0],Point{x:1294,y:1614});
    assert!(direct_base_lookup(&f,&base,base[0]));
    assert!(direct_base_lookup(&f,&base,Point{x:1294,y:6577}));
    assert!(!direct_base_lookup(&f,&base,Point{x:7706,y:1806}));
    let direct=[base[0],Point{x:base[0].x,y:f.neg(base[0].y)}];
    assert!(!distinct_x(&direct));
    let leaves=[Point{x:1294,y:1614},Point{x:1294,y:6577},Point{x:1594,y:284},
                Point{x:2037,y:1043},Point{x:6897,y:3210}];
    for &p in &leaves {assert!(f.on_curve(p));assert_eq!(f.dickson(p.x,8),0)}
    assert!(!distinct_x(&leaves));
    let target=Point{x:530,y:2594};let mut calls=0;
    assert_eq!(f.sum(&leaves,&mut calls),Some(target));
    let params=[7657,5576,7900,2110,5454];
    let q=quintic(&f,target,params);
    assert_eq!(q,[6848,7361,5283,4941,3266,1]);
    assert_eq!(eval_poly(&f,&q,1294),0);
    let deriv=[q[1],f.mul(2,q[2]),f.mul(3,q[3]),f.mul(4,q[4]),f.mul(5,q[5])];
    assert_eq!(eval_poly(&f,&deriv,1294),0);
    assert_eq!(remainder(&f,8,&q),[1990,3877,1470,6404,2509]);
    // One-field corruption of an accepted section must not be accepted as-is.
    let planted=[6050,2776,8012,7992,5988];
    let good=quintic(&f,Point{x:7706,y:1806},planted);
    assert_eq!(remainder(&f,8,&good),[0;5]);
    let mut altered=planted;altered[0]=f.add(altered[0],1);
    let r=7706;let s=1806;
    let target_condition=f.add(f.add(f.add(f.mul(f.mul(r,r),r),f.mul(altered[0],f.mul(r,r))),
        f.mul(altered[1],r)),f.add(altered[2],f.mul(f.add(f.mul(altered[3],r),altered[4]),f.neg(s))));
    assert_ne!(target_condition,0);
    println!("CONTROL_OK target_in_base=1 duplicate_list=1 duplicate_section=1 section_mutation=1");
}
fn main() {
    let args:Vec<String>=env::args().collect();
    match args.as_slice() {
        [_,flag] if flag=="--controls"=>controls(),
        [_,flag] if flag=="--all"=>{
            println!("{HEADER}");for &case in &CASES {println!("{}",row(case))}
        }
        [_,flag,id] if flag=="--case"=>{
            let case=CASES.iter().copied().find(|f|f.id==id).unwrap_or_else(||panic!("unknown fixture {}", id));
            println!("{HEADER}");println!("{}",row(case));
        }
        _=>{eprintln!("usage: producer --controls | --all | --case ID");std::process::exit(2)}
    }
}
