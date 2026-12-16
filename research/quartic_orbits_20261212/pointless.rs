//! External-point atlas, with orbit reduction and rational-fiber masks.
include!("lib.rs");

#[derive(Clone,Copy)]
struct Mat(U,U,U,U);
fn group(p:U,a:U,b:U)->Vec<Mat> {
    let mut g=Vec::new();
    if a==0 {
        for s in 1..p {for t in 1..p {g.push(Mat(s,0,0,t));}}
    } else if b==0 {
        for s in [1,p-1] {for r in 0..p {for t in 1..p {g.push(Mat(s,0,r,t));}}}
    } else {
        assert_eq!(a,1);
        for u in 0..p {
            for v in 0..p {
                if (u*u+b*v*v)%p==1 {
                    for t in [1,p-1] {g.push(Mat(u,(p-b)*v*t%p,v,u*t%p));}
                }
            }
        }
    }
    for &Mat(u,v,r,s) in &g {
        assert!((u*s+p*p-r*v)%p!=0);
        assert_eq!(((a*u*u+b*r*r)%p,(a*u*v+b*r*s)%p,(a*v*v+b*s*s)%p),(a,0,b));
    }
    g
}
fn transform(p:U,f:&[U],Mat(u,v,r,s):Mat)->U {
    let mut out=[0;5];
    for (i,&coeff) in f.iter().enumerate() {
        if coeff==0 { continue; }
        let mut part=[0;5];
        part[0]=coeff;
        for j in 0..f.len()-1 {
            let (x,z)=if j<i {(u,v)} else {(r,s)};
            for k in (1..=j+1).rev() {part[k]=(z*part[k]+x*part[k-1])%p;}
            part[0]=part[0]*z%p;
        }
        for j in 0..5 {out[j]=(out[j]+part[j])%p;}
    }
    out.into_iter().rev().fold(0,|t,v|t*p+v)
}
fn allowed(p:U,a:U,c:U)->U {
    let mut mask=(1<<p)-1;
    for y in 0..p {
        let d=(y.pow(4)+a*y*y+c*y)%p;
        mask &= !(1<<((p-d)%p));
    }
    mask
}
fn extension(f:&Field,a:U,b:U,c:&[U],d:&[U])->U {
    let mut total=0;
    let mut dirs=f.reps();
    dirs.push((f.q,1));
    for (x,wt) in dirs {
        let (m,n,l)=if x==f.q {(a,c[3],d[4])} else {
            (f.add(f.mul(a,f.mul(x,x)),b),f.value(c,x),f.value(d,x))
        };
        for y in 0..f.q {
            let z=f.mul(y,y);
            if f.add(f.mul(z,f.add(z,m)),f.add(f.mul(n,y),l))==0 {total+=wt;}
        }
    }
    total
}
fn run(p:U) {
    let targets=targets::list(p as i64);
    let mut need=Need::new(&targets,true);
    let fields=fields(p);
    let ns=(1..p).find(|t|(1..p).all(|x| x*x%p!=*t)).unwrap();
    let chunk=p.pow(3);
    // d1*x+...+d4*x^4 for each possible nonconstant tail.
    let mut vals=Vec::new();
    for i in 0..p.pow(4) {
        let d=digits(i*p,p,5);
        for x in 0..p { vals.push(fields[0].value(&d,x) as u8); }
    }
    for (a,b) in [(0,0),(1,0),(ns,0),(1,1),(1,ns)] {
        let g=group(p,a,b);
        let mut seen=vec![false;p.pow(4)];
        let (mut mass,mut cubics,mut passed,mut reps,mut symmetric,mut full_mass)=(0,0,0,0,0,0);
        for i in 0..p.pow(4) {
            if seen[i] {continue;}
            let c=digits(i,p,4);
            let mut stab=Vec::new();
            let mut size=0;
            for &m in &g {
                let j=transform(p,&c,m);
                assert!(j>=i);
                if !seen[j] {seen[j]=true;size+=1;}
                if j==i {stab.push(m);}
            }
            assert_eq!(size*stab.len(),g.len());
            mass+=size;
            cubics+=1;
            let inf=allowed(p,a,c[3]);
            let mut masks=vec![0;p*p];
            for x in 0..p {
                let mask=allowed(p,(a*x*x+b)%p,fields[0].value(&c,x));
                for v in 0..p { masks[x*p+v]=((mask|(mask<<p))>>v)&((1<<p)-1); }
            }
            let mut count=0;
            let mut recovered=0;
            for d4 in 0..p {
                if inf&(1<<d4)==0 {continue;}
                for k in d4*chunk..(d4+1)*chunk {
                    let mut good=masks[0];
                    for (j,&v) in vals[k*p+1..(k+1)*p].iter().enumerate() {
                        good&=masks[(j+1)*p+v as U];
                        if good==0 {break;}
                    }
                    'bits: while good!=0 {
                        let d0=good.trailing_zeros() as U;
                        good&=good-1;
                        count+=1;
                        let id=k*p+d0;
                        let d=digits(id,p,5);
                        let mut fixed=0;
                        for &m in &stab {
                            let t=transform(p,&d,m);
                            if t<id { continue 'bits; }
                            if t==id {fixed+=1;}
                        }
                        assert!(fixed>0 && stab.len()%fixed==0);
                        recovered+=stab.len()/fixed;
                        symmetric+=U::from(fixed>1);
                        reps+=1;
                        assert_eq!(extension(&fields[0],a,b,&c,&d),0);
                        if need.left==0 {continue;}
                        let y=extension(&fields[1],a,b,&c,&d);
                        if y>=512 || need.pair[y]==0 {continue;}
                        let z=extension(&fields[2],a,b,&c,&d);
                        need.accept(p,[0,y,z],reps,||{
                            let mut form=[0;15];
                            form[pos(0,4)]=1; form[pos(2,2)]=a; form[pos(0,2)]=b;
                            for j in 0..4 {form[pos(j,1)]=c[j];}
                            for j in 0..5 {form[pos(j,0)]=d[j];}
                            form
                        });
                    }
                }
            }
            assert_eq!(count,recovered);
            passed+=count;
            full_mass+=size*count;
        }
        assert_eq!(mass,p.pow(4));
        println!("  Q={a},{b} group={} cubics={cubics} passed={passed} symmetric={symmetric} reps={reps} mass={full_mass} pending={}",g.len(),need.left);
    }
    let mut out=String::new();
    for (i,t) in targets.iter().enumerate() {
        if t.n[0]==0 {out.push_str(&format!("{i},{}\n",label(&need.forms[i])));}
    }
    std::fs::write(format!("z{p}.csv"),out).unwrap();
}
fn main(){for arg in std::env::args().skip(1) {run(arg.parse().unwrap());}}
