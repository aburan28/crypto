mod intervals;
mod powers;
type I=i64;
const FIELDS:[I;12]=[5,7,11,13,17,19,23,29,31,43,61,101];
const AUX:[I;6]=[5,13,17,29,37,41];

fn inverse(x:I,l:I)->I {(1..l).find(|k|(x*k)%l==1).unwrap()}
fn mask(p:I,a:I,b:I,l:I)->u64 {
    if p==l {return 0;}
    let mut direct=0;
    for t in 1..l {
        if (t*t-p)%l==0 {continue;}
        let f=t.pow(6)+a*t.pow(5)+b*t.pow(4)+p*b*t*t+p*p*a*t+p.pow(3);
        let c=(-f*inverse(t,l).pow(3)).rem_euclid(l);
        let df=6*t.pow(5)+5*a*t.pow(4)+4*b*t.pow(3)+3*c*t*t+2*p*b*t+p*p*a;
        if df%l!=0 {direct|=1<<c;}
    }
    let mut projected=0;
    let mut square=vec![false;l as usize];
    for x in 1..l {square[(x*x%l) as usize]=true;}
    for w in 0..l {
        if !square[(w*w-4*p).rem_euclid(l) as usize] || (3*w*w+2*a*w+b-3*p)%l==0 {continue;}
        let c=(2*p*a-w.pow(3)-a*w*w-(b-3*p)*w).rem_euclid(l);
        projected|=1<<c;
    }
    assert_eq!(direct,projected);
    direct
}

fn hankel([x,y,z,u,v]:[I;5])->i128{
    let (x,y,z,u,v)=(x as i128,y as i128,z as i128,u as i128,v as i128);
    x*(z*v-u*u)-y*(y*v-z*u)+z*(y*u-z*z)
}
fn product(p:I,a:I,b:I,c:I)->I{
    let (d,e)=(b-3*p,c-2*p*a);
    let disc=a*a*d*d-4*d.pow(3)-4*a.pow(3)*e-27*e*e+18*a*d*e;
    let norm=4*p*(b+p).pow(2)-(c+2*p*a).pow(2);
    let mut s=[3,-a,a*a-2*d,0,0,0,0];
    for i in 3..7 {s[i]=-a*s[i-1]-d*s[i-2]-e*s[i-3];}
    assert_eq!(hankel(s[..5].try_into().unwrap()),disc as i128);
    let t=std::array::from_fn(|i|4*p*s[i]-s[i+2]);
    assert_eq!(hankel(t),(disc as i128)*(norm as i128));
    disc*norm
}
fn run(p:I){
    let old=if p<=17 {std::fs::read_to_string(format!("control{p}.csv")).unwrap()}else{String::new()};
    let mut records=old.lines().skip(1).map(|s|s.split(',').map(|v|v.parse::<I>().unwrap()).collect::<Vec<_>>()).peekable();
    let lim=(p as usize+1+(4*p).isqrt() as usize+1).pow(3);
    let mut prime=vec![true;lim+1];prime[0]=false;prime[1]=false;
    for k in 2..=lim.isqrt(){if prime[k]{for j in (k*k..=lim).step_by(k){prime[j]=false;}}}
    let mut n=0;
    let (mut nonordinary,mut reducible,mut drop3,mut drop7)=(0,0,0,0);
    let (mut paired,mut controls,mut thin,mut broad,mut zero,mut fixed_max)=(0,0,0,0,0,0);
    let mut par=[0;8];
    let mut left=[0;6];
    let mut inside=[0;6];
    let mut signed=0;
    let mut split=[0;6];
    let exceptions=powers::seventh(p);
    let t=(4*p).isqrt();
    assert_eq!(product(p,0,3*p,0),0);
    assert_eq!(product(p,0,-p,0),0);
    assert!(!intervals::sturm(p,0,3*p,0) && !intervals::sturm(p,0,-p,0));
    for a in 0..=(36*p).isqrt() {
        let mut fixed=0;
        for b in -15*p..=15*p {
            let range=intervals::column(p,a,b);
            assert_eq!(range,intervals::sturm_column(p,a,b));
            assert_eq!(range.map(|(x,y)|(-y,-x)),intervals::sturm_column(p,-a,b));
            let Some((lo,hi))=range else {continue;};
            assert!(!intervals::sturm(p,a,b,lo-1) && !intervals::sturm(p,a,b,hi+1));
            signed+=(hi-lo+1)*if a==0 {1}else{2};
            let masks=AUX.map(|l|mask(p,a.rem_euclid(l),b.rem_euclid(l),l));
            for c in lo..=hi {
                assert!(intervals::sturm(p,a,b,c));
                if a==0 && c<0 {continue;}
                let disc=product(p,a,b,c);
                assert!(disc>0);
                if c%p==0 {nonordinary+=1; continue;}
                if (-t..=t).any(|x|((x+a)*x+b-3*p)*x+c-2*p*a==0){reducible+=1;continue;}
                let (d3,d7)=powers::drops(p,a,b,c);
                assert_eq!((d3,d7),(a==0 && b==0,exceptions.contains(&(a,b,c))));
                if d3 {drop3+=1;continue;}
                if d7 {drop7+=1;continue;}
                n+=1;
                par[(4*(a%2)+2*b.rem_euclid(2)+c.rem_euclid(2)) as usize]+=1;
                zero+=I::from(a==0);
                if disc<=p.pow(4){thin+=1;fixed+=1;}
                broad+=I::from(disc<=p.pow(5));
                for j in 0..6 {
                    if masks[j]&(1u64<<c.rem_euclid(AUX[j]))!=0 {split[j]+=1;break;}
                    left[j]+=1;
                    inside[j]+=I::from(disc<=p.pow(4));
                }
                let u=p.pow(3)+1+(p+1)*b;
                let v=(p*p+1)*a+c;
                if prime[(u+v) as usize] && prime[(u-v) as usize] {
                    paired+=1;
                    if records.peek().is_some_and(|row|row[0]==paired){
                        let row=records.next().unwrap();
                        assert_eq!(&row[1..4],&[a,b,c]);
                        assert!(row[4]>0 && row[4]<row[5]);
                        controls+=1;
                    }
                }
            }
        }
        fixed_max=fixed_max.max(fixed);
    }
    assert!(records.next().is_none() && par.iter().sum::<I>()==n);
    assert_eq!(signed+4*p-1,2*(n+nonordinary+reducible+drop3+drop7));
    assert_eq!(split.iter().sum::<I>()+left[5],n);
    if p<=17 {
        assert_eq!((paired,controls),match p {5=>(123,44),7=>(186,65),11=>(767,360),13=>(892,421),_=>(2122,1044)});
    }
    println!("p={p} signed={signed} nonordinary={nonordinary} reducible={reducible} cube={drop3} seventh={drop7} orbits={n} zero_trace={zero} paired={paired} control_H={controls}");
    println!("  parity={par:?} D4={thin} D5={broad} D4_trace_max={fixed_max}");
    println!("  left={left:?} left_D4={inside:?}");
}
fn main(){for p in FIELDS {run(p);}}
