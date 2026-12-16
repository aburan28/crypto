mod intervals;
type I=i64;
include!("determinants.rs");
// Interpolate via the differences at zero in the falling factorial basis.
fn coefficients(p:I,a:I,b:I)->[i128;5] {
    let (p,a,b)=(p as i128,a as i128,b as i128);
    let mut vals=std::array::from_fn::<_,5,_>(|i|{
        let h=a*a-3*(b-3*p);
        let j=2*a.pow(3)-9*a*(b-3*p)+27*(i as i128-2*p*a);
        (4*h.pow(3)-j*j)/27*(4*p*(b+p).pow(2)-(i as i128+2*p*a).pow(2))
    });
    let mut coeff=[0;5];
    for i in 0..5{
        coeff[i]=vals[0];
        for j in 0..4-i{vals[j]=vals[j+1]-vals[j];}
    }
    assert_eq!(coeff[4],27*24);
    coeff
}
fn check(p:I,expected:I){
    let mut stats=[[0_i64;6];4];
    let mut n=0;
    let amax=(36*p).isqrt();
    for a in -amax..=amax {for b in -15*p..=15*p{
        let Some((lo,hi))=intervals::column(p,a,b) else{continue;};
        assert_eq!(intervals::sturm_column(p,a,b),Some((lo,hi)));
        assert!(intervals::sturm(p,a,b,lo) && intervals::sturm(p,a,b,hi));
        let coeff=coefficients(p,a,b);
        let mut run=[0;4];
        let mut blocks=[0;4];
        let mut hits=[0;4];
        for c in lo..=hi {
            let mut approx=0;
            let mut choose=1;
            for k in 0..5{
                approx+=coeff[k]*choose;
                let next=choose*(c-k as I) as i128;
                assert_eq!(next%(k as i128+1),0);
                choose=next/(k as i128+1);
            }
            let approx=I::try_from(approx).unwrap();
            assert_eq!(product(p,a,b,c),approx);
            n+=1;
            for i in 0..4{
                let s=1_i64<<i;
                if s*s>p{break;}
                if approx<=p.pow(6)/s.pow(12){
                    blocks[i]+=I::from(run[i]==0);run[i]+=1;hits[i]+=1;
                    stats[i][3]=stats[i][3].max(run[i]);
                }else{run[i]=0;}
            }
        }
        for i in 0..4{
            let s=1_i64<<i;
            if s*s>p{break;}
            assert!(blocks[i]<=5);
            // Four intervals each of radius (p^6/(27*s^12))^(1/4) in c.
            let excess=(hits[i]-4).max(0) as i128;
            assert!(27*excess.pow(4)*(s as i128).pow(12)<=8_i128.pow(4)*(p as i128).pow(6));
            let row=&mut stats[i];
            row[0]+=1;row[1]+=I::from(hits[i]==0);
            row[2]=row[2].max(blocks[i]);row[4]+=hits[i];row[5]=row[5].max(hits[i]);
        }
    }}
    assert_eq!(n,expected);
    for (i,[cols,empty,runs,longest,hits,max]) in stats.into_iter().enumerate(){
        if cols==0{continue;}
        println!("p={p} s={} columns={cols} empty={empty} runs_max={runs} longest={longest} hits={hits} width_max={max}",1<<i);
    }
}
fn main(){
    // All powers are in units of 1/120000.
    let one=120000_i64;
    let (theta,rho,kappa,beta,outer,gap)=(one/100,one/10,one/4000,one*23/25,one/125,one/800);
    assert!(6*rho<one && 18*rho<2*one && 9*(one+rho)<10*one);
    assert!(beta*(one+one/24)<one*one);
    assert!(2*one>2*one-gap);
    let losses=[
        3*one-beta*(one+rho)/one,2*one-beta/2,3*one/2,
        4*one+7*theta-(3*one-beta-kappa),
        5*one-theta-(3*one-outer-kappa),
        2*one-outer/6
    ];
    assert!(losses.iter().all(|&x|x<2*one-gap));
    assert!(42*theta+one/2<one-theta);
    println!("denominator={one} exponents={losses:?} target={}",2*one-gap);
    for line in std::fs::read_to_string("signed.txt").unwrap().lines(){
        let (p,n)=line.split_once(' ').unwrap();
        check(p.parse().unwrap(),n.parse().unwrap());
    }
}
