mod intervals;
type I=i64;
include!("determinants.rs");

fn main(){
    let (r,s)=(1,24); // Holder exponents 6 and 6/5
    assert!(18*r<s && 9*(s+r)<10*s && 9*r<s);
    let bad_den=8; assert!(9*r>bad_den); // failure at r/s=1/8 on the endpoint scale
    let mut failures=0;
    let prev=std::fs::read_to_string("signed.txt").unwrap();
    for line in prev.lines(){
        let (f,n)=line.split_once(' ').unwrap();
        let p:I=f.parse().unwrap();
        let expected:I=n.parse().unwrap();
        let mut signed=0;
        let mut counts=[[0_i64;4];4];
        let scales=[1,2,4,8];
        let steps=scales.map(|s|p.isqrt()/s);
        let radius=(4*p).isqrt();
        let mut centers=vec![];
        for &step in &steps{
            let mut net=vec![];
            if step>0 {
                let lim=radius/step;
                for k in -lim..=lim {net.push((step*k,false));}
                net.push((-radius,true));
                net.push((radius,true));
            }
            centers.push(net);
        }
        let p3=p.pow(3);
        let thresholds=scales.map(|s|p.pow(6)/s.pow(12));
        let cap=(36*p).isqrt();
        for a in -cap..=cap {
            for b in -15*p..=15*p {
                let col=intervals::column(p,a,b);
                assert_eq!(col,intervals::sturm_column(p,a,b));
                let Some((lo,hi))=col else{continue;};
                for c in lo..=hi {
                    signed+=1;
                    assert!(intervals::sturm(p,a,b,c));
                    let disc=product(p,a,b,c);
                    assert!(disc>0);
                    for (i,&s) in scales.iter().enumerate(){
                        if steps[i]==0 || disc>thresholds[i]{break;}
                        let d=b-3*p;
                        let e=c-2*p*a;
                        let mut hits=0;
                        let mut narrow=false;
                        for &(j,edge) in &centers[i] {
                            let aa=a+3*j;
                            let dd=d+2*a*j+3*j*j;
                            let ee=((j+a)*j+d)*j+e;
                            assert_eq!(((1+aa)+dd)+ee,(((j+1)+a)*(j+1)+d)*(j+1)+e);
                            let v=ee*s*s;
                            let width=if edge {200}else{12};
                            if (edge || dd.abs()*s<=20*p) && v*v<=width*width*p3 {hits+=1;}
                            narrow|=dd.abs()*s<=p && v*v*16<=p3;
                        }
                        assert!(hits>0);
                        let t=&mut counts[i];
                        t[0]+=1;t[1]+=hits;t[2]=t[2].max(hits);t[3]+=I::from(!narrow);
                        failures+=I::from(!narrow);
                    }
                }
            }
        }
        assert_eq!(signed,expected);
        for (i,&s) in scales.iter().enumerate(){
            if steps[i]==0{continue;}
            let [thin,total,max,miss]=counts[i];
            println!("p={p} s={s} signed={signed} thin={thin} hits={total} peak={max} narrow_miss={miss}");
        }
    }
    assert!(failures>0);
}
