include!("lib.rs");
fn main(){
    let control=std::fs::read_to_string("control.csv").unwrap();
    let mut old=control.lines().skip(1);
    let cert=std::fs::read_to_string("certificate.csv").unwrap();
    let mut nc=0;
    println!("p parity orbits plane_orbits both_planes plane_signs hyper_orbits same_sign certified");
    for p in [5_usize,7,11,13,17] {
        smooth::controls(p);
        let list=targets::list(p as i64);
        let input=|s:&str|std::fs::read_to_string(format!("{s}{p}.csv")).unwrap();
        let (m,z,h)=(input("m"),input("z"),input("h"));
        let mut marked=m.lines();
        let mut empty=z.lines();
        let mut branches=h.lines();
        let mut stats=[[0_usize;7];5];
        let mut outputs=vec![String::from("orbit,sign,a,b,c,order,plane,hyper\n");4];
        let mut first=[false;2];
        for (k,t) in list.iter().enumerate(){
            let [a,b,c]=t.abc;
            let parity=(2*a.rem_euclid(2)+b.rem_euclid(2)) as U;
            let (abc,mut plane)=marked.next().unwrap().rsplit_once(',').unwrap();
            assert_eq!(abc,format!("{a},{b},{c}"));
            let [x,y,w]=t.n;
            if x==0 {
                assert_eq!(plane,"-");
                let (j,f)=empty.next().unwrap().split_once(',').unwrap();
                assert_eq!(j,k.to_string());
                plane=f;
            }
            let hyper=branches.next().unwrap();
            let id=k/2+1;
            let sign=if k%2==0 {"+"} else {"-"};
            let r=t.r;
            if p<=7 {
                let row=old.next().unwrap();
                let (data,h0)=row.rsplit_once(',').unwrap();
                let (data,f0)=data.rsplit_once(',').unwrap();
                assert_eq!(data,format!("{p},{id},{sign},{a},{b},{c},{x},{y},{w},{r},{}",list[k^1].r));
                assert_eq!([plane=="-",hyper=="-"],[f0=="-",h0=="-"]);
            }
            outputs[parity].push_str(&format!("{id},{sign},{a},{b},{c},{r},{plane},{hyper}\n"));
            let (f,g)=(plane!="-",hyper!="-");
            if k%2==0 { first=[f,g]; continue; }
            assert_eq!(first[1],g);
            assert!(!g || parity%2==1);
            let count=U::from(first[0])+U::from(f);
            let prefix=format!("{p},{id},");
            let yes=cert.lines().any(|row|row.starts_with(&prefix)&&row.ends_with(",true"));
            if yes {assert!(g && parity==3 && count>0); nc+=1;}
            for i in [parity,4] {
                let values=[1,U::from(count>0),U::from(count==2),count,U::from(g),count*U::from(g),U::from(yes)];
                for (v,s) in values.into_iter().zip(&mut stats[i]) {*s+=v;}
            }
        }
        assert!(marked.next().is_none() && branches.next().is_none() && empty.next().is_none());
        for (i,s) in stats.iter().enumerate(){
            let key=if i==4 {"all".to_string()} else {format!("{i:02b}")};
            println!("{p} {key} {}",s.map(|k|k.to_string()).join(" "));
            if i<4 {std::fs::write(format!("p{p}_{key}.csv"),&outputs[i]).unwrap();}
        }
    }
    assert!(old.next().is_none());
    assert_eq!(nc,cert.lines().filter(|s|s.ends_with(",true")).count());
}
