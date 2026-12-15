// Re-extract a minimal fixture from a clean #7908 results directory.
use std::collections::BTreeMap;
fn main(){
    let root=std::env::args().nth(1).unwrap();
    let reference=std::fs::read_to_string(format!("{root}/reference.csv")).unwrap();
    let mut rows=reference.lines().skip(1);
    let mut hist=[0;4];
    for p in [5,7,11,13,17]{
        let mut map=BTreeMap::new();
        let data=std::fs::read_to_string(format!("{root}/counts{p}.csv")).unwrap();
        let preds=std::fs::read_to_string(format!("{root}/pred{p}.csv")).unwrap();
        let mut ps=preds.lines().skip(1);
        for s in data.lines().skip(1){
            let v:Vec<_>=s.split(',').collect();
            let u:Vec<_>=ps.next().unwrap().split(',').collect();
            assert_eq!((v[1],v[5]),(u[0],u[2]));
            assert_eq!(v[0],p.to_string());
            let h:i64=v[5].parse().unwrap();
            assert_eq!(u[5].parse::<i64>().unwrap(),h+1);
            if u[4]!="base" {hist[2]+=1;}
            if !u[6].is_empty(){hist[3]+=1;}
            let id=v[1].parse::<usize>().unwrap();
            assert!(map.insert(id,format!("{},{},{},{h},{}",v[2],v[3],v[4],u[5])).is_none());
            hist[1]+=1;
        }
        assert!(ps.next().is_none());
        let mut csv=String::from("id,a,b,c,H,lower\n");
        let n=match p {5=>123,7=>186,11=>767,13=>892,_=>2122};
        for j in 1..=n {
            let v:Vec<_>=rows.next().unwrap().split(',').collect();
            assert_eq!(v[0],p.to_string());
            assert_eq!(v[1],j.to_string());
            assert_ne!(v[2],"0");
            let rec=map.remove(&j);
            assert_eq!(v[3],if rec.is_some(){"3"}else{"0"});
            if let Some(val)=rec{csv.push_str(&format!("{j},{val}\n"));}
            hist[0]+=1;
        }
        assert!(map.is_empty());
        std::fs::write(format!("control{p}.csv"),csv).unwrap();
    }
    assert!(rows.next().is_none());
    assert_eq!(hist,[4090,1934,10,355]);
    println!("paired={} positive_H={} extended={} returns={}",hist[0],hist[1],hist[2],hist[3]);
}
