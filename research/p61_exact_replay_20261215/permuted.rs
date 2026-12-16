// A paired permutation control. Keep inventory.rs byte-identical to the first run.
#[allow(dead_code)]
mod fixture {
    include!("inventory.rs");
    const MULTIPLIER:usize=65537;
    fn inverse(n:usize)->usize {
        // Find a multiple of n just below a multiple of 65537.
        for k in 1..MULTIPLIER {
            let v=k*n+1;
            if v%MULTIPLIER==0 {
                let inv=v/MULTIPLIER;
                assert_eq!(inv*MULTIPLIER%n,1);
                return inv
            }
        }
        panic!("permutation must cover the run")
    }
    pub fn test(big:bool) {
        let (n,q,record)=if big {(N,29,include_str!("full.txt"))}
            else {(70003,13,include_str!("medium.txt"))};
        let mut lines=record.lines();
        let numbers=|line:&str|line.split(',').map(|x|x.parse::<usize>().unwrap()).collect::<Vec<_>>();
        let meta=numbers(lines.nth(1).unwrap());
        assert_eq!(&meta[..2],&[n,q]);
        let l=n.div_ceil(14)*2;
        let sizes=[4*l,2*l,n-6*l];
        let bounds=[0,4*l,6*l,n];
        let inverses=sizes.map(inverse);
        let sentinel=invalid(q);
        let step=(sentinel-1)/(n as u64-1);
        let sorted=|i:usize| match n-i {
            1|2=>sentinel,
            3=>sentinel-1,
            _=>step*(i-(i&1023==1023) as usize) as u64
        };
        let source=|p:usize| {
            let s=usize::from(p>=4*l)+usize::from(p>=6*l);
            sorted(bounds[s]+(p-bounds[s])*MULTIPLIER%sizes[s])
        };
        for &j in &bounds[..3] {assert!(source(j)<source(j+1))}
        let mut index=Index::build(sizes,q,source);
        index.check(sorted);
        let mut queries=vec![];
        let mut expected=vec![];
        let mut changes=0;
        for (t,row) in lines.skip(1).enumerate() {
            let vals=numbers(row);
            let id=vals[1] as u64;
            queries.push(sentinel);
            for j in 0..4096 {queries.push(sorted((t*4096+j)*123457%(n-3))+1)}
            assert_eq!(queries.len(),vals[0]);
            queries.push(id);
            // All equal ranks are contiguous. Map them back with an inverse,
            // then choose the earliest position even when a tie spans runs.
            let mut a=0;
            let mut b=n;
            while a<b {
                let mid=a+(b-a)/2;
                if sorted(mid)<id {a=mid+1} else {b=mid}
            }
            let mut best=n;
            while a<n && sorted(a)==id {
                let j=bounds.partition_point(|&v|v<=a)-1;
                let pos=(a-bounds[j])*inverses[j]%sizes[j]+bounds[j];
                assert_eq!(source(pos),id);
                best=best.min(pos);
                a+=1;
            }
            assert!(best<n);
            if !big {assert_eq!((0..n).find(|&i|source(i)==id),Some(best))}
            changes+=usize::from(best!=vals[2]);
            expected.push((vals[0],id,best));
        }
        assert_eq!(expected.len(),43);
        assert!(changes>0);
        queries.push(0);
        let got=resolve(&mut index,&queries,43,n,source);
        assert_eq!(got,Transcript{consumed:meta[6],hits:expected,visits:n});
        assert_eq!(index.probes,meta[8]);
        println!("inventory,sorted_runs,queries,run_probes,hits,replayed,positions_changed");
        println!("{n},3,{},{},43,{n},{changes}",got.consumed,index.probes);
        println!("transaction,id,first_record");
        for (i,id,p) in got.hits {println!("{i},{id},{p}")}
        if big {
            let path="/proc/self/smaps_rollup";
            let rss=kib(path,"Rss:");
            let anon=kib(path,"Anonymous:");
            let swap=kib(path,"Swap:");
            let remaining=free();
            eprintln!("rss_bytes,anonymous_bytes,swap_bytes,headroom_bytes");
            eprintln!("{rss},{anon},{swap},{remaining}");
            assert!(remaining>=GIB && swap==0 && anon>=meta[5]);
        }
        drop(black_box(index));
    }
}
fn main() {
    match std::env::args().nth(1).as_deref() {
        None=>fixture::test(false),
        Some("--full-inventory")=>fixture::test(true),
        _=>panic!("unknown fixture")
    }
}
