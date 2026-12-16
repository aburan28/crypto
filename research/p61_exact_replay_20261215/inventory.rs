// A fixed integer inventory fixture. There is no reader for external records.
use std::{env,fs,hint::black_box};
const N: usize = 2_974_096_502;
const GIB: usize = 1<<30;
fn invalid(q: usize) -> u64 { (1u64<<(q+32))-1 }

fn kib(name:&str, key:&str)->usize {
    let text=fs::read_to_string(name).unwrap();
    let field=text.lines().find_map(|s|s.strip_prefix(key)).unwrap();
    field.split_whitespace().next().unwrap().parse::<usize>().unwrap()*1024
}
fn free()->usize {
    let read=|k:&str| fs::read_to_string(format!("/sys/fs/cgroup/memory.{k}")).unwrap();
    let host=kib("/proc/meminfo","MemAvailable:");
    let m=read("max");
    if m.trim()=="max" {return host}
    host.min(m.trim().parse::<usize>().unwrap().saturating_sub(read("current").trim().parse().unwrap()))
}
fn guard(big:bool) {if big {assert!(free()>=GIB,"less than 1 GiB headroom")}}

struct Run {
    count:usize,
    start:usize, // in suffix slots
    high:Vec<u64>,
    zeros:Vec<u64>,
}
impl Run {
    fn select(&self,k:usize)->usize {
        let block=self.zeros.partition_point(|&n| n<=k as u64);
        let before=if block==0 {0} else {self.zeros[block-1] as usize};
        let mut left=k-before;
        for j in block*8..(block*8+8).min(self.high.len()) {
            let mut w=!self.high[j];
            let z=w.count_ones() as usize;
            if left<z {
                for _ in 0..left {w &= w-1}
                return 64*j+w.trailing_zeros() as usize;
            }
            left-=z;
        }
        unreachable!("missing zero")
    }
}
struct Index {
    raw:Vec<u64>,
    runs:Vec<Run>,
    q:usize,
    probes:usize,
}
impl Index {
    fn build(lengths:[usize;3],q:usize,mut source:impl FnMut(usize)->u64)->Self {
        let big=lengths.iter().sum::<usize>()==N;
        if big {assert!(free()>=14*GIB+GIB/2);}
        let mut raw=vec![0u64;lengths[0]];
        let mut start=0;
        let mut runs=Vec::new();
        for count in lengths {
            assert_eq!(start%2,0);
            let words=&mut raw[start/2..start/2+count];
            let mut descending=true;
            let mut previous=u64::MAX;
            for (i,item) in words.iter_mut().enumerate() {
                if i%(1<<23)==0 {guard(big)}
                *item=source(start+i);
                assert!(*item<=invalid(q));
                descending &= *item<=previous;
                previous=*item;
            }
            if descending {words.reverse()} else {words.sort_unstable()}
            let bits=(1usize<<q)+count;
            let mut high=vec![0u64;bits.div_ceil(64)];
            // Touch empty buckets too, including long runs of unused high values.
            high.fill(black_box(0));
            // Read a pair before writing it back into the first half of the slice.
            for k in 0..count.div_ceil(2) {
                if k%(1<<23)==0 {guard(big)}
                let mut pair=0;
                for j in 0..2 {
                    let i=2*k+j;
                    if i>=count {break}
                    let key=words[i];
                    let pos=(key>>32) as usize+i;
                    high[pos/64] |= 1u64<<(pos%64);
                    pair|=(key & 0xffff_ffff)<<(32*j);
                }
                words[k]=pair;
            }
            let mut zeros=Vec::with_capacity(bits.div_ceil(512));
            let mut ones=0;
            for (i,group) in high.chunks(8).enumerate() {
                ones+=group.iter().map(|w|w.count_ones() as usize).sum::<usize>();
                zeros.push(((512*i+512).min(bits)-ones) as u64);
            }
            assert_eq!(ones,count);
            assert_eq!(zeros.last(),Some(&(1u64<<q)));
            runs.push(Run{count,start,high,zeros});
            start+=count;
            guard(big);
        }
        Self{raw,runs,q,probes:0}
    }
    fn low(&self,i:usize)->u32 { (self.raw[i/2]>>(32*(i%2))) as u32 }
    fn has(&mut self,key:u64)->bool {
        if key>=invalid(self.q) {return false}
        let b=(key>>32) as usize;
        for run in &self.runs {
            self.probes+=1;
            let mut lo=if b==0 {0} else {run.select(b-1)-(b-1)};
            let hi=run.select(b)-b;
            let mut end=hi;
            while lo<end {
                let mid=(lo+end)/2;
                if self.low(run.start+mid)<key as u32 {lo=mid+1} else {end=mid}
            }
            if lo<hi && self.low(run.start+lo)==key as u32 {return true}
        }
        false
    }
    // Scan stored one-bits directly, independent of select and lookup.
    fn check(&self,expected:impl Fn(usize)->u64) {
        for r in &self.runs {
            let mut n=0usize;
            for (j,&v) in r.high.iter().enumerate() {
                let mut w=v;
                while w!=0 {
                    let p=64*j+w.trailing_zeros() as usize;
                    let value=(((p-n) as u64)<<32) | self.low(r.start+n) as u64;
                    assert_eq!(value,expected(r.start+n));
                    w &= w-1;
                    n+=1;
                }
                if j%8==7 || j+1==r.high.len() {
                    let used=(64*j+64).min((1<<self.q)+r.count);
                    assert_eq!(r.zeros[j/8],(used-n) as u64);
                }
            }
            assert_eq!(n,r.count);
        }
    }
}

#[derive(PartialEq,Eq,Debug)]
struct Transcript {consumed:usize,visits:usize,hits:Vec<(usize,u64,usize)>}
fn resolve(index:&mut Index,queries:&[u64],quota:usize,len:usize,
           mut source:impl FnMut(usize)->u64)->Transcript {
    let mut hits=Vec::with_capacity(quota);
    let mut consumed=0;
    for (i,&key) in queries.iter().enumerate() {
        consumed+=1;
        if index.has(key) {hits.push((i,key,usize::MAX))}
        if hits.len()==quota {break}
    }
    hits.sort_unstable_by_key(|x| (x.1,x.0));
    // The finite toy stream also checks partial results on exhaustion.
    let mut visits=0;
    for i in 0..len {
        let key=source(i);
        visits+=1;
        let j=hits.partition_point(|x|x.1<key);
        if j==hits.len() || hits[j].1!=key || hits[j].2!=usize::MAX {continue}
        for item in &mut hits[j..] {
            if item.1!=key {break}
            item.2=i;
        }
    }
    hits.sort_unstable_by_key(|x|x.0);
    assert!(hits.iter().all(|x|x.2<len));
    Transcript{consumed,visits,hits}
}

fn small() {
    let alphabet=[0,1,(2u64<<32)+1,invalid(2)];
    let mut complete=0;
    let mut probes=0;
    let mut consumed=0;
    let mut winners=0;
    let mut transactions=0;
    for code in 0..16384usize {
        let src:[u64;7]=std::array::from_fn(|i|alphabet[(code>>(2*i))&3]);
        let mut sorted=src;
        sorted[0..4].sort_unstable();
        sorted[4..6].sort_unstable();
        let mut index=Index::build([4,2,1],2,|i|src[i]);
        index.check(|i|sorted[i]);
        let distinct=alphabet[..3].iter().filter(|x|src.contains(x)).count();
        let ok=(0..7).filter(|&i|src[i]!=invalid(2) && !src[..i].contains(&src[i])).count();
        assert_eq!(ok,distinct);
        winners+=ok;
        for stream in 0..256usize {
            let keys:[u64;4]=std::array::from_fn(|i|alphabet[(stream>>(2*i))&3]);
            let mut hits=Vec::new();
            let mut seen=0;
            for (j,&key) in keys.iter().enumerate() {
                seen+=1;
                if key!=invalid(2) {
                    if let Some(k)=src.iter().position(|&x|x==key) {hits.push((j,key,k))}
                }
                if hits.len()==2 {break}
            }
            let got=resolve(&mut index,&keys,2,7,|i|src[i]);
            assert_eq!(got,Transcript{consumed:seen,visits:7,hits});
            complete+=usize::from(got.hits.len()==2);
            consumed+=seen;
            transactions+=1;
        }
        probes+=index.probes;
    }
    assert_eq!(transactions,4_194_304);
    println!("inventories,accepted_indices,transcripts,complete,consumed,run_probes");
    println!("16384,{winners},{transactions},{complete},{consumed},{probes}");
}

fn scaled(n:usize,q:usize,physical:bool) {
    let l=n.div_ceil(14)*2;
    let lengths=[4*l,2*l,n-6*l];
    assert!(lengths[2]>0 && lengths[2]<=l);
    let invalid=invalid(q);
    let step=(invalid-1)/(n as u64-1);
    assert!(step>2);
    // Rank j in a global monotone sequence maps to the reversed slot in its run.
    let reverse=|j:usize| {
        let (a,b)=if j<4*l {(0,4*l)} else if j<6*l {(4*l,6*l)} else {(6*l,n)};
        a+(b-1-j)
    };
    let key=|j:usize| {
        if j>=n-2 {invalid}
        else if j==n-3 {invalid-1}
        else {(j-usize::from(j%1024==1023)) as u64 * step}
    };
    let src=|i:usize|key(reverse(i));
    // Reference answer from division and at most two possible source slots.
    let slot=|rank:usize| {
        let mut rest=rank;
        let mut base=0;
        for len in lengths {
            if rest<len {return base+len-rest-1;}
            rest-=len;
            base+=len;
        }
        unreachable!()
    };
    let first=|x:u64|->Option<usize>{
        if x>=invalid {return None}
        if x==invalid-1 {return Some(slot(n-3))}
        if x%step!=0 {return None}
        let k=(x/step) as usize;
        if k>=n-3 || k%1024==1023 {return None}
        let mut pos=slot(k);
        if k%1024==1022 && k+1<n-3 {pos=pos.min(slot(k+1))}
        Some(pos)
    };
    let mut index=Index::build(lengths,q,src);
    index.check(key);
    let mut queries=Vec::new();
    let mut hits=Vec::new();
    for j in 0..43 {
        queries.push(invalid);
        for t in 0..4096 {
            let k=(j*4096+t)*123457%(n-3);
            queries.push(key(k)+1);
        }
        let k=match j {
            0=>0,1=>n-3,2=>1023,3=>1022,4=>4*l,5=>6*l,
            6=>4*l-1,7=>6*l-1,8=>0,42=>6*l,
            _=>j*(n-4)/43,
        };
        let id=key(k);
        hits.push((queries.len(),id,first(id).unwrap()));
        queries.push(id);
    }
    let terminal=queries.len();
    queries.push(0); // a valid transaction beyond the stop point
    let expected:Vec<_>=queries.iter().enumerate()
        .filter_map(|(i,&x)|first(x).map(|pos|(i,x,pos))).take(43).collect();
    assert_eq!(expected,hits);
    let got=resolve(&mut index,&queries,43,n,src);
    assert_eq!(got,Transcript{consumed:terminal,visits:n,hits:expected});
    let high:usize=index.runs.iter().map(|r|r.high.len()*8).sum();
    let directory:usize=index.runs.iter().map(|r|r.zeros.len()*8).sum();
    let total=directory+high+8*index.raw.len();
    assert!(total<13*GIB+GIB/2);
    println!("inventory,q,raw_words,unary_bytes,directory_bytes,vector_bytes,queries,hits,run_probes,replayed");
    println!("{n},{q},{},{high},{directory},{total},{terminal},43,{},{}",index.raw.len(),index.probes,got.visits);
    println!("transaction,id,first_record");
    for (i,x,r) in got.hits {println!("{i},{x},{r}")}
    if physical {
        let rollup="/proc/self/smaps_rollup";
        let rss=kib(rollup,"Rss:");
        let anon=kib(rollup,"Anonymous:");
        let swap=kib(rollup,"Swap:");
        let remaining=free();
        eprintln!("rss_bytes,anonymous_bytes,swap_bytes,headroom_bytes");
        eprintln!("{rss},{anon},{swap},{remaining}");
        assert!(remaining>=GIB && swap==0 && anon>=total);
    }
    drop(black_box(index));
}
fn main(){
    match env::args().nth(1).as_deref() {
        None=>small(),
        Some("--medium")=>scaled(70_003,13,false),
        Some("--full-inventory")=>scaled(N,29,true),
        _=>panic!("unknown fixture"),
    }
}
