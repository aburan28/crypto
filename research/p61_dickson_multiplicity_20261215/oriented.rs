// Concatenated after the pinned public P-61 definitions by replay.sh.
// No target, query path or output of point values. Whole-spectrum checks only.
fn emit(name: &str, xs: &mut [u64]) -> io::Result<()> {
    use std::process::{Command, Stdio};
    xs.sort_unstable();
    let repeats = xs.windows(2).filter(|w| w[0] == w[1]).count();
    let mut child = Command::new("sha256sum").stdin(Stdio::piped())
        .stdout(Stdio::piped()).spawn()?;
    {
        let mut sink = io::BufWriter::with_capacity(65536,child.stdin.take().unwrap());
        for &x in xs.iter() {sink.write_all(&x.to_be_bytes())?;}
        sink.flush()?;
    }
    let out = child.wait_with_output()?;
    assert!(out.status.success());
    let digest=std::str::from_utf8(&out.stdout).unwrap().split_whitespace().next().unwrap();
    assert_eq!(digest.len(),64);
    println!("{name},{},{repeats},{digest}",xs.len());
    assert_eq!(repeats,0);
    Ok(())
}
fn main() -> io::Result<()> {
    let g=fp2_pow(norm_one_generator(),(P+1)/4096);
    let mut labels=Vec::new();
    let mut roots=HashSet::new();
    for i in 0..1024 {
        let Fp2(u,_)=fp2_pow(g,2*i+1);
        let x=add(u,u);
        assert!(roots.insert(x));
        let d=(0..10).fold(x,|a,_|sub(mul(a,a),2));
        assert_eq!(d,0);
        let y=pow(rhs(x),(P+1)/4);
        if mul(y,y)==rhs(x) {
            assert_ne!(y,0);
            labels.push(Point{x,y});
        }
    }
    let n=labels.len();
    assert_eq!(n,486);
    let mut pairs=Vec::with_capacity(n*n);
    let mut ball=Vec::with_capacity(76_764_348);
    let mut prefix=vec![1u64;n+1];
    for (i,&u) in labels.iter().enumerate() {
        ball.push(u.x);
        for (j,&v) in labels.iter().enumerate().skip(i) {
            for sign in 0..if j==i {1} else {2} {
                let second=if sign==0 {v} else {Point{x:v.x,y:P-v.y}};
                let w=ec_add(Some(u),Some(second)).unwrap();
                assert!(on_curve(w) && !roots.contains(&w.x));
                pairs.push(w.x);
                // Sorted indices k<=i<=j. The sign at i is fixed positive.
                // If k=i, the sign at k is forced and there is no lower-norm copy.
                for k in 0..=i {
                    prefix[k+1]=mul(prefix[k],sub(labels[k].x,w.x));
                }
                assert_ne!(prefix[i+1],0);
                let mut z=inv(prefix[i+1]);
                for k in (0..=i).rev() {
                    let t=labels[k];
                    let ix=mul(z,prefix[k]);
                    z=mul(z,sub(t.x,w.x));
                    for neg in 0..if k==i {1} else {2} {
                        let y=if neg==0 {t.y} else {P-t.y};
                        let slope=mul(sub(y,w.y),ix);
                        let x=sub(mul(slope,slope),add(t.x,w.x));
                        assert_eq!(s3(t.x,w.x,x),0);
                        ball.push(x);
                    }
                }
                assert_eq!(z,1);
            }
        }
    }
    assert_eq!(pairs.len(),n*n);
    assert_eq!(ball.len(),n+n+2*n*(n-1)+4*n*(n-1)*(n-2)/6);
    println!("set,classes,repeated_x,sha256_sorted_u64be");
    emit("pairs",&mut pairs)?;
    ball.extend_from_slice(&pairs);
    emit("ball_without_origin",&mut ball)
}
