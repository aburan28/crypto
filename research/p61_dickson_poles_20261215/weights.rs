// Append to the pinned public field definitions. No point queries or inputs.
// Only the dimensions and hashes of the fixed tables leave memory.
fn digest(xs: &[u64]) -> io::Result<String> {
    use std::process::{Command, Stdio};
    let mut child = Command::new("sha256sum")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .spawn()?;
    {
        let mut out = io::BufWriter::new(child.stdin.take().unwrap());
        for x in xs {
            out.write_all(&x.to_be_bytes())?;
        }
        out.flush()?;
    }
    let h = child.wait_with_output()?;
    assert!(h.status.success());
    Ok(std::str::from_utf8(&h.stdout)
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap()
        .to_owned())
}
fn main() -> io::Result<()> {
    let g = fp2_pow(norm_one_generator(), (P + 1) / 4096);
    let mut xs = vec![];
    let mut roots = HashSet::new();
    for j in 0..1024 {
        let Fp2(u, _) = fp2_pow(g, 2 * j + 1);
        let x = add(u, u);
        assert_ne!(x, 0);
        assert!(roots.insert(x));
        assert_eq!((0..10).fold(x, |v, _| sub(mul(v, v), 2)), 0);
        let s = rhs(x);
        assert_ne!(s, 0);
        if pow(s, (P - 1) / 2) == 1 {
            xs.push(x);
        }
    }
    xs.sort_unstable();
    let b = xs.len();
    assert_eq!(b, 486);
    let mut nodes = Vec::new();
    let mut data = Vec::new();
    let mut prefix = vec![1; b + 1];
    let mut z = 0;
    while nodes.len() < 1 + 7 * (2 * b - 1) {
        for (j, &x) in xs.iter().enumerate() {
            prefix[j + 1] = mul(prefix[j], sub(1, mul(z, x)));
        }
        // All Dickson roots give the degree-1024 reciprocal polynomial.
        let mut e = 1;
        let mut zm = z;
        for _ in 0..10 {
            zm = mul(zm, zm);
            e = sub(mul(e, e), add(zm, zm));
        }
        assert_eq!(e, roots.iter().fold(1, |v, &x| mul(v, sub(1, mul(z, x)))));
        if prefix[b] != 0 {
            nodes.push(z);
            let mut r = inv(prefix[b]);
            let start = data.len();
            data.resize(start + b, 0);
            for j in (0..b).rev() {
                data[start + j] = mul(prefix[j], r);
                let factor = sub(1, mul(z, xs[j]));
                assert_eq!(mul(factor, data[start + j]), 1);
                r = mul(r, factor);
            }
            assert_eq!(r, 1);
        }
        z += 1;
    }
    println!("array,entries,u64_bytes,sha256_be");
    for (label, a) in [("axes", &xs), ("nodes", &nodes), ("weights", &data)] {
        println!("{label},{},{},{}", a.len(), a.len() * 8, digest(a)?);
    }
    assert_eq!(nodes[0], 0);
    println!("skipped,{},0,na", z - nodes.len() as u64);
    Ok(())
}
