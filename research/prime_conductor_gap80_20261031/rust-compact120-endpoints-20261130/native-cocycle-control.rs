// Exhaustive p43/ell3 correctness control only. No timing or general-field claim.
use serde_json::json;
use std::fs::OpenOptions;
use std::io::Write;

const P: u64 = 43;
fn add(a: u64, b: u64) -> u64 {
    (a + b) % P
}
fn sub(a: u64, b: u64) -> u64 {
    (a + P - b) % P
}
fn mul(a: u64, b: u64) -> u64 {
    a * b % P
}
fn inv(a: u64) -> u64 {
    assert_ne!(a, 0);
    let (mut n, mut e, mut v) = (a, P - 2, 1);
    while e != 0 {
        if e & 1 != 0 {
            v = mul(v, n);
        }
        n = mul(n, n);
        e >>= 1;
    }
    assert_eq!(mul(a, v), 1);
    v
}
fn div(a: u64, b: u64) -> u64 {
    mul(a, inv(b))
}
fn f2(a: [u64; 2], b: [u64; 2]) -> [u64; 2] {
    [
        add(mul(a[0], b[0]), mul(2, mul(a[1], b[1]))),
        add(mul(a[0], b[1]), mul(a[1], b[0])),
    ]
}
fn norm(a: [u64; 2]) -> u64 {
    sub(mul(a[0], a[0]), mul(2, mul(a[1], a[1])))
}
fn scale(a: [u64; 2], k: u64) -> [u64; 2] {
    [mul(a[0], k), mul(a[1], k)]
}
type Base = Option<[u64; 2]>;
fn base_add(a: Base, b: Base, coeff: u64) -> Base {
    let (a, b) = match (a, b) {
        (None, p) | (p, None) => return p,
        (Some(a), Some(b)) => (a, b),
    };
    if a[0] == b[0] && add(a[1], b[1]) == 0 {
        return None;
    }
    let slope = if a == b {
        div(add(mul(3, mul(a[0], a[0])), coeff), mul(2, a[1]))
    } else {
        div(sub(b[1], a[1]), sub(b[0], a[0]))
    };
    let x = sub(sub(mul(slope, slope), a[0]), b[0]);
    Some([x, sub(mul(slope, sub(a[0], x)), a[1])])
}
fn base_vec(a: Base) -> Vec<u64> {
    a.map_or_else(|| vec![0], |p| p.to_vec())
}
#[derive(Clone, Debug, PartialEq, Eq)]
enum Compact {
    Origin,
    Finite([u64; 4]),
}
impl Compact {
    fn vec(&self) -> Vec<u64> {
        match self {
            Self::Origin => vec![0],
            Self::Finite(p) => p.to_vec(),
        }
    }
}
struct Context {
    k: [u64; 2],
    tangent: u64,
    intercept: u64,
}
impl Context {
    fn new(k: [u64; 2]) -> Self {
        assert!(k.iter().all(|x| *x < P));
        assert_eq!(
            mul(k[1], k[1]),
            add(add(mul(mul(k[0], k[0]), k[0]), mul(27, k[0])), 36)
        );
        assert_eq!(base_add(base_add(Some(k), Some(k), 27), Some(k), 27), None);
        let tangent = div(add(mul(3, mul(k[0], k[0])), 27), mul(2, k[1]));
        Self {
            k,
            tangent,
            intercept: sub(k[1], mul(tangent, k[0])),
        }
    }
    // Full degree3 root/norm validation is retained; norm alone is insufficient.
    fn decode(&self, row: &[u64]) -> Result<Compact, &'static str> {
        if row == [0] {
            return Ok(Compact::Origin);
        }
        if row.len() != 4 || row.iter().any(|x| *x >= P) {
            return Err("shape/range");
        }
        let (x, c, a, b) = (row[0], row[1], row[2], row[3]);
        if mul(2, mul(c, c)) != add(add(mul(mul(x, x), x), mul(27, x)), 36) {
            return Err("base curve");
        }
        let n = sub(self.k[0], x);
        if n == 0 || norm([a, b]) != n {
            return Err("norm");
        }
        if f2(f2([a, b], [a, b]), [a, b]) != [add(mul(self.tangent, x), self.intercept), sub(0, c)]
        {
            return Err("root");
        }
        Ok(Compact::Finite([x, c, a, b]))
    }
    // Candidate formula; only points from the full decoder enter this operator.
    fn sum(&self, p: &Compact, q: &Compact, counts: &mut [u64; 4]) -> Compact {
        let (p, q) = match (p, q) {
            (Compact::Origin, p) | (p, Compact::Origin) => {
                counts[0] += 1;
                return p.clone();
            }
            (Compact::Finite(p), Compact::Finite(q)) => (p, q),
        };
        if p[0] == q[0] && add(p[1], q[1]) == 0 {
            counts[1] += 1;
            return Compact::Origin;
        }
        let slope = if p[0] == q[0] {
            assert_eq!(p[1], q[1]);
            counts[2] += 1;
            div(add(mul(3, mul(p[0], p[0])), 27), mul(4, p[1]))
        } else {
            counts[3] += 1;
            div(sub(q[1], p[1]), sub(q[0], p[0]))
        };
        let x = sub(sub(mul(2, mul(slope, slope)), p[0]), q[0]);
        let c = sub(mul(slope, sub(p[0], x)), p[1]);
        let h = add(p[1], mul(slope, sub(self.k[0], p[0])));
        let den = mul(sub(self.k[0], p[0]), sub(self.k[0], q[0]));
        let z = scale(f2(f2([p[2], p[3]], [q[2], q[3]]), [self.k[1], h]), inv(den));
        Compact::Finite([x, c, z[0], z[1]])
    }
}
fn run() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 {
        return Err("usage: conductor-native-cocycle-control FIXTURE NEW_OUT_DIR".into());
    }
    let bytes = std::fs::read(&args[1])?;
    let fixtures: Vec<(Vec<u64>, Vec<Vec<u64>>)> = serde_json::from_slice(&bytes)?;
    assert_eq!(fixtures.len(), 4);
    std::fs::create_dir(&args[2])?;
    let out = std::path::Path::new(&args[2]);
    let mut partial = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("rows.partial.jsonl"))?;
    let mut rows = Vec::new();
    let mut negatives = Vec::new();
    let mut branches = [0u64; 4];
    let unit = scale(f2([1, 1], [1, 1]), inv(sub(1, 2)));
    assert_eq!(norm(unit), 1);
    assert_ne!(unit, [1, 0]);
    assert_ne!(f2(f2(unit, unit), unit), [1, 0]);
    for (ci, (k, input)) in fixtures.iter().enumerate() {
        assert_eq!(k.len(), 2);
        assert_eq!(input.len(), 42);
        let ctx = Context::new([k[0], k[1]]);
        let mut sources = vec![None];
        let mut points = vec![Compact::Origin];
        for row in input {
            assert_eq!(row.len(), 6);
            let point = ctx.decode(&row[2..])?;
            assert!(matches!(point, Compact::Finite(_)));
            sources.push(Some([row[0], row[1]]));
            points.push(point);
            let mut bad = row[2..].to_vec();
            let changed = f2([bad[2], bad[3]], unit);
            bad[2] = changed[0];
            bad[3] = changed[1];
            assert_eq!(norm(changed), norm([row[4], row[5]]));
            assert_eq!(ctx.decode(&bad), Err("root"));
            negatives.push(json!([ci, sources.len() - 1, bad]));
        }
        for i in 0..43 {
            for j in 0..43 {
                let sum = base_add(sources[i], sources[j], 22);
                let idx = sources
                    .iter()
                    .position(|p| *p == sum)
                    .ok_or("source group lookup failed")?;
                let actual = ctx.sum(&points[i], &points[j], &mut branches);
                let record = json!([ci, i, j, base_vec(sum), actual.vec()]);
                serde_json::to_writer(&mut partial, &record)?;
                writeln!(partial)?;
                partial.flush()?;
                if actual != points[idx] {
                    return Err(format!(
                        "cocycle mismatch context={ci} i={i} j={j}; actual={:?} expected={:?}",
                        actual, points[idx]
                    )
                    .into());
                }
                ctx.decode(&actual.vec())?;
                rows.push(record);
            }
        }
    }
    std::fs::write(out.join("rows.gpvec"), serde_json::to_string(&rows)? + "\n")?;
    std::fs::write(
        out.join("negative-rows.gpvec"),
        serde_json::to_string(&negatives)? + "\n",
    )?;
    let summary = json!({"schema":"conductor.native-cocycle-small-control/v1","p":43,"ell":3,"contexts":4,"complete_source_group_size":43,"native_pairs":rows.len(),"norm_preserving_wrong_fiber_rejections":negatives.len(),"branches":{"origin":branches[0],"inverse":branches[1],"tangent":branches[2],"chord":branches[3]},"scope":"Exact p43/ell3 finite control; no large-field native implementation or performance claim","independent_GP_replay_pending":true});
    std::fs::write(
        out.join("summary.json"),
        serde_json::to_vec_pretty(&summary)?,
    )?;
    println!("PASS native small cocycle: {} pairs, {} norm-preserving wrong-fiber rejections; independent replay pending",rows.len(),negatives.len());
    Ok(())
}
fn main() {
    if let Err(e) = run() {
        eprintln!("ERROR: {e}");
        std::process::exit(2);
    }
}
