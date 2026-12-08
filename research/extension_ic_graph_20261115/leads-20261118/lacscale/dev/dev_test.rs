/// LACSCALE dev test (not frozen): the column-scaled loop must give the same
/// ResultRow (kernel, certificate, attempts with every step, refusal) as the
/// plain lasmall loop.  `lacscale()` caches its flag per process, so each arm
/// runs in a child process of this test binary.
#[cfg(test)]
mod lacscale_dev_tests {
    use super::*;
    use rand::Rng;
    fn gen(seed: u64, l: u64, n: usize, m: usize, k: usize, empty: Option<usize>) -> Matrix {
        let mut r = StdRng::seed_from_u64(seed);
        let h: Vec<u64> = (0..n).map(|_| r.gen_range(0..l)).collect();
        let mut rows = Vec::new();
        while rows.len() < m {
            let mut cols: Vec<usize> = Vec::new();
            while cols.len() < k.min(n - usize::from(empty.is_some())) {
                let j = r.gen_range(0..n);
                if Some(j) != empty && !cols.contains(&j) {
                    cols.push(j);
                }
            }
            cols.sort_unstable();
            let mut row = Vec::new();
            let mut rhs = 0u64;
            for j in cols {
                let a = match r.gen_range(0..10) {
                    0..=6 => {
                        let s = r.gen_range(1..=3u64.min(l - 1));
                        if r.gen_bool(0.5) { s } else { l - s }
                    }
                    _ => r.gen_range(1..l),
                };
                rhs = (rhs + (a as u128 * h[j] as u128 % l as u128) as u64) % l;
                row.push((j, a));
            }
            let rhs = (l - rhs) % l;
            if rhs != 0 {
                row.push((n, rhs));
            }
            rows.push(row);
        }
        Matrix { modulus: l, columns: n + 1, rows }
    }
    fn cases() -> Vec<Matrix> {
        let mut v = Vec::new();
        let mut s = 1u64;
        for &l in &[101u64, 1009, 65537, 263807419614139553, (1u64 << 61) - 1] {
            for &(n, extra, k) in &[(5usize, 3usize, 2usize), (12, 6, 3), (40, 20, 4), (90, 30, 5), (150, 10, 3)] {
                for empty in [None, Some(n / 2)] {
                    v.push(gen(s, l, n, n + extra, k, empty));
                    s += 1;
                }
            }
        }
        v
    }
    #[test]
    fn dump() {
        if std::env::var("LACSCALE_DUMP").as_deref() != Ok("1") {
            return;
        }
        for (i, m) in cases().iter().enumerate() {
            m.validate().unwrap();
            let r = randomized_lanczos(m, 433 + i as u64, 3).unwrap();
            let mut j = serde_json::to_value(&r).unwrap();
            let counts = j.as_object_mut().unwrap().remove("counts").unwrap();
            println!("CASE\t{i}\t{}\t{}\t{}", m.columns - 1, serde_json::to_string(&j).unwrap(), counts);
        }
    }
    fn run(lacscale: &str) -> Vec<(String, String, String)> {
        let out = std::process::Command::new(std::env::current_exe().unwrap())
            .args(["lacscale_dev_tests::dump", "--nocapture", "--test-threads=1"])
            .env("LACSCALE_DUMP", "1")
            .env("LASMALL", "1")
            .env("LACSCALE", lacscale)
            .output()
            .unwrap();
        assert!(out.status.success());
        String::from_utf8(out.stdout)
            .unwrap()
            .lines()
            .filter_map(|x| x.find("CASE\t").map(|k| &x[k..]))
            .map(|x| {
                let f: Vec<&str> = x.split('\t').collect();
                (f[2].to_string(), f[3].to_string(), f[4].to_string())
            })
            .collect()
    }
    #[test]
    fn lacscale_result_rows_are_identical() {
        if std::env::var("LACSCALE_DUMP").is_ok() {
            return;
        }
        let a = run("0");
        let b = run("1");
        assert_eq!(a.len(), cases().len());
        assert_eq!(a.len(), b.len());
        let (mut kern, mut fail, mut iters, mut pa, mut pb) = (0, 0, 0u64, 0u64, 0u64);
        for ((na, ra, ca), (_, rb, cb)) in a.iter().zip(&b) {
            assert_eq!(ra, rb, "ResultRow differs");
            let r: serde_json::Value = serde_json::from_str(ra).unwrap();
            if r["kernel"].is_null() { fail += 1 } else { kern += 1 }
            let n: u64 = na.parse().unwrap();
            for at in r["attempts"].as_array().unwrap() {
                iters += at["iterations"].as_u64().unwrap() * n;
            }
            let ca: serde_json::Value = serde_json::from_str(ca).unwrap();
            let cb: serde_json::Value = serde_json::from_str(cb).unwrap();
            pa += ca["products"].as_u64().unwrap();
            pb += cb["products"].as_u64().unwrap();
            assert!(cb["products"].as_u64().unwrap() <= ca["products"].as_u64().unwrap() + 6 * n * 3);
        }
        eprintln!("LACSCALE_DEV cases={} kernel={kern} no_kernel={fail} sum_iters_x_n={iters} products_plain={pa} products_lacscale={pb}", a.len());
        assert!(kern > 0 && fail > 0);
    }
}
