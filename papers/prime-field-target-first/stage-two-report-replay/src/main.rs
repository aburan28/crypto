use num_bigint::BigInt;
use num_traits::{One, Signed, Zero};
use std::{
    collections::{BTreeMap, BTreeSet},
    env, fs, process,
};

type Matrix = Vec<Vec<BigInt>>;

fn fail(s: impl AsRef<str>) -> ! {
    eprintln!("FAIL: {}", s.as_ref());
    process::exit(1)
}

fn field<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    let p = line.find(key)? + key.len();
    let rest = &line[p..];
    Some(&rest[..rest.find(' ').unwrap_or(rest.len())])
}

fn bracket_after(line: &str, key: &str) -> Result<String, String> {
    let start = line.find(key).ok_or_else(|| format!("missing {key}"))? + key.len();
    let bytes = line.as_bytes();
    if bytes.get(start) != Some(&b'[') {
        return Err(format!("{key} not followed by ["));
    }
    let mut depth = 0i32;
    for i in start..bytes.len() {
        match bytes[i] {
            b'[' => depth += 1,
            b']' => {
                depth -= 1;
                if depth == 0 {
                    return Ok(line[start..=i].to_string());
                }
            }
            _ => {}
        }
    }
    Err(format!("unterminated {key}"))
}

fn matrix(s: &str) -> Result<Matrix, String> {
    struct P<'a> {
        b: &'a [u8],
        i: usize,
    }
    impl<'a> P<'a> {
        fn ws(&mut self) {
            while self.i < self.b.len() && self.b[self.i].is_ascii_whitespace() {
                self.i += 1
            }
        }
        fn take(&mut self, c: u8) -> Result<(), String> {
            self.ws();
            if self.b.get(self.i) == Some(&c) {
                self.i += 1;
                Ok(())
            } else {
                Err(format!("expected {:?} at {}", c as char, self.i))
            }
        }
        fn int(&mut self) -> Result<BigInt, String> {
            self.ws();
            let start = self.i;
            if self.b.get(self.i) == Some(&b'-') {
                self.i += 1
            }
            let digits = self.i;
            while self.i < self.b.len() && self.b[self.i].is_ascii_digit() {
                self.i += 1
            }
            if self.i == digits {
                return Err(format!("expected digits at {digits}"));
            }
            std::str::from_utf8(&self.b[start..self.i])
                .unwrap()
                .parse()
                .map_err(|_| "bad integer".into())
        }
        fn row(&mut self) -> Result<Vec<BigInt>, String> {
            self.take(b'[')?;
            let mut v = vec![self.int()?];
            loop {
                self.ws();
                match self.b.get(self.i) {
                    Some(b',') => {
                        self.i += 1;
                        v.push(self.int()?)
                    }
                    Some(b']') => {
                        self.i += 1;
                        return Ok(v);
                    }
                    _ => return Err(format!("expected comma or ] at {}", self.i)),
                }
            }
        }
        fn mat(&mut self) -> Result<Matrix, String> {
            self.take(b'[')?;
            let mut v = vec![self.row()?];
            loop {
                self.ws();
                match self.b.get(self.i) {
                    Some(b',') => {
                        self.i += 1;
                        v.push(self.row()?)
                    }
                    Some(b']') => {
                        self.i += 1;
                        self.ws();
                        if self.i != self.b.len() {
                            return Err(format!("trailing matrix syntax at {}", self.i));
                        }
                        return Ok(v);
                    }
                    _ => return Err(format!("expected comma or ] at {}", self.i)),
                }
            }
        }
    }
    P {
        b: s.as_bytes(),
        i: 0,
    }
    .mat()
}

fn square(m: &Matrix) -> Result<usize, String> {
    let n = m.len();
    if n != 25 || m.iter().any(|r| r.len() != n) {
        Err(format!("expected 25x25, got {} rows", n))
    } else {
        Ok(n)
    }
}

fn mul(a: &Matrix, b: &Matrix) -> Matrix {
    let n = a.len();
    let mut c = vec![vec![BigInt::zero(); n]; n];
    for i in 0..n {
        for k in 0..n {
            if !a[i][k].is_zero() {
                for j in 0..n {
                    c[i][j] += &a[i][k] * &b[k][j];
                }
            }
        }
    }
    c
}

fn det_bareiss(a: &Matrix) -> Result<BigInt, String> {
    let n = a.len();
    let mut m = a.clone();
    let mut sign = BigInt::one();
    let mut prev = BigInt::one();
    for k in 0..n - 1 {
        let pivot = (k..n).find(|&i| !m[i][k].is_zero());
        let Some(p) = pivot else {
            return Ok(BigInt::zero());
        };
        if p != k {
            m.swap(p, k);
            sign = -sign;
        }
        let pk = m[k][k].clone();
        for i in k + 1..n {
            for j in k + 1..n {
                let num = &m[i][j] * &pk - &m[i][k] * &m[k][j];
                let rem = &num % &prev;
                if !rem.is_zero() {
                    return Err(format!("non-exact Bareiss division at ({i},{j}), step {k}"));
                }
                m[i][j] = num / &prev;
            }
            m[i][k] = BigInt::zero();
        }
        prev = pk;
    }
    Ok(sign * &m[n - 1][n - 1])
}

fn key(line: &str) -> Result<(u64, u64, u64), String> {
    Ok((
        field(line, "field=")
            .ok_or("field")?
            .parse()
            .map_err(|_| "field")?,
        field(line, "H=").ok_or("H")?.parse().map_err(|_| "H")?,
        field(line, "target=")
            .ok_or("target")?
            .parse()
            .map_err(|_| "target")?,
    ))
}
fn required<'a>(line: &'a str, k: &str) -> Result<&'a str, String> {
    field(line, k).ok_or_else(|| format!("missing {k}"))
}
fn boolean(line: &str, k: &str) -> Result<bool, String> {
    match required(line, k)? {
        "true" => Ok(true),
        "false" => Ok(false),
        x => Err(format!("bad {k}{x}")),
    }
}
fn validate_lattice(line: &str) -> Result<(), String> {
    let b = matrix(&bracket_after(line, "input=")?)?;
    let r = matrix(&bracket_after(line, "reduced=")?)?;
    let u_text = bracket_after(line, "transformation=")?;
    if !line.ends_with(&u_text) {
        return Err("trailing junk after transformation matrix".into());
    }
    let u = matrix(&u_text)?;
    square(&b)?;
    square(&r)?;
    square(&u)?;
    if mul(&u, &b) != r {
        return Err("transformation * input != reduced".into());
    }
    let d = det_bareiss(&u)?;
    if d.abs() != BigInt::one() {
        return Err(format!("det(transform)={d}, not +/-1"));
    }
    Ok(())
}

fn main() {
    let mut partial = false;
    let mut path = None;
    for a in env::args().skip(1) {
        if a == "--partial" {
            partial = true
        } else if path.replace(a).is_some() {
            fail("usage: replay [--partial] REPORT")
        }
    }
    let path = path.unwrap_or_else(|| fail("usage: replay [--partial] REPORT"));
    let text = fs::read_to_string(&path).unwrap_or_else(|e| fail(e.to_string()));
    let mut cases = 0usize;
    let mut lattices = 0usize;
    let mut lll_complete = 0usize;
    let mut finite = 0usize;
    let mut truth_misses = 0usize;
    let mut caps = 0usize;
    let mut summary = None;
    let mut seen_cases = BTreeSet::new();
    let mut seen_lattices = BTreeSet::new();
    let mut pending = None;
    let mut orders = BTreeMap::new();
    let expected_fixtures = [(101u64, 83u64), (509, 479), (1009, 1069)];
    let mut fixture_index = 0usize;
    let mut fixture_progress: BTreeMap<u64, usize> = BTreeMap::new();
    let mut counts: BTreeMap<&str, usize> = [
        "nonempty_truth",
        "recovery_cases",
        "finite_witness_cases",
        "partial_lll_cases",
        "partial_pair_search_cases",
        "pair_cap_without_witness_cases",
        "status_no_certified",
        "status_too_few",
        "status_no_finite_witness",
        "status_exhausted_grid",
        "status_extracted",
    ]
    .into_iter()
    .map(|k| (k, 0))
    .collect();
    for (ln, line) in text.lines().enumerate() {
        if line.starts_with("fixture ") {
            if pending.is_some()
                || (fixture_index > 0
                    && fixture_progress.get(&expected_fixtures[fixture_index - 1].0) != Some(&16))
            {
                fail("new fixture before the preceding fixture completed its 16 cases")
            }
            let f: u64 = field(line, "field=")
                .unwrap_or("")
                .parse()
                .unwrap_or_else(|_| fail("bad fixture field"));
            let n: u64 = field(line, "order=")
                .unwrap_or("")
                .parse()
                .unwrap_or_else(|_| fail("bad fixture order"));
            if fixture_index >= expected_fixtures.len()
                || (f, n) != expected_fixtures[fixture_index]
            {
                fail(format!("unexpected fixture #{fixture_index}: ({f},{n})"))
            }
            fixture_index += 1;
            if orders.insert(f, n).is_some() {
                fail("duplicate fixture")
            }
        }
        if line.starts_with("case ") {
            let k =
                key(line).unwrap_or_else(|e| fail(format!("line {} bad case key: {e}", ln + 1)));
            if fixture_index == 0 || expected_fixtures[fixture_index - 1].0 != k.0 {
                fail("case does not belong to the current frozen fixture")
            }
            if !seen_cases.insert(k) {
                fail(format!("duplicate case {k:?}"))
            }
            if pending.is_some() {
                fail("case encountered before preceding lattice")
            };
            let n = *orders
                .get(&k.0)
                .unwrap_or_else(|| fail(format!("case before fixture {k:?}")));
            let pos = fixture_progress.entry(k.0).or_default();
            let expected = (k.0, (*pos / 8 + 1) as u64, ((*pos % 8 + 1) as u64) * n / 9);
            if k != expected || *pos >= 16 {
                fail(format!(
                    "case outside frozen prefix: got {k:?}, expected {expected:?}"
                ))
            }
            *pos += 1;
            pending = Some(k);
            cases += 1;
            let truth_n: usize = required(line, "truth_relations=")
                .and_then(|x| x.parse().map_err(|_| "bad truth_relations".into()))
                .unwrap_or_else(|e| fail(e));
            let recovered_n: usize = required(line, "recovered_relations=")
                .and_then(|x| x.parse().map_err(|_| "bad recovered_relations".into()))
                .unwrap_or_else(|e| fail(e));
            let truth = truth_n > 0;
            let recovered = recovered_n > 0;
            if truth && !recovered {
                truth_misses += 1
            }
            let lll = boolean(line, "lll_complete=").unwrap_or_else(|e| fail(e));
            let pair_complete = boolean(line, "pair_search_complete=").unwrap_or_else(|e| fail(e));
            let _reduced = boolean(line, "lll_reduced=").unwrap_or_else(|e| fail(e));
            let status = required(line, "status=").unwrap_or_else(|e| fail(e));
            if ![
                "NoCertifiedPolynomial",
                "TooFewCertificates",
                "NoFinitePairWitnessFound",
                "ExhaustedBoundedGrid",
                "ExtractedRelation",
            ]
            .contains(&status)
            {
                fail(format!("bad status {status}"))
            }
            if truth {
                *counts.get_mut("nonempty_truth").unwrap() += 1
            }
            if recovered {
                *counts.get_mut("recovery_cases").unwrap() += 1
            }
            if lll {
                lll_complete += 1
            } else {
                *counts.get_mut("partial_lll_cases").unwrap() += 1
            }
            if !pair_complete {
                *counts.get_mut("partial_pair_search_cases").unwrap() += 1
            }
            if line.contains("finite_pair=Some(") {
                finite += 1;
                *counts.get_mut("finite_witness_cases").unwrap() += 1
            }
            if !pair_complete && !line.contains("finite_pair=Some(") {
                caps += 1;
                *counts.get_mut("pair_cap_without_witness_cases").unwrap() += 1
            }
            for (needle, key) in [
                ("status=NoCertifiedPolynomial", "status_no_certified"),
                ("status=TooFewCertificates", "status_too_few"),
                (
                    "status=NoFinitePairWitnessFound",
                    "status_no_finite_witness",
                ),
                ("status=ExhaustedBoundedGrid", "status_exhausted_grid"),
                ("status=ExtractedRelation", "status_extracted"),
            ] {
                if line.contains(needle) {
                    *counts.get_mut(key).unwrap() += 1
                }
            }
        }
        if line.starts_with("summary ") {
            if summary.is_some() {
                fail("duplicate summary line")
            }
            summary = Some(line.to_string())
        }
        if line.starts_with("lattice ") {
            let k =
                key(line).unwrap_or_else(|e| fail(format!("line {} bad lattice key: {e}", ln + 1)));
            if pending != Some(k) {
                fail(format!(
                    "lattice key {k:?} does not match pending {pending:?}"
                ))
            }
            if !seen_lattices.insert(k) {
                fail(format!("duplicate lattice {k:?}"))
            }
            validate_lattice(line).unwrap_or_else(|e| fail(format!("line {}: {e}", ln + 1)));
            pending = None;
            lattices += 1;
        }
    }
    if lattices != cases && !(partial && pending.is_some() && lattices + 1 == cases) {
        fail(format!("cases={cases}, lattice records={lattices}"))
    }
    if !partial {
        if cases != 48 {
            fail(format!("complete mode requires 48 cases, found {cases}"))
        }
        if fixture_index != 3
            || orders.len() != 3
            || fixture_progress.len() != 3
            || fixture_progress.values().any(|&n| n != 16)
        {
            fail("complete mode requires three fixtures with 16 ordered cases each")
        }
        let s = summary
            .as_ref()
            .unwrap_or_else(|| fail("complete mode requires summary line"));
        if field(s, "cases=") != Some("48") {
            fail("summary cases is not 48")
        }
        for (key, value) in &counts {
            let token = format!("{key}=");
            let got = field(s, &token)
                .and_then(|x| x.parse::<usize>().ok())
                .unwrap_or_else(|| fail(format!("missing/bad summary {key}")));
            if got != *value {
                fail(format!(
                    "summary {key}={got}, independently counted {value}"
                ))
            }
        }
    }
    println!("PASS mode={} cases={} lattices={} lll_complete={} finite_pairs={} truth_misses={} pair_caps={} summary={}",if partial{"partial"}else{"complete"},cases,lattices,lll_complete,finite,truth_misses,caps,summary.is_some());
}

#[cfg(test)]
mod tests {
    use super::*;
    fn eye() -> Matrix {
        let mut m = vec![vec![BigInt::zero(); 25]; 25];
        for (i, row) in m.iter_mut().enumerate() {
            row[i] = BigInt::one()
        }
        m
    }
    fn fmt(m: &Matrix) -> String {
        format!(
            "{:?}",
            m.iter()
                .map(|r| r.iter().map(ToString::to_string).collect::<Vec<_>>())
                .collect::<Vec<_>>()
        )
        .replace('"', "")
    }
    fn line(b: &Matrix, r: &Matrix, u: &Matrix) -> String {
        format!(
            "lattice field=101 H=1 target=9 input={} reduced={} transformation={}",
            fmt(b),
            fmt(r),
            fmt(u)
        )
    }
    #[test]
    fn rejects_tampered_report() {
        let b = eye();
        let u = eye();
        let mut r = mul(&u, &b);
        r[3][7] += 1;
        assert!(validate_lattice(&line(&b, &r, &u))
            .unwrap_err()
            .contains("!="))
    }
    #[test]
    fn rejects_singular_report() {
        let b = eye();
        let mut u = eye();
        u[1] = u[0].clone();
        let r = mul(&u, &b);
        assert!(validate_lattice(&line(&b, &r, &u))
            .unwrap_err()
            .contains("not +/-1"))
    }
    #[test]
    fn accepts_swap_and_negative_pivot() {
        let b = eye();
        let mut u = eye();
        u.swap(0, 1);
        u[2][2] = -BigInt::one();
        u[3][2] = BigInt::from(7);
        let r = mul(&u, &b);
        validate_lattice(&line(&b, &r, &u)).unwrap();
        assert_eq!(det_bareiss(&u).unwrap().abs(), BigInt::one())
    }
    #[test]
    fn rejects_matrix_junk() {
        assert!(matrix("[[1x]]").is_err());
        assert!(matrix("[[1-2]]").is_err());
        assert!(matrix("[[1,,2]]").is_err());
        assert!(matrix("[[1,2]").is_err());
        assert!(matrix("[[1,2]],").is_err());
    }
}
