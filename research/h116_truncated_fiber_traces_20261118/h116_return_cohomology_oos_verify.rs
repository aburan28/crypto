use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::Path;

const PROTOCOL: &str = "H116-CHIRAL-FROBENIUS-RETURN-COHOMOLOGY-OOS-007";
const COHORT_SHA256: &str = "29e2fd5596ce3ed8e93933161e05b92229cd3065a892bc8ee59d6265f6fa2d99";
const OOS_SHA256: &str = "bf89357661d122371585a008cede2c521063d238292ff5c6defd1f33d526134d";

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Point {
    O,
    A(u64, u64),
}

#[derive(Clone, Copy)]
struct Curve {
    p: u64,
    a: u64,
    b: u64,
}

impl Curve {
    fn inv(self, value: u64) -> Result<u64, String> {
        if value == 0 {
            return Err("zero denominator".to_string());
        }
        let mut base = value;
        let mut exponent = self.p - 2;
        let mut out = 1_u64;
        while exponent != 0 {
            if exponent & 1 != 0 {
                out = ((out as u128 * base as u128) % self.p as u128) as u64;
            }
            base = ((base as u128 * base as u128) % self.p as u128) as u64;
            exponent >>= 1;
        }
        Ok(out)
    }

    fn add(self, left: Point, right: Point) -> Result<Point, String> {
        let (Point::A(x1, y1), Point::A(x2, y2)) = (left, right) else {
            return Ok(if left == Point::O { right } else { left });
        };
        if x1 == x2 && (y1 + y2) % self.p == 0 {
            return Ok(Point::O);
        }
        let slope = if left == right {
            let numerator =
                ((3_u128 * x1 as u128 * x1 as u128 + self.a as u128) % self.p as u128) as u64;
            let denominator = 2 * y1 % self.p;
            (numerator as u128 * self.inv(denominator)? as u128 % self.p as u128) as u64
        } else {
            let numerator = (y2 + self.p - y1) % self.p;
            let denominator = (x2 + self.p - x1) % self.p;
            (numerator as u128 * self.inv(denominator)? as u128 % self.p as u128) as u64
        };
        let x3 = (slope as u128 * slope as u128 + 2 * self.p as u128 - x1 as u128 - x2 as u128)
            % self.p as u128;
        let y3 = (slope as u128 * ((x1 + self.p - x3 as u64) % self.p) as u128 + self.p as u128
            - y1 as u128)
            % self.p as u128;
        Ok(Point::A(x3 as u64, y3 as u64))
    }

    fn repeated(self, count: u64, point: Point, steps: &mut u64) -> Result<Point, String> {
        let mut out = Point::O;
        for _ in 0..count {
            out = self.add(out, point)?;
            *steps += 1;
        }
        Ok(out)
    }

    fn points(self) -> Vec<Point> {
        let mut out = vec![Point::O];
        for x in 0..self.p {
            let rhs = ((x as u128 * x as u128 % self.p as u128) * x as u128
                + self.a as u128 * x as u128
                + self.b as u128)
                % self.p as u128;
            for y in 0..self.p {
                if y as u128 * y as u128 % self.p as u128 == rhs {
                    out.push(Point::A(x, y));
                }
            }
        }
        out
    }
}

#[derive(Clone)]
struct LevelRow {
    slug: String,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    generator: Point,
    level: u32,
    m: u64,
    inverse: u64,
    cells: usize,
    zero_classes: usize,
    unique_preimages: usize,
    decoder_zero_matches: usize,
    decoder_one_matches: usize,
    coordinate_digest: String,
}

#[derive(Clone)]
struct Probe {
    p: u64,
    a: u64,
    b: u64,
    q: Point,
    level: u32,
    preimages: usize,
    class: String,
}

struct Parsed {
    verdict: String,
    candidate_numbers: BTreeMap<String, u64>,
    rows: Vec<LevelRow>,
    control_numbers: BTreeMap<String, u64>,
    probes: Vec<Probe>,
    histogram: BTreeMap<(u64, u32, usize), usize>,
    class23_fixed: usize,
    class27_fixed: usize,
}

struct Parser<'a> {
    bytes: &'a [u8],
    at: usize,
}

impl<'a> Parser<'a> {
    fn new(text: &'a str) -> Self {
        Self {
            bytes: text.as_bytes(),
            at: 0,
        }
    }
    fn whitespace(&mut self) {
        while self.at < self.bytes.len() && self.bytes[self.at].is_ascii_whitespace() {
            self.at += 1;
        }
    }
    fn take(&mut self, token: &str) -> Result<(), String> {
        self.whitespace();
        if self.bytes.get(self.at..self.at + token.len()) == Some(token.as_bytes()) {
            self.at += token.len();
            Ok(())
        } else {
            Err(format!("expected {token:?} at byte {}", self.at))
        }
    }
    fn string(&mut self) -> Result<String, String> {
        self.whitespace();
        self.take("\"")?;
        let start = self.at;
        while self.at < self.bytes.len() && self.bytes[self.at] != b'"' {
            if self.bytes[self.at] == b'\\' {
                return Err("escaped strings are not admitted".to_string());
            }
            self.at += 1;
        }
        let out = std::str::from_utf8(&self.bytes[start..self.at])
            .map_err(|error| error.to_string())?
            .to_string();
        self.take("\"")?;
        Ok(out)
    }
    fn key(&mut self, expected: &str) -> Result<(), String> {
        if self.string()? != expected {
            return Err(format!("expected key {expected}"));
        }
        self.take(":")
    }
    fn number(&mut self) -> Result<u64, String> {
        self.whitespace();
        let start = self.at;
        while self.at < self.bytes.len() && self.bytes[self.at].is_ascii_digit() {
            self.at += 1;
        }
        if start == self.at {
            return Err(format!("expected number at byte {}", self.at));
        }
        std::str::from_utf8(&self.bytes[start..self.at])
            .map_err(|error| error.to_string())?
            .parse::<u64>()
            .map_err(|error| error.to_string())
    }
    fn object_numbers(&mut self) -> Result<BTreeMap<String, u64>, String> {
        let mut out = BTreeMap::new();
        self.take("{")?;
        loop {
            self.whitespace();
            if self.bytes.get(self.at) == Some(&b'}') {
                self.at += 1;
                break;
            }
            let key = self.string()?;
            self.take(":")?;
            let value = self.number()?;
            if out.insert(key, value).is_some() {
                return Err("duplicate numeric object key".to_string());
            }
            self.whitespace();
            if self.bytes.get(self.at) == Some(&b',') {
                self.at += 1;
            } else {
                self.take("}")?;
                break;
            }
        }
        Ok(out)
    }
    fn point_string(&mut self) -> Result<Point, String> {
        let value = self.string()?;
        if value == "O" {
            return Ok(Point::O);
        }
        let (x, y) = value.split_once(',').ok_or("invalid point string")?;
        Ok(Point::A(
            x.parse().map_err(|_| "bad point x")?,
            y.parse().map_err(|_| "bad point y")?,
        ))
    }
    fn generator(&mut self) -> Result<Point, String> {
        self.take("[")?;
        let x = self.number()?;
        self.take(",")?;
        let y = self.number()?;
        self.take("]")?;
        Ok(Point::A(x, y))
    }
    fn rows(&mut self) -> Result<Vec<LevelRow>, String> {
        let mut rows = Vec::new();
        self.take("[")?;
        loop {
            self.whitespace();
            if self.bytes.get(self.at) == Some(&b']') {
                self.at += 1;
                break;
            }
            self.take("{")?;
            self.key("slug")?;
            let slug = self.string()?;
            self.take(",")?;
            self.key("p")?;
            let p = self.number()?;
            self.take(",")?;
            self.key("a")?;
            let a = self.number()?;
            self.take(",")?;
            self.key("b")?;
            let b = self.number()?;
            self.take(",")?;
            self.key("r")?;
            let r = self.number()?;
            self.take(",")?;
            self.key("generator")?;
            let generator = self.generator()?;
            self.take(",")?;
            self.key("level")?;
            let level = u32::try_from(self.number()?).map_err(|_| "level overflow")?;
            self.take(",")?;
            self.key("m")?;
            let m = self.number()?;
            self.take(",")?;
            self.key("inverse")?;
            let inverse = self.number()?;
            self.take(",")?;
            self.key("cells")?;
            let cells = usize::try_from(self.number()?).map_err(|_| "cells overflow")?;
            self.take(",")?;
            self.key("zero_classes")?;
            let zero_classes = usize::try_from(self.number()?).map_err(|_| "zero overflow")?;
            self.take(",")?;
            self.key("unique_preimages")?;
            let unique_preimages =
                usize::try_from(self.number()?).map_err(|_| "unique overflow")?;
            self.take(",")?;
            self.key("decoder_zero_matches")?;
            let decoder_zero_matches =
                usize::try_from(self.number()?).map_err(|_| "matches overflow")?;
            self.take(",")?;
            self.key("decoder_one_matches")?;
            let decoder_one_matches =
                usize::try_from(self.number()?).map_err(|_| "matches overflow")?;
            self.take(",")?;
            self.key("coordinate_digest")?;
            let coordinate_digest = self.string()?;
            self.take("}")?;
            rows.push(LevelRow {
                slug,
                p,
                a,
                b,
                r,
                generator,
                level,
                m,
                inverse,
                cells,
                zero_classes,
                unique_preimages,
                decoder_zero_matches,
                decoder_one_matches,
                coordinate_digest,
            });
            self.whitespace();
            if self.bytes.get(self.at) == Some(&b',') {
                self.at += 1;
            } else {
                self.take("]")?;
                break;
            }
        }
        Ok(rows)
    }
    fn probes(&mut self) -> Result<Vec<Probe>, String> {
        let mut out = Vec::new();
        self.take("[")?;
        loop {
            self.whitespace();
            if self.bytes.get(self.at) == Some(&b']') {
                self.at += 1;
                break;
            }
            self.take("{")?;
            self.key("p")?;
            let p = self.number()?;
            self.take(",")?;
            self.key("a")?;
            let a = self.number()?;
            self.take(",")?;
            self.key("b")?;
            let b = self.number()?;
            self.take(",")?;
            self.key("q")?;
            let q = self.point_string()?;
            self.take(",")?;
            self.key("level")?;
            let level = u32::try_from(self.number()?).map_err(|_| "level overflow")?;
            self.take(",")?;
            self.key("preimages")?;
            let preimages = usize::try_from(self.number()?).map_err(|_| "preimages overflow")?;
            self.take(",")?;
            self.key("class")?;
            let class = self.string()?;
            self.take("}")?;
            out.push(Probe {
                p,
                a,
                b,
                q,
                level,
                preimages,
                class,
            });
            self.whitespace();
            if self.bytes.get(self.at) == Some(&b',') {
                self.at += 1;
            } else {
                self.take("]")?;
                break;
            }
        }
        Ok(out)
    }
    fn histogram(&mut self) -> Result<BTreeMap<(u64, u32, usize), usize>, String> {
        let mut out = BTreeMap::new();
        self.take("[")?;
        loop {
            self.whitespace();
            if self.bytes.get(self.at) == Some(&b']') {
                self.at += 1;
                break;
            }
            self.take("{")?;
            self.key("p")?;
            let p = self.number()?;
            self.take(",")?;
            self.key("level")?;
            let level = u32::try_from(self.number()?).map_err(|_| "level overflow")?;
            self.take(",")?;
            self.key("preimages")?;
            let preimages = usize::try_from(self.number()?).map_err(|_| "preimages overflow")?;
            self.take(",")?;
            self.key("cells")?;
            let cells = usize::try_from(self.number()?).map_err(|_| "cells overflow")?;
            self.take("}")?;
            if out.insert((p, level, preimages), cells).is_some() {
                return Err("duplicate histogram row".to_string());
            }
            self.whitespace();
            if self.bytes.get(self.at) == Some(&b',') {
                self.at += 1;
            } else {
                self.take("]")?;
                break;
            }
        }
        Ok(out)
    }
    fn skip_balanced(&mut self) -> Result<(), String> {
        self.whitespace();
        if self.bytes.get(self.at) != Some(&b'{') {
            return Err("expected skipped object".to_string());
        }
        let mut depth = 0_i32;
        let mut string = false;
        while self.at < self.bytes.len() {
            let byte = self.bytes[self.at];
            self.at += 1;
            if byte == b'"' {
                string = !string;
            } else if !string {
                if byte == b'{' {
                    depth += 1;
                } else if byte == b'}' {
                    depth -= 1;
                    if depth == 0 {
                        return Ok(());
                    }
                }
            }
        }
        Err("unterminated skipped object".to_string())
    }
}

fn parse(text: &str) -> Result<Parsed, String> {
    let mut p = Parser::new(text);
    p.take("{")?;
    p.key("schema")?;
    if p.string()? != "h116-return-cohomology-oos/v1" {
        return Err("schema mismatch".to_string());
    }
    p.take(",")?;
    p.key("protocol_id")?;
    if p.string()? != PROTOCOL {
        return Err("protocol mismatch".to_string());
    }
    p.take(",")?;
    p.key("cohort_sha256")?;
    if p.string()? != COHORT_SHA256 {
        return Err("cohort binding mismatch".to_string());
    }
    p.take(",")?;
    p.key("formal_scalar_oos_sha256")?;
    if p.string()? != OOS_SHA256 {
        return Err("OOS binding mismatch".to_string());
    }
    p.take(",")?;
    p.key("verdict")?;
    let verdict = p.string()?;
    p.take(",")?;
    p.key("candidate")?;
    let candidate_numbers = p.object_numbers()?;
    p.take(",")?;
    p.key("curve_levels")?;
    let rows = p.rows()?;
    p.take(",")?;
    p.key("even_order_control")?;
    p.take("{")?;
    let mut control_numbers = BTreeMap::new();
    for key in [
        "primes",
        "models",
        "cells",
        "zero_classes",
        "nonzero_classes",
    ] {
        p.key(key)?;
        control_numbers.insert(key.to_string(), p.number()?);
        p.take(",")?;
    }
    p.key("probes")?;
    let probes = p.probes()?;
    p.take(",")?;
    p.key("histogram")?;
    let histogram = p.histogram()?;
    p.take("}")?;
    p.take(",")?;
    p.key("affine_control")?;
    p.take("{")?;
    p.key("class23_fixed_points")?;
    let class23_fixed = usize::try_from(p.number()?).map_err(|_| "fixed overflow")?;
    p.take(",")?;
    p.key("class27_fixed_points")?;
    let class27_fixed = usize::try_from(p.number()?).map_err(|_| "fixed overflow")?;
    p.take("}")?;
    p.take(",")?;
    p.key("cost")?;
    p.skip_balanced()?;
    p.take("}")?;
    p.whitespace();
    if p.at != p.bytes.len() {
        return Err("trailing bytes".to_string());
    }
    Ok(Parsed {
        verdict,
        candidate_numbers,
        rows,
        control_numbers,
        probes,
        histogram,
        class23_fixed,
        class27_fixed,
    })
}

fn point_text(point: Point) -> String {
    match point {
        Point::O => "O".to_string(),
        Point::A(x, y) => format!("{x},{y}"),
    }
}

fn sha256_hex(bytes: &[u8]) -> String {
    // Separately structured SHA-256 implementation used only by the verifier.
    const K: [u32; 64] = [
        0x428a2f98, 0x71374491, 0xb5c0fbcf, 0xe9b5dba5, 0x3956c25b, 0x59f111f1, 0x923f82a4,
        0xab1c5ed5, 0xd807aa98, 0x12835b01, 0x243185be, 0x550c7dc3, 0x72be5d74, 0x80deb1fe,
        0x9bdc06a7, 0xc19bf174, 0xe49b69c1, 0xefbe4786, 0x0fc19dc6, 0x240ca1cc, 0x2de92c6f,
        0x4a7484aa, 0x5cb0a9dc, 0x76f988da, 0x983e5152, 0xa831c66d, 0xb00327c8, 0xbf597fc7,
        0xc6e00bf3, 0xd5a79147, 0x06ca6351, 0x14292967, 0x27b70a85, 0x2e1b2138, 0x4d2c6dfc,
        0x53380d13, 0x650a7354, 0x766a0abb, 0x81c2c92e, 0x92722c85, 0xa2bfe8a1, 0xa81a664b,
        0xc24b8b70, 0xc76c51a3, 0xd192e819, 0xd6990624, 0xf40e3585, 0x106aa070, 0x19a4c116,
        0x1e376c08, 0x2748774c, 0x34b0bcb5, 0x391c0cb3, 0x4ed8aa4a, 0x5b9cca4f, 0x682e6ff3,
        0x748f82ee, 0x78a5636f, 0x84c87814, 0x8cc70208, 0x90befffa, 0xa4506ceb, 0xbef9a3f7,
        0xc67178f2,
    ];
    let bit_len = (bytes.len() as u64) * 8;
    let mut data = bytes.to_vec();
    data.push(0x80);
    while data.len() % 64 != 56 {
        data.push(0);
    }
    data.extend_from_slice(&bit_len.to_be_bytes());
    let mut h = [
        0x6a09e667_u32,
        0xbb67ae85,
        0x3c6ef372,
        0xa54ff53a,
        0x510e527f,
        0x9b05688c,
        0x1f83d9ab,
        0x5be0cd19,
    ];
    for chunk in data.chunks_exact(64) {
        let mut w = [0_u32; 64];
        for (i, word) in chunk.chunks_exact(4).enumerate() {
            w[i] = u32::from_be_bytes([word[0], word[1], word[2], word[3]]);
        }
        for i in 16..64 {
            let s0 = w[i - 15].rotate_right(7) ^ w[i - 15].rotate_right(18) ^ (w[i - 15] >> 3);
            let s1 = w[i - 2].rotate_right(17) ^ w[i - 2].rotate_right(19) ^ (w[i - 2] >> 10);
            w[i] = w[i - 16]
                .wrapping_add(s0)
                .wrapping_add(w[i - 7])
                .wrapping_add(s1);
        }
        let (mut a, mut b, mut c, mut d, mut e, mut f, mut g, mut hh) =
            (h[0], h[1], h[2], h[3], h[4], h[5], h[6], h[7]);
        for i in 0..64 {
            let s1 = e.rotate_right(6) ^ e.rotate_right(11) ^ e.rotate_right(25);
            let ch = (e & f) ^ (!e & g);
            let t1 = hh
                .wrapping_add(s1)
                .wrapping_add(ch)
                .wrapping_add(K[i])
                .wrapping_add(w[i]);
            let s0 = a.rotate_right(2) ^ a.rotate_right(13) ^ a.rotate_right(22);
            let maj = (a & b) ^ (a & c) ^ (b & c);
            let t2 = s0.wrapping_add(maj);
            hh = g;
            g = f;
            f = e;
            e = d.wrapping_add(t1);
            d = c;
            c = b;
            b = a;
            a = t1.wrapping_add(t2);
        }
        for (i, value) in [a, b, c, d, e, f, g, hh].iter().enumerate() {
            h[i] = h[i].wrapping_add(*value);
        }
    }
    h.iter()
        .flat_map(|word| word.to_be_bytes())
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

fn affine_fixed(matrix: [[u64; 2]; 2], translation: [u64; 2]) -> usize {
    let mut count = 0;
    for x in 0..4 {
        for y in 0..4 {
            count += usize::from(
                [
                    (matrix[0][0] * x + matrix[0][1] * y + translation[0]) % 4,
                    (matrix[1][0] * x + matrix[1][1] * y + translation[1]) % 4,
                ] == [x, y],
            );
        }
    }
    count
}

fn verify(parsed: &Parsed) -> Result<u64, String> {
    if parsed.verdict != "RATIONAL_SUBGROUP_RETURN_CLASS_TRIVIAL" {
        return Err("verdict mismatch".to_string());
    }
    let expected = [
        ("curves", 4),
        ("targets", 1394),
        ("levels", 8),
        ("cells", 11152),
        ("zero_classes", 11152),
        ("unique_preimages", 11152),
        ("decoder_zero_matches", 5576),
        ("decoder_one_matches", 5576),
        ("exact_decoders", 0),
    ];
    for (key, value) in expected {
        if parsed.candidate_numbers.get(key) != Some(&value) {
            return Err(format!("candidate {key} mismatch"));
        }
    }
    if parsed.rows.len() != 32 {
        return Err("curve-level row count mismatch".to_string());
    }
    let mut seen = BTreeSet::new();
    let mut steps = 0_u64;
    for row in &parsed.rows {
        if !seen.insert((row.slug.clone(), row.level)) {
            return Err("duplicate curve-level row".to_string());
        }
        let curve = Curve {
            p: row.p,
            a: row.a,
            b: row.b,
        };
        let points = curve.points();
        if points.len() as u64 != row.r {
            return Err("row group order mismatch".to_string());
        }
        if !points.contains(&row.generator) {
            return Err("generator missing".to_string());
        }
        if row.m != 1_u64 << row.level || row.m * row.inverse % row.r != 1 {
            return Err("row inverse mismatch".to_string());
        }
        let mut targets = BTreeMap::<Point, usize>::new();
        for &source in &points {
            *targets
                .entry(curve.repeated(row.m, source, &mut steps)?)
                .or_default() += 1;
        }
        let mut q = Point::O;
        let mut digest = format!(
            "{PROTOCOL}\0{}\0{}\0{}\0{}\0{}\0{}\n",
            row.slug, row.p, row.a, row.b, row.r, row.level
        );
        let mut zero = 0;
        let mut unique = 0;
        let mut d0 = 0;
        let mut d1 = 0;
        for scalar in 1..row.r {
            q = curve.add(q, row.generator)?;
            steps += 1;
            let preimage = curve.repeated(row.inverse, q, &mut steps)?;
            if curve.repeated(row.m, preimage, &mut steps)? != q {
                return Err("verifier division identity failed".to_string());
            }
            let count = *targets.get(&q).ok_or("missing target count")?;
            zero += usize::from(count > 0);
            unique += usize::from(count == 1);
            d0 += usize::from(scalar % 2 == 0);
            d1 += usize::from(scalar % 2 == 1);
            digest.push_str(&format!(
                "{}|{}|{}|1|{}\n",
                point_text(q),
                point_text(preimage),
                count,
                row.level
            ));
        }
        if (
            row.cells,
            row.zero_classes,
            row.unique_preimages,
            row.decoder_zero_matches,
            row.decoder_one_matches,
        ) != (row.r as usize - 1, zero, unique, d0, d1)
        {
            return Err("curve-level counts mismatch".to_string());
        }
        if sha256_hex(digest.as_bytes()) != row.coordinate_digest {
            return Err("coordinate digest mismatch".to_string());
        }
    }
    let mut histogram = BTreeMap::new();
    let mut models = 0_u64;
    let mut cells = 0_u64;
    let mut zero = 0_u64;
    let mut nonzero = 0_u64;
    for p in [5_u64, 7, 11, 13] {
        for a in 0..p {
            for b in 0..p {
                let a3 = (a as u128 * a as u128 % p as u128) * a as u128 % p as u128;
                let b2 = b as u128 * b as u128 % p as u128;
                if (4 * a3 + 27 * b2) % p as u128 == 0 {
                    continue;
                }
                models += 1;
                let curve = Curve { p, a, b };
                let points = curve.points();
                for level in 1_u32..=4 {
                    let m = 1_u64 << level;
                    let mut counts = BTreeMap::<Point, usize>::new();
                    for &source in &points {
                        *counts
                            .entry(curve.repeated(m, source, &mut steps)?)
                            .or_default() += 1;
                    }
                    for &q in &points {
                        let count = counts.get(&q).copied().unwrap_or(0);
                        cells += 1;
                        zero += u64::from(count > 0);
                        nonzero += u64::from(count == 0);
                        *histogram.entry((p, level, count)).or_default() += 1;
                    }
                }
            }
        }
    }
    for (key, value) in [
        ("primes", 4),
        ("models", models),
        ("cells", cells),
        ("zero_classes", zero),
        ("nonzero_classes", nonzero),
    ] {
        if parsed.control_numbers.get(key) != Some(&value) {
            return Err(format!("control {key} mismatch"));
        }
    }
    if histogram != parsed.histogram {
        return Err("control histogram mismatch".to_string());
    }
    if parsed.probes.len() != 2 {
        return Err("control probe count mismatch".to_string());
    }
    for probe in &parsed.probes {
        let curve = Curve {
            p: probe.p,
            a: probe.a,
            b: probe.b,
        };
        let points = curve.points();
        let mut count = 0;
        for source in points {
            count +=
                usize::from(curve.repeated(1_u64 << probe.level, source, &mut steps)? == probe.q);
        }
        if count != probe.preimages {
            return Err("control probe preimage count mismatch".to_string());
        }
        let class = if count > 0 { "zero" } else { "nonzero" };
        if probe.class != class {
            return Err("control probe class mismatch".to_string());
        }
    }
    if parsed.class23_fixed != 0
        || parsed.class27_fixed != 0
        || affine_fixed([[1, 0], [2, 1]], [0, 1]) != 0
        || affine_fixed([[1, 2], [2, 1]], [0, 1]) != 0
    {
        return Err("affine control mismatch".to_string());
    }
    Ok(steps)
}

fn selftest() -> Result<(), String> {
    if sha256_hex(b"abc") != "ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad" {
        return Err("SHA selftest failed".to_string());
    }
    let mut steps = 0;
    let curve = Curve { p: 5, a: 1, b: 1 };
    for point in curve.points() {
        if curve.repeated(0, point, &mut steps)? != Point::O {
            return Err("repeated-zero selftest failed".to_string());
        }
    }
    println!("h116 return-cohomology verifier selftest: pass");
    Ok(())
}

fn real_main() -> Result<(), String> {
    let args: Vec<String> = std::env::args().collect();
    match args.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, result] => {
            let text = fs::read_to_string(Path::new(result))
                .map_err(|error| format!("{result}: {error}"))?;
            let parsed = parse(&text)?;
            let steps = verify(&parsed)?;
            println!("h116 return-cohomology verify: pass repeated_addition_steps={steps}");
            Ok(())
        }
        _ => Err("usage: h116_return_cohomology_oos_verify --selftest | RESULT.json".to_string()),
    }
}
fn main() {
    if let Err(error) = real_main() {
        eprintln!("h116 return-cohomology verify error: {error}");
        std::process::exit(1);
    }
}
