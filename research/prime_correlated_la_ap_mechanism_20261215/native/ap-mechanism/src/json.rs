// Vendored unchanged from isogeny-labs/crypto#8170 `research/prime_correlated_la_ap_followup_20261214/native/apctl/src/json.rs` (with credit).

//! Minimal JSON writer (no dependencies). Values are emitted in insertion order, so the output is
//! byte-stable and can be hashed for the replay receipt.
#[derive(Clone, Debug)]
pub enum J {
    Null,
    B(bool),
    N(f64),
    I(i64),
    U(u64),
    S(String),
    A(Vec<J>),
    O(Vec<(String, J)>),
}

impl J {
    pub fn s(v: &str) -> J {
        J::S(v.to_string())
    }
    pub fn obj(v: Vec<(&str, J)>) -> J {
        J::O(v.into_iter().map(|(k, x)| (k.to_string(), x)).collect())
    }
    pub fn write(&self, out: &mut String) {
        match self {
            J::Null => out.push_str("null"),
            J::B(b) => out.push_str(if *b { "true" } else { "false" }),
            J::I(i) => out.push_str(&i.to_string()),
            J::U(u) => out.push_str(&u.to_string()),
            J::N(f) => {
                if f.is_nan() {
                    out.push_str("null");
                } else if f.is_infinite() {
                    out.push_str(if *f > 0.0 { "\"+inf\"" } else { "\"-inf\"" });
                } else {
                    // 6 significant decimals: stable across runs and enough for every reported statistic
                    out.push_str(&format!("{:.6}", f));
                }
            }
            J::S(s) => {
                out.push('"');
                for ch in s.chars() {
                    match ch {
                        '"' => out.push_str("\\\""),
                        '\\' => out.push_str("\\\\"),
                        '\n' => out.push_str("\\n"),
                        '\t' => out.push_str("\\t"),
                        '\r' => out.push_str("\\r"),
                        c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
                        c => out.push(c),
                    }
                }
                out.push('"');
            }
            J::A(v) => {
                out.push('[');
                for (i, x) in v.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    x.write(out);
                }
                out.push(']');
            }
            J::O(v) => {
                out.push('{');
                for (i, (k, x)) in v.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    J::S(k.clone()).write(out);
                    out.push(':');
                    x.write(out);
                }
                out.push('}');
            }
        }
    }
    pub fn to_string_compact(&self) -> String {
        let mut s = String::new();
        self.write(&mut s);
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn escaping_and_order_are_stable() {
        let v = J::obj(vec![
            ("b", J::B(true)),
            ("a", J::U(3)),
            ("s", J::s("x\"y\\z\n")),
            ("f", J::N(1.5)),
            ("nan", J::N(f64::NAN)),
            ("inf", J::N(f64::INFINITY)),
            ("arr", J::A(vec![J::I(-1), J::Null])),
        ]);
        assert_eq!(
            v.to_string_compact(),
            "{\"b\":true,\"a\":3,\"s\":\"x\\\"y\\\\z\\n\",\"f\":1.500000,\"nan\":null,\"inf\":\"+inf\",\"arr\":[-1,null]}"
        );
    }
}
