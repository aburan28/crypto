//! Minimal deterministic JSON writer (no dependencies). Objects keep
//! insertion order; strings are escaped; integers and booleans only.

#[derive(Clone)]
pub enum J {
    Null,
    Bool(bool),
    Int(i64),
    Uint(u64),
    Str(String),
    Arr(Vec<J>),
    Obj(Vec<(String, J)>),
}

impl J {
    pub fn obj<K: Into<String>>(items: Vec<(K, J)>) -> J {
        J::Obj(items.into_iter().map(|(k, v)| (k.into(), v)).collect())
    }
    pub fn arr(items: Vec<J>) -> J {
        J::Arr(items)
    }

    pub fn render(&self) -> String {
        let mut s = String::new();
        self.write(&mut s);
        s
    }

    fn write(&self, out: &mut String) {
        match self {
            J::Null => out.push_str("null"),
            J::Bool(b) => out.push_str(if *b { "true" } else { "false" }),
            J::Int(i) => out.push_str(&i.to_string()),
            J::Uint(u) => out.push_str(&u.to_string()),
            J::Str(s) => {
                out.push('"');
                for c in s.chars() {
                    match c {
                        '"' => out.push_str("\\\""),
                        '\\' => out.push_str("\\\\"),
                        '\n' => out.push_str("\\n"),
                        '\r' => out.push_str("\\r"),
                        '\t' => out.push_str("\\t"),
                        c if (c as u32) < 0x20 => {
                            out.push_str(&format!("\\u{:04x}", c as u32));
                        }
                        c => out.push(c),
                    }
                }
                out.push('"');
            }
            J::Arr(items) => {
                out.push('[');
                for (i, it) in items.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    it.write(out);
                }
                out.push(']');
            }
            J::Obj(items) => {
                out.push('{');
                for (i, (k, v)) in items.iter().enumerate() {
                    if i > 0 {
                        out.push(',');
                    }
                    J::Str(k.clone()).write(out);
                    out.push(':');
                    v.write(out);
                }
                out.push('}');
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn renders_deterministically() {
        let j = J::obj(vec![
            ("b", J::Int(2)),
            ("a", J::arr(vec![J::Uint(1), J::Str("x\"y\n".into())])),
            ("c", J::Bool(true)),
            ("d", J::Null),
        ]);
        assert_eq!(
            j.render(),
            r#"{"b":2,"a":[1,"x\"y\n"],"c":true,"d":null}"#
        );
        // stable under re-render
        assert_eq!(j.render(), j.render());
    }
}
