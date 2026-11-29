//! Minimal deterministic JSON writer.

#[derive(Clone, Debug)]
pub enum J {
    Null,
    B(bool),
    I(i128),
    U(u128),
    F(f64),
    S(String),
    A(Vec<J>),
    O(Vec<(String, J)>),
}

pub fn kv(k: &str, v: J) -> (String, J) {
    (k.to_string(), v)
}

pub fn u<T: Into<u128>>(v: T) -> J {
    J::U(v.into())
}

pub fn s(v: &str) -> J {
    J::S(v.to_string())
}

fn fmt_f64(x: f64) -> String {
    if !x.is_finite() {
        return "null".into();
    }
    if x == 0.0 {
        return "0.0".into();
    }
    let a = x.abs();
    if (1e-4..1e15).contains(&a) {
        let s = format!("{}", x);
        if s.contains('.') {
            s
        } else {
            format!("{}.0", s)
        }
    } else {
        format!("{:e}", x)
    }
}

fn esc(s: &str, out: &mut String) {
    out.push('"');
    for ch in s.chars() {
        match ch {
            '"' => out.push_str("\\\""),
            '\\' => out.push_str("\\\\"),
            '\n' => out.push_str("\\n"),
            c if (c as u32) < 0x20 => out.push_str(&format!("\\u{:04x}", c as u32)),
            c => out.push(c),
        }
    }
    out.push('"');
}

impl J {
    fn is_scalar(&self) -> bool {
        !matches!(self, J::A(_) | J::O(_))
    }

    fn compact(&self) -> bool {
        match self {
            J::A(v) => v.iter().all(|e| e.is_scalar() || (matches!(e, J::A(_)) && e.compact())),
            _ => self.is_scalar(),
        }
    }

    pub fn write(&self, out: &mut String, ind: usize) {
        match self {
            J::Null => out.push_str("null"),
            J::B(b) => out.push_str(if *b { "true" } else { "false" }),
            J::I(v) => out.push_str(&v.to_string()),
            J::U(v) => out.push_str(&v.to_string()),
            J::F(v) => out.push_str(&fmt_f64(*v)),
            J::S(v) => esc(v, out),
            J::A(v) => {
                if v.is_empty() {
                    out.push_str("[]");
                } else if self.compact() {
                    out.push('[');
                    for (i, e) in v.iter().enumerate() {
                        if i > 0 {
                            out.push(',');
                        }
                        e.write(out, ind);
                    }
                    out.push(']');
                } else {
                    out.push_str("[\n");
                    for (i, e) in v.iter().enumerate() {
                        out.push_str(&" ".repeat(ind + 2));
                        e.write(out, ind + 2);
                        if i + 1 < v.len() {
                            out.push(',');
                        }
                        out.push('\n');
                    }
                    out.push_str(&" ".repeat(ind));
                    out.push(']');
                }
            }
            J::O(v) => {
                if v.is_empty() {
                    out.push_str("{}");
                    return;
                }
                out.push_str("{\n");
                for (i, (k, e)) in v.iter().enumerate() {
                    out.push_str(&" ".repeat(ind + 2));
                    esc(k, out);
                    out.push_str(": ");
                    e.write(out, ind + 2);
                    if i + 1 < v.len() {
                        out.push(',');
                    }
                    out.push('\n');
                }
                out.push_str(&" ".repeat(ind));
                out.push('}');
            }
        }
    }

    pub fn render(&self) -> String {
        let mut s = String::new();
        self.write(&mut s, 0);
        s.push('\n');
        s
    }
}
