//! Minimal JSON reader (no dependencies). Numbers are kept as their source text.

#[derive(Clone, Debug)]
pub enum J {
    Null,
    Bool(bool),
    Num(String),
    Str(String),
    Arr(Vec<J>),
    Obj(Vec<(String, J)>),
}

impl J {
    pub fn get(&self, k: &str) -> Option<&J> {
        if let J::Obj(v) = self {
            v.iter().find(|(a, _)| a == k).map(|(_, b)| b)
        } else {
            None
        }
    }
    pub fn arr(&self) -> &[J] {
        match self {
            J::Arr(v) => v,
            _ => panic!("expected array"),
        }
    }
    pub fn i64(&self) -> i64 {
        match self {
            J::Num(s) => s.parse().unwrap_or_else(|_| panic!("not an integer: {s}")),
            _ => panic!("expected number"),
        }
    }
    pub fn opt_i64(&self) -> Option<i64> {
        match self {
            J::Null => None,
            _ => Some(self.i64()),
        }
    }
}

pub fn parse(s: &str) -> J {
    let b = s.as_bytes();
    let mut i = 0usize;
    let v = val(b, &mut i);
    ws(b, &mut i);
    assert!(i == b.len(), "trailing data at {i}");
    v
}

fn ws(b: &[u8], i: &mut usize) {
    while *i < b.len() && (b[*i] as char).is_ascii_whitespace() {
        *i += 1;
    }
}

fn val(b: &[u8], i: &mut usize) -> J {
    ws(b, i);
    match b[*i] {
        b'{' => {
            *i += 1;
            let mut out = Vec::new();
            ws(b, i);
            if b[*i] == b'}' {
                *i += 1;
                return J::Obj(out);
            }
            loop {
                ws(b, i);
                let k = match val(b, i) {
                    J::Str(s) => s,
                    _ => panic!("object key"),
                };
                ws(b, i);
                assert!(b[*i] == b':');
                *i += 1;
                let v = val(b, i);
                out.push((k, v));
                ws(b, i);
                if b[*i] == b',' {
                    *i += 1;
                } else {
                    assert!(b[*i] == b'}');
                    *i += 1;
                    return J::Obj(out);
                }
            }
        }
        b'[' => {
            *i += 1;
            let mut out = Vec::new();
            ws(b, i);
            if b[*i] == b']' {
                *i += 1;
                return J::Arr(out);
            }
            loop {
                out.push(val(b, i));
                ws(b, i);
                if b[*i] == b',' {
                    *i += 1;
                } else {
                    assert!(b[*i] == b']');
                    *i += 1;
                    return J::Arr(out);
                }
            }
        }
        b'"' => {
            *i += 1;
            let st = *i;
            while b[*i] != b'"' {
                if b[*i] == b'\\' {
                    *i += 1;
                }
                *i += 1;
            }
            let s = String::from_utf8_lossy(&b[st..*i]).to_string();
            *i += 1;
            J::Str(s)
        }
        b't' => {
            *i += 4;
            J::Bool(true)
        }
        b'f' => {
            *i += 5;
            J::Bool(false)
        }
        b'n' => {
            *i += 4;
            J::Null
        }
        _ => {
            let st = *i;
            while *i < b.len() && !matches!(b[*i], b',' | b']' | b'}') && !(b[*i] as char).is_ascii_whitespace() {
                *i += 1;
            }
            J::Num(String::from_utf8_lossy(&b[st..*i]).to_string())
        }
    }
}
