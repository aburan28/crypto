//! Minimal JSON reader (objects, arrays, numbers, strings, true/false/null) and a
//! small writer helper. No dependencies. Enough for the frozen formula files and
//! the recorded `data/*.jsonl` rows of the 2026-11-21 study.

#[derive(Clone, Debug, PartialEq)]
pub enum J {
    Null,
    Bool(bool),
    Num(f64, Option<i64>), // value, and the exact integer when the literal was integral
    Str(String),
    Arr(Vec<J>),
    Obj(Vec<(String, J)>),
}

impl J {
    pub fn get(&self, k: &str) -> Option<&J> {
        match self {
            J::Obj(v) => v.iter().find(|(kk, _)| kk == k).map(|(_, x)| x),
            _ => None,
        }
    }
    pub fn arr(&self) -> &[J] {
        match self {
            J::Arr(v) => v,
            _ => panic!("not an array: {:?}", self),
        }
    }
    pub fn int(&self) -> i64 {
        match self {
            J::Num(_, Some(i)) => *i,
            _ => panic!("not an integer: {:?}", self),
        }
    }
    pub fn opt_int(&self) -> Option<i64> {
        match self {
            J::Null => None,
            J::Num(_, Some(i)) => Some(*i),
            _ => panic!("not an integer or null: {:?}", self),
        }
    }
    pub fn str(&self) -> &str {
        match self {
            J::Str(s) => s,
            _ => panic!("not a string: {:?}", self),
        }
    }
    pub fn boolean(&self) -> bool {
        match self {
            J::Bool(b) => *b,
            _ => panic!("not a bool: {:?}", self),
        }
    }
}

pub fn parse(s: &str) -> J {
    let b = s.as_bytes();
    let mut i = 0usize;
    let v = value(b, &mut i);
    ws(b, &mut i);
    assert!(i == b.len(), "trailing data at {}", i);
    v
}

fn ws(b: &[u8], i: &mut usize) {
    while *i < b.len() && (b[*i] as char).is_ascii_whitespace() {
        *i += 1;
    }
}

fn value(b: &[u8], i: &mut usize) -> J {
    ws(b, i);
    match b[*i] {
        b'{' => {
            *i += 1;
            let mut v = Vec::new();
            ws(b, i);
            if b[*i] == b'}' {
                *i += 1;
                return J::Obj(v);
            }
            loop {
                ws(b, i);
                let k = match value(b, i) {
                    J::Str(s) => s,
                    x => panic!("object key {:?}", x),
                };
                ws(b, i);
                assert_eq!(b[*i], b':');
                *i += 1;
                let x = value(b, i);
                v.push((k, x));
                ws(b, i);
                match b[*i] {
                    b',' => *i += 1,
                    b'}' => {
                        *i += 1;
                        return J::Obj(v);
                    }
                    c => panic!("unexpected {} in object", c as char),
                }
            }
        }
        b'[' => {
            *i += 1;
            let mut v = Vec::new();
            ws(b, i);
            if b[*i] == b']' {
                *i += 1;
                return J::Arr(v);
            }
            loop {
                v.push(value(b, i));
                ws(b, i);
                match b[*i] {
                    b',' => *i += 1,
                    b']' => {
                        *i += 1;
                        return J::Arr(v);
                    }
                    c => panic!("unexpected {} in array", c as char),
                }
            }
        }
        b'"' => {
            *i += 1;
            let mut s = String::new();
            while b[*i] != b'"' {
                if b[*i] == b'\\' {
                    *i += 1;
                    match b[*i] {
                        b'n' => s.push('\n'),
                        b't' => s.push('\t'),
                        b'u' => {
                            let h = std::str::from_utf8(&b[*i + 1..*i + 5]).unwrap();
                            s.push(char::from_u32(u32::from_str_radix(h, 16).unwrap()).unwrap_or('?'));
                            *i += 4;
                        }
                        c => s.push(c as char),
                    }
                    *i += 1;
                } else {
                    // copy one UTF-8 scalar
                    let st = *i;
                    *i += 1;
                    while *i < b.len() && (b[*i] & 0xC0) == 0x80 {
                        *i += 1;
                    }
                    s.push_str(std::str::from_utf8(&b[st..*i]).unwrap());
                }
            }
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
            while *i < b.len() && matches!(b[*i], b'-' | b'+' | b'.' | b'e' | b'E' | b'0'..=b'9') {
                *i += 1;
            }
            let t = std::str::from_utf8(&b[st..*i]).unwrap();
            let iv = t.parse::<i64>().ok();
            J::Num(t.parse::<f64>().unwrap(), iv)
        }
    }
}

/// Tiny JSON object writer: keys in insertion order, values preformatted.
pub struct W {
    parts: Vec<String>,
}

impl W {
    pub fn new() -> Self {
        W { parts: Vec::new() }
    }
    pub fn raw(mut self, k: &str, v: String) -> Self {
        self.parts.push(format!("\"{}\":{}", k, v));
        self
    }
    pub fn s(self, k: &str, v: &str) -> Self {
        self.raw(k, format!("\"{}\"", v.replace('\\', "\\\\").replace('"', "\\\"")))
    }
    pub fn i(self, k: &str, v: i64) -> Self {
        self.raw(k, v.to_string())
    }
    pub fn b(self, k: &str, v: bool) -> Self {
        self.raw(k, v.to_string())
    }
    pub fn oi(self, k: &str, v: Option<i64>) -> Self {
        self.raw(k, v.map(|x| x.to_string()).unwrap_or_else(|| "null".into()))
    }
    pub fn done(self) -> String {
        format!("{{{}}}", self.parts.join(","))
    }
}

pub fn ints<T: std::fmt::Display>(v: &[T]) -> String {
    format!("[{}]", v.iter().map(|x| x.to_string()).collect::<Vec<_>>().join(","))
}
