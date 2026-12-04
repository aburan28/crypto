//! Minimal JSON reader (no dependencies). Accessors panic on a missing key or a wrong type, so a
//! script that reads a key the records do not have fails loudly instead of comparing None == None.

#[derive(Debug, Clone)]
pub enum J {
    Null,
    Bool(bool),
    Int(i64),
    Num(f64),
    Str(String),
    Arr(Vec<J>),
    Obj(Vec<(String, J)>),
}

impl J {
    pub fn get(&self, k: &str) -> &J {
        match self {
            J::Obj(v) => {
                for (kk, vv) in v {
                    if kk == k {
                        return vv;
                    }
                }
                panic!("missing key {:?}", k)
            }
            _ => panic!("not an object when reading key {:?}", k),
        }
    }
    pub fn int(&self) -> i64 {
        match self {
            J::Int(i) => *i,
            other => panic!("not an integer: {:?}", other),
        }
    }
    pub fn boolean(&self) -> bool {
        match self {
            J::Bool(b) => *b,
            other => panic!("not a bool: {:?}", other),
        }
    }
    pub fn string(&self) -> &str {
        match self {
            J::Str(s) => s,
            other => panic!("not a string: {:?}", other),
        }
    }
    pub fn arr(&self) -> &Vec<J> {
        match self {
            J::Arr(a) => a,
            other => panic!("not an array: {:?}", other),
        }
    }
}

struct P<'a> {
    b: &'a [u8],
    i: usize,
}

impl<'a> P<'a> {
    fn ws(&mut self) {
        while self.i < self.b.len() && (self.b[self.i] as char).is_ascii_whitespace() {
            self.i += 1;
        }
    }
    fn expect(&mut self, c: u8) {
        self.ws();
        if self.i >= self.b.len() || self.b[self.i] != c {
            panic!("json: expected {:?} at byte {}", c as char, self.i);
        }
        self.i += 1;
    }
    fn lit(&mut self, s: &str) {
        let n = s.len();
        if self.b[self.i..].starts_with(s.as_bytes()) {
            self.i += n;
        } else {
            panic!("json: bad literal at byte {}", self.i);
        }
    }
    fn value(&mut self) -> J {
        self.ws();
        match self.b[self.i] {
            b'{' => {
                self.i += 1;
                let mut v = Vec::new();
                self.ws();
                if self.b[self.i] == b'}' {
                    self.i += 1;
                    return J::Obj(v);
                }
                loop {
                    self.ws();
                    let k = self.string();
                    self.expect(b':');
                    let x = self.value();
                    v.push((k, x));
                    self.ws();
                    match self.b[self.i] {
                        b',' => self.i += 1,
                        b'}' => {
                            self.i += 1;
                            return J::Obj(v);
                        }
                        _ => panic!("json: bad object at byte {}", self.i),
                    }
                }
            }
            b'[' => {
                self.i += 1;
                let mut v = Vec::new();
                self.ws();
                if self.b[self.i] == b']' {
                    self.i += 1;
                    return J::Arr(v);
                }
                loop {
                    v.push(self.value());
                    self.ws();
                    match self.b[self.i] {
                        b',' => self.i += 1,
                        b']' => {
                            self.i += 1;
                            return J::Arr(v);
                        }
                        _ => panic!("json: bad array at byte {}", self.i),
                    }
                }
            }
            b'"' => J::Str(self.string()),
            b't' => {
                self.lit("true");
                J::Bool(true)
            }
            b'f' => {
                self.lit("false");
                J::Bool(false)
            }
            b'n' => {
                self.lit("null");
                J::Null
            }
            _ => {
                let s = self.i;
                while self.i < self.b.len()
                    && matches!(self.b[self.i], b'-' | b'+' | b'.' | b'e' | b'E' | b'0'..=b'9')
                {
                    self.i += 1;
                }
                let t = std::str::from_utf8(&self.b[s..self.i]).unwrap();
                if t.is_empty() {
                    panic!("json: unexpected byte at {}", s);
                }
                if t.contains('.') || t.contains('e') || t.contains('E') {
                    J::Num(t.parse::<f64>().unwrap())
                } else {
                    J::Int(t.parse::<i64>().unwrap())
                }
            }
        }
    }
    fn string(&mut self) -> String {
        self.expect(b'"');
        let mut s = String::new();
        loop {
            let c = self.b[self.i];
            self.i += 1;
            match c {
                b'"' => return s,
                b'\\' => {
                    let d = self.b[self.i];
                    self.i += 1;
                    match d {
                        b'n' => s.push('\n'),
                        b't' => s.push('\t'),
                        b'"' => s.push('"'),
                        b'\\' => s.push('\\'),
                        b'/' => s.push('/'),
                        _ => panic!("json: unsupported escape at byte {}", self.i),
                    }
                }
                _ => s.push(c as char),
            }
        }
    }
}

pub fn parse(s: &str) -> J {
    let mut p = P { b: s.as_bytes(), i: 0 };
    let v = p.value();
    p.ws();
    if p.i != p.b.len() {
        panic!("json: trailing bytes at {}", p.i);
    }
    v
}
