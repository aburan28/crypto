//! Minimal JSON reader (no dependencies). Missing keys panic: every key a check reads must exist.

#[derive(Debug, Clone)]
pub enum J {
    Null,
    Bool(bool),
    Num(String),
    Str(String),
    Arr(Vec<J>),
    Obj(Vec<(String, J)>),
}

impl J {
    pub fn get(&self, k: &str) -> &J {
        match self {
            J::Obj(v) => match v.iter().find(|(kk, _)| kk == k) {
                Some((_, x)) => x,
                None => panic!("json: missing key {:?}", k),
            },
            _ => panic!("json: get({:?}) on non-object", k),
        }
    }
    pub fn has(&self, k: &str) -> bool {
        match self {
            J::Obj(v) => v.iter().any(|(kk, _)| kk == k),
            _ => false,
        }
    }
    pub fn arr(&self) -> &Vec<J> {
        match self {
            J::Arr(v) => v,
            _ => panic!("json: not an array: {:?}", self),
        }
    }
    pub fn i64(&self) -> i64 {
        match self {
            J::Num(s) => s.parse::<i64>().unwrap_or_else(|_| panic!("json: not an integer: {}", s)),
            _ => panic!("json: not a number: {:?}", self),
        }
    }
    pub fn u64(&self) -> u64 {
        let x = self.i64();
        assert!(x >= 0, "json: negative");
        x as u64
    }
    pub fn str(&self) -> &str {
        match self {
            J::Str(s) => s,
            _ => panic!("json: not a string: {:?}", self),
        }
    }
    pub fn bool(&self) -> bool {
        match self {
            J::Bool(b) => *b,
            _ => panic!("json: not a bool: {:?}", self),
        }
    }
    pub fn is_null(&self) -> bool {
        matches!(self, J::Null)
    }
}

struct P<'a> {
    s: &'a [u8],
    i: usize,
}

impl<'a> P<'a> {
    fn ws(&mut self) {
        while self.i < self.s.len() && (self.s[self.i] as char).is_ascii_whitespace() {
            self.i += 1;
        }
    }
    fn expect(&mut self, c: u8) -> Result<(), String> {
        if self.i < self.s.len() && self.s[self.i] == c {
            self.i += 1;
            Ok(())
        } else {
            Err(format!("json: expected {:?} at byte {}", c as char, self.i))
        }
    }
    fn lit(&mut self, w: &str) -> bool {
        if self.s[self.i..].starts_with(w.as_bytes()) {
            self.i += w.len();
            true
        } else {
            false
        }
    }
    fn string(&mut self) -> Result<String, String> {
        self.expect(b'"')?;
        let mut out = Vec::new();
        loop {
            if self.i >= self.s.len() {
                return Err("json: unterminated string".into());
            }
            let c = self.s[self.i];
            self.i += 1;
            match c {
                b'"' => break,
                b'\\' => {
                    let e = self.s[self.i];
                    self.i += 1;
                    match e {
                        b'"' => out.push(b'"'),
                        b'\\' => out.push(b'\\'),
                        b'/' => out.push(b'/'),
                        b'n' => out.push(b'\n'),
                        b't' => out.push(b'\t'),
                        b'r' => out.push(b'\r'),
                        b'b' => out.push(8),
                        b'f' => out.push(12),
                        b'u' => {
                            let h = std::str::from_utf8(&self.s[self.i..self.i + 4]).map_err(|e| e.to_string())?;
                            let cp = u32::from_str_radix(h, 16).map_err(|e| e.to_string())?;
                            self.i += 4;
                            let ch = char::from_u32(cp).unwrap_or('?');
                            let mut b = [0u8; 4];
                            out.extend_from_slice(ch.encode_utf8(&mut b).as_bytes());
                        }
                        _ => return Err("json: bad escape".into()),
                    }
                }
                _ => out.push(c),
            }
        }
        String::from_utf8(out).map_err(|e| e.to_string())
    }
    fn value(&mut self) -> Result<J, String> {
        self.ws();
        if self.i >= self.s.len() {
            return Err("json: unexpected end".into());
        }
        match self.s[self.i] {
            b'{' => {
                self.i += 1;
                let mut v = Vec::new();
                self.ws();
                if self.s[self.i] == b'}' {
                    self.i += 1;
                    return Ok(J::Obj(v));
                }
                loop {
                    self.ws();
                    let k = self.string()?;
                    self.ws();
                    self.expect(b':')?;
                    let x = self.value()?;
                    v.push((k, x));
                    self.ws();
                    if self.s[self.i] == b',' {
                        self.i += 1;
                    } else {
                        self.expect(b'}')?;
                        break;
                    }
                }
                Ok(J::Obj(v))
            }
            b'[' => {
                self.i += 1;
                let mut v = Vec::new();
                self.ws();
                if self.s[self.i] == b']' {
                    self.i += 1;
                    return Ok(J::Arr(v));
                }
                loop {
                    v.push(self.value()?);
                    self.ws();
                    if self.s[self.i] == b',' {
                        self.i += 1;
                    } else {
                        self.expect(b']')?;
                        break;
                    }
                }
                Ok(J::Arr(v))
            }
            b'"' => Ok(J::Str(self.string()?)),
            b't' => {
                if self.lit("true") {
                    Ok(J::Bool(true))
                } else {
                    Err("json: bad literal".into())
                }
            }
            b'f' => {
                if self.lit("false") {
                    Ok(J::Bool(false))
                } else {
                    Err("json: bad literal".into())
                }
            }
            b'n' => {
                if self.lit("null") {
                    Ok(J::Null)
                } else {
                    Err("json: bad literal".into())
                }
            }
            _ => {
                let st = self.i;
                while self.i < self.s.len() {
                    let c = self.s[self.i];
                    if c.is_ascii_digit() || c == b'-' || c == b'+' || c == b'.' || c == b'e' || c == b'E' {
                        self.i += 1;
                    } else {
                        break;
                    }
                }
                if st == self.i {
                    return Err(format!("json: unexpected byte {:?} at {}", self.s[self.i] as char, self.i));
                }
                Ok(J::Num(String::from_utf8(self.s[st..self.i].to_vec()).unwrap()))
            }
        }
    }
}

pub fn parse(s: &str) -> Result<J, String> {
    let mut p = P { s: s.as_bytes(), i: 0 };
    let v = p.value()?;
    p.ws();
    if p.i != s.len() {
        return Err(format!("json: trailing data at byte {}", p.i));
    }
    Ok(v)
}
