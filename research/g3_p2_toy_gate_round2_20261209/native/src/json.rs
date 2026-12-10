//! Minimal JSON parser for the frozen theta tables (integers, arrays,
//! objects; no external dependencies per the crate policy). The table files
//! contain only numbers, arrays and object keys — strings are parsed but
//! only used as object keys here.

#[derive(Clone, Debug, PartialEq)]
pub enum Json {
    Num(i64),
    Str(String),
    Arr(Vec<Json>),
    Obj(Vec<(String, Json)>),
}

impl Json {
    pub fn as_arr(&self) -> Option<&[Json]> {
        match self {
            Json::Arr(a) => Some(a),
            _ => None,
        }
    }
    pub fn as_num(&self) -> Option<i64> {
        match self {
            Json::Num(n) => Some(*n),
            _ => None,
        }
    }
    pub fn get(&self, key: &str) -> Option<&Json> {
        match self {
            Json::Obj(m) => m.iter().find(|(k, _)| k == key).map(|(_, v)| v),
            _ => None,
        }
    }
    pub fn nums(&self) -> Option<Vec<i64>> {
        self.as_arr()?.iter().map(|v| v.as_num()).collect()
    }
}

pub fn parse(s: &str) -> Result<Json, String> {
    let mut p = Parser { b: s.as_bytes(), i: 0 };
    p.ws();
    let v = p.value()?;
    p.ws();
    if p.i != p.b.len() {
        return Err(format!("trailing input at {}", p.i));
    }
    Ok(v)
}

struct Parser<'a> {
    b: &'a [u8],
    i: usize,
}

impl<'a> Parser<'a> {
    fn ws(&mut self) {
        while self.i < self.b.len() && matches!(self.b[self.i], b' ' | b'\t' | b'\n' | b'\r') {
            self.i += 1;
        }
    }
    fn value(&mut self) -> Result<Json, String> {
        self.ws();
        if self.i >= self.b.len() {
            return Err("unexpected end".into());
        }
        match self.b[self.i] {
            b'[' => {
                self.i += 1;
                let mut out = Vec::new();
                self.ws();
                if self.i < self.b.len() && self.b[self.i] == b']' {
                    self.i += 1;
                    return Ok(Json::Arr(out));
                }
                loop {
                    out.push(self.value()?);
                    self.ws();
                    if self.i >= self.b.len() {
                        return Err("unterminated array".into());
                    }
                    if self.b[self.i] == b',' {
                        self.i += 1;
                        continue;
                    }
                    if self.b[self.i] == b']' {
                        self.i += 1;
                        return Ok(Json::Arr(out));
                    }
                    return Err(format!("expected , or ] at {}", self.i));
                }
            }
            b'{' => {
                self.i += 1;
                let mut out = Vec::new();
                self.ws();
                if self.i < self.b.len() && self.b[self.i] == b'}' {
                    self.i += 1;
                    return Ok(Json::Obj(out));
                }
                loop {
                    self.ws();
                    let k = self.string()?;
                    self.ws();
                    if self.i >= self.b.len() || self.b[self.i] != b':' {
                        return Err(format!("expected : at {}", self.i));
                    }
                    self.i += 1;
                    let v = self.value()?;
                    out.push((k, v));
                    self.ws();
                    if self.i >= self.b.len() {
                        return Err("unterminated object".into());
                    }
                    if self.b[self.i] == b',' {
                        self.i += 1;
                        continue;
                    }
                    if self.b[self.i] == b'}' {
                        self.i += 1;
                        return Ok(Json::Obj(out));
                    }
                    return Err(format!("expected , or }} at {}", self.i));
                }
            }
            b'"' => Ok(Json::Str(self.string()?)),
            b't' => {
                self.expect(b"true")?;
                Ok(Json::Num(1)) // booleans unused in the tables; fold to 1
            }
            b'f' => {
                self.expect(b"false")?;
                Ok(Json::Num(0))
            }
            b'n' => {
                self.expect(b"null")?;
                Ok(Json::Num(0))
            }
            _ => {
                // Number: optional -, digits, optional fraction (tables are
                // integer-valued; fractions parse and truncate — unused).
                let start = self.i;
                if self.i < self.b.len() && self.b[self.i] == b'-' {
                    self.i += 1;
                }
                let mut digits = 0;
                while self.i < self.b.len() && self.b[self.i].is_ascii_digit() {
                    self.i += 1;
                    digits += 1;
                }
                if digits == 0 {
                    return Err(format!("unexpected char at {}", self.i));
                }
                let mut is_float = false;
                if self.i < self.b.len() && self.b[self.i] == b'.' {
                    is_float = true;
                    self.i += 1;
                    while self.i < self.b.len() && self.b[self.i].is_ascii_digit() {
                        self.i += 1;
                    }
                }
                if self.i < self.b.len() && matches!(self.b[self.i], b'e' | b'E') {
                    is_float = true;
                    self.i += 1;
                    if self.i < self.b.len() && matches!(self.b[self.i], b'+' | b'-') {
                        self.i += 1;
                    }
                    while self.i < self.b.len() && self.b[self.i].is_ascii_digit() {
                        self.i += 1;
                    }
                }
                let txt = std::str::from_utf8(&self.b[start..self.i]).unwrap();
                if is_float {
                    let f: f64 = txt.parse().map_err(|_| format!("bad number {txt}"))?;
                    Ok(Json::Num(f as i64))
                } else {
                    let n: i64 = txt.parse().map_err(|_| format!("bad number {txt}"))?;
                    Ok(Json::Num(n))
                }
            }
        }
    }
    fn string(&mut self) -> Result<String, String> {
        if self.i >= self.b.len() || self.b[self.i] != b'"' {
            return Err(format!("expected string at {}", self.i));
        }
        self.i += 1;
        let start = self.i;
        while self.i < self.b.len() && self.b[self.i] != b'"' {
            self.i += 1;
        }
        if self.i >= self.b.len() {
            return Err("unterminated string".into());
        }
        let s = std::str::from_utf8(&self.b[start..self.i])
            .map_err(|_| "bad utf8".to_string())?
            .to_string();
        self.i += 1;
        Ok(s)
    }
    fn expect(&mut self, w: &[u8]) -> Result<(), String> {
        if self.i + w.len() > self.b.len() || &self.b[self.i..self.i + w.len()] != w {
            return Err(format!("expected literal at {}", self.i));
        }
        self.i += w.len();
        Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parses_nested_structures() {
        let v = parse(r#"{"a": [1, -2, 3], "b": {"c": 4}}"#).unwrap();
        assert_eq!(v.get("a").unwrap().nums().unwrap(), vec![1, -2, 3]);
        assert_eq!(v.get("b").unwrap().get("c").unwrap().as_num(), Some(4));
    }

    #[test]
    fn rejects_malformed() {
        assert!(parse("[1,").is_err());
        assert!(parse("{\"a\"}").is_err());
        assert!(parse("[1] trailing").is_err());
    }
}
