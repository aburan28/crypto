use crate::field::Field;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug)]
pub struct ShortWeierstrass {
    pub f: Field,
    pub a: u64,
    pub b: u64,
}

impl ShortWeierstrass {
    pub fn new(f: Field, a: u64, b: u64) -> Result<Self, String> {
        let a3 = f.mul(f.mul(a, a), a);
        let b2 = f.mul(b, b);
        let disc = f.add(f.mul(4, a3), f.mul(27, b2));
        if disc == 0 {
            return Err("singular short Weierstrass curve".into());
        }
        Ok(Self { f, a, b })
    }

    pub fn contains(&self, p: Point) -> bool {
        match p {
            Point::Infinity => true,
            Point::Affine(x, y) => {
                let f = self.f;
                let rhs = f.add(f.add(f.mul(f.mul(x, x), x), f.mul(self.a, x)), self.b);
                f.mul(y, y) == rhs
            }
        }
    }

    pub fn neg(&self, p: Point) -> Point {
        match p {
            Point::Infinity => Point::Infinity,
            Point::Affine(x, y) => Point::Affine(x, self.f.neg(y)),
        }
    }

    pub fn add(&self, p: Point, q: Point) -> Result<Point, String> {
        let f = self.f;
        match (p, q) {
            (Point::Infinity, r) | (r, Point::Infinity) => return Ok(r),
            _ => {}
        }
        let (Point::Affine(x1, y1), Point::Affine(x2, y2)) = (p, q) else {
            unreachable!()
        };
        if x1 == x2 && f.add(y1, y2) == 0 {
            return Ok(Point::Infinity);
        }
        let lambda = if x1 == x2 && y1 == y2 {
            let num = f.add(f.mul(3, f.mul(x1, x1)), self.a);
            f.div(num, f.mul(2, y1))?
        } else {
            f.div(f.sub(y2, y1), f.sub(x2, x1))?
        };
        let x3 = f.sub(f.sub(f.mul(lambda, lambda), x1), x2);
        let y3 = f.sub(f.mul(lambda, f.sub(x1, x3)), y1);
        Ok(Point::Affine(x3, y3))
    }

    pub fn sum(&self, points: &[Point]) -> Result<Point, String> {
        let mut out = Point::Infinity;
        for &p in points {
            out = self.add(out, p)?;
        }
        Ok(out)
    }
}

pub fn projective_points(f: Field, curve: ShortWeierstrass) -> Vec<Point> {
    let mut out = vec![Point::Infinity];
    for x in 0..f.p {
        for y in 0..f.p {
            let p = Point::Affine(x, y);
            if curve.contains(p) {
                out.push(p);
            }
        }
    }
    out
}

pub fn to_projective(p: Point) -> Option<[u64; 3]> {
    match p {
        Point::Infinity => Some([0, 1, 0]),
        Point::Affine(x, y) => Some([x, y, 1]),
    }
}
