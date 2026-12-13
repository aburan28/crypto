//! Exact nearest-plane radius, followed by complete enumeration including ties.
use super::kernel::*;
type Wide = [i128; 10];
pub struct Form {
    pub n: usize,
    pub piv: [i128; 11],
    pub triangular: [Wide; 10],
    pub dual: [Wide; 10],
}
impl Form {
    pub fn new(b: &Matrix, n: usize, g: &Matrix, det: usize) -> Self {
        let mut dual = b.map(|v| row(&v, g).map(i128::from));
        let mut triangular = [[0; 10]; 10];
        let mut piv = [1; 11];
        for i in 0..n {
            for j in i..n {
                triangular[i][j] = inner(&dual[i], &b[j]);
            }
            let d = triangular[i][i];
            assert!(d > 0);
            piv[i + 1] = d;
            for j in i + 1..n {
                for k in 0..n {
                    let x = d * dual[j][k] - triangular[i][j] * dual[i][k];
                    assert_eq!(x % piv[i], 0);
                    dual[j][k] = x / piv[i];
                }
            }
        }
        assert_eq!(
            piv[n],
            (det as i128).pow(2) * if n == 9 { 512 } else { 3328 }
        );
        Self {
            n,
            piv,
            triangular,
            dual,
        }
    }
}
fn inner(a: &Wide, b: &Row) -> i128 {
    a.iter().zip(b).map(|(x, y)| x * i128::from(*y)).sum()
}
fn combine(b: &Matrix, v: &Row, x: &Row) -> Row {
    let mut a = *v;
    for (r, &k) in b.iter().zip(x) {
        if k != 0 {
            for j in 0..10 {
                a[j] += r[j] * k
            }
        }
    }
    a
}
pub struct Answer {
    pub h: i64,
    pub labels: Vec<super::Label>,
    pub nodes: usize,
}
struct Search<'a> {
    form: &'a Form,
    b: &'a Matrix,
    v: &'a Row,
    x: Row,
    offset: Wide,
    answer: Answer,
}
impl Search<'_> {
    fn linear(&self, i: usize) -> i128 {
        let mut z = self.offset[i];
        for j in i + 1..self.form.n {
            z += self.form.triangular[i][j] * i128::from(self.x[j]);
        }
        z
    }
    fn visit(&mut self, i: usize, budget: i128, bound: i64) {
        let d = self.form.piv[i + 1];
        let a = budget * self.form.piv[i];
        let t = self.linear(i);
        let root = a.isqrt();
        for x in -(t + root).div_euclid(d)..=(root - t).div_euclid(d) {
            self.answer.nodes += 1;
            self.x[i] = i64::try_from(x).unwrap();
            let z = a - (d * x + t).pow(2);
            assert_eq!(z % d, 0);
            let left = z / d;
            if i > 0 {
                self.visit(i - 1, left, bound)
            } else {
                let h = bound - i64::try_from(left).unwrap();
                if h < self.answer.h {
                    self.answer.h = h;
                    self.answer.labels.clear();
                }
                if h == self.answer.h {
                    self.answer
                        .labels
                        .push(label(&combine(self.b, self.v, &self.x)));
                }
            }
        }
    }
}
pub fn solve(form: &Form, b: &Matrix, v: &Row, g: &Matrix) -> Answer {
    let mut search = Search {
        form,
        b,
        v,
        x: [0; 10],
        offset: form.dual.map(|a| inner(&a, v)),
        answer: Answer {
            h: i64::MAX,
            labels: vec![],
            nodes: 0,
        },
    };
    for i in (0..form.n).rev() {
        let d = form.piv[i + 1];
        search.x[i] = i64::try_from((d / 2 - search.linear(i)).div_euclid(d)).unwrap();
    }
    let a = combine(b, v, &search.x);
    let h = dot(&a, &row(&a, g));
    search.visit(form.n - 1, i128::from(h) * form.piv[form.n], h);
    assert!(!search.answer.labels.is_empty());
    search.answer.labels.sort_unstable();
    search.answer
}
