//! Independent labels for the orbits of perfect forms.
use crate::matrix::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum Class {
    Nonalternating, // Refers to the binary block V, not to the whole form.
    Pair(u8, u8),   // Negative signs on the distinguished pair and singleton.
    Total(u8),      // Negative signs on the whole orthonormal basis.
}
impl std::fmt::Display for Class {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Nonalternating => write!(f, "N"),
            Self::Pair(r, s) => write!(f, "A{r}{s}"),
            Self::Total(k) => write!(f, "A{k}"),
        }
    }
}
pub fn labels(quartic: bool) -> Vec<Class> {
    let mut list = vec![Class::Nonalternating];
    if quartic {
        for r in 0..=2 {
            for s in 0..=1 {
                list.push(Class::Pair(r, s));
            }
        }
    } else {
        for k in 0..=3 {
            list.push(Class::Total(k));
        }
    }
    list
}
pub fn representative(label: Class, quartic: bool) -> Mat {
    let mut m = if quartic { SWAP } else { DIAG };
    if label == Class::Nonalternating {
        return m;
    }
    m[3][3] = 0;
    m[4][4] = 0;
    m[3][4] = 2;
    m[4][3] = 2;
    match label {
        Class::Pair(r, s) => {
            assert!(quartic && r <= 2 && s <= 1);
            let q1 = 1 + 2 * u8::from(r == 2);
            let q2 = 1 + 2 * u8::from(r >= 1);
            let q3 = 1 + 2 * s;
            let f = (q2 + 6 - q1) % 4;
            let u = (q3 + 4 - f) % 4;
            m[0][0] = (q1 + 4 - u) % 4;
            m[1][1] = u;
            m[2][2] = f;
        }
        Class::Total(k) => {
            assert!(!quartic && k <= 3);
            for (i, row) in m.iter_mut().enumerate().take(usize::from(k)) {
                row[i] = 3;
            }
        }
        Class::Nonalternating => unreachable!(),
    }
    m
}
fn value(p: &Mat, x: u8, y: u8) -> u8 {
    let mut sum = 0;
    for (i, row) in p.iter().enumerate().take(3) {
        for (j, &a) in row.iter().enumerate().take(3) {
            sum += ((x >> i) & 1) * ((y >> j) & 1) * a;
        }
    }
    sum % 4
}

// Find all odd vectors that are not characteristic. For alternating V
// these have well-defined norms in Z/4 on the quotient M/M[2].
pub fn classify(p: &Mat, quartic: bool) -> Class {
    if p[3][3] != 0 || p[4][4] != 0 {
        return Class::Nonalternating;
    }
    let mut basis = [0; 3];
    let (mut len, mut singleton, mut total, mut sign) = (0, 0, 0, 0);
    for x in 1..8 {
        let norm = value(p, x, x);
        if norm.is_multiple_of(2) || (0..3).all(|i| value(p, x, 1 << i) % 2 == p[i][i] % 2) {
            continue;
        }
        assert!(basis[..len]
            .iter()
            .all(|&y| value(p, x, y).is_multiple_of(2)));
        basis[len] = x;
        len += 1;
        total += norm / 2;
        if quartic && value(p, x, 4).is_multiple_of(2) {
            singleton += 1;
            sign = norm / 2;
        }
    }
    assert_eq!(len, 3);
    if quartic {
        assert_eq!(singleton, 1);
        Class::Pair(total - sign, sign)
    } else {
        Class::Total(total)
    }
}
pub fn extend(label: Class) -> Class {
    match label {
        Class::Pair(r, s) => Class::Total(r + s),
        x => x,
    }
}
pub fn expected_size(label: Class, quartic: bool) -> usize {
    // 64 choices of mixed entries, 8 choices of lifted off-diagonals.
    let unit = if quartic { 4 * 64 * 8 } else { 28 * 64 * 8 };
    unit * match label {
        Class::Nonalternating => 3 * 8,
        Class::Pair(1, _) => 2,
        Class::Total(1 | 2) => 3,
        _ => 1,
    }
}
