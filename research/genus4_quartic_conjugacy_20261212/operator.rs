use crate::{
    ambient::{self, Matrix},
    conjugacy::*,
    cross,
    points::*,
    witness,
};

// Matrix of A-I via C. On the stabilizer every entry is even,
// including the mixed long diagonal. Its binary rank gives log2 |im|.
pub fn rank(k: u32, n: usize) -> usize {
    let mut piv = [0u8; 4];
    for i in 0..n {
        let mut row = 0u8;
        for j in 0..n {
            let a = cross::entry(k, n, i, j);
            assert_eq!(a % 2, 0);
            assert_eq!(a, cross::entry(k, n, j, i));
            row |= (a / 2) << j;
        }
        while row != 0 {
            let j = row.trailing_zeros() as usize;
            if piv[j] == 0 {
                piv[j] = row;
                break;
            }
            row ^= piv[j];
        }
    }
    piv.iter().filter(|&&a| a != 0).count()
}
pub fn vanishes(k: u32, n: usize, p: &Action) -> bool {
    (0..16u8).all(|x| cross::value(k, n, x, p.q[x as usize]) == 0)
}
pub struct Target {
    pub tr: [u8; 256],
    pub du: [u8; 256],
    pub size: usize,
    pub v: u8,
    pub k: u32,
}
impl Target {
    pub fn new(data: &Data, r: &Row, b: &Matrix, m: u32, t: u32) -> Self {
        let h = witness::hom(&r.chart, m, t);
        let tr = witness::operator(&r.chart, &data.tr, 4, &h);
        let du = witness::operator(&r.dual, &data.du, 4, &data.mapped(&h));
        let k = ambient::plus(t, 2);
        let n = h.len();
        assert!(ambient::preserves(b, &BASIS.map(|x| tr[x as usize]), 1));
        // Count the image directly, without reference to the rank test.
        let mut seen = [false; 256];
        let mut size = 0;
        let mut v = 0;
        for x in 0..=255u8 {
            let y = tr[x as usize];
            assert_eq!(tr[y as usize], x);
            assert_eq!(du[data.phi[x as usize] as usize], data.phi[y as usize]);
            let z = add(y, neg(x));
            assert_ne!(r.chart.li[z as usize], 255);
            assert_eq!(twice(z), 0);
            if !seen[z as usize] {
                seen[z as usize] = true;
                size += 1;
                if z != 0 {
                    v = z;
                }
            }
        }
        assert_eq!(size, 1 << rank(k, n));
        let c = &r.chart;
        for (i, &x) in c.q.iter().enumerate() {
            let z = add(tr[x as usize], neg(x));
            for (j, &y) in c.q.iter().enumerate() {
                assert_eq!(ambient::value(b, z, y), cross::entry(k, n, i, j));
            }
        }
        if size == 2 {
            for x in 0..=255u8 {
                assert_eq!(tr[x as usize], add(x, direction(b, v, x)));
            }
        } else {
            v = 0;
        }
        Self { tr, du, size, v, k }
    }
}
