//! Recover actual generator images and check the corrected operator
//! directly in the two original point tables.
use crate::{ambient, cross, points::*};

pub fn hom(c: &Chart, m: u32, k: u32) -> Vec<u8> {
    let n = c.l.len();
    let mut h = Vec::new();
    for i in 0..n {
        let matches: Vec<_> = (0..16u8)
            .filter(|&l| {
                axes(n)
                    .iter()
                    .enumerate()
                    .all(|(j, &q)| cross::value(m, n, l, q) == cross::entry(k, n, i, j))
            })
            .collect();
        assert_eq!(matches.len(), 1);
        let z = c.members[matches[0] as usize];
        if n == 4 || i > 0 {
            assert_eq!(twice(z), 0);
        }
        h.push(z);
    }
    h
}
pub fn operator(c: &Chart, t: &Table, d: usize, h: &[u8]) -> [u8; 256] {
    std::array::from_fn(|x| {
        let y = power(&t.f, x as u8, d);
        add(y, combine(h, c.qi[y as usize]))
    })
}
pub fn check(data: &Data, r: &Row, m: u32, b: u32, k: u32, d: usize) -> String {
    let c = &r.chart;
    let h = hom(c, m, k);
    let dh = data.mapped(&h);
    let op = operator(c, &data.tr, d, &h);
    let dual = operator(&r.dual, &data.du, d, &dh);
    let form = ambient::decode(b);
    let mu = (11u32.pow(d as u32) % 4) as u8;
    for x in 0..=255u8 {
        let i = x as usize;
        let y = op[i];
        assert_eq!(dual[data.phi[i] as usize], data.phi[y as usize]);
        assert_eq!(power(&op, x, 8 / d), x);
        assert_eq!(c.qi[y as usize], c.qi[power(&data.tr.f, x, d) as usize]);
        if c.li[i] != 255 {
            assert_eq!(y, power(&data.tr.f, x, d));
        }
        for z in 0..=255u8 {
            assert_eq!(op[add(x, z) as usize], add(y, op[z as usize]));
            assert_eq!(
                ambient::value(&form, y, op[z as usize]),
                mu * ambient::value(&form, x, z) % 4
            );
        }
    }
    let img = BASIS.map(|x| op[x as usize]);
    format!(
        "{}\t{}\t{}\t{}",
        data.tr.names(&h),
        data.du.names(&dh),
        data.tr.names(&img),
        data.du.names(&data.mapped(&img))
    )
}
