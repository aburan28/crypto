use super::*;
pub(super) fn check(
    g: &Geometry,
    rows: &[Row],
    mut data: &[u8],
    parts: &BTreeMap<i32, (Label, Triple)>,
) -> (usize, usize) {
    let mut checks = 0;
    let mut evals = 0;
    let max = *parts.keys().max().unwrap() as usize;
    let mut cache = vec![(u64::MAX, INF); max + 1];
    for group in rows.chunk_by(|a, b| u(a, 0) == u(b, 0)) {
        let s = u(&group[0], 0);
        let c = evaluate::curve(g, s);
        for b in group {
            let target = point(b);
            let n = data[1];
            data = &data[2..];
            for _ in 0..n {
                let [x, y] = [2, 6].map(|k| {
                    let j = i32::from_le_bytes(data[k..k + 4].try_into().unwrap());
                    if j == 0 {
                        return INF;
                    }
                    let row = &mut cache[j.unsigned_abs() as usize];
                    if row.0 != s {
                        evals += 1;
                        *row = (s, evaluate::point(c.f, &parts[&j.abs()].1, s));
                    }
                    if j < 0 {
                        c.neg(row.1)
                    } else {
                        row.1
                    }
                });
                assert_eq!(c.add(x, y), target);
                if weight(target) == 2 {
                    assert_eq!(c.add(c.neg(x), c.neg(y)), c.neg(target));
                }
                checks += weight(target);
                data = &data[10..];
            }
        }
    }
    assert!(data.is_empty());
    (checks, evals)
}
