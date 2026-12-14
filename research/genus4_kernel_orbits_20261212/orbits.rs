//! Full orbit records. Both id columns are hexadecimal. A trace
//! kernel id is the product word itself. Dual ids index reduced classes.
use crate::{elliptic::*, scan::*, torsion::*};
use std::collections::{BTreeMap, BTreeSet};
use std::fmt::Write;

#[derive(Clone, Copy)]
pub struct Row {
    pub id: usize,
    pub order: usize,
    pub frob: usize,
    pub double: usize,
}
pub fn rows(a: &Product, s: &Scan) -> [Vec<Row>; 2] {
    let t = s
        .kernel
        .iter()
        .map(|&x| Row {
            id: x as usize,
            order: order(x),
            frob: a.frob(x) as usize,
            double: twice(x) as usize,
        })
        .collect();
    let u = (0..s.classes.len())
        .map(|i| Row {
            id: i,
            order: s.dual_order(i),
            frob: s.f[i],
            double: s.id(twice(s.reps[i])),
        })
        .collect();
    [t, u]
}
fn partition(data: &[Row]) -> BTreeMap<usize, (usize, usize)> {
    let by_id = data.iter().map(|&r| (r.id, r)).collect::<BTreeMap<_, _>>();
    assert_eq!(by_id.len(), 256);
    assert_eq!(
        data.iter().map(|r| r.frob).collect::<BTreeSet<_>>().len(),
        256
    );
    let mut info = BTreeMap::new();
    for r in data {
        let mut orbit = Vec::new();
        let mut x = r.id;
        loop {
            orbit.push(x);
            let q = by_id[&x];
            assert_eq!(q.order, r.order);
            assert_eq!(by_id[&q.frob].double, by_id[&q.double].frob);
            x = q.frob;
            if x == r.id {
                break;
            }
            assert!(orbit.len() < 8);
        }
        assert!(8usize.is_multiple_of(orbit.len()));
        info.insert(r.id, (*orbit.iter().min().unwrap(), orbit.len()));
    }
    info
}
fn count(data: &[Row], keep: impl Fn(&Row) -> bool) -> [usize; 3] {
    let mut c = [0; 3];
    for row in data.iter().filter(|r| keep(r)) {
        c[match row.order {
            1 => 0,
            2 => 1,
            4 => 2,
            _ => unreachable!(),
        }] += 1;
    }
    c
}

pub fn report(a: &Product, s: &Scan, codes: &crate::action::Codes) -> [String; 2] {
    let both = rows(a, s);
    std::array::from_fn(|j| {
        let label = ["T", "U"][j];
        let data = &both[j];
        let info = partition(data);
        let doubles = data.iter().map(|r| r.double).collect::<BTreeSet<_>>();
        assert_eq!(doubles.len(), 8);
        println!("{label} order columns=[1,2,4]");
        let mut orbits = 0;
        for (i, d) in [1usize, 2, 4, 8].into_iter().enumerate() {
            let fixed = |r: &Row| d.is_multiple_of(info[&r.id].1);
            let exact = count(data, |r| info[&r.id].1 == d);
            let cycles = count(data, |r| info[&r.id] == (r.id, d));
            assert_eq!(cycles.map(|n| n * d), exact);
            orbits += cycles.iter().sum::<usize>();
            let c = count(data, fixed);
            let h = data
                .iter()
                .filter(|r| fixed(r) && doubles.contains(&r.id))
                .count();
            // Fixed two-torsion and geometric doubles from #7945.
            assert_eq!(c[0] + c[1], [4, 8, 32, 32][i]);
            assert_eq!(h, [2, 4, 8, 8][i]);
            println!("  d={d} fixed={c:?} total={} minimal={exact:?} orbits={cycles:?} fixed-doubles={h}",c.iter().sum::<usize>());
        }
        println!("{label} orbits={orbits}");
        let coords = if j == 0 {
            "E0\tE1\tE2\tE3"
        } else {
            "lift\tu\tv"
        };
        let mut t = format!("id\torder\tF\tdouble\torbit_min\tdegree\tcode\t{coords}\n");
        for r in data {
            let (min, degree) = info[&r.id];
            write!(
                &mut t,
                "{:04x}\t{}\t{:04x}\t{:04x}\t{min:04x}\t{degree}\t",
                r.id, r.order, r.frob, r.double
            )
            .unwrap();
            let code = if j == 0 {
                codes.t[&(r.id as u16)]
            } else {
                codes.u[r.id]
            };
            write!(&mut t, "{code:02x}\t").unwrap();
            if j == 0 {
                writeln!(&mut t, "{}", a.tuple(r.id as u16).map(packed).join("\t")).unwrap();
            } else {
                let c = &s.classes[r.id];
                writeln!(
                    &mut t,
                    "{:04x}\t{:?}\t{:?}",
                    s.reps[r.id],
                    c.u.packed(),
                    c.v.packed()
                )
                .unwrap();
            }
        }
        t
    })
}
