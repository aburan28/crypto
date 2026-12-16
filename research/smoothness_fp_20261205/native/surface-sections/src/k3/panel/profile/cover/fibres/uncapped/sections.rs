//! Polynomial certificates on the original models, including poles at zero.
use super::*;
pub struct Request {
    pub s: u64,
    pub q: Pt,
    pub h: i32,
    pub v: Label,
    pub length: usize,
    pub extremal: bool,
}
pub(super) fn polynomial(g: &Geometry, e: Option<&Extra>, r: &Request) -> Triple {
    let f = g.short.f;
    let h = r.h as usize;
    let samples = (0..f.p)
        .filter(|&t| !g.short.fibre(t).is_singular())
        .filter_map(|t| {
            let q = label_at(g, e, &r.v, t);
            (!q.inf).then_some((t, q))
        })
        .take(2 * h + 3)
        .collect::<Vec<_>>();
    assert_eq!(samples.len(), 2 * h + 3);
    let p = witness::reconstruct(f, h, &samples);
    witness::verify(g, h, label_at(g, e, &r.v, 0), &p);
    for (t, q) in samples {
        assert_eq!(affine(f, &p, t), q)
    }
    assert_eq!(evaluate::point(f, &p, r.s), r.q);
    p
}
pub fn emit(g: &Geometry, e: Option<&Extra>, id: usize, folder: &str, requests: &[Request]) {
    let mut data = String::from("s\tx\ty\theight\tlength\textremal\tlabel\tX\tY\tZ\n");
    let mut cases = data.clone();
    let mut kept = HashSet::new();
    let mut samples = 0usize;
    let max = requests.iter().map(|r| r.h).max();
    for group in requests.chunks(512) {
        let parts = std::thread::scope(|scope| {
            group
                .chunks(128)
                .map(|batch| {
                    scope.spawn(move || {
                        batch
                            .iter()
                            .map(|r| polynomial(g, e, r))
                            .collect::<Vec<_>>()
                    })
                })
                .collect::<Vec<_>>()
                .into_iter()
                .flat_map(|h| h.join().unwrap())
                .collect::<Vec<_>>()
        });
        for (r, p) in group.iter().zip(parts) {
            let line = format!(
                "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
                r.s,
                coords(r.q),
                r.h,
                r.length,
                u8::from(r.extremal),
                list(&r.v),
                list(&p[0]),
                list(&p[1]),
                list(&p[2])
            );
            if (r.length > 4 && kept.insert(0))
                || (Some(r.h) == max && kept.insert(1))
                || r.s == g.short.f.p && kept.insert(2)
            {
                cases += &line
            }
            data += &line;
            samples += 2 * r.h as usize + 3;
        }
    }
    std::fs::write(format!("{folder}/sections-{id}.tsv"), data).unwrap();
    std::fs::write(format!("{folder}/examples-{id}.tsv"), cases).unwrap();
    println!("SECTIONS {id} orbits={} samples={samples}", requests.len());
}
