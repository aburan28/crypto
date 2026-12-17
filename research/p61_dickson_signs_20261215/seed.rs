// Extract only the frozen public test coefficients. No live RNG or reseeding.
fn main() {
    let raw = include_str!("master.hex").trim_end();
    assert_eq!(raw.len(), 88 * 16);
    let mut coeff = vec![];
    for chunk in raw.as_bytes().chunks_exact(16) {
        let word = u64::from_str_radix(std::str::from_utf8(chunk).unwrap(), 16).unwrap();
        let p = (1u64 << 61) - 1;
        let field = word & p;
        assert_ne!(field, p, "incomplete public panel");
        coeff.push(field);
    }
    let streams = [
        ("study/0/P61/dictionary", &coeff[..24]),
        ("study/0/P61/probe", &coeff[24..]),
    ];
    assert_ne!(streams[0].0, streams[1].0);
    assert_ne!(streams[0].1, &streams[1].1[..24]);
    for v in coeff {
        println!("{v:016x}");
    }
}
