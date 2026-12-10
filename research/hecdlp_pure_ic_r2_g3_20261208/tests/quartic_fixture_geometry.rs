use hecdlp_pure_ic_r2_g3_20261208::plane_quartic::PlaneQuartic;

#[test]
fn geometry_inputs_match_the_campaign_fixtures() {
    let mut inputs = include_str!("../check_quartic_geometry.sing")
        .lines()
        .filter(|line| line.starts_with("ring r") || line.starts_with("reportFixture("));

    for p in [127, 257, 521, 1031, 2053] {
        let ring = format!("ring r{p} = {p},(x,y,z),dp;");
        assert_eq!(inputs.next(), Some(ring.as_str()));
        for seed in [7000, 7053, 7106, 7159] {
            let curve = PlaneQuartic::generate_general(p, seed).expect("campaign quartic");
            let coefficients = curve.coeffs.map(|c| c.to_string()).join(", ");
            let row = format!("reportFixture({seed}, intvec({coefficients}));");
            assert_eq!(inputs.next(), Some(row.as_str()), "p={p}, seed={seed}");
        }
    }
    assert_eq!(inputs.next(), None);
}
