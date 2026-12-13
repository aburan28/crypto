//! Build the numerical subset used by the three frozen replay binaries.
//! The replay checks the generated source digest before compiling it. This
//! deliberately targets these pinned items, not arbitrary Rust syntax.
const F4: &str = include_str!("../../src/cryptanalysis/f4_fp.rs");
const ORDER: &str = include_str!("../../src/cryptanalysis/groebner_f4.rs");
const PRIME: &str = include_str!("../../src/cryptanalysis/challenge_ladder.rs");
const GCD: &str = include_str!("../../src/gcd/int.rs");
const OPS: &str = include_str!("../../src/prime_hyperelliptic/ops.rs");

fn item(source: &str, start: &str) {
    // Each selected item ends in a brace at column zero.
    let anchor = format!("\n{start}");
    assert_eq!(
        source.matches(&anchor).count(),
        1,
        "ambiguous or missing {start}"
    );
    let begin = source.find(&anchor).unwrap() + 1;
    let text = &source[begin..];
    let end = text.find("\n}\n").expect("unterminated item");
    println!("{}", &text[..end + 2]);
}

fn main() {
    println!("pub mod gcd {{ pub mod int {{");
    item(GCD, "#[inline]\npub fn inv_mod_u64(");
    println!("}} }}\npub mod cryptanalysis {{ pub mod challenge_ladder {{");
    for name in ["#[inline]\nfn mulm(", "fn powm(", "pub fn is_prime_u64("] {
        item(PRIME, name);
    }

    // No visitor or JV accounting session is installed for this replay.
    // These observers have no return values. Keep overflow errors fatal.
    // The measured counters live in instrument.rs and are always active.
    const JV: &str = r#"}
mod jv_bitops {
    pub enum Kind { FieldAdd, FieldMul, FieldInv }
    pub fn charge(_: Kind, _: u64) {}
    pub fn words(_: u64) {}"#;
    println!("{JV}");
    item(OPS, "pub fn sort_cost(");
    const VISITOR: &str = r#"}
pub mod f4_fp {
    enum VisitAccountingCounter {
        FieldMultiplications, FieldInversions, WordOperations, SortComparisons, FieldAdditions,
    }
    fn visit_account_charge(_: VisitAccountingCounter, _: u64) {}
    fn visit_account_charge_usize(_: VisitAccountingCounter, _: usize) {}
    fn visit_account_block(code: &str, _: Option<&str>, detail: &str) -> ! {
        panic!("{code}: {detail}")
    }"#;
    println!("{VISITOR}");

    let mut types = F4
        .lines()
        .filter(|line| line.starts_with("pub type Poly = "));
    println!("{}", types.next().expect("missing Poly"));
    assert!(types.next().is_none());
    item(
        ORDER,
        "#[derive(Clone, Copy, Debug, PartialEq, Eq)]\npub enum Ordering {",
    );
    item(ORDER, "pub fn cmp_monomial(");
    for name in [
        "#[derive(Clone, Copy)]\nstruct Barrett {",
        "impl Barrett {",
        "fn count_words(",
        "#[inline]\nfn mulmod(",
        "fn invmod(",
        "fn invmod_barrett_raw(",
        "#[inline]\nfn barrett_mul_raw(",
        "fn scale_monic(",
        "pub fn normalise(",
        "fn normalise_owned(",
    ] {
        item(F4, name);
    }
    println!("}} }}");
}
