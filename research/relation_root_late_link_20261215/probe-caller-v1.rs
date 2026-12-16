fn main() {
    // Deliberate edge cases, no selection seed or benchmark clock.
    let values = [0, 1, 63, 64, 65, 1 << 63, u64::MAX - 1, u64::MAX];
    for value in values {
        let actual = late_link_probe::late_link_identity(std::hint::black_box(value));
        assert_eq!(actual, value);
    }
    println!("compiler-only caller: 8 identity checks pass");
}
