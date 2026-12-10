fn main() {
    for x in [0u16, 1, 7, 31, 255, 65535] {
        let a = archive_fixture::evaluate(u64::from(x));
        assert_eq!(a, archive_fixture::generic(x));
        println!("{x}:{a}");
    }
}
