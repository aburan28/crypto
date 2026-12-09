fn main() {
    for x in [0u16, 1, 7, 31, 255, 65535] {
        let a = archive_fixture::evaluate(u64::from(x));
        assert_eq!(a, archive_fixture::generic(x));
        println!("{x}:{a}");
    }
    assert_eq!(archive_fixture::tls(), 9);
    assert_eq!(archive_fixture::tls(), 10);
    assert!(std::panic::catch_unwind(|| archive_fixture::invoke(|| panic!("partial-link-fixture-canary"))).is_err());
    println!("TLS and unwinding passed");
}
