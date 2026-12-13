//! Lift count-restricted dual weights back to full inequalities.
//! No restricted class domain is needed by the independent verifier.
use std::path::Path;
const SHIFT: i64 = 100_000_000;

fn lift(data: &str) -> String {
    let (header, rest) = data.split_once('\n').unwrap();
    let mut parts = header.split_whitespace();
    assert_eq!(parts.next(), Some("2"));
    let c = parts.next().unwrap().parse::<i64>().unwrap();
    assert_eq!(parts.next(), Some("22"));
    let g = parts.next().unwrap().parse::<u32>().unwrap();
    let c = i32::try_from(c + SHIFT).unwrap();
    let g = u32::try_from(i64::from(g) + SHIFT).unwrap();
    let mut first = format!("2 {c} 22 {g}");
    for token in parts {
        first.push(' ');
        first.push_str(token);
    }
    format!("{first}\n{rest}")
}

fn main() {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    assert_eq!(args.len(), 2);
    let out = Path::new(&args[1]);
    std::fs::create_dir(out).unwrap();
    for entry in std::fs::read_dir(&args[0]).unwrap() {
        let e = entry.unwrap();
        let file = e.file_name();
        assert!(file.to_str().unwrap().starts_with("22-2-"));
        let s = std::fs::read_to_string(e.path()).unwrap();
        std::fs::write(out.join(file), lift(&s)).unwrap();
    }
}
#[test]
fn keep_decisions() {
    assert_eq!(
        lift("2 -7 22 5 123 -456\nfoo\n"),
        "2 99999993 22 100000005 123 -456\nfoo\n"
    );
}
#[test]
#[should_panic]
fn reject_lower_threshold() {
    lift("2 0 11 0\n");
}
