//! Print one fibre from an exported census, without loading the other fibres.
use std::io::{Read, Seek, SeekFrom};
fn main() {
    let args: Vec<_> = std::env::args().skip(1).collect();
    assert_eq!(args.len(), 3, "usage: read EXPORT_DIR ID S");
    let (dir, id, s) = (&args[0], &args[1], args[2].parse::<usize>().unwrap());
    let rows = std::fs::read_to_string(format!("{dir}/fibres-{id}.tsv")).unwrap();
    let mut sizes = rows
        .lines()
        .skip(1)
        .map(|line| match line.split('\t').nth(2).unwrap() {
            "-" => 0,
            n => n.parse::<usize>().unwrap(),
        });
    let start: usize = sizes.by_ref().take(s).sum();
    let size = sizes.next().expect("parameter outside the base");
    assert!(size > 0, "singular fibre");
    let mut points = std::fs::File::open(format!("{dir}/points-{id}.bin")).unwrap();
    points.seek(SeekFrom::Start((16 * start) as u64)).unwrap();
    let mut bytes = vec![0; 16 * size];
    points.read_exact(&mut bytes).unwrap();
    let text = std::fs::read_to_string(format!("{dir}/labels-{id}.tsv")).unwrap();
    let labels: Vec<_> = text.lines().collect();
    println!("x\ty\theight\tlength\tpure\tsigned_id\tpure_id\tlabel");
    for row in bytes.as_chunks::<16>().0 {
        let coord = |i| u16::from_le_bytes([row[i], row[i + 1]]);
        let show = |i| match coord(i) {
            65535 => "O".to_string(),
            n => n.to_string(),
        };
        let signed = |i: usize| i32::from_le_bytes(row[i..i + 4].try_into().unwrap());
        assert_eq!(coord(0) as usize, s);
        let (best, pure) = (signed(8), signed(12));
        print!("{}\t{}\t", show(2), show(4));
        if best == 0 {
            println!(
                "{}\t-\t-\t-\t-\t-",
                match row[6] {
                    254 => ">18",
                    255 => "outside-L",
                    _ => panic!("invalid miss"),
                }
            );
            continue;
        }
        let lookup = |i: i32, j| {
            labels[i.unsigned_abs() as usize]
                .split('\t')
                .nth(j)
                .unwrap()
        };
        let label = lookup(best, 2)
            .split(',')
            .map(|v| (v.parse::<i32>().unwrap() * best.signum()).to_string())
            .collect::<Vec<_>>()
            .join(",");
        let length = if pure == 0 {
            -1
        } else {
            lookup(pure, 5).split(',').filter(|x| !x.is_empty()).count() as i32
        };
        println!("{}\t{}\t{length}\t{best}\t{pure}\t{label}", row[6], row[7]);
    }
}
