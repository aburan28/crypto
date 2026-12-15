#[path = "../../src/hash/sha256.rs"]
#[allow(dead_code)]
mod sha256_impl;

use std::fs;
use std::path::Path;

const P: u64 = 223;
const A: u64 = 1;
const B: u64 = 25;
const NU: u64 = 3;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct F2(u64, u64);

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Point {
    O,
    A(F2, F2),
}

fn add(x: u64, y: u64) -> u64 {
    (x + y) % P
}

fn sub(x: u64, y: u64) -> u64 {
    (x + P - y) % P
}

fn mul(x: u64, y: u64) -> u64 {
    ((x as u128 * y as u128) % P as u128) as u64
}

fn pow(mut x: u64, mut n: u64) -> u64 {
    let mut out = 1_u64;
    while n != 0 {
        if n & 1 == 1 {
            out = mul(out, x);
        }
        x = mul(x, x);
        n >>= 1;
    }
    out
}

fn f2_add(x: F2, y: F2) -> F2 {
    F2(add(x.0, y.0), add(x.1, y.1))
}

fn f2_sub(x: F2, y: F2) -> F2 {
    F2(sub(x.0, y.0), sub(x.1, y.1))
}

fn f2_mul(x: F2, y: F2) -> F2 {
    F2(
        add(mul(x.0, y.0), mul(NU, mul(x.1, y.1))),
        add(mul(x.0, y.1), mul(x.1, y.0)),
    )
}

fn f2_inv(x: F2) -> Result<F2, String> {
    let norm = sub(mul(x.0, x.0), mul(NU, mul(x.1, x.1)));
    if norm == 0 {
        return Err("mutation builder zero denominator".to_string());
    }
    let inv = pow(norm, P - 2);
    Ok(F2(mul(x.0, inv), mul((P - x.1) % P, inv)))
}

fn f2_div(x: F2, y: F2) -> Result<F2, String> {
    Ok(f2_mul(x, f2_inv(y)?))
}

fn point_add(left: Point, right: Point) -> Result<Point, String> {
    let (Point::A(x1, y1), Point::A(x2, y2)) = (left, right) else {
        return Ok(if left == Point::O { right } else { left });
    };
    if x1 == x2 && f2_add(y1, y2) == F2(0, 0) {
        return Ok(Point::O);
    }
    let slope = if left == right {
        f2_div(
            f2_add(f2_mul(F2(3, 0), f2_mul(x1, x1)), F2(A, 0)),
            f2_mul(F2(2, 0), y1),
        )?
    } else {
        f2_div(f2_sub(y2, y1), f2_sub(x2, x1))?
    };
    let x3 = f2_sub(f2_sub(f2_mul(slope, slope), x1), x2);
    let y3 = f2_sub(f2_mul(slope, f2_sub(x1, x3)), y1);
    Ok(Point::A(x3, y3))
}

fn tuple(point: Point) -> Result<[u64; 4], String> {
    match point {
        Point::O => Err("mutation builder encountered infinity".to_string()),
        Point::A(F2(x0, x1), F2(y0, y1)) => Ok([x0, x1, y0, y1]),
    }
}

fn sha_hex(bytes: &[u8]) -> String {
    sha256_impl::sha256(bytes)
        .iter()
        .map(|x| format!("{x:02x}"))
        .collect()
}

fn first_two_nonrational() -> Result<([u64; 4], [u64; 4]), String> {
    let rational = Point::A(F2(153, 0), F2(44, 0));
    let mut fiber = Vec::new();
    for x in 0..P {
        let rhs = add(add(mul(mul(x, x), x), mul(A, x)), B);
        for beta in 0..P {
            if mul(NU, mul(beta, beta)) == rhs {
                let translated = point_add(rational, Point::A(F2(x, 0), F2(0, beta)))?;
                if translated != rational {
                    fiber.push(tuple(translated)?);
                }
            }
        }
    }
    fiber.sort();
    fiber.dedup();
    if fiber.len() != 248 {
        return Err(format!(
            "mutation builder fiber size {} != 248",
            fiber.len()
        ));
    }
    Ok((fiber[0], fiber[1]))
}

fn mutate(result_path: &Path, input: &Path, output_dir: &Path) -> Result<(), String> {
    let result_text = fs::read_to_string(result_path).map_err(|e| e.to_string())?;
    let text = fs::read_to_string(input).map_err(|e| e.to_string())?;
    let mut rows: Vec<Vec<String>> = text
        .lines()
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect();
    if rows.len() != 1243 || rows[0].len() != 21 || rows[1].len() != 21 {
        return Err("mutation builder ledger shape mismatch".to_string());
    }
    let (least, next) = first_two_nonrational()?;
    let recorded = [
        rows[1][6].parse::<u64>().map_err(|e| e.to_string())?,
        rows[1][7].parse::<u64>().map_err(|e| e.to_string())?,
        rows[1][8].parse::<u64>().map_err(|e| e.to_string())?,
        rows[1][9].parse::<u64>().map_err(|e| e.to_string())?,
    ];
    if recorded != least || next <= least {
        return Err("mutation builder selector-order precondition failed".to_string());
    }
    fs::create_dir_all(output_dir).map_err(|e| e.to_string())?;

    let render = |table: &[Vec<String>]| {
        let mut out = table
            .iter()
            .map(|row| row.join("\t"))
            .collect::<Vec<_>>()
            .join("\n");
        out.push('\n');
        out
    };
    let original_hash = sha_hex(text.as_bytes());
    if !result_text.contains(&format!("\"ledger_sha256\":\"{original_hash}\"")) {
        return Err("mutation builder original ledger hash is not bound".to_string());
    }
    let write_case = |name: &str, table: &[Vec<String>]| -> Result<(), String> {
        let ledger_text = render(table);
        let ledger_hash = sha_hex(ledger_text.as_bytes());
        let result = result_text.replacen(&original_hash, &ledger_hash, 1);
        if result == result_text {
            return Err(format!("mutation builder failed to bind {name} hash"));
        }
        fs::write(output_dir.join(format!("mutation-{name}.tsv")), ledger_text)
            .map_err(|e| e.to_string())?;
        fs::write(output_dir.join(format!("result-{name}.json")), result)
            .map_err(|e| e.to_string())?;
        Ok(())
    };

    let mut selected = rows.clone();
    for (field, value) in (6..10).zip(next) {
        selected[1][field] = value.to_string();
    }
    write_case("selected", &selected)?;

    let bit = rows[1][11].parse::<u8>().map_err(|e| e.to_string())?;
    if bit > 1 {
        return Err("mutation builder nonbinary candidate".to_string());
    }
    rows[1][11] = (1 - bit).to_string();
    write_case("bit", &rows)?;

    let mut digest = selected;
    digest[1] = text
        .lines()
        .nth(1)
        .ok_or("mutation builder missing row")?
        .split('\t')
        .map(str::to_string)
        .collect();
    let old = &digest[1][17];
    if old.len() != 64 {
        return Err("mutation builder histogram digest width".to_string());
    }
    let replacement = if old.ends_with('0') { '1' } else { '0' };
    digest[1][17].replace_range(63..64, &replacement.to_string());
    write_case("digest", &digest)?;
    println!(
        "h118 mutation builder: pass recorded={least:?} next={next:?} bit={bit}->{}",
        1 - bit
    );
    Ok(())
}

fn selftest() -> Result<(), String> {
    let (least, next) = first_two_nonrational()?;
    if least != [0, 48, 218, 0] || next <= least {
        return Err("H118 mutation builder self-test mismatch".to_string());
    }
    println!("h118 mutation builder selftest: pass least={least:?} next={next:?}");
    Ok(())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let result = match args.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, command, result_path, input, output] if command == "mutate" => {
            mutate(Path::new(result_path), Path::new(input), Path::new(output))
        }
        _ => Err(
            "usage: h118_oriented_signed_holonomy_mutate --selftest | mutate RESULT LEDGER OUTPUT_DIR".to_string(),
        ),
    };
    if let Err(error) = result {
        eprintln!("h118 mutation builder error: {error}");
        std::process::exit(1);
    }
}
