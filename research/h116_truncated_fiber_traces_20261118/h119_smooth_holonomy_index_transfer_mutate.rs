#[path = "../../src/hash/sha256.rs"]
#[allow(dead_code)]
mod sha256_impl;

use std::fs;
use std::path::Path;

const P: u64 = 599;
const A: u64 = 1;
const B: u64 = 318;
const NU: u64 = 7;
const R: u64 = 563;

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
    let mut z = 1;
    while n > 0 {
        if n & 1 == 1 {
            z = mul(z, x);
        }
        x = mul(x, x);
        n >>= 1;
    }
    z
}
fn fadd(x: F2, y: F2) -> F2 {
    F2(add(x.0, y.0), add(x.1, y.1))
}
fn fsub(x: F2, y: F2) -> F2 {
    F2(sub(x.0, y.0), sub(x.1, y.1))
}
fn fmul(x: F2, y: F2) -> F2 {
    F2(
        add(mul(x.0, y.0), mul(NU, mul(x.1, y.1))),
        add(mul(x.0, y.1), mul(x.1, y.0)),
    )
}
fn finv(x: F2) -> Result<F2, String> {
    let n = sub(mul(x.0, x.0), mul(NU, mul(x.1, x.1)));
    if n == 0 {
        return Err("mutation zero denominator".to_string());
    }
    let i = pow(n, P - 2);
    Ok(F2(mul(x.0, i), mul((P - x.1) % P, i)))
}
fn point_add(left: Point, right: Point) -> Result<Point, String> {
    let (Point::A(x1, y1), Point::A(x2, y2)) = (left, right) else {
        return Ok(if left == Point::O { right } else { left });
    };
    if x1 == x2 && fadd(y1, y2) == F2(0, 0) {
        return Ok(Point::O);
    }
    let s = if left == right {
        fmul(
            fadd(fmul(F2(3, 0), fmul(x1, x1)), F2(A, 0)),
            finv(fmul(F2(2, 0), y1))?,
        )
    } else {
        fmul(fsub(y2, y1), finv(fsub(x2, x1))?)
    };
    let x3 = fsub(fsub(fmul(s, s), x1), x2);
    let y3 = fsub(fmul(s, fsub(x1, x3)), y1);
    Ok(Point::A(x3, y3))
}
fn point_mul(mut n: u64, mut point: Point) -> Result<Point, String> {
    let mut out = Point::O;
    while n > 0 {
        if n & 1 == 1 {
            out = point_add(out, point)?
        }
        n >>= 1;
        if n > 0 {
            point = point_add(point, point)?
        }
    }
    Ok(out)
}
fn tuple(point: Point) -> Result<[u64; 4], String> {
    match point {
        Point::O => Err("mutation infinity".to_string()),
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
    let generator = Point::A(F2(0, 0), F2(133, 0));
    let rational = point_mul((R + 1) / 2, generator)?;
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
    if fiber.len() != 636 {
        return Err(format!("mutation fiber size {} != 636", fiber.len()));
    }
    Ok((fiber[0], fiber[1]))
}

fn render(table: &[Vec<String>]) -> String {
    let mut out = table
        .iter()
        .map(|r| r.join("\t"))
        .collect::<Vec<_>>()
        .join("\n");
    out.push('\n');
    out
}

fn mutate(result_path: &Path, ledger_path: &Path, output_dir: &Path) -> Result<(), String> {
    let result_text = fs::read_to_string(result_path).map_err(|e| e.to_string())?;
    let ledger_text = fs::read_to_string(ledger_path).map_err(|e| e.to_string())?;
    let rows: Vec<Vec<String>> = ledger_text
        .lines()
        .map(|line| line.split('\t').map(str::to_string).collect())
        .collect();
    if rows.len() != 2517 || rows[0].len() != 20 || rows[1].len() != 20 {
        return Err("mutation ledger shape".to_string());
    }
    let original_hash = sha_hex(ledger_text.as_bytes());
    if !result_text.contains(&format!("\"ledger_sha256\":\"{original_hash}\"")) {
        return Err("mutation result does not bind ledger".to_string());
    }
    fs::create_dir_all(output_dir).map_err(|e| e.to_string())?;
    let write_case = |name: &str,
                      table: &[Vec<String>],
                      result_override: Option<String>|
     -> Result<(), String> {
        let text = render(table);
        let hash = sha_hex(text.as_bytes());
        let result =
            result_override.unwrap_or_else(|| result_text.replacen(&original_hash, &hash, 1));
        fs::write(output_dir.join(format!("mutation-{name}.tsv")), text)
            .map_err(|e| e.to_string())?;
        fs::write(output_dir.join(format!("result-{name}.json")), result)
            .map_err(|e| e.to_string())?;
        Ok(())
    };

    let (least, next) = first_two_nonrational()?;
    let recorded: [u64; 4] = [
        rows[1][6].parse::<u64>().map_err(|_| "selected number")?,
        rows[1][7].parse::<u64>().map_err(|_| "selected number")?,
        rows[1][8].parse::<u64>().map_err(|_| "selected number")?,
        rows[1][9].parse::<u64>().map_err(|_| "selected number")?,
    ];
    if recorded != least || next <= least {
        return Err("mutation selector precondition".to_string());
    }
    let mut selected = rows.clone();
    for (field, value) in (6..10).zip(next) {
        selected[1][field] = value.to_string();
    }
    write_case("selected", &selected, None)?;

    let mut index = rows.clone();
    let old_index = index[1][11].parse::<u64>().map_err(|_| "index number")?;
    index[1][11] = ((old_index + 1) % 637).to_string();
    write_case("index", &index, None)?;

    let generator_needle = "\"anti_generator\":\"4,41\"";
    let generator_result =
        result_text.replacen(generator_needle, "\"anti_generator\":\"4,558\"", 1);
    if generator_result == result_text {
        return Err("mutation anti-generator field missing".to_string());
    }
    write_case("generator", &rows, Some(generator_result))?;

    let mut affine = rows.clone();
    let old_hat = affine[3][17]
        .parse::<u64>()
        .map_err(|_| "affine witness unavailable")?;
    affine[3][17] = (old_hat + 1).to_string();
    write_case("affine", &affine, None)?;
    println!("h119 mutation builder: pass selected={least:?}->{next:?} index={old_index}->{} affine={old_hat}->{}",(old_index+1)%637,old_hat+1);
    Ok(())
}

fn selftest() -> Result<(), String> {
    let (least, next) = first_two_nonrational()?;
    if next <= least {
        return Err("mutation ordering selftest".to_string());
    }
    println!("h119 mutation builder selftest: pass least={least:?} next={next:?}");
    Ok(())
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let result=match args.as_slice(){[_,flag]if flag=="--selftest"=>selftest(),[_,command,result,ledger,out]if command=="mutate"=>mutate(Path::new(result),Path::new(ledger),Path::new(out)),_=>Err("usage: h119_smooth_holonomy_index_transfer_mutate --selftest | mutate RESULT LEDGER OUTPUT_DIR".to_string())};
    if let Err(error) = result {
        eprintln!("h119 mutation builder error: {error}");
        std::process::exit(1)
    }
}
