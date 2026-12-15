#[path = "../../src/hash/sha256.rs"]
#[allow(dead_code)]
mod sha256_impl;

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
enum Point {
    Infinity,
    Affine { x: u64, y: u64 },
}

#[derive(Clone, Copy)]
struct Row {
    slug: &'static str,
    p: u64,
    a: u64,
    b: u64,
    r: u64,
    trace: u64,
    m: u64,
    factors: &'static [(u64, u32)],
    j: u64,
    nu: u64,
    gx: u64,
    gy: u64,
    ux: u64,
    uy: u64,
}

const PANEL: [Row; 4] = [
    Row {
        slug: "h119-599-1-318",
        p: 599,
        a: 1,
        b: 318,
        r: 563,
        trace: 37,
        m: 637,
        factors: &[(7, 2), (13, 1)],
        j: 346,
        nu: 7,
        gx: 0,
        gy: 133,
        ux: 4,
        uy: 41,
    },
    Row {
        slug: "h119-643-1-84",
        p: 643,
        a: 1,
        b: 84,
        r: 613,
        trace: 31,
        m: 675,
        factors: &[(3, 3), (5, 2)],
        j: 584,
        nu: 2,
        gx: 1,
        gy: 27,
        ux: 0,
        uy: 148,
    },
    Row {
        slug: "h119-683-1-33",
        p: 683,
        a: 1,
        b: 33,
        r: 653,
        trace: 31,
        m: 715,
        factors: &[(5, 1), (11, 1), (13, 1)],
        j: 110,
        nu: 2,
        gx: 1,
        gy: 214,
        ux: 2,
        uy: 276,
    },
    Row {
        slug: "h119-691-1-26",
        p: 691,
        a: 1,
        b: 26,
        r: 691,
        trace: 1,
        m: 693,
        factors: &[(3, 2), (7, 1), (11, 1)],
        j: 305,
        nu: 2,
        gx: 0,
        gy: 59,
        ux: 3,
        uy: 277,
    },
];

fn add_mod(x: u64, y: u64, p: u64) -> u64 {
    (x + y) % p
}

fn sub_mod(x: u64, y: u64, p: u64) -> u64 {
    (x + p - y) % p
}

fn mul_mod(x: u64, y: u64, p: u64) -> u64 {
    ((x as u128 * y as u128) % p as u128) as u64
}

fn pow_mod(mut x: u64, mut n: u64, p: u64) -> u64 {
    let mut out = 1_u64;
    while n > 0 {
        if n & 1 == 1 {
            out = mul_mod(out, x, p);
        }
        x = mul_mod(x, x, p);
        n >>= 1;
    }
    out
}

fn inv_mod(x: u64, p: u64) -> Result<u64, String> {
    if x == 0 {
        Err("zero denominator".to_string())
    } else {
        Ok(pow_mod(x, p - 2, p))
    }
}

fn legendre(x: u64, p: u64) -> i8 {
    if x == 0 {
        0
    } else if pow_mod(x, (p - 1) / 2, p) == 1 {
        1
    } else {
        -1
    }
}

fn rhs(row: Row, x: u64) -> u64 {
    add_mod(
        add_mod(
            mul_mod(mul_mod(x, x, row.p), x, row.p),
            mul_mod(row.a, x, row.p),
            row.p,
        ),
        row.b,
        row.p,
    )
}

fn point_add(row: Row, left: Point, right: Point, anti: bool) -> Result<Point, String> {
    let (Point::Affine { x: x1, y: y1 }, Point::Affine { x: x2, y: y2 }) = (left, right) else {
        return Ok(if left == Point::Infinity { right } else { left });
    };
    if x1 == x2 && add_mod(y1, y2, row.p) == 0 {
        return Ok(Point::Infinity);
    }
    let slope_coefficient = if left == right {
        let numerator = add_mod(mul_mod(3, mul_mod(x1, x1, row.p), row.p), row.a, row.p);
        let denominator = if anti {
            mul_mod(mul_mod(2, y1, row.p), row.nu, row.p)
        } else {
            mul_mod(2, y1, row.p)
        };
        mul_mod(numerator, inv_mod(denominator, row.p)?, row.p)
    } else {
        mul_mod(
            sub_mod(y2, y1, row.p),
            inv_mod(sub_mod(x2, x1, row.p), row.p)?,
            row.p,
        )
    };
    let slope_square = mul_mod(slope_coefficient, slope_coefficient, row.p);
    let geometric_square = if anti {
        mul_mod(row.nu, slope_square, row.p)
    } else {
        slope_square
    };
    let x3 = sub_mod(sub_mod(geometric_square, x1, row.p), x2, row.p);
    let y3 = sub_mod(
        mul_mod(slope_coefficient, sub_mod(x1, x3, row.p), row.p),
        y1,
        row.p,
    );
    Ok(Point::Affine { x: x3, y: y3 })
}

fn point_mul(row: Row, mut n: u64, mut point: Point, anti: bool) -> Result<Point, String> {
    let mut out = Point::Infinity;
    while n > 0 {
        if n & 1 == 1 {
            out = point_add(row, out, point, anti)?;
        }
        n >>= 1;
        if n > 0 {
            point = point_add(row, point, point, anti)?;
        }
    }
    Ok(out)
}

fn exact_order(
    row: Row,
    point: Point,
    order: u64,
    factors: &[(u64, u32)],
    anti: bool,
) -> Result<bool, String> {
    if point_mul(row, order, point, anti)? != Point::Infinity {
        return Ok(false);
    }
    for &(prime, _) in factors {
        if point_mul(row, order / prime, point, anti)? == Point::Infinity {
            return Ok(false);
        }
    }
    Ok(true)
}

fn factor_product(factors: &[(u64, u32)]) -> u64 {
    factors.iter().map(|(q, e)| q.pow(*e)).product()
}

fn factor_text(factors: &[(u64, u32)]) -> String {
    factors
        .iter()
        .map(|(q, e)| {
            if *e == 1 {
                q.to_string()
            } else {
                format!("{q}^{e}")
            }
        })
        .collect::<Vec<_>>()
        .join("*")
}

fn enumerate(row: Row, anti: bool) -> Vec<Point> {
    let mut out = vec![Point::Infinity];
    for x in 0..row.p {
        for y in 0..row.p {
            let square = mul_mod(y, y, row.p);
            let left = if anti {
                mul_mod(row.nu, square, row.p)
            } else {
                square
            };
            if left == rhs(row, x) {
                out.push(Point::Affine { x, y });
            }
        }
    }
    out
}

fn verify_row(row: Row) -> Result<(), String> {
    if row.r != row.p + 1 - row.trace || row.m != row.p + 1 + row.trace {
        return Err(format!("{} order/trace identity", row.slug));
    }
    if factor_product(row.factors) != row.m || row.factors.iter().any(|(q, _)| *q > 13) {
        return Err(format!("{} factorization", row.slug));
    }
    let nu = (2..row.p)
        .find(|&x| legendre(x, row.p) == -1)
        .ok_or("no nonsquare")?;
    if nu != row.nu {
        return Err(format!("{} nonresidue", row.slug));
    }
    let four_a3 = mul_mod(
        4,
        mul_mod(mul_mod(row.a, row.a, row.p), row.a, row.p),
        row.p,
    );
    let denominator = add_mod(
        four_a3,
        mul_mod(27, mul_mod(row.b, row.b, row.p), row.p),
        row.p,
    );
    let j = mul_mod(
        mul_mod(1728 % row.p, four_a3, row.p),
        inv_mod(denominator, row.p)?,
        row.p,
    );
    if j != row.j {
        return Err(format!("{} j invariant", row.slug));
    }
    let base = enumerate(row, false);
    let anti = enumerate(row, true);
    if base.len() as u64 != row.r || anti.len() as u64 != row.m {
        return Err(format!("{} group cardinality", row.slug));
    }
    let g = Point::Affine {
        x: row.gx,
        y: row.gy,
    };
    let u = Point::Affine {
        x: row.ux,
        y: row.uy,
    };
    if base.iter().copied().find(|p| *p != Point::Infinity) != Some(g) {
        return Err(format!("{} canonical base generator", row.slug));
    }
    if !exact_order(row, g, row.r, &[(row.r, 1)], false)? {
        return Err(format!("{} base order", row.slug));
    }
    let least_anti_generator = anti
        .iter()
        .copied()
        .filter(|p| *p != Point::Infinity)
        .find(|&p| exact_order(row, p, row.m, row.factors, true).unwrap_or(false));
    if least_anti_generator != Some(u) || !exact_order(row, u, row.m, row.factors, true)? {
        return Err(format!("{} canonical anti-fixed generator", row.slug));
    }
    Ok(())
}

fn panel_text() -> String {
    let mut out = "slug\tp\tA\tB\tr\ttrace\tm\tfactors\tj\tnu\tgx\tgy\tux\tuy\n".to_string();
    for row in PANEL {
        out.push_str(&format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\n",
            row.slug,
            row.p,
            row.a,
            row.b,
            row.r,
            row.trace,
            row.m,
            factor_text(row.factors),
            row.j,
            row.nu,
            row.gx,
            row.gy,
            row.ux,
            row.uy
        ));
    }
    out
}

fn main() {
    for row in PANEL {
        if let Err(error) = verify_row(row) {
            eprintln!("h119 panel verifier error: {error}");
            std::process::exit(1);
        }
    }
    let digest = sha256_impl::sha256(panel_text().as_bytes())
        .iter()
        .map(|x| format!("{x:02x}"))
        .collect::<String>();
    if digest != "99ca2143a3ae8853e7c265be5038519cf945f3d138fab086a43418cd57e3b747" {
        eprintln!("h119 panel verifier error: panel digest {digest}");
        std::process::exit(1);
    }
    println!("h119 independent panel verifier: pass curves=4 digest={digest}");
}
