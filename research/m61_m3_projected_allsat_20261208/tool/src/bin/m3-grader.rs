use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::{BTreeSet, HashMap, HashSet};
use std::fs;
use std::path::Path;
use std::time::Instant;

const P: u64 = 131_071;
const A: u64 = P - 3;
const B_COEFF: u64 = 40;
const GROUP_ORDER: u64 = 131_017;
const H: u64 = 37;
const R: u64 = 3_541;
const ROOT_ORDER: usize = 102;
const ROOT_GENERATOR: u64 = 37_206;
const SEED: u64 = 0x6d33_a115_2026_1208;
const RELATION_SCHEMA: &str = "e40.m3-projected-relation/v1";
const FIXTURE_SCHEMA: &str = "e40.m3-projected-fixture-manifest/v1";
const GRADE_SCHEMA: &str = "e40.m3-projected-grade/v1";

#[derive(Clone, Copy, Debug, Eq, Hash, Ord, PartialEq, PartialOrd)]
enum Point {
    Infinity,
    Affine(u64, u64),
}

#[derive(Clone, Copy, Debug, Default, Serialize)]
struct Arithmetic {
    additions: u64,
    scalar_ladder_additions: u64,
    inversions: u64,
    multiplications: u64,
    square_roots: u64,
}

#[derive(Clone, Copy, Debug)]
struct Field {
    p: u64,
}

impl Field {
    fn mul(self, left: u64, right: u64, counts: &mut Arithmetic) -> u64 {
        counts.multiplications += 1;
        (u128::from(left) * u128::from(right) % u128::from(self.p)) as u64
    }

    fn pow(self, mut base: u64, mut exponent: u64, counts: &mut Arithmetic) -> u64 {
        let mut result = 1;
        while exponent != 0 {
            if exponent & 1 != 0 {
                result = self.mul(result, base, counts);
            }
            base = self.mul(base, base, counts);
            exponent >>= 1;
        }
        result
    }

    fn inverse(self, value: u64, counts: &mut Arithmetic) -> Option<u64> {
        if value == 0 {
            return None;
        }
        counts.inversions += 1;
        Some(self.pow(value, self.p - 2, counts))
    }

    fn rhs(self, x: u64, counts: &mut Arithmetic) -> u64 {
        let x2 = self.mul(x, x, counts);
        let x3 = self.mul(x2, x, counts);
        (x3 + self.p - self.mul(3, x, counts) + B_COEFF) % self.p
    }

    fn lift(self, x: u64, counts: &mut Arithmetic) -> Option<Point> {
        let rhs = self.rhs(x, counts);
        if rhs == 0 {
            return Some(Point::Affine(x, 0));
        }
        counts.square_roots += 1;
        let y = self.pow(rhs, (self.p + 1) / 4, counts);
        (self.mul(y, y, counts) == rhs).then_some(Point::Affine(x, y.min(self.p - y)))
    }
}

fn neg(point: Point) -> Point {
    match point {
        Point::Infinity => Point::Infinity,
        Point::Affine(x, y) => Point::Affine(x, if y == 0 { 0 } else { P - y }),
    }
}

fn canonical(point: Point) -> Point {
    match point {
        Point::Infinity => Point::Infinity,
        Point::Affine(x, y) => Point::Affine(x, y.min(if y == 0 { 0 } else { P - y })),
    }
}

fn add(left: Point, right: Point, counts: &mut Arithmetic) -> Point {
    counts.additions += 1;
    match (left, right) {
        (Point::Infinity, point) | (point, Point::Infinity) => point,
        (Point::Affine(x1, y1), Point::Affine(x2, y2)) => {
            if x1 == x2 && (y1 + y2) % P == 0 {
                return Point::Infinity;
            }
            let field = Field { p: P };
            let (numerator, denominator) = if x1 == x2 {
                ((3 * field.mul(x1, x1, counts) + A) % P, 2 * y1 % P)
            } else {
                ((y2 + P - y1) % P, (x2 + P - x1) % P)
            };
            let inverse = field
                .inverse(denominator, counts)
                .expect("nonexceptional EC denominator");
            let slope = field.mul(numerator, inverse, counts);
            let x3 = (field.mul(slope, slope, counts) + 2 * P - x1 - x2) % P;
            let y3 = (field.mul(slope, (x1 + P - x3) % P, counts) + P - y1) % P;
            Point::Affine(x3, y3)
        }
    }
}

fn scalar_mul(mut scalar: u64, mut point: Point, counts: &mut Arithmetic) -> Point {
    let mut result = Point::Infinity;
    while scalar != 0 {
        if scalar & 1 != 0 {
            result = add(result, point, counts);
            counts.scalar_ladder_additions += 1;
        }
        scalar >>= 1;
        if scalar != 0 {
            point = add(point, point, counts);
            counts.scalar_ladder_additions += 1;
        }
    }
    result
}

fn on_curve(point: Point) -> bool {
    match point {
        Point::Infinity => true,
        Point::Affine(x, y) => {
            if x >= P || y >= P {
                return false;
            }
            let mut counts = Arithmetic::default();
            Field { p: P }.mul(y, y, &mut counts) == Field { p: P }.rhs(x, &mut counts)
        }
    }
}

fn point_count() -> u64 {
    let field = Field { p: P };
    let mut count = 1;
    let mut counts = Arithmetic::default();
    for x in 0..P {
        let rhs = field.rhs(x, &mut counts);
        count += if rhs == 0 {
            1
        } else if field.pow(rhs, (P - 1) / 2, &mut counts) == 1 {
            2
        } else {
            0
        };
    }
    count
}

fn root_base() -> Result<(Vec<Point>, Arithmetic), String> {
    let field = Field { p: P };
    let mut counts = Arithmetic::default();
    let mut x = 1;
    let mut raw = 0usize;
    let mut points = Vec::new();
    let mut seen = HashSet::new();
    for _ in 0..ROOT_ORDER {
        if let Some(Point::Affine(_, y)) = field.lift(x, &mut counts) {
            if y != 0 {
                raw += 1;
                let projected = canonical(scalar_mul(H, Point::Affine(x, y), &mut counts));
                if let Point::Affine(px, _) = projected {
                    if seen.insert(px) {
                        if scalar_mul(R, projected, &mut Arithmetic::default()) != Point::Infinity {
                            return Err("projected root point is outside order-r subgroup".into());
                        }
                        points.push(projected);
                    }
                }
            }
        }
        x = field.mul(x, ROOT_GENERATOR, &mut counts);
    }
    if x != 1 || raw != 54 || points.len() != 52 {
        return Err(format!(
            "root fixture mismatch: cycle_end={x}, raw={raw}, nonzero_distinct={}",
            points.len()
        ));
    }
    Ok((points, counts))
}

fn choose_generator(base32: &[Point]) -> Result<(Point, Arithmetic), String> {
    let field = Field { p: P };
    let excluded = base32
        .iter()
        .filter_map(|point| match point {
            Point::Affine(x, _) => Some(*x),
            Point::Infinity => None,
        })
        .collect::<HashSet<_>>();
    let mut counts = Arithmetic::default();
    for x in 0..P {
        if let Some(point) = field.lift(x, &mut counts) {
            let projected = canonical(scalar_mul(H, point, &mut counts));
            if let Point::Affine(px, _) = projected {
                if !excluded.contains(&px)
                    && scalar_mul(R, projected, &mut Arithmetic::default()) == Point::Infinity
                {
                    return Ok((projected, counts));
                }
            }
        }
    }
    Err("failed to find subgroup generator outside B32".into())
}

fn discrete_log(generator: Point, target: Point) -> Option<u64> {
    let mut point = Point::Infinity;
    let mut counts = Arithmetic::default();
    for scalar in 0..R {
        if point == target {
            return Some(scalar);
        }
        point = add(point, generator, &mut counts);
    }
    None
}

#[derive(Clone, Copy, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
struct Affine {
    x: u64,
    y: u64,
}

impl TryFrom<Point> for Affine {
    type Error = String;

    fn try_from(point: Point) -> Result<Self, Self::Error> {
        match point {
            Point::Infinity => Err("infinity cannot be serialized as affine".into()),
            Point::Affine(x, y) => Ok(Self { x, y }),
        }
    }
}

impl From<Affine> for Point {
    fn from(point: Affine) -> Self {
        Self::Affine(point.x, point.y)
    }
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
struct CurveSpec {
    p: u64,
    a: u64,
    b: u64,
    order: Option<u64>,
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
struct Relation {
    schema: String,
    case_id: String,
    curve: CurveSpec,
    subgroup_order: u64,
    cofactor: u64,
    target: Affine,
    points: Vec<Affine>,
}

impl Relation {
    fn from_points(case_id: String, target: Point, points: &[Point]) -> Result<Self, String> {
        Ok(Self {
            schema: RELATION_SCHEMA.into(),
            case_id,
            curve: CurveSpec {
                p: P,
                a: A,
                b: B_COEFF,
                order: Some(GROUP_ORDER),
            },
            subgroup_order: R,
            cofactor: H,
            target: target.try_into()?,
            points: points
                .iter()
                .copied()
                .map(Affine::try_from)
                .collect::<Result<Vec<_>, _>>()?,
        })
    }

    fn validate_registered(&self) -> Result<Vec<Point>, String> {
        if self.schema != RELATION_SCHEMA
            || self.curve
                != (CurveSpec {
                    p: P,
                    a: A,
                    b: B_COEFF,
                    order: Some(GROUP_ORDER),
                })
            || self.subgroup_order != R
            || self.cofactor != H
        {
            return Err("relation parameters differ from registered fixture".into());
        }
        let target: Point = self.target.into();
        if !on_curve(target) || scalar_mul(R, target, &mut Arithmetic::default()) != Point::Infinity
        {
            return Err("relation target fails independent subgroup validation".into());
        }
        let points = self
            .points
            .iter()
            .copied()
            .map(Point::from)
            .collect::<Vec<_>>();
        if points.len() < 3 {
            return Err("relation has fewer than three points".into());
        }
        let (expected, _) = root_base()?;
        if points != expected[..points.len()] {
            return Err("relation base is not the registered nested root prefix".into());
        }
        Ok(points)
    }
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize)]
struct Witness {
    indices: [usize; 3],
    signs: [bool; 3],
}

fn replay(points: &[Point], witness: Witness, counts: &mut Arithmetic) -> Point {
    let signed = |slot: usize| {
        let point = points[witness.indices[slot]];
        if witness.signs[slot] {
            neg(point)
        } else {
            point
        }
    };
    add(add(signed(0), signed(1), counts), signed(2), counts)
}

fn truth(points: &[Point], target: Point) -> (BTreeSet<Witness>, u64, Arithmetic) {
    let mut result = BTreeSet::new();
    let mut assignments = 0;
    let mut counts = Arithmetic::default();
    for i in 0..points.len() {
        for j in i + 1..points.len() {
            for k in j + 1..points.len() {
                for mask in 0u8..8 {
                    assignments += 1;
                    let witness = Witness {
                        indices: [i, j, k],
                        signs: std::array::from_fn(|bit| mask & (1 << bit) != 0),
                    };
                    if replay(points, witness, &mut counts) == target {
                        result.insert(witness);
                    }
                }
            }
        }
    }
    (result, assignments, counts)
}

#[derive(Clone, Copy)]
struct Pair {
    i: usize,
    j: usize,
    sign_i: bool,
    sign_j: bool,
}

#[derive(Serialize)]
struct NativeCounts {
    pair_entries: usize,
    pair_table_distinct_keys: usize,
    pair_table_payload_bytes_lower_bound: usize,
    setup_group_additions: u64,
    query_probes: u64,
    query_group_additions: u64,
    raw_hits: u64,
    filtered_overlapping_or_unordered: u64,
    duplicate_rows: u64,
}

fn native_2plus1(points: &[Point], target: Point) -> (BTreeSet<Witness>, NativeCounts) {
    let mut table: HashMap<Point, Vec<Pair>> = HashMap::new();
    let mut setup = Arithmetic::default();
    let mut pair_entries = 0;
    for i in 0..points.len() {
        for j in i + 1..points.len() {
            for mask in 0u8..4 {
                let left = if mask & 1 != 0 {
                    neg(points[i])
                } else {
                    points[i]
                };
                let right = if mask & 2 != 0 {
                    neg(points[j])
                } else {
                    points[j]
                };
                table
                    .entry(add(left, right, &mut setup))
                    .or_default()
                    .push(Pair {
                        i,
                        j,
                        sign_i: mask & 1 != 0,
                        sign_j: mask & 2 != 0,
                    });
                pair_entries += 1;
            }
        }
    }
    let mut rows = BTreeSet::new();
    let mut query = Arithmetic::default();
    let mut probes = 0;
    let mut raw_hits = 0;
    let mut filtered = 0;
    let mut duplicates = 0;
    for (k, point) in points.iter().copied().enumerate() {
        for sign_k in [false, true] {
            probes += 1;
            let term = if sign_k { neg(point) } else { point };
            let needed = add(target, neg(term), &mut query);
            if let Some(pairs) = table.get(&needed) {
                for pair in pairs {
                    raw_hits += 1;
                    if pair.j >= k {
                        filtered += 1;
                        continue;
                    }
                    let inserted = rows.insert(Witness {
                        indices: [pair.i, pair.j, k],
                        signs: [pair.sign_i, pair.sign_j, sign_k],
                    });
                    duplicates += u64::from(!inserted);
                }
            }
        }
    }
    let payload =
        pair_entries * std::mem::size_of::<Pair>() + table.len() * std::mem::size_of::<Point>();
    (
        rows,
        NativeCounts {
            pair_entries,
            pair_table_distinct_keys: table.len(),
            pair_table_payload_bytes_lower_bound: payload,
            setup_group_additions: setup.additions,
            query_probes: probes,
            query_group_additions: query.additions,
            raw_hits,
            filtered_overlapping_or_unordered: filtered,
            duplicate_rows: duplicates,
        },
    )
}

fn splitmix_next(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e37_79b9_7f4a_7c15);
    let mut value = *state;
    value = (value ^ (value >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
    value = (value ^ (value >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
    value ^ (value >> 31)
}

fn scalar_stream(count: usize) -> Vec<u64> {
    let mut state = SEED;
    let mut seen = HashSet::new();
    let mut scalars = Vec::with_capacity(count);
    while scalars.len() < count {
        let scalar = 1 + splitmix_next(&mut state) % (R - 1);
        if seen.insert(scalar) {
            scalars.push(scalar);
        }
    }
    scalars
}

fn sha256(bytes: &[u8]) -> String {
    Sha256::digest(bytes)
        .iter()
        .map(|byte| format!("{byte:02x}"))
        .collect()
}

fn write_json(path: &Path, value: &impl Serialize) -> Result<String, String> {
    let mut bytes = serde_json::to_vec_pretty(value).map_err(|error| error.to_string())?;
    bytes.push(b'\n');
    fs::write(path, &bytes).map_err(|error| format!("write {}: {error}", path.display()))?;
    Ok(sha256(&bytes))
}

fn read_relation(path: &Path) -> Result<(Relation, Vec<u8>), String> {
    let bytes = fs::read(path).map_err(|error| format!("read {}: {error}", path.display()))?;
    let relation = serde_json::from_slice::<Relation>(&bytes).map_err(|error| error.to_string())?;
    relation.validate_registered()?;
    Ok((relation, bytes))
}

#[derive(Serialize)]
struct TargetManifest {
    id: String,
    class: &'static str,
    public_case: String,
    scalar: u64,
    target: Affine,
    relation_path: String,
    relation_sha256: String,
    truth_models: usize,
}

#[derive(Serialize)]
struct FixtureManifest {
    schema: &'static str,
    p: u64,
    a: u64,
    b: u64,
    group_order: u64,
    subgroup_order: u64,
    cofactor: u64,
    root_order: usize,
    root_generator: u64,
    root_lifts: usize,
    projected_nonzero_distinct: usize,
    base_size: usize,
    semantic_assignments: u64,
    generator: Affine,
    splitmix_seed: u64,
    targets: Vec<TargetManifest>,
    setup_arithmetic: Arithmetic,
    forbidden_candidate_inputs: [&'static str; 7],
    pcc: &'static str,
}

fn fixtures(base_size: usize, output: &Path) -> Result<(), String> {
    if !matches!(base_size, 8 | 16 | 32) {
        return Err("base size must be 8, 16, or 32".into());
    }
    if point_count() != GROUP_ORDER {
        return Err("independent point count differs from registered order".into());
    }
    fs::create_dir_all(output).map_err(|error| format!("create {}: {error}", output.display()))?;
    let (all_points, root_arithmetic) = root_base()?;
    let points = all_points[..base_size].to_vec();
    let (generator, generator_arithmetic) = choose_generator(&all_points[..32])?;
    if !on_curve(generator)
        || scalar_mul(R, generator, &mut Arithmetic::default()) != Point::Infinity
    {
        return Err("selected generator failed subgroup checks".into());
    }

    let mut plant_counts = Arithmetic::default();
    let planted = add(
        add(points[0], points[1], &mut plant_counts),
        neg(points[2]),
        &mut plant_counts,
    );
    if planted == Point::Infinity {
        return Err("registered planted target is infinity".into());
    }
    let planted_scalar = discrete_log(generator, planted).ok_or("planted target has no log")?;
    let (planted_truth, _, _) = truth(&points, planted);
    if !planted_truth.contains(&Witness {
        indices: [0, 1, 2],
        signs: [false, false, true],
    }) {
        return Err("registered planted witness not recovered".into());
    }

    let mut stream_state = SEED;
    let (absent_scalar, absent, absent_truth) = loop {
        let scalar = 1 + splitmix_next(&mut stream_state) % (R - 1);
        let target = scalar_mul(scalar, generator, &mut Arithmetic::default());
        let (models, _, _) = truth(&points, target);
        if models.is_empty() {
            break (scalar, target, models);
        }
    };
    if !absent_truth.is_empty() {
        return Err("absent target selection failed".into());
    }

    let rank_scalars = scalar_stream(16);
    let mut specifications = vec![
        ("planted".to_owned(), "planted", planted_scalar, planted),
        ("absent".to_owned(), "absent", absent_scalar, absent),
    ];
    for (index, scalar) in rank_scalars.into_iter().enumerate() {
        specifications.push((
            format!("rank-{index:02}"),
            "rank",
            scalar,
            scalar_mul(scalar, generator, &mut Arithmetic::default()),
        ));
    }

    let mut targets = Vec::new();
    for (ordinal, (id, class, scalar, target)) in specifications.into_iter().enumerate() {
        let public_case = format!("case-{ordinal:02}");
        let case_id = format!("e40-p{P}-r{R}-b{base_size}-{public_case}");
        let relation = Relation::from_points(case_id, target, &points)?;
        let path = output.join(format!("{public_case}.relation.json"));
        let digest = write_json(&path, &relation)?;
        let (models, _, _) = truth(&points, target);
        targets.push(TargetManifest {
            id,
            class,
            public_case,
            scalar,
            target: target.try_into()?,
            relation_path: path
                .file_name()
                .ok_or("relation path has no filename")?
                .to_string_lossy()
                .into_owned(),
            relation_sha256: digest,
            truth_models: models.len(),
        });
    }
    let semantic_assignments = 8 * u64::try_from(base_size * (base_size - 1) * (base_size - 2) / 6)
        .map_err(|_| "assignment count overflow")?;
    let setup_arithmetic = Arithmetic {
        additions: root_arithmetic.additions
            + generator_arithmetic.additions
            + plant_counts.additions,
        scalar_ladder_additions: root_arithmetic.scalar_ladder_additions
            + generator_arithmetic.scalar_ladder_additions
            + plant_counts.scalar_ladder_additions,
        inversions: root_arithmetic.inversions
            + generator_arithmetic.inversions
            + plant_counts.inversions,
        multiplications: root_arithmetic.multiplications
            + generator_arithmetic.multiplications
            + plant_counts.multiplications,
        square_roots: root_arithmetic.square_roots
            + generator_arithmetic.square_roots
            + plant_counts.square_roots,
    };
    let manifest = FixtureManifest {
        schema: FIXTURE_SCHEMA,
        p: P,
        a: A,
        b: B_COEFF,
        group_order: GROUP_ORDER,
        subgroup_order: R,
        cofactor: H,
        root_order: ROOT_ORDER,
        root_generator: ROOT_GENERATOR,
        root_lifts: 54,
        projected_nonzero_distinct: all_points.len(),
        base_size,
        semantic_assignments,
        generator: generator.try_into()?,
        splitmix_seed: SEED,
        targets,
        setup_arithmetic,
        forbidden_candidate_inputs: [
            "target_scalar",
            "expected_label",
            "planted_witness",
            "factor_base_logarithms",
            "pair_table",
            "truth_inventory",
            "rank_state",
        ],
        pcc: "unverified",
    };
    write_json(&output.join("fixture-manifest.json"), &manifest)?;
    Ok(())
}

#[derive(Serialize)]
struct Grade {
    schema: &'static str,
    case_id: String,
    relation_sha256: String,
    semantic_assignments: u64,
    truth_rows: Vec<Witness>,
    truth_models: usize,
    truth_arithmetic: Arithmetic,
    truth_wall_ns: u128,
    native_rows: Vec<Witness>,
    native_models: usize,
    native_counts: NativeCounts,
    native_wall_ns: u128,
    sets_equal: bool,
    every_row_replayed: bool,
    process_cpu_ns: u128,
    peak_rss_bytes: Option<u64>,
    pcc: &'static str,
}

fn cpu_ns() -> Result<u128, String> {
    let mut value = libc::timespec {
        tv_sec: 0,
        tv_nsec: 0,
    };
    if unsafe { libc::clock_gettime(libc::CLOCK_PROCESS_CPUTIME_ID, &mut value) } != 0 {
        return Err("process CPU clock failed".into());
    }
    Ok(
        u128::try_from(value.tv_sec).map_err(|_| "negative CPU seconds")? * 1_000_000_000
            + u128::try_from(value.tv_nsec).map_err(|_| "negative CPU nanos")?,
    )
}

fn peak_rss_bytes() -> Option<u64> {
    let mut usage: libc::rusage = unsafe { std::mem::zeroed() };
    if unsafe { libc::getrusage(libc::RUSAGE_SELF, &mut usage) } != 0 {
        return None;
    }
    let raw = u64::try_from(usage.ru_maxrss).ok()?;
    #[cfg(target_os = "macos")]
    return Some(raw);
    #[cfg(not(target_os = "macos"))]
    raw.checked_mul(1024)
}

fn grade(relation_path: &Path, output_path: &Path) -> Result<(), String> {
    let cpu_start = cpu_ns()?;
    let (relation, relation_bytes) = read_relation(relation_path)?;
    let points = relation.validate_registered()?;
    let target: Point = relation.target.into();
    let truth_start = Instant::now();
    let (truth_rows, semantic_assignments, truth_arithmetic) = truth(&points, target);
    let truth_wall_ns = truth_start.elapsed().as_nanos();
    let native_start = Instant::now();
    let (native_rows, native_counts) = native_2plus1(&points, target);
    let native_wall_ns = native_start.elapsed().as_nanos();
    if truth_rows != native_rows {
        return Err("native 2+1 set differs from exhaustive truth".into());
    }
    let mut replay_counts = Arithmetic::default();
    let every_row_replayed = truth_rows
        .iter()
        .copied()
        .all(|witness| replay(&points, witness, &mut replay_counts) == target);
    if !every_row_replayed {
        return Err("truth row failed independent replay".into());
    }
    let result = Grade {
        schema: GRADE_SCHEMA,
        case_id: relation.case_id,
        relation_sha256: sha256(&relation_bytes),
        semantic_assignments,
        truth_models: truth_rows.len(),
        truth_rows: truth_rows.iter().copied().collect(),
        truth_arithmetic,
        truth_wall_ns,
        native_models: native_rows.len(),
        native_rows: native_rows.iter().copied().collect(),
        native_counts,
        native_wall_ns,
        sets_equal: true,
        every_row_replayed,
        process_cpu_ns: cpu_ns()? - cpu_start,
        peak_rss_bytes: peak_rss_bytes(),
        pcc: "unverified",
    };
    write_json(output_path, &result)?;
    Ok(())
}

fn self_check() -> Result<(), String> {
    if point_count() != GROUP_ORDER {
        return Err("point-count self-check failed".into());
    }
    let (base, _) = root_base()?;
    let (generator, _) = choose_generator(&base[..32])?;
    if base.len() != 52
        || base.iter().any(|point| !on_curve(*point))
        || base
            .iter()
            .any(|point| scalar_mul(R, *point, &mut Arithmetic::default()) != Point::Infinity)
        || base[..32].contains(&generator)
        || base[..32].contains(&neg(generator))
    {
        return Err("registered fixture self-check failed".into());
    }
    let target = add(
        add(base[0], base[1], &mut Arithmetic::default()),
        neg(base[2]),
        &mut Arithmetic::default(),
    );
    let (expected, assignments, _) = truth(&base[..8], target);
    let (native, _) = native_2plus1(&base[..8], target);
    if assignments != 448 || expected != native || expected.is_empty() {
        return Err("B8 truth/native self-check failed".into());
    }
    println!(
        "SELF_CHECK_OK p={P} order={GROUP_ORDER} r={R} roots={} B8_assignments={assignments} planted_models={}",
        base.len(),
        expected.len()
    );
    Ok(())
}

fn usage() -> String {
    "usage:\n  m3-grader fixtures B OUT_DIR\n  m3-grader grade RELATION OUTPUT\n  m3-grader self-check".into()
}

fn run() -> Result<(), String> {
    let args = std::env::args().collect::<Vec<_>>();
    match args.get(1).map(String::as_str) {
        Some("fixtures") if args.len() == 4 => fixtures(
            args[2]
                .parse::<usize>()
                .map_err(|_| "B must be an integer")?,
            Path::new(&args[3]),
        ),
        Some("grade") if args.len() == 4 => grade(Path::new(&args[2]), Path::new(&args[3])),
        Some("self-check") if args.len() == 2 => self_check(),
        _ => Err(usage()),
    }
}

fn main() {
    if let Err(error) = run() {
        eprintln!("m3-grader: {error}");
        std::process::exit(2);
    }
}
