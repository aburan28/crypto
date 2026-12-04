//! Finite affine-torsor conjugacy census for H116.
//!
//! The scientific entry point (`--run`) exhausts `AGL(2, Z/4)` only after
//! the source gate is pushed.  `--selftest` is restricted to the classical
//! `AGL(2, 2) = S_4` control and hand-checked ring identities.

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;
use std::path::Path;
use std::time::Instant;

const PROTOCOL_ID: &str = "H116-CHIRAL-FROBENIUS-AFFINE-TORSOR-001";

type Point = [u8; 2];

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Matrix {
    entries: [u8; 4],
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Affine {
    matrix: Matrix,
    translation: Point,
}

#[derive(Clone, Debug)]
struct ClassRecord {
    representative: Affine,
    members: Vec<usize>,
    signature: String,
}

#[derive(Clone, Debug)]
struct Census {
    modulus: u8,
    matrix_candidates: usize,
    invertible_matrices: usize,
    elements: Vec<Affine>,
    classes: Vec<ClassRecord>,
    signature_classes: BTreeMap<String, Vec<usize>>,
    full_cycle_types: BTreeSet<String>,
    conjugator_applications: u64,
    point_evaluations: u64,
}

fn add_mod(left: u8, right: u8, modulus: u8) -> u8 {
    ((u16::from(left) + u16::from(right)) % u16::from(modulus)) as u8
}

fn mul_mod(left: u8, right: u8, modulus: u8) -> u8 {
    ((u16::from(left) * u16::from(right)) % u16::from(modulus)) as u8
}

fn neg_mod(value: u8, modulus: u8) -> u8 {
    if value == 0 {
        0
    } else {
        modulus - value
    }
}

fn sub_mod(left: u8, right: u8, modulus: u8) -> u8 {
    add_mod(left, neg_mod(right, modulus), modulus)
}

fn scalar_inverse(value: u8, modulus: u8) -> Option<u8> {
    (0..modulus).find(|&candidate| mul_mod(value, candidate, modulus) == 1)
}

impl Matrix {
    fn identity() -> Self {
        Self {
            entries: [1, 0, 0, 1],
        }
    }

    fn determinant(self, modulus: u8) -> u8 {
        sub_mod(
            mul_mod(self.entries[0], self.entries[3], modulus),
            mul_mod(self.entries[1], self.entries[2], modulus),
            modulus,
        )
    }

    fn is_invertible(self, modulus: u8) -> bool {
        scalar_inverse(self.determinant(modulus), modulus).is_some()
    }

    fn apply(self, point: Point, modulus: u8) -> Point {
        [
            add_mod(
                mul_mod(self.entries[0], point[0], modulus),
                mul_mod(self.entries[1], point[1], modulus),
                modulus,
            ),
            add_mod(
                mul_mod(self.entries[2], point[0], modulus),
                mul_mod(self.entries[3], point[1], modulus),
                modulus,
            ),
        ]
    }

    fn compose(self, other: Self, modulus: u8) -> Self {
        let [a, b, c, d] = self.entries;
        let [e, f, g, h] = other.entries;
        Self {
            entries: [
                add_mod(mul_mod(a, e, modulus), mul_mod(b, g, modulus), modulus),
                add_mod(mul_mod(a, f, modulus), mul_mod(b, h, modulus), modulus),
                add_mod(mul_mod(c, e, modulus), mul_mod(d, g, modulus), modulus),
                add_mod(mul_mod(c, f, modulus), mul_mod(d, h, modulus), modulus),
            ],
        }
    }

    fn inverse(self, modulus: u8) -> Result<Self, String> {
        let determinant_inverse = scalar_inverse(self.determinant(modulus), modulus)
            .ok_or("matrix determinant is not a unit")?;
        let [a, b, c, d] = self.entries;
        Ok(Self {
            entries: [
                mul_mod(determinant_inverse, d, modulus),
                mul_mod(determinant_inverse, neg_mod(b, modulus), modulus),
                mul_mod(determinant_inverse, neg_mod(c, modulus), modulus),
                mul_mod(determinant_inverse, a, modulus),
            ],
        })
    }

    fn reduce(self, modulus: u8) -> Self {
        Self {
            entries: self.entries.map(|value| value % modulus),
        }
    }
}

impl Affine {
    fn identity() -> Self {
        Self {
            matrix: Matrix::identity(),
            translation: [0, 0],
        }
    }

    fn apply(self, point: Point, modulus: u8) -> Point {
        let linear = self.matrix.apply(point, modulus);
        [
            add_mod(linear[0], self.translation[0], modulus),
            add_mod(linear[1], self.translation[1], modulus),
        ]
    }

    fn compose(self, other: Self, modulus: u8) -> Self {
        let moved_translation = self.matrix.apply(other.translation, modulus);
        Self {
            matrix: self.matrix.compose(other.matrix, modulus),
            translation: [
                add_mod(moved_translation[0], self.translation[0], modulus),
                add_mod(moved_translation[1], self.translation[1], modulus),
            ],
        }
    }

    fn inverse(self, modulus: u8) -> Result<Self, String> {
        let matrix = self.matrix.inverse(modulus)?;
        let moved = matrix.apply(self.translation, modulus);
        Ok(Self {
            matrix,
            translation: [neg_mod(moved[0], modulus), neg_mod(moved[1], modulus)],
        })
    }

    fn reduce(self, modulus: u8) -> Self {
        Self {
            matrix: self.matrix.reduce(modulus),
            translation: self.translation.map(|value| value % modulus),
        }
    }
}

fn points(modulus: u8) -> Vec<Point> {
    let mut output = Vec::with_capacity(usize::from(modulus).pow(2));
    for first in 0..modulus {
        for second in 0..modulus {
            output.push([first, second]);
        }
    }
    output
}

fn point_index(point: Point, modulus: u8) -> usize {
    usize::from(point[0]) * usize::from(modulus) + usize::from(point[1])
}

fn enumerate_matrices(modulus: u8) -> Vec<Matrix> {
    let mut matrices = Vec::new();
    for a in 0..modulus {
        for b in 0..modulus {
            for c in 0..modulus {
                for d in 0..modulus {
                    let matrix = Matrix {
                        entries: [a, b, c, d],
                    };
                    if matrix.is_invertible(modulus) {
                        matrices.push(matrix);
                    }
                }
            }
        }
    }
    matrices
}

fn enumerate_affine(modulus: u8) -> Vec<Affine> {
    let mut elements = Vec::new();
    for matrix in enumerate_matrices(modulus) {
        for translation in points(modulus) {
            elements.push(Affine {
                matrix,
                translation,
            });
        }
    }
    elements.sort();
    elements
}

fn action_permutation(element: Affine, modulus: u8) -> Result<Vec<usize>, String> {
    let domain = points(modulus);
    let permutation: Vec<usize> = domain
        .iter()
        .map(|&point| point_index(element.apply(point, modulus), modulus))
        .collect();
    let image: BTreeSet<usize> = permutation.iter().copied().collect();
    if image.len() != domain.len() || image.iter().copied().ne(0..domain.len()) {
        return Err("affine action is not a permutation".to_string());
    }
    Ok(permutation)
}

fn permutation_cycles(permutation: &[usize]) -> Result<Vec<Vec<usize>>, String> {
    let mut seen = vec![false; permutation.len()];
    let mut cycles = Vec::new();
    for start in 0..permutation.len() {
        if seen[start] {
            continue;
        }
        let mut cycle = Vec::new();
        let mut current = start;
        while !seen[current] {
            seen[current] = true;
            cycle.push(current);
            current = *permutation
                .get(current)
                .ok_or("permutation image is out of range")?;
        }
        if current != start {
            return Err("permutation traversal entered an earlier cycle".to_string());
        }
        cycles.push(cycle);
    }
    cycles.sort_by_key(|cycle| (cycle.len(), cycle[0]));
    Ok(cycles)
}

fn count_lengths(cycles: &[Vec<usize>]) -> BTreeMap<usize, usize> {
    let mut counts = BTreeMap::new();
    for cycle in cycles {
        *counts.entry(cycle.len()).or_insert(0) += 1;
    }
    counts
}

fn format_counts(counts: &BTreeMap<usize, usize>) -> String {
    counts
        .iter()
        .map(|(length, count)| format!("{length}x{count}"))
        .collect::<Vec<_>>()
        .join(",")
}

fn full_cycle_type(element: Affine, modulus: u8) -> Result<String, String> {
    let cycles = permutation_cycles(&action_permutation(element, modulus)?)?;
    Ok(format_counts(&count_lengths(&cycles)))
}

fn quotient_decorated_signature(element: Affine, modulus: u8) -> Result<String, String> {
    if modulus % 2 != 0 || modulus < 4 {
        return Err("quotient signature requires an even modulus at least four".to_string());
    }
    let quotient_modulus = modulus / 2;
    let full_points = points(modulus);
    let full_cycles = permutation_cycles(&action_permutation(element, modulus)?)?;
    let quotient_element = element.reduce(quotient_modulus);
    let quotient_cycles =
        permutation_cycles(&action_permutation(quotient_element, quotient_modulus)?)?;

    let mut quotient_orbit_of = vec![usize::MAX; points(quotient_modulus).len()];
    for (orbit_index, orbit) in quotient_cycles.iter().enumerate() {
        for &point in orbit {
            quotient_orbit_of[point] = orbit_index;
        }
    }
    if quotient_orbit_of.contains(&usize::MAX) {
        return Err("quotient orbit lookup is incomplete".to_string());
    }

    let mut leaf_counts = vec![BTreeMap::<usize, usize>::new(); quotient_cycles.len()];
    for cycle in &full_cycles {
        let first = full_points[cycle[0]];
        let quotient_point = [first[0] % quotient_modulus, first[1] % quotient_modulus];
        let orbit_index = quotient_orbit_of[point_index(quotient_point, quotient_modulus)];
        for &point_index_full in cycle {
            let point = full_points[point_index_full];
            let quotient = [point[0] % quotient_modulus, point[1] % quotient_modulus];
            if quotient_orbit_of[point_index(quotient, quotient_modulus)] != orbit_index {
                return Err("a leaf cycle crosses quotient orbits".to_string());
            }
        }
        *leaf_counts[orbit_index].entry(cycle.len()).or_insert(0) += 1;
    }

    let fiber_size = (usize::from(modulus) / usize::from(quotient_modulus)).pow(2);
    let mut profiles = Vec::with_capacity(quotient_cycles.len());
    for (orbit_index, orbit) in quotient_cycles.iter().enumerate() {
        let weighted_leaf_count: usize = leaf_counts[orbit_index]
            .iter()
            .map(|(length, count)| length * count)
            .sum();
        if weighted_leaf_count != fiber_size * orbit.len() {
            return Err("quotient profile does not partition its leaf fibers".to_string());
        }
        profiles.push(format!(
            "q{}[{}]",
            orbit.len(),
            format_counts(&leaf_counts[orbit_index])
        ));
    }
    profiles.sort();
    Ok(format!(
        "full={}|parents={}",
        format_counts(&count_lengths(&full_cycles)),
        profiles.join(";")
    ))
}

fn validate_group(elements: &[Affine], modulus: u8) -> Result<(), String> {
    let identity = Affine::identity();
    let element_set: BTreeSet<Affine> = elements.iter().copied().collect();
    if element_set.len() != elements.len() {
        return Err("affine enumeration contains duplicates".to_string());
    }
    for &element in elements {
        let inverse = element.inverse(modulus)?;
        if element.compose(inverse, modulus) != identity
            || inverse.compose(element, modulus) != identity
        {
            return Err("affine inverse identity failed".to_string());
        }
        if !element_set.contains(&inverse) {
            return Err("affine inverse is absent from the enumeration".to_string());
        }
        action_permutation(element, modulus)?;
        if modulus >= 4 {
            let reduced = element.reduce(modulus / 2);
            for point in points(modulus) {
                let acted = element.apply(point, modulus);
                let reduced_point = [point[0] % (modulus / 2), point[1] % (modulus / 2)];
                let reduced_acted = [acted[0] % (modulus / 2), acted[1] % (modulus / 2)];
                if reduced.apply(reduced_point, modulus / 2) != reduced_acted {
                    return Err("affine action does not commute with reduction".to_string());
                }
            }
        }
    }
    Ok(())
}

fn conjugacy_census(modulus: u8, quotient_signature: bool) -> Result<Census, String> {
    let matrix_candidates = usize::from(modulus).pow(4);
    let matrices = enumerate_matrices(modulus);
    let invertible_matrices = matrices.len();
    let elements = enumerate_affine(modulus);
    validate_group(&elements, modulus)?;

    let element_index: BTreeMap<Affine, usize> = elements
        .iter()
        .copied()
        .enumerate()
        .map(|(index, element)| (element, index))
        .collect();
    let inverses: Vec<Affine> = elements
        .iter()
        .map(|&element| element.inverse(modulus))
        .collect::<Result<_, _>>()?;
    let signatures: Vec<String> = elements
        .iter()
        .map(|&element| {
            if quotient_signature {
                quotient_decorated_signature(element, modulus)
            } else {
                full_cycle_type(element, modulus)
            }
        })
        .collect::<Result<_, _>>()?;
    let full_cycle_types: BTreeSet<String> = elements
        .iter()
        .map(|&element| full_cycle_type(element, modulus))
        .collect::<Result<_, _>>()?;

    let mut unassigned: BTreeSet<usize> = (0..elements.len()).collect();
    let mut classes = Vec::new();
    let mut conjugator_applications = 0_u64;
    while let Some(&representative_index) = unassigned.iter().next() {
        let representative = elements[representative_index];
        let mut members = BTreeSet::new();
        for (&conjugator, &conjugator_inverse) in elements.iter().zip(&inverses) {
            let conjugate = conjugator
                .compose(representative, modulus)
                .compose(conjugator_inverse, modulus);
            let index = *element_index
                .get(&conjugate)
                .ok_or("conjugate is absent from affine enumeration")?;
            members.insert(index);
            conjugator_applications += 1;
        }
        if !members.contains(&representative_index) {
            return Err("conjugacy class omits its representative".to_string());
        }
        let signature = signatures[representative_index].clone();
        if members.iter().any(|&index| signatures[index] != signature) {
            return Err("frozen signature is not conjugacy invariant".to_string());
        }
        for &member in &members {
            if !unassigned.remove(&member) {
                return Err("conjugacy classes overlap".to_string());
            }
        }
        classes.push(ClassRecord {
            representative,
            members: members.into_iter().collect(),
            signature,
        });
    }

    if classes
        .iter()
        .map(|class| class.members.len())
        .sum::<usize>()
        != elements.len()
    {
        return Err("conjugacy classes do not partition the affine group".to_string());
    }
    let mut signature_classes = BTreeMap::<String, Vec<usize>>::new();
    for (class_index, class) in classes.iter().enumerate() {
        signature_classes
            .entry(class.signature.clone())
            .or_default()
            .push(class_index);
    }
    let point_count = u64::from(modulus).pow(2);
    let point_evaluations = (elements.len() as u64) * point_count;
    Ok(Census {
        modulus,
        matrix_candidates,
        invertible_matrices,
        elements,
        classes,
        signature_classes,
        full_cycle_types,
        conjugator_applications,
        point_evaluations,
    })
}

fn format_affine(element: Affine) -> String {
    let [a, b, c, d] = element.matrix.entries;
    let [u, v] = element.translation;
    format!("{{\"m\":[[{a},{b}],[{c},{d}]],\"c\":[{u},{v}]}}")
}

fn json_escape(input: &str) -> String {
    let mut output = String::with_capacity(input.len() + 8);
    for character in input.chars() {
        match character {
            '\\' => output.push_str("\\\\"),
            '"' => output.push_str("\\\""),
            '\n' => output.push_str("\\n"),
            '\r' => output.push_str("\\r"),
            '\t' => output.push_str("\\t"),
            _ => output.push(character),
        }
    }
    output
}

fn census_json(census: &Census) -> String {
    let collided: Vec<(&String, &Vec<usize>)> = census
        .signature_classes
        .iter()
        .filter(|(_, classes)| classes.len() > 1)
        .collect();
    let collision_pairs: usize = collided
        .iter()
        .map(|(_, classes)| classes.len() * (classes.len() - 1) / 2)
        .sum();
    let maximum_classes = census
        .signature_classes
        .values()
        .map(Vec::len)
        .max()
        .unwrap_or(0);

    let mut output = String::new();
    output.push_str("{\n");
    output.push_str("  \"schema\":\"h116-affine-torsor-conjugacy-result/v1\",\n");
    output.push_str(&format!("  \"protocol_id\":\"{PROTOCOL_ID}\",\n"));
    output.push_str(&format!("  \"modulus\":{},\n", census.modulus));
    output.push_str(&format!(
        "  \"matrix_candidates\":{},\n  \"invertible_matrices\":{},\n",
        census.matrix_candidates, census.invertible_matrices
    ));
    output.push_str(&format!(
        "  \"affine_elements\":{},\n  \"conjugacy_classes\":{},\n",
        census.elements.len(),
        census.classes.len()
    ));
    output.push_str(&format!(
        "  \"full_cycle_types\":{},\n  \"quotient_decorated_signatures\":{},\n",
        census.full_cycle_types.len(),
        census.signature_classes.len()
    ));
    output.push_str(&format!(
        "  \"collided_signatures\":{},\n  \"collision_pairs\":{},\n",
        collided.len(),
        collision_pairs
    ));
    output.push_str(&format!(
        "  \"maximum_classes_per_signature\":{},\n",
        maximum_classes
    ));
    output.push_str(&format!(
        "  \"class_size_checksum\":{},\n",
        census
            .classes
            .iter()
            .map(|class| class.members.len())
            .sum::<usize>()
    ));
    output.push_str(&format!(
        "  \"conjugator_applications\":{},\n  \"point_evaluations\":{},\n",
        census.conjugator_applications, census.point_evaluations
    ));
    output.push_str("  \"collisions\":[\n");
    for (collision_index, (signature, class_indices)) in collided.iter().enumerate() {
        output.push_str(&format!(
            "    {{\"signature\":\"{}\",\"classes\":[",
            json_escape(signature)
        ));
        for (index_in_collision, &class_index) in class_indices.iter().enumerate() {
            let class = &census.classes[class_index];
            output.push_str(&format!(
                "{{\"class_id\":{},\"size\":{},\"representative\":{}}}",
                class_index,
                class.members.len(),
                format_affine(class.representative)
            ));
            if index_in_collision + 1 != class_indices.len() {
                output.push(',');
            }
        }
        output.push_str("]}");
        if collision_index + 1 != collided.len() {
            output.push(',');
        }
        output.push('\n');
    }
    output.push_str("  ]\n}\n");
    output
}

fn selftest() -> Result<(), String> {
    if add_mod(3, 3, 4) != 2
        || sub_mod(0, 1, 4) != 3
        || mul_mod(3, 3, 4) != 1
        || scalar_inverse(3, 4) != Some(3)
        || scalar_inverse(2, 4).is_some()
    {
        return Err("modular arithmetic fixture failed".to_string());
    }
    let shear = Matrix {
        entries: [1, 1, 0, 1],
    };
    if shear.compose(shear, 2) != Matrix::identity() || shear.inverse(4)?.entries != [1, 3, 0, 1] {
        return Err("matrix fixture failed".to_string());
    }

    let control = conjugacy_census(2, false)?;
    if control.invertible_matrices != 6
        || control.elements.len() != 24
        || control.classes.len() != 5
        || control.full_cycle_types.len() != 5
        || control.signature_classes.len() != 5
        || control
            .signature_classes
            .values()
            .any(|classes| classes.len() != 1)
    {
        return Err("AGL(2,2) class/cycle-type control failed".to_string());
    }
    println!(
        "h116 affine torsor selftest: pass mod2_elements={} mod2_classes={} cycle_types={}",
        control.elements.len(),
        control.classes.len(),
        control.full_cycle_types.len()
    );
    Ok(())
}

fn run(output_path: &Path) -> Result<(), String> {
    let started = Instant::now();
    let census = conjugacy_census(4, true)?;
    if census.invertible_matrices != 96 || census.elements.len() != 1_536 {
        return Err("AGL(2,Z/4) population control failed".to_string());
    }
    let output = census_json(&census);
    fs::write(output_path, output).map_err(|error| format!("write result: {error}"))?;
    let collided = census
        .signature_classes
        .values()
        .filter(|classes| classes.len() > 1)
        .count();
    println!(
        "h116 affine torsor census: elements={} classes={} signatures={} collided_signatures={} elapsed_ms={}",
        census.elements.len(),
        census.classes.len(),
        census.signature_classes.len(),
        collided,
        started.elapsed().as_millis()
    );
    Ok(())
}

fn usage() {
    eprintln!("usage: h116_affine_torsor_conjugacy --selftest | --run OUTPUT.json");
}

fn main() {
    let arguments: Vec<String> = env::args().collect();
    let result = match arguments.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, flag, output] if flag == "--run" => run(Path::new(output)),
        _ => {
            usage();
            Err("invalid arguments".to_string())
        }
    };
    if let Err(error) = result {
        eprintln!("error: {error}");
        std::process::exit(1);
    }
}
