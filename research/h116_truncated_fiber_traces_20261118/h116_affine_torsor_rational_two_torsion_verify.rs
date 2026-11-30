//! Independent verifier for the H116 rational-two-torsion lift screen.
//!
//! This file does not include or call the producer.  It identifies affine
//! classes by minimizing every element over all conjugates, rather than by the
//! producer's partition walk, and compares the complete canonical JSON bytes.

use std::collections::{BTreeMap, BTreeSet};
use std::env;
use std::fs;
use std::path::Path;

const PROTOCOL: &str = "H116-CHIRAL-FROBENIUS-AFFINE-TORSOR-R2T-003";

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd)]
struct Transform([u8; 6]);

fn m(value: i16, modulus: u8) -> u8 {
    value.rem_euclid(i16::from(modulus)) as u8
}

fn det(entries: [u8; 4], modulus: u8) -> u8 {
    m(
        i16::from(entries[0]) * i16::from(entries[3])
            - i16::from(entries[1]) * i16::from(entries[2]),
        modulus,
    )
}

fn unit_inverse(value: u8, modulus: u8) -> Option<u8> {
    (0..modulus).find(|&candidate| {
        (u16::from(value) * u16::from(candidate)) % u16::from(modulus) == 1
    })
}

fn matrix_apply(entries: [u8; 4], point: [u8; 2], modulus: u8) -> [u8; 2] {
    [
        m(
            i16::from(entries[0]) * i16::from(point[0])
                + i16::from(entries[1]) * i16::from(point[1]),
            modulus,
        ),
        m(
            i16::from(entries[2]) * i16::from(point[0])
                + i16::from(entries[3]) * i16::from(point[1]),
            modulus,
        ),
    ]
}

fn matrix_product(left: [u8; 4], right: [u8; 4], modulus: u8) -> [u8; 4] {
    [
        m(
            i16::from(left[0]) * i16::from(right[0])
                + i16::from(left[1]) * i16::from(right[2]),
            modulus,
        ),
        m(
            i16::from(left[0]) * i16::from(right[1])
                + i16::from(left[1]) * i16::from(right[3]),
            modulus,
        ),
        m(
            i16::from(left[2]) * i16::from(right[0])
                + i16::from(left[3]) * i16::from(right[2]),
            modulus,
        ),
        m(
            i16::from(left[2]) * i16::from(right[1])
                + i16::from(left[3]) * i16::from(right[3]),
            modulus,
        ),
    ]
}

fn matrix_inverse(entries: [u8; 4], modulus: u8) -> Result<[u8; 4], String> {
    let inverse = unit_inverse(det(entries, modulus), modulus)
        .ok_or("verifier encountered a singular matrix")?;
    Ok([
        m(i16::from(inverse) * i16::from(entries[3]), modulus),
        m(-i16::from(inverse) * i16::from(entries[1]), modulus),
        m(-i16::from(inverse) * i16::from(entries[2]), modulus),
        m(i16::from(inverse) * i16::from(entries[0]), modulus),
    ])
}

impl Transform {
    fn matrix(self) -> [u8; 4] {
        [self.0[0], self.0[1], self.0[2], self.0[3]]
    }

    fn translation(self) -> [u8; 2] {
        [self.0[4], self.0[5]]
    }

    fn apply(self, point: [u8; 2], modulus: u8) -> [u8; 2] {
        let linear = matrix_apply(self.matrix(), point, modulus);
        [
            m(i16::from(linear[0]) + i16::from(self.0[4]), modulus),
            m(i16::from(linear[1]) + i16::from(self.0[5]), modulus),
        ]
    }

    fn compose(self, other: Self, modulus: u8) -> Self {
        let matrix = matrix_product(self.matrix(), other.matrix(), modulus);
        let moved = matrix_apply(self.matrix(), other.translation(), modulus);
        Self([
            matrix[0],
            matrix[1],
            matrix[2],
            matrix[3],
            m(i16::from(moved[0]) + i16::from(self.0[4]), modulus),
            m(i16::from(moved[1]) + i16::from(self.0[5]), modulus),
        ])
    }

    fn inverse(self, modulus: u8) -> Result<Self, String> {
        let matrix = matrix_inverse(self.matrix(), modulus)?;
        let moved = matrix_apply(matrix, self.translation(), modulus);
        Ok(Self([
            matrix[0],
            matrix[1],
            matrix[2],
            matrix[3],
            m(-i16::from(moved[0]), modulus),
            m(-i16::from(moved[1]), modulus),
        ]))
    }
}

fn points(modulus: u8) -> Vec<[u8; 2]> {
    let mut result = Vec::new();
    for x in 0..modulus {
        for y in 0..modulus {
            result.push([x, y]);
        }
    }
    result
}

fn matrices(modulus: u8) -> Vec<[u8; 4]> {
    let mut result = Vec::new();
    for a in 0..modulus {
        for b in 0..modulus {
            for c in 0..modulus {
                for d in 0..modulus {
                    let entries = [a, b, c, d];
                    if unit_inverse(det(entries, modulus), modulus).is_some() {
                        result.push(entries);
                    }
                }
            }
        }
    }
    result
}

fn affine_group(modulus: u8) -> Vec<Transform> {
    let mut result = Vec::new();
    for matrix in matrices(modulus) {
        for translation in points(modulus) {
            result.push(Transform([
                matrix[0],
                matrix[1],
                matrix[2],
                matrix[3],
                translation[0],
                translation[1],
            ]));
        }
    }
    result.sort();
    result
}

fn canonical_conjugate(
    element: Transform,
    conjugators: &[Transform],
    inverses: &[Transform],
) -> Transform {
    conjugators
        .iter()
        .zip(inverses)
        .map(|(&change, &inverse)| change.compose(element, 4).compose(inverse, 4))
        .min()
        .expect("affine group is nonempty")
}

fn permutation(element: Transform, modulus: u8) -> Result<Vec<usize>, String> {
    let result: Vec<usize> = points(modulus)
        .into_iter()
        .map(|point| {
            let image = element.apply(point, modulus);
            usize::from(image[0]) * usize::from(modulus) + usize::from(image[1])
        })
        .collect();
    let image: BTreeSet<usize> = result.iter().copied().collect();
    if image.len() != result.len() {
        return Err("verifier affine action is not a permutation".to_string());
    }
    Ok(result)
}

fn cycles(permutation: &[usize]) -> Result<Vec<Vec<usize>>, String> {
    let mut seen = vec![false; permutation.len()];
    let mut result = Vec::new();
    for start in 0..permutation.len() {
        if seen[start] {
            continue;
        }
        let mut orbit = Vec::new();
        let mut current = start;
        while !seen[current] {
            seen[current] = true;
            orbit.push(current);
            current = permutation[current];
        }
        if current != start {
            return Err("verifier permutation traversal merged cycles".to_string());
        }
        result.push(orbit);
    }
    Ok(result)
}

fn counts(orbits: &[Vec<usize>]) -> BTreeMap<usize, usize> {
    let mut result = BTreeMap::new();
    for orbit in orbits {
        *result.entry(orbit.len()).or_insert(0) += 1;
    }
    result
}

fn format_counts(counts: &BTreeMap<usize, usize>) -> String {
    counts
        .iter()
        .map(|(length, count)| format!("{length}x{count}"))
        .collect::<Vec<_>>()
        .join(",")
}

fn signature(element: Transform) -> Result<String, String> {
    let full_points = points(4);
    let full_cycles = cycles(&permutation(element, 4)?)?;
    let reduced = Transform([
        element.0[0] % 2,
        element.0[1] % 2,
        element.0[2] % 2,
        element.0[3] % 2,
        element.0[4] % 2,
        element.0[5] % 2,
    ]);
    let quotient_cycles = cycles(&permutation(reduced, 2)?)?;
    let mut orbit_of = [usize::MAX; 4];
    for (index, orbit) in quotient_cycles.iter().enumerate() {
        for &point in orbit {
            orbit_of[point] = index;
        }
    }
    let mut leaf_counts = vec![BTreeMap::new(); quotient_cycles.len()];
    for orbit in &full_cycles {
        let point = full_points[orbit[0]];
        let quotient_index = usize::from(point[0] % 2) * 2 + usize::from(point[1] % 2);
        let parent_orbit = orbit_of[quotient_index];
        for &point_index in orbit {
            let child = full_points[point_index];
            let quotient = usize::from(child[0] % 2) * 2 + usize::from(child[1] % 2);
            if orbit_of[quotient] != parent_orbit {
                return Err("verifier leaf cycle crossed quotient orbits".to_string());
            }
        }
        *leaf_counts[parent_orbit].entry(orbit.len()).or_insert(0) += 1;
    }
    let mut profiles = Vec::new();
    for (index, orbit) in quotient_cycles.iter().enumerate() {
        let weighted: usize = leaf_counts[index]
            .iter()
            .map(|(length, count)| length * count)
            .sum();
        if weighted != 4 * orbit.len() {
            return Err("verifier quotient profile has wrong fiber size".to_string());
        }
        profiles.push(format!(
            "q{}[{}]",
            orbit.len(),
            format_counts(&leaf_counts[index])
        ));
    }
    profiles.sort();
    Ok(format!(
        "full={}|parents={}",
        format_counts(&counts(&full_cycles)),
        profiles.join(";")
    ))
}

fn json_escape(input: &str) -> String {
    input.replace('\\', "\\\\").replace('"', "\\\"")
}

fn expected_json() -> Result<String, String> {
    let conjugators = affine_group(4);
    if conjugators.len() != 1_536 {
        return Err("verifier AGL(2,Z/4) population failed".to_string());
    }
    let inverses: Vec<Transform> = conjugators
        .iter()
        .map(|&element| element.inverse(4))
        .collect::<Result<_, _>>()?;
    let representatives: Vec<Transform> = conjugators
        .iter()
        .map(|&element| canonical_conjugate(element, &conjugators, &inverses))
        .collect::<BTreeSet<_>>()
        .into_iter()
        .collect();
    if representatives.len() != 33 {
        return Err("verifier exact class count is not 33".to_string());
    }
    let class_id: BTreeMap<Transform, usize> = representatives
        .iter()
        .copied()
        .enumerate()
        .map(|(index, representative)| (representative, index))
        .collect();

    let linear = matrices(8);
    if linear.len() != 1_536 {
        return Err("verifier GL(2,Z/8) population failed".to_string());
    }
    let torsion_points = [[4_u8, 0_u8], [0_u8, 4_u8], [4_u8, 4_u8]];
    let mut admitted_pairs = 0_usize;
    let mut origin_checks = 0_usize;
    let mut point_checks = 0_usize;
    let mut induced_elements = BTreeSet::new();
    let mut pair_counts = BTreeMap::<usize, usize>::new();

    for matrix in linear {
        let inverse = matrix_inverse(matrix, 8)?;
        if matrix_product(matrix, inverse, 8) != [1, 0, 0, 1]
            || matrix_product(inverse, matrix, 8) != [1, 0, 0, 1]
        {
            return Err("verifier GL(2,Z/8) inverse failed".to_string());
        }
        for torsion in torsion_points {
            if matrix_apply(matrix, torsion, 8) != torsion {
                continue;
            }
            admitted_pairs += 1;
            let origins: Vec<[u8; 2]> = points(8)
                .into_iter()
                .filter(|beta| {
                    [m(4 * i16::from(beta[0]), 8), m(4 * i16::from(beta[1]), 8)]
                        == torsion
                })
                .collect();
            if origins.len() != 16 {
                return Err("verifier division fiber size failed".to_string());
            }
            let mut selected_class = None;
            for beta in origins {
                let moved = matrix_apply(matrix, beta, 8);
                let difference = [
                    m(i16::from(moved[0]) - i16::from(beta[0]), 8),
                    m(i16::from(moved[1]) - i16::from(beta[1]), 8),
                ];
                if difference[0] % 2 != 0 || difference[1] % 2 != 0 {
                    return Err("verifier displacement is not even".to_string());
                }
                let affine = Transform([
                    matrix[0] % 4,
                    matrix[1] % 4,
                    matrix[2] % 4,
                    matrix[3] % 4,
                    difference[0] / 2,
                    difference[1] / 2,
                ]);
                for point in points(4) {
                    let fiber = [
                        m(i16::from(beta[0]) + 2 * i16::from(point[0]), 8),
                        m(i16::from(beta[1]) + 2 * i16::from(point[1]), 8),
                    ];
                    let left = matrix_apply(matrix, fiber, 8);
                    let affine_image = affine.apply(point, 4);
                    let right = [
                        m(i16::from(beta[0]) + 2 * i16::from(affine_image[0]), 8),
                        m(i16::from(beta[1]) + 2 * i16::from(affine_image[1]), 8),
                    ];
                    if left != right {
                        return Err("verifier restriction identity failed".to_string());
                    }
                    point_checks += 1;
                }
                origin_checks += 1;
                let representative = canonical_conjugate(affine, &conjugators, &inverses);
                let id = *class_id
                    .get(&representative)
                    .ok_or("verifier class representative is missing")?;
                match selected_class {
                    None => selected_class = Some(id),
                    Some(previous) if previous == id => {}
                    Some(_) => return Err("verifier origin independence failed".to_string()),
                }
                induced_elements.insert(affine);
            }
            *pair_counts
                .entry(selected_class.ok_or("verifier admitted pair had no origin")?)
                .or_insert(0) += 1;
        }
    }

    if [3_usize, 6, 9]
        .into_iter()
        .any(|class| pair_counts.contains_key(&class))
    {
        return Err("verifier found a forbidden order-three class".to_string());
    }
    let mut by_signature = BTreeMap::<String, Vec<usize>>::new();
    for &id in pair_counts.keys() {
        by_signature
            .entry(signature(representatives[id])?)
            .or_default()
            .push(id);
    }
    let collisions: Vec<(String, Vec<usize>)> = by_signature
        .into_iter()
        .filter(|(_, classes)| classes.len() > 1)
        .collect();
    let collision_pairs: usize = collisions
        .iter()
        .map(|(_, classes)| classes.len() * (classes.len() - 1) / 2)
        .sum();
    let first_pair = collisions
        .first()
        .and_then(|(signature, classes)| classes.get(1).map(|&b| (signature, classes[0], b)));

    let mut output = String::new();
    output.push_str("{\n");
    output.push_str("  \"schema\":\"h116-affine-torsor-rational-two-torsion-result/v1\",\n");
    output.push_str(&format!("  \"protocol_id\":\"{PROTOCOL}\",\n"));
    output.push_str("  \"linear_modulus\":8,\n  \"affine_modulus\":4,\n");
    output.push_str("  \"linear_elements\":1536,\n  \"marked_torsion_tests\":4608,\n");
    output.push_str(&format!(
        "  \"admitted_linear_torsion_pairs\":{admitted_pairs},\n  \"origin_checks\":{origin_checks},\n  \"restriction_point_checks\":{point_checks},\n"
    ));
    output.push_str(&format!(
        "  \"distinct_induced_affine_elements\":{},\n  \"compatible_conjugacy_classes\":{},\n",
        induced_elements.len(),
        pair_counts.len()
    ));
    output.push_str(&format!(
        "  \"compatible_collided_signatures\":{},\n  \"compatible_collision_pairs\":{},\n",
        collisions.len(), collision_pairs
    ));
    output.push_str("  \"excluded_classes_3_6_9\":true,\n");
    match first_pair {
        Some((signature, first, second)) => output.push_str(&format!(
            "  \"canonical_compatible_pair\":{{\"signature\":\"{}\",\"class_ids\":[{first},{second}]}},\n",
            json_escape(signature)
        )),
        None => output.push_str("  \"canonical_compatible_pair\":null,\n"),
    }
    output.push_str("  \"class_pair_counts\":[");
    for (index, (id, count)) in pair_counts.iter().enumerate() {
        if index != 0 {
            output.push(',');
        }
        output.push_str(&format!(
            "{{\"class_id\":{id},\"admitted_linear_torsion_pairs\":{count}}}"
        ));
    }
    output.push_str("],\n  \"collisions\":[\n");
    for (index, (signature, classes)) in collisions.iter().enumerate() {
        output.push_str(&format!(
            "    {{\"signature\":\"{}\",\"class_ids\":[",
            json_escape(signature)
        ));
        for (class_index, id) in classes.iter().enumerate() {
            if class_index != 0 {
                output.push(',');
            }
            output.push_str(&id.to_string());
        }
        output.push_str("]}");
        if index + 1 != collisions.len() {
            output.push(',');
        }
        output.push('\n');
    }
    output.push_str("  ]\n}\n");
    Ok(output)
}

fn selftest() -> Result<(), String> {
    if matrices(2).len() != 6 || affine_group(2).len() != 24 {
        return Err("verifier modulus-two population fixture failed".to_string());
    }
    let order_three = [0, 1, 1, 1];
    if [[1, 0], [0, 1], [1, 1]]
        .into_iter()
        .any(|point| matrix_apply(order_three, point, 2) == point)
    {
        return Err("verifier order-three fixed-vector fixture failed".to_string());
    }
    println!("h116 rational-two-torsion verifier selftest: pass");
    Ok(())
}

fn verify(path: &Path) -> Result<(), String> {
    let observed = fs::read_to_string(path).map_err(|error| format!("read result: {error}"))?;
    let expected = expected_json()?;
    if observed != expected {
        return Err("complete producer result differs from independent recomputation".to_string());
    }
    println!("h116 rational-two-torsion independent verifier: pass");
    Ok(())
}

fn main() {
    let arguments: Vec<String> = env::args().collect();
    let result = match arguments.as_slice() {
        [_, flag] if flag == "--selftest" => selftest(),
        [_, flag, path] if flag == "--verify" => verify(Path::new(path)),
        _ => Err(
            "usage: h116_affine_torsor_rational_two_torsion_verify --selftest | --verify RESULT.json"
                .to_string(),
        ),
    };
    if let Err(error) = result {
        eprintln!("error: {error}");
        std::process::exit(1);
    }
}
