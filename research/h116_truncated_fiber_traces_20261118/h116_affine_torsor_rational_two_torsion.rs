//! Rational-two-torsion compatibility screen for the H116 affine census.
//!
//! The frozen modulus-four result remains byte-addressed separately. This
//! successor reconstructs its affine partition, enumerates linear actions on
//! `(Z/8)^2`, fixes a nonzero two-torsion point, and restricts each action to
//! its sixteen-point division fiber.

#[allow(dead_code)]
mod frozen {
    use std::collections::{BTreeMap, BTreeSet};
    use std::fs;
    use std::path::Path;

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

    struct ClassRecord {
        members: Vec<usize>,
        signature: String,
    }

    struct Census {
        elements: Vec<Affine>,
        classes: Vec<ClassRecord>,
    }

    fn add_mod(left: u8, right: u8, modulus: u8) -> u8 {
        ((u16::from(left) + u16::from(right)) % u16::from(modulus)) as u8
    }

    fn mul_mod(left: u8, right: u8, modulus: u8) -> u8 {
        ((u16::from(left) * u16::from(right)) % u16::from(modulus)) as u8
    }

    fn neg_mod(value: u8, modulus: u8) -> u8 {
        if value == 0 { 0 } else { modulus - value }
    }

    fn sub_mod(left: u8, right: u8, modulus: u8) -> u8 {
        add_mod(left, neg_mod(right, modulus), modulus)
    }

    fn scalar_inverse(value: u8, modulus: u8) -> Option<u8> {
        (0..modulus).find(|&candidate| mul_mod(value, candidate, modulus) == 1)
    }

    impl Matrix {
        fn identity() -> Self {
            Self { entries: [1, 0, 0, 1] }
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
            let inverse = scalar_inverse(self.determinant(modulus), modulus)
                .ok_or("matrix determinant is not a unit")?;
            let [a, b, c, d] = self.entries;
            Ok(Self {
                entries: [
                    mul_mod(inverse, d, modulus),
                    mul_mod(inverse, neg_mod(b, modulus), modulus),
                    mul_mod(inverse, neg_mod(c, modulus), modulus),
                    mul_mod(inverse, a, modulus),
                ],
            })
        }

        fn reduce(self, modulus: u8) -> Self {
            Self { entries: self.entries.map(|entry| entry % modulus) }
        }
    }

    impl Affine {
        fn identity() -> Self {
            Self { matrix: Matrix::identity(), translation: [0, 0] }
        }

        fn apply(self, point: Point, modulus: u8) -> Point {
            let linear = self.matrix.apply(point, modulus);
            [
                add_mod(linear[0], self.translation[0], modulus),
                add_mod(linear[1], self.translation[1], modulus),
            ]
        }

        fn compose(self, other: Self, modulus: u8) -> Self {
            let moved = self.matrix.apply(other.translation, modulus);
            Self {
                matrix: self.matrix.compose(other.matrix, modulus),
                translation: [
                    add_mod(moved[0], self.translation[0], modulus),
                    add_mod(moved[1], self.translation[1], modulus),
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
                translation: self.translation.map(|entry| entry % modulus),
            }
        }
    }

    fn points(modulus: u8) -> Vec<Point> {
        let mut result = Vec::new();
        for x in 0..modulus {
            for y in 0..modulus {
                result.push([x, y]);
            }
        }
        result
    }

    fn point_index(point: Point, modulus: u8) -> usize {
        usize::from(point[0]) * usize::from(modulus) + usize::from(point[1])
    }

    fn enumerate_matrices(modulus: u8) -> Vec<Matrix> {
        let mut result = Vec::new();
        for a in 0..modulus {
            for b in 0..modulus {
                for c in 0..modulus {
                    for d in 0..modulus {
                        let matrix = Matrix { entries: [a, b, c, d] };
                        if matrix.is_invertible(modulus) {
                            result.push(matrix);
                        }
                    }
                }
            }
        }
        result
    }

    fn enumerate_affine(modulus: u8) -> Vec<Affine> {
        let mut result = Vec::new();
        for matrix in enumerate_matrices(modulus) {
            for translation in points(modulus) {
                result.push(Affine { matrix, translation });
            }
        }
        result.sort();
        result
    }

    fn action_permutation(element: Affine, modulus: u8) -> Result<Vec<usize>, String> {
        let permutation: Vec<usize> = points(modulus)
            .into_iter()
            .map(|point| point_index(element.apply(point, modulus), modulus))
            .collect();
        if permutation.iter().copied().collect::<BTreeSet<_>>().len() != permutation.len() {
            return Err("affine action is not a permutation".to_string());
        }
        Ok(permutation)
    }

    fn permutation_cycles(permutation: &[usize]) -> Result<Vec<Vec<usize>>, String> {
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
                return Err("permutation traversal merged cycles".to_string());
            }
            result.push(orbit);
        }
        Ok(result)
    }

    fn count_lengths(orbits: &[Vec<usize>]) -> BTreeMap<usize, usize> {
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

    fn quotient_decorated_signature(element: Affine, modulus: u8) -> Result<String, String> {
        let quotient_modulus = modulus / 2;
        let full_points = points(modulus);
        let full_cycles = permutation_cycles(&action_permutation(element, modulus)?)?;
        let quotient_cycles = permutation_cycles(&action_permutation(
            element.reduce(quotient_modulus),
            quotient_modulus,
        )?)?;
        let mut orbit_of = vec![usize::MAX; usize::from(quotient_modulus).pow(2)];
        for (index, orbit) in quotient_cycles.iter().enumerate() {
            for &point in orbit {
                orbit_of[point] = index;
            }
        }
        let mut leaf_counts = vec![BTreeMap::new(); quotient_cycles.len()];
        for orbit in &full_cycles {
            let first = full_points[orbit[0]];
            let quotient = [first[0] % quotient_modulus, first[1] % quotient_modulus];
            let parent = orbit_of[point_index(quotient, quotient_modulus)];
            for &child_index in orbit {
                let child = full_points[child_index];
                let child_quotient = [
                    child[0] % quotient_modulus,
                    child[1] % quotient_modulus,
                ];
                if orbit_of[point_index(child_quotient, quotient_modulus)] != parent {
                    return Err("leaf cycle crosses quotient orbits".to_string());
                }
            }
            *leaf_counts[parent].entry(orbit.len()).or_insert(0) += 1;
        }
        let fiber_size = (usize::from(modulus) / usize::from(quotient_modulus)).pow(2);
        let mut profiles = Vec::new();
        for (index, orbit) in quotient_cycles.iter().enumerate() {
            let weighted: usize = leaf_counts[index]
                .iter()
                .map(|(length, count)| length * count)
                .sum();
            if weighted != fiber_size * orbit.len() {
                return Err("quotient profile has wrong fiber size".to_string());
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
            format_counts(&count_lengths(&full_cycles)),
            profiles.join(";")
        ))
    }

    fn conjugacy_census(modulus: u8, quotient_signature: bool) -> Result<Census, String> {
        if !quotient_signature || modulus != 4 {
            return Err("producer census requires the frozen modulus-four signature".to_string());
        }
        let elements = enumerate_affine(modulus);
        let inverses: Vec<Affine> = elements
            .iter()
            .map(|&element| element.inverse(modulus))
            .collect::<Result<_, _>>()?;
        let signatures: Vec<String> = elements
            .iter()
            .map(|&element| quotient_decorated_signature(element, modulus))
            .collect::<Result<_, _>>()?;
        let mut unassigned: BTreeSet<usize> = (0..elements.len()).collect();
        let mut classes = Vec::new();
        while let Some(&representative_index) = unassigned.iter().next() {
            let representative = elements[representative_index];
            let mut members = BTreeSet::new();
            for (&change, &inverse) in elements.iter().zip(&inverses) {
                let conjugate = change
                    .compose(representative, modulus)
                    .compose(inverse, modulus);
                let index = elements
                    .binary_search(&conjugate)
                    .map_err(|_| "conjugate is absent from affine enumeration")?;
                members.insert(index);
            }
            if members
                .iter()
                .any(|&index| signatures[index] != signatures[representative_index])
            {
                return Err("signature is not conjugacy invariant".to_string());
            }
            for &member in &members {
                if !unassigned.remove(&member) {
                    return Err("conjugacy classes overlap".to_string());
                }
            }
            classes.push(ClassRecord {
                members: members.into_iter().collect(),
                signature: signatures[representative_index].clone(),
            });
        }
        Ok(Census { elements, classes })
    }

    fn json_escape(input: &str) -> String {
        input.replace('\\', "\\\\").replace('"', "\\\"")
    }

    const R2T_PROTOCOL_ID: &str = "H116-CHIRAL-FROBENIUS-AFFINE-TORSOR-R2T-003";

    fn scale_point(scalar: u8, point: Point, modulus: u8) -> Point {
        [
            mul_mod(scalar, point[0], modulus),
            mul_mod(scalar, point[1], modulus),
        ]
    }

    fn add_point(left: Point, right: Point, modulus: u8) -> Point {
        [
            add_mod(left[0], right[0], modulus),
            add_mod(left[1], right[1], modulus),
        ]
    }

    fn origins_for(torsion: Point) -> Vec<Point> {
        points(8)
            .into_iter()
            .filter(|&beta| scale_point(4, beta, 8) == torsion)
            .collect()
    }

    fn induced_affine(matrix: Matrix, beta: Point, torsion: Point) -> Result<Affine, String> {
        if matrix.apply(torsion, 8) != torsion || scale_point(4, beta, 8) != torsion {
            return Err("invalid fixed-torsion fiber input".to_string());
        }
        let moved = matrix.apply(beta, 8);
        let difference = [sub_mod(moved[0], beta[0], 8), sub_mod(moved[1], beta[1], 8)];
        if difference[0] % 2 != 0 || difference[1] % 2 != 0 {
            return Err("fixed-torsion displacement is not divisible by two".to_string());
        }
        let affine = Affine {
            matrix: matrix.reduce(4),
            translation: [difference[0] / 2, difference[1] / 2],
        };
        for u in points(4) {
            let fiber_point = add_point(beta, scale_point(2, u, 8), 8);
            let left = matrix.apply(fiber_point, 8);
            let right = add_point(beta, scale_point(2, affine.apply(u, 4), 8), 8);
            if left != right {
                return Err("linear action and induced affine restriction disagree".to_string());
            }
        }
        Ok(affine)
    }

    fn class_lookup(census: &Census) -> Result<BTreeMap<Affine, usize>, String> {
        let mut output = BTreeMap::new();
        for (class_id, class) in census.classes.iter().enumerate() {
            for &member in &class.members {
                let element = *census
                    .elements
                    .get(member)
                    .ok_or("class member index is out of range")?;
                if output.insert(element, class_id).is_some() {
                    return Err("affine element belongs to multiple classes".to_string());
                }
            }
        }
        if output.len() != census.elements.len() {
            return Err("class lookup does not cover AGL(2,Z/4)".to_string());
        }
        Ok(output)
    }

    fn compatible_json() -> Result<String, String> {
        let census = conjugacy_census(4, true)?;
        if census.elements.len() != 1_536 || census.classes.len() != 33 {
            return Err("parent modulus-four census changed".to_string());
        }
        let class_of = class_lookup(&census)?;
        let matrices = enumerate_matrices(8);
        if matrices.len() != 1_536 {
            return Err("GL(2,Z/8) population control failed".to_string());
        }
        for &matrix in &matrices {
            let inverse = matrix.inverse(8)?;
            if matrix.compose(inverse, 8) != Matrix::identity()
                || inverse.compose(matrix, 8) != Matrix::identity()
            {
                return Err("GL(2,Z/8) two-sided inverse control failed".to_string());
            }
        }

        let marked_torsion = [[4_u8, 0_u8], [0_u8, 4_u8], [4_u8, 4_u8]];
        let mut admitted_pairs = 0_usize;
        let mut origin_checks = 0_usize;
        let mut restriction_point_checks = 0_usize;
        let mut induced_elements = BTreeSet::new();
        let mut class_pair_counts = BTreeMap::<usize, usize>::new();

        for matrix in matrices {
            for torsion in marked_torsion {
                let reduced_torsion = [torsion[0] / 4, torsion[1] / 4];
                if reduced_torsion == [0, 0] {
                    return Err("zero marked torsion entered the screen".to_string());
                }
                if matrix.apply(torsion, 8) != torsion {
                    continue;
                }
                if matrix.reduce(2).apply(reduced_torsion, 2) != reduced_torsion {
                    return Err("reduced linear action does not fix marked E[2] vector".to_string());
                }
                admitted_pairs += 1;
                let origins = origins_for(torsion);
                if origins.len() != 16 {
                    return Err("marked division fiber does not have sixteen origins".to_string());
                }
                let mut pair_class = None;
                for beta in origins {
                    let affine = induced_affine(matrix, beta, torsion)?;
                    restriction_point_checks += 16;
                    origin_checks += 1;
                    let class_id = *class_of
                        .get(&affine)
                        .ok_or("induced affine element is absent from parent census")?;
                    if quotient_decorated_signature(affine, 4)?
                        != census.classes[class_id].signature
                    {
                        return Err("induced affine signature disagrees with parent class".to_string());
                    }
                    match pair_class {
                        None => pair_class = Some(class_id),
                        Some(previous) if previous == class_id => {}
                        Some(_) => {
                            return Err(
                                "division-origin change altered exact affine class".to_string(),
                            )
                        }
                    }
                    induced_elements.insert(affine);
                }
                let class_id = pair_class.ok_or("admitted pair has no division origin")?;
                *class_pair_counts.entry(class_id).or_insert(0) += 1;
            }
        }

        for excluded in [3_usize, 6, 9] {
            if class_pair_counts.contains_key(&excluded) {
                return Err(format!(
                    "predicted incompatible class {excluded} acquired a rational-torsion lift"
                ));
            }
        }

        let compatible_classes: BTreeSet<usize> = class_pair_counts.keys().copied().collect();
        let mut compatible_by_signature = BTreeMap::<String, Vec<usize>>::new();
        for &class_id in &compatible_classes {
            compatible_by_signature
                .entry(census.classes[class_id].signature.clone())
                .or_default()
                .push(class_id);
        }
        let collided: Vec<(String, Vec<usize>)> = compatible_by_signature
            .into_iter()
            .filter(|(_, classes)| classes.len() > 1)
            .collect();
        let collision_pairs: usize = collided
            .iter()
            .map(|(_, classes)| classes.len() * (classes.len() - 1) / 2)
            .sum();
        let first_pair = collided.first().and_then(|(signature, classes)| {
            classes
                .get(1)
                .map(|&second| (signature, classes[0], second))
        });

        let mut output = String::new();
        output.push_str("{\n");
        output.push_str("  \"schema\":\"h116-affine-torsor-rational-two-torsion-result/v1\",\n");
        output.push_str(&format!("  \"protocol_id\":\"{R2T_PROTOCOL_ID}\",\n"));
        output.push_str("  \"linear_modulus\":8,\n  \"affine_modulus\":4,\n");
        output.push_str(&format!(
            "  \"linear_elements\":1536,\n  \"marked_torsion_tests\":{},\n",
            1_536 * 3
        ));
        output.push_str(&format!(
            "  \"admitted_linear_torsion_pairs\":{admitted_pairs},\n  \"origin_checks\":{origin_checks},\n  \"restriction_point_checks\":{restriction_point_checks},\n"
        ));
        output.push_str(&format!(
            "  \"distinct_induced_affine_elements\":{},\n  \"compatible_conjugacy_classes\":{},\n",
            induced_elements.len(),
            compatible_classes.len()
        ));
        output.push_str(&format!(
            "  \"compatible_collided_signatures\":{},\n  \"compatible_collision_pairs\":{},\n",
            collided.len(), collision_pairs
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
        for (index, (class_id, count)) in class_pair_counts.iter().enumerate() {
            if index != 0 {
                output.push(',');
            }
            output.push_str(&format!(
                "{{\"class_id\":{class_id},\"admitted_linear_torsion_pairs\":{count}}}"
            ));
        }
        output.push_str("],\n  \"collisions\":[\n");
        for (collision_index, (signature, classes)) in collided.iter().enumerate() {
            output.push_str(&format!(
                "    {{\"signature\":\"{}\",\"class_ids\":[",
                json_escape(signature)
            ));
            for (index, class_id) in classes.iter().enumerate() {
                if index != 0 {
                    output.push(',');
                }
                output.push_str(&class_id.to_string());
            }
            output.push_str("]}");
            if collision_index + 1 != collided.len() {
                output.push(',');
            }
            output.push('\n');
        }
        output.push_str("  ]\n}\n");
        Ok(output)
    }

    pub(super) fn selftest_r2t() -> Result<(), String> {
        let identity = Matrix::identity();
        let torsion = [4, 0];
        let origins = origins_for(torsion);
        if origins.len() != 16 {
            return Err("identity fixture fiber size failed".to_string());
        }
        for beta in origins {
            if induced_affine(identity, beta, torsion)? != Affine::identity() {
                return Err("identity fixture did not induce affine identity".to_string());
            }
        }
        let order_three = Matrix {
            entries: [0, 1, 1, 1],
        };
        if [[4, 0], [0, 4], [4, 4]]
            .into_iter()
            .any(|torsion| order_three.apply(torsion, 8) == torsion)
        {
            return Err("order-three incompatibility fixture failed".to_string());
        }
        println!("h116 rational-two-torsion selftest: pass origins=16 excluded_fixture=3,6,9");
        Ok(())
    }

    pub(super) fn run_r2t(output: &Path) -> Result<(), String> {
        let result = compatible_json()?;
        fs::write(output, &result).map_err(|error| format!("write result: {error}"))?;
        let collided = result
            .lines()
            .find(|line| line.contains("compatible_collided_signatures"))
            .ok_or("result omitted collided-signature count")?;
        println!("h116 rational-two-torsion census: {}", collided.trim().trim_end_matches(','));
        Ok(())
    }
}

use std::env;
use std::path::Path;

fn main() {
    let arguments: Vec<String> = env::args().collect();
    let result = match arguments.as_slice() {
        [_, flag] if flag == "--selftest" => frozen::selftest_r2t(),
        [_, flag, output] if flag == "--run" => frozen::run_r2t(Path::new(output)),
        _ => Err("usage: h116_affine_torsor_rational_two_torsion --selftest | --run OUTPUT.json".to_string()),
    };
    if let Err(error) = result {
        eprintln!("error: {error}");
        std::process::exit(1);
    }
}
