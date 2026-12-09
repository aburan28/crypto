//! Frozen `JFA5` joint full-adder census and multiplier scoring path.
//!
//! The registered complete command is intentionally invoked only after a
//! separately merged source commit and pre-call receipt.

use super::*;

const JFA_SCHEMA: &str = "isogeny-labs/btms1-joint-full-adder-rank-rewrite-repair1/v1";
const JFA_FORMULA_SCHEMA: &str = "isogeny-labs/btms1-jfa5-formula/v1";
const JFA_PROOF_CONTROL_SCHEMA: &str = "isogeny-labs/btms1-jfa5-proof-control-repair1/v1";
const JFA_REPAIR_PROTOCOL: &str = "research/bounded_treewidth_multiplier_sat_20261208/binary_factor_role_transfer/joint_full_adder_rank_rewrite/REPAIR1_PROTOCOL.md";
const JFA_UNIT_PROPAGATION_MARKER: &[u8] = b"c UNSAT via unit propagation on the input instance";
const JFA_SENTINEL_FORMULA_SHA256: &str =
    "a26911ef186ed96c096df9b9b414316a0234df420182138cada5470a544ad856";
const JFA_SENTINEL_PROOF_SHA256: &str =
    "d2bb0c2065d2de232478b9b1e51260958512e62f3b5926ae253f2df8fcb7113c";
const JFA_SENTINEL_FORMULA_BYTES: usize = 8_535;
const JFA_SENTINEL_PROOF_BYTES: usize = 2_903;
const JFA_SENTINEL_PROOF_LINES: usize = 187;
const JFA_SENTINEL_REJECTED_PREDECESSOR: usize = 182;
const JFA_SENTINEL_FIRST_ACCEPTED: usize = 183;
const JFA_MAX_GATES: usize = 5;
const JFA_CANONICAL_MAGIC: &[u8] = b"JFA5\0";
const JFA_CORPUS_DOMAIN: &[u8] = b"BTMS1 JFA5 corpus v1\0";
const JFA_SEED_DOMAIN: &[u8] = b"btms1/joint-full-adder/v1\0";
const JFA_MAX_CANONICAL_GADGETS: usize = 100_000;
const JFA_MAX_RAW_SERIALIZATIONS: usize = 1_000_000;
const JFA_OPERATIONS: [GateOp; 3] = [GateOp::Xor2, GateOp::And2, GateOp::Or2];

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize)]
pub(super) struct JfaGate {
    op: GateOp,
    left: u8,
    right: u8,
}

#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize)]
pub(super) struct JfaGadget {
    gates: Vec<JfaGate>,
    sum: u8,
    carry: u8,
}

fn jfa_operation_code(operation: GateOp) -> Result<u8, String> {
    match operation {
        GateOp::Xor2 => Ok(0),
        GateOp::And2 => Ok(1),
        GateOp::Or2 => Ok(2),
        _ => Err("JFA5 operation outside XOR2/AND2/OR2".to_owned()),
    }
}

fn jfa_operation_from_code(code: usize) -> Result<GateOp, String> {
    JFA_OPERATIONS
        .get(code)
        .copied()
        .ok_or_else(|| "JFA5 operation code".to_owned())
}

fn jfa_primary_signature(source: usize) -> u8 {
    let mut signature = 0u8;
    for assignment in 0..8usize {
        if assignment & (1usize << source) != 0 {
            signature |= 1u8 << assignment;
        }
    }
    signature
}

fn jfa_sum_signature() -> u8 {
    jfa_primary_signature(0) ^ jfa_primary_signature(1) ^ jfa_primary_signature(2)
}

fn jfa_carry_signature() -> u8 {
    let a = jfa_primary_signature(0);
    let p = jfa_primary_signature(1);
    let c = jfa_primary_signature(2);
    (a & p) | (a & c) | (p & c)
}

fn jfa_apply_signature(operation: GateOp, left: u8, right: u8) -> Result<u8, String> {
    match operation {
        GateOp::Xor2 => Ok(left ^ right),
        GateOp::And2 => Ok(left & right),
        GateOp::Or2 => Ok(left | right),
        _ => Err("JFA5 signature operation".to_owned()),
    }
}

fn jfa_gate_signatures(gates: &[JfaGate]) -> Result<Vec<u8>, String> {
    let mut signatures = vec![
        jfa_primary_signature(0),
        jfa_primary_signature(1),
        jfa_primary_signature(2),
    ];
    for (index, gate) in gates.iter().enumerate() {
        let limit = 3 + index;
        let left = usize::from(gate.left);
        let right = usize::from(gate.right);
        if left >= right || right >= limit {
            return Err(format!("JFA5 gate {index} source order or range"));
        }
        let signature = jfa_apply_signature(gate.op, signatures[left], signatures[right])?;
        if matches!(signature, 0 | u8::MAX) {
            return Err(format!("JFA5 gate {index} is constant"));
        }
        signatures.push(signature);
    }
    Ok(signatures)
}

fn jfa_live_gates(gadget: &JfaGadget) -> Result<Vec<bool>, String> {
    let mut live = vec![false; gadget.gates.len()];
    for source in [gadget.sum, gadget.carry] {
        let source = usize::from(source);
        if source >= 3 + gadget.gates.len() {
            return Err("JFA5 output source range".to_owned());
        }
        if source >= 3 {
            live[source - 3] = true;
        }
    }
    for index in (0..gadget.gates.len()).rev() {
        if !live[index] {
            continue;
        }
        for source in [gadget.gates[index].left, gadget.gates[index].right] {
            let source = usize::from(source);
            if source >= 3 {
                live[source - 3] = true;
            }
        }
    }
    Ok(live)
}

impl JfaGadget {
    pub(super) fn validate(&self) -> Result<(), String> {
        if self.gates.is_empty() || self.gates.len() > JFA_MAX_GATES {
            return Err("JFA5 gate count".to_owned());
        }
        let signatures = jfa_gate_signatures(&self.gates)?;
        if usize::from(self.sum) >= signatures.len() || usize::from(self.carry) >= signatures.len()
        {
            return Err("JFA5 output source range".to_owned());
        }
        if signatures[usize::from(self.sum)] != jfa_sum_signature()
            || signatures[usize::from(self.carry)] != jfa_carry_signature()
        {
            return Err("JFA5 ordered output truth tables".to_owned());
        }
        if jfa_live_gates(self)?.iter().any(|live| !live) {
            return Err("JFA5 dead gate".to_owned());
        }
        Ok(())
    }

    fn canonical_bytes(&self) -> Result<Vec<u8>, String> {
        self.validate()?;
        let mut bytes = Vec::with_capacity(8 + 3 * self.gates.len());
        bytes.extend_from_slice(JFA_CANONICAL_MAGIC);
        bytes.push(u8::try_from(self.gates.len()).map_err(|_| "JFA5 gate byte count")?);
        for gate in &self.gates {
            bytes.push(jfa_operation_code(gate.op)?);
            bytes.push(gate.left);
            bytes.push(gate.right);
        }
        bytes.push(self.sum);
        bytes.push(self.carry);
        Ok(bytes)
    }

    fn sha256(&self) -> Result<String, String> {
        self.canonical_bytes().map(|bytes| hex_digest(&bytes))
    }
}

pub(super) fn planted_gadget() -> JfaGadget {
    JfaGadget {
        gates: vec![
            JfaGate {
                op: GateOp::Xor2,
                left: 1,
                right: 2,
            },
            JfaGate {
                op: GateOp::Xor2,
                left: 0,
                right: 3,
            },
            JfaGate {
                op: GateOp::And2,
                left: 1,
                right: 2,
            },
            JfaGate {
                op: GateOp::And2,
                left: 0,
                right: 3,
            },
            JfaGate {
                op: GateOp::Or2,
                left: 5,
                right: 6,
            },
        ],
        sum: 4,
        carry: 7,
    }
}

fn jfa_source(
    local: u8,
    accumulated: &Source,
    partial: &Source,
    incoming_carry: &Source,
    emitted: &[Source],
) -> Result<Source, String> {
    match usize::from(local) {
        0 => Ok(accumulated.clone()),
        1 => Ok(partial.clone()),
        2 => Ok(incoming_carry.clone()),
        source => emitted
            .get(source - 3)
            .cloned()
            .ok_or_else(|| "JFA5 emitted source range".to_owned()),
    }
}

pub(super) fn emit_gadget(
    slots: &mut Vec<Gate>,
    gadget: &JfaGadget,
    accumulated: Source,
    partial: Source,
    incoming_carry: Source,
) -> Result<(Source, Source), String> {
    gadget.validate()?;
    let mut emitted = Vec::with_capacity(gadget.gates.len());
    for gate in &gadget.gates {
        let left = jfa_source(gate.left, &accumulated, &partial, &incoming_carry, &emitted)?;
        let right = jfa_source(
            gate.right,
            &accumulated,
            &partial,
            &incoming_carry,
            &emitted,
        )?;
        emitted.push(push_gate(slots, gate.op, vec![left, right]));
    }
    Ok((
        jfa_source(
            gadget.sum,
            &accumulated,
            &partial,
            &incoming_carry,
            &emitted,
        )?,
        jfa_source(
            gadget.carry,
            &accumulated,
            &partial,
            &incoming_carry,
            &emitted,
        )?,
    ))
}

fn permutations(length: usize) -> Vec<Vec<usize>> {
    fn visit(
        length: usize,
        used: &mut [bool],
        current: &mut Vec<usize>,
        out: &mut Vec<Vec<usize>>,
    ) {
        if current.len() == length {
            out.push(current.clone());
            return;
        }
        for value in 0..length {
            if used[value] {
                continue;
            }
            used[value] = true;
            current.push(value);
            visit(length, used, current, out);
            current.pop();
            used[value] = false;
        }
    }
    let mut out = Vec::new();
    visit(length, &mut vec![false; length], &mut Vec::new(), &mut out);
    out
}

fn remap_jfa_source(source: u8, old_to_new: &[usize]) -> Result<u8, String> {
    let source = usize::from(source);
    if source < 3 {
        return Ok(source as u8);
    }
    old_to_new
        .get(source - 3)
        .and_then(|value| u8::try_from(3 + *value).ok())
        .ok_or_else(|| "JFA5 permutation source".to_owned())
}

fn remap_gadget(gadget: &JfaGadget, new_to_old: &[usize]) -> Result<Option<JfaGadget>, String> {
    if new_to_old.len() != gadget.gates.len() {
        return Err("JFA5 permutation width".to_owned());
    }
    let mut old_to_new = vec![usize::MAX; new_to_old.len()];
    for (new, &old) in new_to_old.iter().enumerate() {
        if old >= new_to_old.len() || old_to_new[old] != usize::MAX {
            return Err("JFA5 permutation".to_owned());
        }
        old_to_new[old] = new;
    }
    let mut gates = Vec::with_capacity(gadget.gates.len());
    for (new, &old) in new_to_old.iter().enumerate() {
        let gate = gadget.gates[old];
        let mut left = remap_jfa_source(gate.left, &old_to_new)?;
        let mut right = remap_jfa_source(gate.right, &old_to_new)?;
        if left > right {
            std::mem::swap(&mut left, &mut right);
        }
        if usize::from(right) >= 3 + new {
            return Ok(None);
        }
        gates.push(JfaGate {
            op: gate.op,
            left,
            right,
        });
    }
    let remapped = JfaGadget {
        gates,
        sum: remap_jfa_source(gadget.sum, &old_to_new)?,
        carry: remap_jfa_source(gadget.carry, &old_to_new)?,
    };
    remapped.validate()?;
    Ok(Some(remapped))
}

fn topological_serializations(gadget: &JfaGadget) -> Result<BTreeMap<Vec<u8>, JfaGadget>, String> {
    gadget.validate()?;
    let mut serializations = BTreeMap::new();
    for permutation in permutations(gadget.gates.len()) {
        if let Some(remapped) = remap_gadget(gadget, &permutation)? {
            serializations.insert(remapped.canonical_bytes()?, remapped);
        }
    }
    if serializations.is_empty() {
        return Err("JFA5 has no topological serialization".to_owned());
    }
    Ok(serializations)
}

fn canonical_gadget(gadget: &JfaGadget) -> Result<JfaGadget, String> {
    topological_serializations(gadget)?
        .into_iter()
        .next()
        .map(|(_, gadget)| gadget)
        .ok_or_else(|| "JFA5 canonical gadget".to_owned())
}

#[derive(Clone, Copy, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize)]
struct NativeJfaGate {
    op: GateOp,
    left: u8,
    right: u8,
}

#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize)]
struct NativeJfaGadget {
    gates: Vec<NativeJfaGate>,
    sum: u8,
    carry: u8,
}

fn native_operation_code(operation: GateOp) -> Result<u8, String> {
    match operation {
        GateOp::Xor2 => Ok(0),
        GateOp::And2 => Ok(1),
        GateOp::Or2 => Ok(2),
        _ => Err("native JFA5 operation outside grammar".to_owned()),
    }
}

fn native_primary_signature(source: usize) -> u8 {
    let mut signature = 0u8;
    for assignment in 0..8usize {
        if assignment & (1usize << source) != 0 {
            signature |= 1u8 << assignment;
        }
    }
    signature
}

fn native_target_signatures() -> (u8, u8) {
    let a = native_primary_signature(0);
    let p = native_primary_signature(1);
    let c = native_primary_signature(2);
    (a ^ p ^ c, (a & p) | (a & c) | (p & c))
}

fn native_apply_signature(operation: GateOp, left: u8, right: u8) -> Result<u8, String> {
    let mut output = 0u8;
    for assignment in 0..8usize {
        let inputs = [
            left & (1u8 << assignment) != 0,
            right & (1u8 << assignment) != 0,
        ];
        if operation.evaluate(&inputs) {
            output |= 1u8 << assignment;
        }
    }
    if !matches!(operation, GateOp::Xor2 | GateOp::And2 | GateOp::Or2) {
        return Err("native JFA5 signature operation".to_owned());
    }
    Ok(output)
}

fn native_gate_signatures(gates: &[NativeJfaGate]) -> Result<Vec<u8>, String> {
    let mut signatures = vec![
        native_primary_signature(0),
        native_primary_signature(1),
        native_primary_signature(2),
    ];
    for (index, gate) in gates.iter().enumerate() {
        let left = usize::from(gate.left);
        let right = usize::from(gate.right);
        if left >= right || right >= 3 + index {
            return Err("native JFA5 source order or range".to_owned());
        }
        let signature = native_apply_signature(gate.op, signatures[left], signatures[right])?;
        if matches!(signature, 0 | u8::MAX) {
            return Err("native JFA5 constant gate".to_owned());
        }
        signatures.push(signature);
    }
    Ok(signatures)
}

fn native_validate(gadget: &NativeJfaGadget) -> Result<(), String> {
    if gadget.gates.is_empty() || gadget.gates.len() > 5 {
        return Err("native JFA5 gate count".to_owned());
    }
    let signatures = native_gate_signatures(&gadget.gates)?;
    let (sum, carry) = native_target_signatures();
    if usize::from(gadget.sum) >= signatures.len()
        || usize::from(gadget.carry) >= signatures.len()
        || signatures[usize::from(gadget.sum)] != sum
        || signatures[usize::from(gadget.carry)] != carry
    {
        return Err("native JFA5 output truth tables".to_owned());
    }
    let mut live = vec![false; gadget.gates.len()];
    for source in [gadget.sum, gadget.carry] {
        if source >= 3 {
            live[usize::from(source - 3)] = true;
        }
    }
    for index in (0..gadget.gates.len()).rev() {
        if live[index] {
            for source in [gadget.gates[index].left, gadget.gates[index].right] {
                if source >= 3 {
                    live[usize::from(source - 3)] = true;
                }
            }
        }
    }
    if live.iter().any(|value| !value) {
        return Err("native JFA5 dead gate".to_owned());
    }
    Ok(())
}

fn native_gadget_bytes(gadget: &NativeJfaGadget) -> Result<Vec<u8>, String> {
    native_validate(gadget)?;
    let mut bytes = Vec::with_capacity(8 + 3 * gadget.gates.len());
    bytes.extend_from_slice(b"JFA5\0");
    bytes.push(u8::try_from(gadget.gates.len()).map_err(|_| "native JFA5 gate count")?);
    for gate in &gadget.gates {
        bytes.extend([native_operation_code(gate.op)?, gate.left, gate.right]);
    }
    bytes.extend([gadget.sum, gadget.carry]);
    Ok(bytes)
}

fn native_partial_bytes(gates: &[NativeJfaGate]) -> Result<Vec<u8>, String> {
    native_gate_signatures(gates)?;
    let mut bytes = Vec::with_capacity(6 + 3 * gates.len());
    bytes.extend_from_slice(b"JFA5P\0");
    bytes.push(u8::try_from(gates.len()).map_err(|_| "native JFA5 partial count")?);
    for gate in gates {
        bytes.extend([native_operation_code(gate.op)?, gate.left, gate.right]);
    }
    Ok(bytes)
}

fn native_permutations(length: usize) -> Vec<Vec<usize>> {
    fn visit(length: usize, used: &mut [bool], prefix: &mut Vec<usize>, out: &mut Vec<Vec<usize>>) {
        if prefix.len() == length {
            out.push(prefix.clone());
            return;
        }
        for value in 0..length {
            if !used[value] {
                used[value] = true;
                prefix.push(value);
                visit(length, used, prefix, out);
                prefix.pop();
                used[value] = false;
            }
        }
    }
    let mut out = Vec::new();
    visit(length, &mut vec![false; length], &mut Vec::new(), &mut out);
    out
}

fn native_remap_source(source: u8, old_to_new: &[usize]) -> Result<u8, String> {
    if source < 3 {
        return Ok(source);
    }
    old_to_new
        .get(usize::from(source - 3))
        .and_then(|index| u8::try_from(3 + *index).ok())
        .ok_or_else(|| "native JFA5 remap source".to_owned())
}

fn native_remap_gates(
    gates: &[NativeJfaGate],
    new_to_old: &[usize],
) -> Result<Option<(Vec<NativeJfaGate>, Vec<usize>)>, String> {
    if gates.len() != new_to_old.len() {
        return Err("native JFA5 permutation width".to_owned());
    }
    let mut old_to_new = vec![usize::MAX; gates.len()];
    for (new, &old) in new_to_old.iter().enumerate() {
        if old >= gates.len() || old_to_new[old] != usize::MAX {
            return Err("native JFA5 permutation".to_owned());
        }
        old_to_new[old] = new;
    }
    let mut remapped = Vec::with_capacity(gates.len());
    for (new, &old) in new_to_old.iter().enumerate() {
        let gate = gates[old];
        let mut left = native_remap_source(gate.left, &old_to_new)?;
        let mut right = native_remap_source(gate.right, &old_to_new)?;
        if left > right {
            std::mem::swap(&mut left, &mut right);
        }
        if usize::from(right) >= 3 + new {
            return Ok(None);
        }
        remapped.push(NativeJfaGate {
            op: gate.op,
            left,
            right,
        });
    }
    native_gate_signatures(&remapped)?;
    Ok(Some((remapped, old_to_new)))
}

fn native_canonical_partial(gates: &[NativeJfaGate]) -> Result<Vec<NativeJfaGate>, String> {
    let mut best = None::<(Vec<u8>, Vec<NativeJfaGate>)>;
    for permutation in native_permutations(gates.len()) {
        let Some((remapped, _)) = native_remap_gates(gates, &permutation)? else {
            continue;
        };
        let bytes = native_partial_bytes(&remapped)?;
        if best.as_ref().is_none_or(|(current, _)| bytes < *current) {
            best = Some((bytes, remapped));
        }
    }
    best.map(|(_, gates)| gates)
        .ok_or_else(|| "native JFA5 partial canonicalization".to_owned())
}

fn native_canonical_gadget(gadget: &NativeJfaGadget) -> Result<NativeJfaGadget, String> {
    native_validate(gadget)?;
    let mut best = None::<(Vec<u8>, NativeJfaGadget)>;
    for permutation in native_permutations(gadget.gates.len()) {
        let Some((gates, old_to_new)) = native_remap_gates(&gadget.gates, &permutation)? else {
            continue;
        };
        let candidate = NativeJfaGadget {
            gates,
            sum: native_remap_source(gadget.sum, &old_to_new)?,
            carry: native_remap_source(gadget.carry, &old_to_new)?,
        };
        let bytes = native_gadget_bytes(&candidate)?;
        if best.as_ref().is_none_or(|(current, _)| bytes < *current) {
            best = Some((bytes, candidate));
        }
    }
    best.map(|(_, gadget)| gadget)
        .ok_or_else(|| "native JFA5 canonicalization".to_owned())
}

#[derive(Debug, Serialize)]
struct NativeJfaCorpus {
    gadgets_by_k: BTreeMap<usize, Vec<NativeJfaGadget>>,
    counts_by_k: BTreeMap<usize, usize>,
    aggregate_sha256: String,
    native_extensions_examined: u64,
}

fn corpus_digest(gadgets_by_k: &BTreeMap<usize, Vec<JfaGadget>>) -> Result<String, String> {
    let mut hasher = Sha256::new();
    hasher.update(JFA_CORPUS_DOMAIN);
    for gadgets in gadgets_by_k.values() {
        for gadget in gadgets {
            let bytes = gadget.canonical_bytes()?;
            hasher.update(
                u32::try_from(bytes.len())
                    .map_err(|_| "JFA5 canonical record length")?
                    .to_le_bytes(),
            );
            hasher.update(bytes);
        }
    }
    Ok(format!("{:x}", hasher.finalize()))
}

fn native_corpus_digest(
    gadgets_by_k: &BTreeMap<usize, Vec<NativeJfaGadget>>,
) -> Result<String, String> {
    let mut hasher = Sha256::new();
    hasher.update(b"BTMS1 JFA5 corpus v1\0");
    for gadgets in gadgets_by_k.values() {
        for gadget in gadgets {
            let bytes = native_gadget_bytes(gadget)?;
            hasher.update(
                u32::try_from(bytes.len())
                    .map_err(|_| "native JFA5 record length")?
                    .to_le_bytes(),
            );
            hasher.update(bytes);
        }
    }
    Ok(format!("{:x}", hasher.finalize()))
}

fn native_census() -> Result<NativeJfaCorpus, String> {
    let mut states = BTreeMap::<Vec<u8>, Vec<NativeJfaGate>>::new();
    states.insert(native_partial_bytes(&[])?, Vec::new());
    let mut gadgets_by_k = BTreeMap::<usize, Vec<NativeJfaGadget>>::new();
    let mut native_extensions_examined = 0u64;
    let mut canonical_gadgets = 0usize;

    for gate_count in 1..=JFA_MAX_GATES {
        let mut next_states = BTreeMap::<Vec<u8>, Vec<NativeJfaGate>>::new();
        let mut gadgets = BTreeMap::<Vec<u8>, NativeJfaGadget>::new();
        for gates in states.values() {
            let source_count = 3 + gates.len();
            for operation in JFA_OPERATIONS {
                for left in 0..source_count {
                    for right in left + 1..source_count {
                        let mut extended = gates.clone();
                        extended.push(NativeJfaGate {
                            op: operation,
                            left: u8::try_from(left).map_err(|_| "JFA5 native left source")?,
                            right: u8::try_from(right).map_err(|_| "JFA5 native right source")?,
                        });
                        if native_gate_signatures(&extended).is_err() {
                            continue;
                        }
                        native_extensions_examined = native_extensions_examined
                            .checked_add(1)
                            .ok_or_else(|| "JFA5 native extension count".to_owned())?;

                        let signatures = native_gate_signatures(&extended)?;
                        let (sum_signature, carry_signature) = native_target_signatures();
                        let sums = signatures
                            .iter()
                            .enumerate()
                            .filter_map(|(source, signature)| {
                                (*signature == sum_signature).then_some(source)
                            })
                            .collect::<Vec<_>>();
                        let carries = signatures
                            .iter()
                            .enumerate()
                            .filter_map(|(source, signature)| {
                                (*signature == carry_signature).then_some(source)
                            })
                            .collect::<Vec<_>>();
                        for &sum in &sums {
                            for &carry in &carries {
                                let gadget = NativeJfaGadget {
                                    gates: extended.clone(),
                                    sum: u8::try_from(sum).map_err(|_| "JFA5 native sum")?,
                                    carry: u8::try_from(carry).map_err(|_| "JFA5 native carry")?,
                                };
                                if native_validate(&gadget).is_err() {
                                    continue;
                                }
                                let canonical = native_canonical_gadget(&gadget)?;
                                gadgets.insert(native_gadget_bytes(&canonical)?, canonical);
                            }
                        }

                        if gate_count < JFA_MAX_GATES {
                            let canonical = native_canonical_partial(&extended)?;
                            next_states.insert(native_partial_bytes(&canonical)?, canonical);
                        }
                    }
                }
            }
        }
        canonical_gadgets = canonical_gadgets
            .checked_add(gadgets.len())
            .ok_or_else(|| "JFA5 native canonical gadget count".to_owned())?;
        if canonical_gadgets >= JFA_MAX_CANONICAL_GADGETS {
            return Err("CENSORED: JFA5 native canonical gadget cap".to_owned());
        }
        gadgets_by_k.insert(gate_count, gadgets.into_values().collect());
        states = next_states;
    }
    let counts_by_k = gadgets_by_k
        .iter()
        .map(|(gate_count, gadgets)| (*gate_count, gadgets.len()))
        .collect();
    let aggregate_sha256 = native_corpus_digest(&gadgets_by_k)?;
    Ok(NativeJfaCorpus {
        gadgets_by_k,
        counts_by_k,
        aggregate_sha256,
        native_extensions_examined,
    })
}

#[derive(Clone, Debug)]
struct JfaFormula {
    gate_count: usize,
    cnf: Cnf,
    operations: Vec<Vec<Lit>>,
    selectors: Vec<Vec<Vec<Lit>>>,
    outputs: Vec<Vec<Lit>>,
}

#[derive(Debug, Serialize)]
struct JfaFormulaManifest {
    schema: &'static str,
    gate_count: usize,
    variables: usize,
    clauses: usize,
    cnf_sha256: String,
    variable_names: Vec<String>,
}

fn jfa_formula_source(source: usize, simulation: &[Lit], assignment: usize) -> FormulaValue {
    match source {
        0..=2 => FormulaValue::Constant(assignment & (1usize << source) != 0),
        _ => FormulaValue::Variable(simulation[source - 3]),
    }
}

impl JfaFormula {
    fn build(gate_count: usize) -> Result<Self, String> {
        if !(1..=JFA_MAX_GATES).contains(&gate_count) {
            return Err("JFA5 formula gate count".to_owned());
        }
        let mut cnf = Cnf::new();
        let mut operations = Vec::with_capacity(gate_count);
        let mut selectors = Vec::with_capacity(gate_count);
        for gate in 0..gate_count {
            let operation_literals = JFA_OPERATIONS
                .iter()
                .map(|operation| cnf.variable(format!("gate/{gate}/op/{}", operation.name())))
                .collect::<Vec<_>>();
            cnf.exactly_one(&operation_literals);
            operations.push(operation_literals);

            let source_count = 3 + gate;
            let mut ports = Vec::with_capacity(2);
            for port in 0..2 {
                let choices = (0..source_count)
                    .map(|source| cnf.variable(format!("gate/{gate}/port/{port}/source/{source}")))
                    .collect::<Vec<_>>();
                cnf.exactly_one(&choices);
                ports.push(choices);
            }
            for left in 0..source_count {
                for right in 0..source_count {
                    if left >= right {
                        cnf.clause(vec![-ports[0][left], -ports[1][right]]);
                    }
                }
            }
            selectors.push(ports);
        }

        let mut outputs = Vec::with_capacity(2);
        for name in ["sum", "carry"] {
            let choices = (0..3 + gate_count)
                .map(|source| cnf.variable(format!("output/{name}/source/{source}")))
                .collect::<Vec<_>>();
            cnf.exactly_one(&choices);
            outputs.push(choices);
        }

        for gate in 0..gate_count {
            let source = 3 + gate;
            let mut references = vec![outputs[0][source], outputs[1][source]];
            for later in gate + 1..gate_count {
                references.push(selectors[later][0][source]);
                references.push(selectors[later][1][source]);
            }
            cnf.clause(references);
        }

        let mut all_simulations = Vec::with_capacity(8);
        for assignment in 0..8usize {
            let simulation = (0..gate_count)
                .map(|gate| cnf.variable(format!("assignment/{assignment}/gate/{gate}/value")))
                .collect::<Vec<_>>();
            let mut port_values = Vec::with_capacity(gate_count);
            for gate in 0..gate_count {
                let ports = (0..2)
                    .map(|port| {
                        cnf.variable(format!(
                            "assignment/{assignment}/gate/{gate}/port/{port}/value"
                        ))
                    })
                    .collect::<Vec<_>>();
                for (port, &port_value) in ports.iter().enumerate() {
                    for (source, &selector) in selectors[gate][port].iter().enumerate() {
                        imply_equal(
                            &mut cnf,
                            selector,
                            port_value,
                            jfa_formula_source(source, &simulation, assignment),
                        );
                    }
                }
                port_values.push(ports);
            }
            for gate in 0..gate_count {
                for (operation_index, operation) in JFA_OPERATIONS.iter().copied().enumerate() {
                    let operation_literal = operations[gate][operation_index];
                    for truth_assignment in 0..8usize {
                        let left = truth_assignment & 1 != 0;
                        let right = truth_assignment & 2 != 0;
                        let output = truth_assignment & 4 != 0;
                        if operation.evaluate(&[left, right]) == output {
                            continue;
                        }
                        cnf.clause(vec![
                            -operation_literal,
                            if left {
                                -port_values[gate][0]
                            } else {
                                port_values[gate][0]
                            },
                            if right {
                                -port_values[gate][1]
                            } else {
                                port_values[gate][1]
                            },
                            if output {
                                -simulation[gate]
                            } else {
                                simulation[gate]
                            },
                        ]);
                    }
                }
            }
            let expected = [
                assignment.count_ones() % 2 == 1,
                assignment.count_ones() >= 2,
            ];
            for (output, choices) in outputs.iter().enumerate() {
                for (source, &selector) in choices.iter().enumerate() {
                    imply_expected(
                        &mut cnf,
                        selector,
                        jfa_formula_source(source, &simulation, assignment),
                        expected[output],
                    );
                }
            }
            all_simulations.push(simulation);
        }

        for gate in 0..gate_count {
            let values = all_simulations
                .iter()
                .map(|simulation| simulation[gate])
                .collect::<Vec<_>>();
            cnf.clause(values.clone());
            cnf.clause(
                values
                    .into_iter()
                    .map(|literal| -literal)
                    .collect::<Vec<_>>(),
            );
        }

        Ok(Self {
            gate_count,
            cnf,
            operations,
            selectors,
            outputs,
        })
    }

    fn bytes(&self) -> Vec<u8> {
        self.cnf.render()
    }

    fn manifest(&self) -> JfaFormulaManifest {
        let bytes = self.bytes();
        JfaFormulaManifest {
            schema: JFA_FORMULA_SCHEMA,
            gate_count: self.gate_count,
            variables: self.cnf.names.len(),
            clauses: self.cnf.clauses.len(),
            cnf_sha256: hex_digest(&bytes),
            variable_names: self.cnf.names.clone(),
        }
    }

    fn decode(&self, model: &SatModel) -> Result<JfaGadget, String> {
        if !self.cnf.satisfied_by(model) {
            return Err("JFA5 model does not satisfy CNF".to_owned());
        }
        let selected = |choices: &[Lit]| -> Result<usize, String> {
            let selected = choices
                .iter()
                .enumerate()
                .filter_map(|(index, literal)| {
                    (model.literal(*literal) == Some(true)).then_some(index)
                })
                .collect::<Vec<_>>();
            if selected.len() != 1 {
                return Err("JFA5 one-hot decode".to_owned());
            }
            Ok(selected[0])
        };
        let mut gates = Vec::with_capacity(self.gate_count);
        for gate in 0..self.gate_count {
            gates.push(JfaGate {
                op: jfa_operation_from_code(selected(&self.operations[gate])?)?,
                left: u8::try_from(selected(&self.selectors[gate][0])?)
                    .map_err(|_| "JFA5 left source decode")?,
                right: u8::try_from(selected(&self.selectors[gate][1])?)
                    .map_err(|_| "JFA5 right source decode")?,
            });
        }
        let gadget = JfaGadget {
            gates,
            sum: u8::try_from(selected(&self.outputs[0])?).map_err(|_| "JFA5 sum decode")?,
            carry: u8::try_from(selected(&self.outputs[1])?).map_err(|_| "JFA5 carry decode")?,
        };
        gadget.validate()?;
        Ok(gadget)
    }

    fn blocker(&self, gadget: &JfaGadget) -> Result<Vec<Lit>, String> {
        gadget.validate()?;
        if gadget.gates.len() != self.gate_count {
            return Err("JFA5 blocker gate count".to_owned());
        }
        let mut clause = Vec::with_capacity(3 * self.gate_count + 2);
        for (index, gate) in gadget.gates.iter().enumerate() {
            let operation = usize::from(jfa_operation_code(gate.op)?);
            clause.push(-self.operations[index][operation]);
            clause.push(-self.selectors[index][0][usize::from(gate.left)]);
            clause.push(-self.selectors[index][1][usize::from(gate.right)]);
        }
        clause.push(-self.outputs[0][usize::from(gadget.sum)]);
        clause.push(-self.outputs[1][usize::from(gadget.carry)]);
        Ok(clause)
    }
}

#[derive(Clone, Debug, Serialize)]
struct JfaDerivedSeed {
    domain: &'static str,
    gate_count: usize,
    iteration: usize,
    formula_sha256: String,
    digest_sha256: String,
    cadical_seed: u64,
}

fn jfa_seed(gate_count: usize, iteration: usize, formula: &[u8]) -> JfaDerivedSeed {
    let formula_sha256 = hex_digest(formula);
    let mut hasher = Sha256::new();
    hasher.update(JFA_SEED_DOMAIN);
    hasher.update((gate_count as u64).to_le_bytes());
    hasher.update((iteration as u64).to_le_bytes());
    hasher.update(Sha256::digest(formula));
    let digest: [u8; 32] = hasher.finalize().into();
    let raw = u64::from_le_bytes(digest[..8].try_into().expect("eight seed bytes"));
    JfaDerivedSeed {
        domain: "btms1/joint-full-adder/v1",
        gate_count,
        iteration,
        formula_sha256,
        digest_sha256: hex_bytes(&digest),
        cadical_seed: 1 + raw % 2_000_000_000,
    }
}

fn normalize_checker_stdout(stdout: &[u8]) -> Result<Vec<u8>, String> {
    let text = std::str::from_utf8(stdout)
        .map_err(|_| "JFA5 proof-checker stdout is not UTF-8".to_owned())?;
    let mut normalized = String::with_capacity(text.len());
    let mut timing_lines = 0usize;
    for line in text.split_inclusive('\n') {
        let has_newline = line.ends_with('\n');
        let without_newline = line.strip_suffix('\n').unwrap_or(line);
        let (core, trailing_carriage_return) = without_newline
            .strip_suffix('\r')
            .map_or((without_newline, false), |core| (core, true));
        let (leading_carriage_return, visible) = if let Some(visible) = core.strip_prefix('\r') {
            (true, visible)
        } else {
            (false, core)
        };
        if let Some(value) = visible
            .strip_prefix("c verification time: ")
            .and_then(|value| value.strip_suffix(" seconds"))
        {
            let mut decimal_parts = value.split('.');
            let whole = decimal_parts.next().unwrap_or_default();
            let fraction = decimal_parts.next();
            let valid_decimal = !whole.is_empty()
                && whole.bytes().all(|byte| byte.is_ascii_digit())
                && fraction.is_none_or(|digits| {
                    !digits.is_empty() && digits.bytes().all(|byte| byte.is_ascii_digit())
                })
                && decimal_parts.next().is_none();
            if !valid_decimal {
                return Err("JFA5 proof-checker timing syntax".to_owned());
            }
            timing_lines += 1;
            if leading_carriage_return {
                normalized.push('\r');
            }
            normalized.push_str("c verification time: <normalized>");
            if trailing_carriage_return {
                normalized.push('\r');
            }
            if has_newline {
                normalized.push('\n');
            }
        } else if visible.starts_with("c verification time:") {
            return Err("JFA5 proof-checker timing syntax".to_owned());
        } else {
            normalized.push_str(line);
        }
    }
    if timing_lines != 1 {
        return Err(format!(
            "JFA5 proof-checker expected one timing line, found {timing_lines}"
        ));
    }
    Ok(normalized.into_bytes())
}

fn jfa_run_limited(
    program: &Path,
    arguments: &[String],
    recorded_arguments: &[String],
    stdout_path: &Path,
    stderr_path: &Path,
    normalize_checker: bool,
) -> AppResult<LimitedOutput> {
    if arguments.len() != recorded_arguments.len() {
        return Err(app_error("JFA5 process argument record width"));
    }
    let mut argv = vec![program.display().to_string()];
    argv.extend(recorded_arguments.iter().cloned());
    let output = Command::new("/usr/bin/prlimit")
        .arg("--as=2147483648")
        .arg("--")
        .arg("/usr/bin/timeout")
        .arg("--signal=TERM")
        .arg("--kill-after=5s")
        .arg("120s")
        .arg(program)
        .args(arguments)
        .output()?;
    let stdout = if normalize_checker {
        normalize_checker_stdout(&output.stdout).map_err(app_error)?
    } else {
        output.stdout
    };
    fs::write(stdout_path, &stdout)?;
    fs::write(stderr_path, &output.stderr)?;
    Ok(LimitedOutput {
        argv,
        status_code: output.status.code(),
        wall_milliseconds: 0,
        stdout_sha256: hex_digest(&stdout),
        stderr_sha256: hex_digest(&output.stderr),
    })
}

fn jfa_unit_propagation_marker_count(stdout: &[u8]) -> usize {
    stdout
        .split(|byte| *byte == b'\n')
        .filter(|raw_line| {
            let mut line = *raw_line;
            if line.first() == Some(&b'\r') {
                line = &line[1..];
            }
            if line.last() == Some(&b'\r') {
                line = &line[..line.len() - 1];
            }
            line == JFA_UNIT_PROPAGATION_MARKER
        })
        .count()
}

#[derive(Clone, Copy, Debug, Eq, PartialEq, Serialize)]
#[serde(rename_all = "snake_case")]
enum JfaProofMode {
    SelfCertifyingInput,
    ProofDependent,
}

#[derive(Clone, Copy, Debug)]
struct JfaProofTruthTuple {
    full_accepted: bool,
    full_rejected: bool,
    empty_accepted: bool,
    empty_rejected: bool,
    empty_unit_propagation_marker_count: usize,
    first_accepted_line_boundary: Option<usize>,
    rejected_immediate_predecessor: Option<usize>,
}

fn jfa_classify_proof_control(tuple: JfaProofTruthTuple) -> (Option<JfaProofMode>, bool) {
    let full_explicit = tuple.full_accepted ^ tuple.full_rejected;
    let empty_explicit = tuple.empty_accepted ^ tuple.empty_rejected;
    if !empty_explicit {
        return (None, false);
    }
    let mode = if tuple.empty_accepted {
        JfaProofMode::SelfCertifyingInput
    } else {
        JfaProofMode::ProofDependent
    };
    let admitted = full_explicit
        && tuple.full_accepted
        && match mode {
            JfaProofMode::SelfCertifyingInput => {
                tuple.empty_unit_propagation_marker_count == 1
                    && tuple.first_accepted_line_boundary.is_none()
                    && tuple.rejected_immediate_predecessor.is_none()
            }
            JfaProofMode::ProofDependent => {
                tuple.empty_unit_propagation_marker_count == 0
                    && tuple
                        .first_accepted_line_boundary
                        .zip(tuple.rejected_immediate_predecessor)
                        .is_some_and(|(accepted, rejected)| accepted == rejected + 1)
            }
        };
    (Some(mode), admitted)
}

#[derive(Clone, Debug, Serialize)]
struct JfaProofPrefixCheck {
    lines: usize,
    bytes: usize,
    accepted: bool,
    rejected: bool,
    unit_propagation_marker_count: usize,
    call: LimitedOutput,
}

#[derive(Clone, Debug, Serialize)]
struct JfaProofControlReport {
    schema: &'static str,
    formula_sha256: String,
    formula_bytes: usize,
    proof_sha256: String,
    proof_bytes: usize,
    proof_lines: usize,
    mode: Option<JfaProofMode>,
    full_accepted: bool,
    full_rejected: bool,
    empty_accepted: bool,
    empty_rejected: bool,
    empty_unit_propagation_marker_count: usize,
    first_accepted_line_boundary: Option<usize>,
    rejected_immediate_predecessor: Option<usize>,
    admitted: bool,
    checks: Vec<JfaProofPrefixCheck>,
}

fn jfa_proof_prefix_check(
    formula_path: &Path,
    proof: &[u8],
    boundaries: &[usize],
    lines: usize,
    drat_trim: &Path,
    output_directory: &Path,
) -> AppResult<JfaProofPrefixCheck> {
    let bytes = if lines == 0 {
        0
    } else {
        *boundaries
            .get(lines - 1)
            .ok_or_else(|| app_error("JFA5 proof-prefix line range"))?
    };
    let stem = format!("prefix-{lines:06}");
    let prefix_path = output_directory.join(format!("{stem}.drat"));
    fs::write(&prefix_path, &proof[..bytes])?;
    let arguments = vec![
        formula_path.display().to_string(),
        prefix_path.display().to_string(),
    ];
    let call = jfa_run_limited(
        drat_trim,
        &arguments,
        &["<formula.cnf>".to_owned(), format!("<{stem}.drat>")],
        &output_directory.join(format!("{stem}.stdout")),
        &output_directory.join(format!("{stem}.stderr")),
        true,
    )?;
    write_json(&output_directory.join(format!("{stem}.call.json")), &call)?;
    let stdout = fs::read(output_directory.join(format!("{stem}.stdout")))?;
    let stderr = fs::read(output_directory.join(format!("{stem}.stderr")))?;
    let accepted = checker_accepted(&stdout, &stderr, call.status_code);
    let rejected = checker_rejected(&stdout, &stderr, call.status_code);
    Ok(JfaProofPrefixCheck {
        lines,
        bytes,
        accepted,
        rejected,
        unit_propagation_marker_count: jfa_unit_propagation_marker_count(&stdout),
        call,
    })
}

fn jfa_proof_control(
    formula_path: &Path,
    proof_path: &Path,
    drat_trim: &Path,
    output_directory: &Path,
) -> AppResult<JfaProofControlReport> {
    fs::create_dir_all(output_directory)?;
    let formula = fs::read(formula_path)?;
    let proof = fs::read(proof_path)?;
    let boundaries = proof_line_boundaries(&proof).map_err(app_error)?;
    let proof_lines = boundaries.len();
    let mut checks = BTreeMap::<usize, JfaProofPrefixCheck>::new();
    for lines in [0, proof_lines] {
        checks.insert(
            lines,
            jfa_proof_prefix_check(
                formula_path,
                &proof,
                &boundaries,
                lines,
                drat_trim,
                output_directory,
            )?,
        );
    }
    let full = checks.get(&proof_lines).expect("JFA5 full proof check");
    let empty = checks.get(&0).expect("JFA5 empty proof check");
    let full_accepted = full.accepted;
    let full_rejected = full.rejected;
    let empty_accepted = empty.accepted;
    let empty_rejected = empty.rejected;
    let empty_unit_propagation_marker_count = empty.unit_propagation_marker_count;
    let mut first_accepted_line_boundary = None;
    let mut rejected_immediate_predecessor = None;
    if full_accepted && !full_rejected && empty_rejected && !empty_accepted {
        let mut rejected = 0usize;
        let mut accepted = proof_lines;
        let mut explicit_boundary = true;
        while accepted - rejected > 1 {
            let middle = rejected + (accepted - rejected) / 2;
            checks.insert(
                middle,
                jfa_proof_prefix_check(
                    formula_path,
                    &proof,
                    &boundaries,
                    middle,
                    drat_trim,
                    output_directory,
                )?,
            );
            let middle_check = checks.get(&middle).expect("JFA5 middle proof check");
            if middle_check.accepted && !middle_check.rejected {
                accepted = middle;
            } else if middle_check.rejected && !middle_check.accepted {
                rejected = middle;
            } else {
                explicit_boundary = false;
                break;
            }
        }
        if explicit_boundary {
            first_accepted_line_boundary = Some(accepted);
            rejected_immediate_predecessor = Some(rejected);
        }
    }
    let (mode, admitted) = jfa_classify_proof_control(JfaProofTruthTuple {
        full_accepted,
        full_rejected,
        empty_accepted,
        empty_rejected,
        empty_unit_propagation_marker_count,
        first_accepted_line_boundary,
        rejected_immediate_predecessor,
    });
    let report = JfaProofControlReport {
        schema: JFA_PROOF_CONTROL_SCHEMA,
        formula_sha256: hex_digest(&formula),
        formula_bytes: formula.len(),
        proof_sha256: hex_digest(&proof),
        proof_bytes: proof.len(),
        proof_lines,
        mode,
        full_accepted,
        full_rejected,
        empty_accepted,
        empty_rejected,
        empty_unit_propagation_marker_count,
        first_accepted_line_boundary,
        rejected_immediate_predecessor,
        admitted,
        checks: checks.into_values().collect(),
    };
    write_json(&output_directory.join("proof-control.json"), &report)?;
    Ok(report)
}

#[derive(Debug, Serialize)]
struct JfaSatModelRecord {
    iteration: usize,
    formula_sha256: String,
    seed: JfaDerivedSeed,
    call: LimitedOutput,
    raw_gadget_sha256: String,
    canonical_gadget_sha256: String,
    topological_serializations: usize,
    blockers_added: usize,
}

#[derive(Debug, Serialize)]
struct JfaBlockerRecord {
    serialization: JfaGadget,
    serialization_sha256: String,
    literals: Vec<Lit>,
    selected_names: Vec<String>,
    clause_sha256: String,
    cumulative_sha256: String,
    excludes_exact_selector_assignment: bool,
}

#[derive(Debug, Serialize)]
struct JfaSatCellReport {
    gate_count: usize,
    base_formula: JfaFormulaManifest,
    canonical_gadgets: usize,
    raw_topological_serializations: usize,
    blocker_stream_sha256: String,
    corpus_sha256: String,
    models: Vec<JfaSatModelRecord>,
    final_formula_sha256: String,
    proof_control: JfaProofControlReport,
}

#[derive(Debug, Serialize)]
struct JfaSatCensus {
    cells: Vec<JfaSatCellReport>,
    gadgets_by_k: BTreeMap<usize, Vec<JfaGadget>>,
    counts_by_k: BTreeMap<usize, usize>,
    aggregate_sha256: String,
    raw_topological_serializations: usize,
    #[serde(skip_serializing)]
    blockers_by_k: BTreeMap<usize, Vec<(JfaGadget, Vec<Lit>)>>,
}

fn per_k_corpus_digest(gate_count: usize, gadgets: &[JfaGadget]) -> Result<String, String> {
    let mut hasher = Sha256::new();
    hasher.update(JFA_CORPUS_DOMAIN);
    hasher.update([u8::try_from(gate_count).map_err(|_| "JFA5 per-K digest")?]);
    for gadget in gadgets {
        let bytes = gadget.canonical_bytes()?;
        hasher.update(
            u32::try_from(bytes.len())
                .map_err(|_| "JFA5 per-K record length")?
                .to_le_bytes(),
        );
        hasher.update(bytes);
    }
    Ok(format!("{:x}", hasher.finalize()))
}

fn jfa_blocker_records(
    formula: &JfaFormula,
    blockers: &[(JfaGadget, Vec<Lit>)],
) -> Result<(Vec<JfaBlockerRecord>, String), String> {
    let mut stream = Sha256::new();
    stream.update(b"BTMS1 JFA5 blocker stream v1\0");
    stream.update((formula.gate_count as u64).to_le_bytes());
    stream.update((blockers.len() as u64).to_le_bytes());
    let mut records = Vec::with_capacity(blockers.len());
    for (serialization, literals) in blockers {
        let expected = formula.blocker(serialization)?;
        let selected_names = literals
            .iter()
            .map(|literal| {
                usize::try_from(literal.unsigned_abs())
                    .ok()
                    .and_then(|variable| variable.checked_sub(1))
                    .and_then(|index| formula.cnf.names.get(index))
                    .cloned()
                    .ok_or_else(|| "JFA5 blocker variable name".to_owned())
            })
            .collect::<Result<Vec<_>, _>>()?;
        let excludes_exact_selector_assignment = expected == *literals
            && literals.len() == 3 * formula.gate_count + 2
            && literals.iter().all(|literal| *literal < 0)
            && literals.iter().copied().collect::<BTreeSet<_>>().len() == literals.len();
        if !excludes_exact_selector_assignment {
            return Err("JFA5 blocker exact-assignment control".to_owned());
        }
        let serialization_bytes = serialization.canonical_bytes()?;
        stream.update((serialization_bytes.len() as u64).to_le_bytes());
        stream.update(serialization_bytes);
        stream.update((literals.len() as u64).to_le_bytes());
        for literal in literals {
            stream.update(literal.to_le_bytes());
        }
        let clause_sha256 = serialized_sha256(literals)?;
        let record = JfaBlockerRecord {
            serialization: serialization.clone(),
            serialization_sha256: serialization.sha256()?,
            literals: literals.clone(),
            selected_names,
            clause_sha256,
            cumulative_sha256: format!("{:x}", stream.clone().finalize()),
            excludes_exact_selector_assignment,
        };
        records.push(record);
    }
    Ok((records, format!("{:x}", stream.finalize())))
}

fn jfa_admit_after_record<F>(admitted: bool, record: F) -> AppResult<()>
where
    F: FnOnce() -> AppResult<()>,
{
    record()?;
    if !admitted {
        return Err(app_error("JFA5 proof boundary control"));
    }
    Ok(())
}

fn run_sat_census(cadical: &Path, drat_trim: &Path, output: &Path) -> AppResult<JfaSatCensus> {
    let mut cells = Vec::new();
    let mut gadgets_by_k = BTreeMap::<usize, Vec<JfaGadget>>::new();
    let mut blockers_by_k = BTreeMap::<usize, Vec<(JfaGadget, Vec<Lit>)>>::new();
    let mut total_raw_serializations = 0usize;
    let mut total_canonical_gadgets = 0usize;

    for gate_count in 1..=JFA_MAX_GATES {
        let cell_directory = output.join(format!("k{gate_count}"));
        fs::create_dir_all(&cell_directory)?;
        let mut formula = JfaFormula::build(gate_count).map_err(app_error)?;
        let base_formula = formula.manifest();
        fs::write(cell_directory.join("base.cnf"), formula.bytes())?;
        write_json(&cell_directory.join("base-manifest.json"), &base_formula)?;
        let mut gadgets = BTreeMap::<Vec<u8>, JfaGadget>::new();
        let mut models = Vec::new();
        let mut blockers = Vec::<(JfaGadget, Vec<Lit>)>::new();
        let mut iteration = 0usize;

        let proof_control = loop {
            let call_directory = cell_directory.join(format!("call-{iteration:06}"));
            fs::create_dir(&call_directory)?;
            let formula_bytes = formula.bytes();
            let formula_path = call_directory.join("formula.cnf");
            let proof_path = call_directory.join("proof.drat");
            fs::write(&formula_path, &formula_bytes)?;
            let seed = jfa_seed(gate_count, iteration, &formula_bytes);
            write_json(&call_directory.join("seed.json"), &seed)?;
            let arguments = vec![
                format!("--seed={}", seed.cadical_seed),
                "--no-binary".to_owned(),
                "--quiet".to_owned(),
                formula_path.display().to_string(),
                proof_path.display().to_string(),
            ];
            let call = jfa_run_limited(
                cadical,
                &arguments,
                &[
                    format!("--seed={}", seed.cadical_seed),
                    "--no-binary".to_owned(),
                    "--quiet".to_owned(),
                    "<formula.cnf>".to_owned(),
                    "<proof.drat>".to_owned(),
                ],
                &call_directory.join("solver.stdout"),
                &call_directory.join("solver.stderr"),
                false,
            )?;
            write_json(&call_directory.join("solver-call.json"), &call)?;
            let stdout = fs::read(call_directory.join("solver.stdout"))?;
            let stderr = fs::read(call_directory.join("solver.stderr"))?;
            match call.status_code {
                Some(10) => {
                    if !stderr.is_empty() {
                        return Err(app_error("JFA5 SAT solver stderr"));
                    }
                    let model = SatModel::parse(
                        std::str::from_utf8(&stdout)
                            .map_err(|_| app_error("JFA5 solver stdout UTF-8"))?,
                        formula.cnf.names.len(),
                    )
                    .map_err(app_error)?;
                    let raw = formula.decode(&model).map_err(app_error)?;
                    let canonical = canonical_gadget(&raw).map_err(app_error)?;
                    let canonical_bytes = canonical.canonical_bytes().map_err(app_error)?;
                    if gadgets
                        .insert(canonical_bytes.clone(), canonical.clone())
                        .is_some()
                    {
                        return Err(app_error("JFA5 isomorphic model escaped blockers"));
                    }
                    total_canonical_gadgets = total_canonical_gadgets
                        .checked_add(1)
                        .ok_or_else(|| app_error("JFA5 canonical gadget count"))?;
                    if total_canonical_gadgets >= JFA_MAX_CANONICAL_GADGETS {
                        return Err(app_error("CENSORED: JFA5 canonical gadget cap"));
                    }
                    let serializations =
                        topological_serializations(&canonical).map_err(app_error)?;
                    let mut blockers_added = 0usize;
                    for serialization in serializations.values() {
                        let blocker = formula.blocker(serialization).map_err(app_error)?;
                        if blocker.len() != 3 * gate_count + 2
                            || blocker.iter().any(|literal| *literal >= 0)
                        {
                            return Err(app_error("JFA5 blocker scope or sign"));
                        }
                        formula.cnf.clause(blocker.clone());
                        blockers.push((serialization.clone(), blocker));
                        blockers_added += 1;
                        total_raw_serializations += 1;
                        if total_raw_serializations >= JFA_MAX_RAW_SERIALIZATIONS {
                            return Err(app_error("CENSORED: JFA5 raw serialization cap"));
                        }
                    }
                    write_json(&call_directory.join("raw-gadget.json"), &raw)?;
                    write_json(&call_directory.join("canonical-gadget.json"), &canonical)?;
                    models.push(JfaSatModelRecord {
                        iteration,
                        formula_sha256: hex_digest(&formula_bytes),
                        seed,
                        call,
                        raw_gadget_sha256: raw.sha256().map_err(app_error)?,
                        canonical_gadget_sha256: canonical.sha256().map_err(app_error)?,
                        topological_serializations: serializations.len(),
                        blockers_added,
                    });
                }
                Some(20) => {
                    if !stderr.is_empty() || !proof_path.is_file() {
                        return Err(app_error("JFA5 UNSAT solver capture or proof"));
                    }
                    let control = jfa_proof_control(
                        &formula_path,
                        &proof_path,
                        drat_trim,
                        &call_directory.join("proof-control"),
                    )?;
                    jfa_admit_after_record(control.admitted, || {
                        write_json(&cell_directory.join("proof-control.json"), &control)
                    })?;
                    fs::write(cell_directory.join("final.cnf"), &formula_bytes)?;
                    fs::write(cell_directory.join("final.drat"), fs::read(&proof_path)?)?;
                    break control;
                }
                Some(124) | Some(137) | Some(143) => {
                    return Err(app_error("CENSORED: JFA5 solver timeout or resource limit"));
                }
                _ => return Err(app_error("JFA5 solver status")),
            }
            iteration = iteration
                .checked_add(1)
                .ok_or_else(|| app_error("JFA5 solver iteration"))?;
        };

        let sorted = gadgets.into_values().collect::<Vec<_>>();
        let corpus_sha256 = per_k_corpus_digest(gate_count, &sorted).map_err(app_error)?;
        let (blocker_records, blocker_stream_sha256) =
            jfa_blocker_records(&formula, &blockers).map_err(app_error)?;
        write_json(&cell_directory.join("blockers.json"), &blocker_records)?;
        cells.push(JfaSatCellReport {
            gate_count,
            base_formula,
            canonical_gadgets: sorted.len(),
            raw_topological_serializations: blockers.len(),
            blocker_stream_sha256,
            corpus_sha256,
            models,
            final_formula_sha256: hex_digest(&formula.bytes()),
            proof_control,
        });
        gadgets_by_k.insert(gate_count, sorted);
        blockers_by_k.insert(gate_count, blockers);
    }

    let counts_by_k = gadgets_by_k
        .iter()
        .map(|(gate_count, gadgets)| (*gate_count, gadgets.len()))
        .collect::<BTreeMap<_, _>>();
    let aggregate_sha256 = corpus_digest(&gadgets_by_k).map_err(app_error)?;
    Ok(JfaSatCensus {
        cells,
        gadgets_by_k,
        counts_by_k,
        aggregate_sha256,
        raw_topological_serializations: total_raw_serializations,
        blockers_by_k,
    })
}

#[derive(Clone, Debug, Serialize)]
struct JfaBlockerMutationControl {
    gate_count: usize,
    blocker_index: usize,
    original_literal: Lit,
    mutated_literal: Lit,
    formula_sha256: String,
    seed: JfaDerivedSeed,
    call: LimitedOutput,
    decoded_gadget: JfaGadget,
    decoded_canonical_sha256: String,
    planted_canonical_sha256: String,
    final_formula_became_sat: bool,
    passed: bool,
}

fn run_blocker_mutation_control(
    cadical: &Path,
    census: &JfaSatCensus,
    output: &Path,
) -> AppResult<JfaBlockerMutationControl> {
    fs::create_dir_all(output)?;
    let gate_count = JFA_MAX_GATES;
    let blockers = census
        .blockers_by_k
        .get(&gate_count)
        .ok_or_else(|| app_error("JFA5 blocker mutation missing K5 corpus"))?;
    let planted = planted_gadget();
    let planted_canonical = canonical_gadget(&planted).map_err(app_error)?;
    let planted_matches = blockers
        .iter()
        .enumerate()
        .filter_map(|(index, (serialization, _))| (serialization == &planted).then_some(index))
        .collect::<Vec<_>>();
    if planted_matches.len() != 1 {
        return Err(app_error("JFA5 planted blocker multiplicity"));
    }
    let blocker_index = planted_matches[0];
    let mut formula = JfaFormula::build(gate_count).map_err(app_error)?;
    let original_literal = blockers[blocker_index]
        .1
        .first()
        .copied()
        .ok_or_else(|| app_error("JFA5 empty planted blocker"))?;
    let mutated_literal = formula.operations[0]
        .iter()
        .copied()
        .map(|literal| -literal)
        .find(|literal| *literal != original_literal)
        .ok_or_else(|| app_error("JFA5 blocker mutation alternative"))?;
    for (index, (_, blocker)) in blockers.iter().enumerate() {
        let mut clause = blocker.clone();
        if index == blocker_index {
            clause[0] = mutated_literal;
        }
        formula.cnf.clause(clause);
    }
    let formula_bytes = formula.bytes();
    let formula_path = output.join("mutated-final.cnf");
    fs::write(&formula_path, &formula_bytes)?;
    let seed = jfa_seed(gate_count, blockers.len() + 1, &formula_bytes);
    let arguments = vec![
        format!("--seed={}", seed.cadical_seed),
        "--no-binary".to_owned(),
        "--quiet".to_owned(),
        formula_path.display().to_string(),
    ];
    let call = jfa_run_limited(
        cadical,
        &arguments,
        &[
            format!("--seed={}", seed.cadical_seed),
            "--no-binary".to_owned(),
            "--quiet".to_owned(),
            "<mutated-final.cnf>".to_owned(),
        ],
        &output.join("solver.stdout"),
        &output.join("solver.stderr"),
        false,
    )?;
    let stdout = fs::read(output.join("solver.stdout"))?;
    let stderr = fs::read(output.join("solver.stderr"))?;
    if call.status_code != Some(10) || !stderr.is_empty() {
        return Err(app_error("JFA5 blocker mutation did not leave SAT"));
    }
    let model = SatModel::parse(
        std::str::from_utf8(&stdout).map_err(|_| app_error("JFA5 blocker mutation model UTF-8"))?,
        formula.cnf.names.len(),
    )
    .map_err(app_error)?;
    let decoded_gadget = formula.decode(&model).map_err(app_error)?;
    let decoded_canonical = canonical_gadget(&decoded_gadget).map_err(app_error)?;
    let decoded_canonical_sha256 = decoded_canonical.sha256().map_err(app_error)?;
    let planted_canonical_sha256 = planted_canonical.sha256().map_err(app_error)?;
    let passed = decoded_canonical == planted_canonical;
    if !passed {
        return Err(app_error("JFA5 blocker mutation witness mismatch"));
    }
    write_json(&output.join("decoded-gadget.json"), &decoded_gadget)?;
    let control = JfaBlockerMutationControl {
        gate_count,
        blocker_index,
        original_literal,
        mutated_literal,
        formula_sha256: hex_digest(&formula_bytes),
        seed,
        call,
        decoded_gadget,
        decoded_canonical_sha256,
        planted_canonical_sha256,
        final_formula_became_sat: true,
        passed,
    };
    write_json(&output.join("control.json"), &control)?;
    Ok(control)
}

fn native_planted_gadget() -> NativeJfaGadget {
    NativeJfaGadget {
        gates: vec![
            NativeJfaGate {
                op: GateOp::Xor2,
                left: 1,
                right: 2,
            },
            NativeJfaGate {
                op: GateOp::Xor2,
                left: 0,
                right: 3,
            },
            NativeJfaGate {
                op: GateOp::And2,
                left: 1,
                right: 2,
            },
            NativeJfaGate {
                op: GateOp::And2,
                left: 0,
                right: 3,
            },
            NativeJfaGate {
                op: GateOp::Or2,
                left: 5,
                right: 6,
            },
        ],
        sum: 4,
        carry: 7,
    }
}

#[derive(Clone, Debug, Serialize)]
struct JfaCensusAgreement {
    sat_counts_by_k: BTreeMap<usize, usize>,
    native_counts_by_k: BTreeMap<usize, usize>,
    sat_aggregate_sha256: String,
    native_aggregate_sha256: String,
    sorted_canonical_sets_equal: bool,
    planted_sat_canonical_sha256: String,
    planted_native_canonical_sha256: String,
    planted_present_in_sat: bool,
    planted_present_in_native: bool,
    sat_final_and_mutation_rejected: bool,
    native_final_and_mutation_rejected: bool,
    passed: bool,
}

fn jfa_census_agreement(
    sat: &JfaSatCensus,
    native: &NativeJfaCorpus,
) -> Result<JfaCensusAgreement, String> {
    let sat_sets = sat
        .gadgets_by_k
        .iter()
        .map(|(&gate_count, gadgets)| {
            gadgets
                .iter()
                .map(JfaGadget::canonical_bytes)
                .collect::<Result<Vec<_>, _>>()
                .map(|bytes| (gate_count, bytes))
        })
        .collect::<Result<BTreeMap<_, _>, _>>()?;
    let native_sets = native
        .gadgets_by_k
        .iter()
        .map(|(&gate_count, gadgets)| {
            gadgets
                .iter()
                .map(native_gadget_bytes)
                .collect::<Result<Vec<_>, _>>()
                .map(|bytes| (gate_count, bytes))
        })
        .collect::<Result<BTreeMap<_, _>, _>>()?;
    let sorted_canonical_sets_equal = sat_sets == native_sets;

    let planted_sat = canonical_gadget(&planted_gadget())?;
    let planted_native = native_canonical_gadget(&native_planted_gadget())?;
    let planted_sat_bytes = planted_sat.canonical_bytes()?;
    let planted_native_bytes = native_gadget_bytes(&planted_native)?;
    let planted_present_in_sat = sat_sets
        .get(&JFA_MAX_GATES)
        .is_some_and(|gadgets| gadgets.binary_search(&planted_sat_bytes).is_ok());
    let planted_present_in_native = native_sets
        .get(&JFA_MAX_GATES)
        .is_some_and(|gadgets| gadgets.binary_search(&planted_native_bytes).is_ok());

    let mut sat_mutant = planted_gadget();
    sat_mutant.gates[4].op = GateOp::And2;
    let sat_final_and_mutation_rejected = sat_mutant.validate().is_err();
    let mut native_mutant = native_planted_gadget();
    native_mutant.gates[4].op = GateOp::And2;
    let native_final_and_mutation_rejected = native_validate(&native_mutant).is_err();
    let passed = sat.counts_by_k == native.counts_by_k
        && sat.aggregate_sha256 == native.aggregate_sha256
        && sorted_canonical_sets_equal
        && planted_sat_bytes == planted_native_bytes
        && planted_present_in_sat
        && planted_present_in_native
        && sat_final_and_mutation_rejected
        && native_final_and_mutation_rejected;
    Ok(JfaCensusAgreement {
        sat_counts_by_k: sat.counts_by_k.clone(),
        native_counts_by_k: native.counts_by_k.clone(),
        sat_aggregate_sha256: sat.aggregate_sha256.clone(),
        native_aggregate_sha256: native.aggregate_sha256.clone(),
        sorted_canonical_sets_equal,
        planted_sat_canonical_sha256: hex_digest(&planted_sat_bytes),
        planted_native_canonical_sha256: hex_digest(&planted_native_bytes),
        planted_present_in_sat,
        planted_present_in_native,
        sat_final_and_mutation_rejected,
        native_final_and_mutation_rejected,
        passed,
    })
}

const JFA_WIDTHS: [usize; 2] = [3, 4];
const JFA_CADICAL_SHA256: &str = "dd2eb780dc696539639a80c75e4ce6b7d468e889a62f24232474a307be026dc8";
const JFA_DRAT_TRIM_SHA256: &str =
    "11928317347a53f2699a0278c7b2156320057318c9ac5cbc8eb2174383b501ce";

#[derive(Clone, Debug)]
struct JfaSentinelInputs {
    formula: Vec<u8>,
    proof: Vec<u8>,
}

fn jfa_read_regular_input(path: &Path, label: &str) -> AppResult<Vec<u8>> {
    let metadata = fs::symlink_metadata(path)?;
    if !metadata.file_type().is_file() {
        return Err(app_error(format!("JFA5 {label} is not a regular file")));
    }
    Ok(fs::read(path)?)
}

fn jfa_load_sentinel_inputs(
    formula_path: &Path,
    proof_path: &Path,
) -> AppResult<JfaSentinelInputs> {
    let formula = jfa_read_regular_input(formula_path, "sentinel formula")?;
    let proof = jfa_read_regular_input(proof_path, "sentinel proof")?;
    if formula.len() != JFA_SENTINEL_FORMULA_BYTES
        || hex_digest(&formula) != JFA_SENTINEL_FORMULA_SHA256
    {
        return Err(app_error("JFA5 sentinel formula bytes or hash"));
    }
    let formula_text =
        std::str::from_utf8(&formula).map_err(|_| app_error("JFA5 sentinel formula UTF-8"))?;
    let mut formula_lines = formula_text.lines();
    if formula_lines.next() != Some("p cnf 106 656") || formula_lines.count() != 656 {
        return Err(app_error("JFA5 sentinel formula dimensions"));
    }
    if proof.len() != JFA_SENTINEL_PROOF_BYTES || hex_digest(&proof) != JFA_SENTINEL_PROOF_SHA256 {
        return Err(app_error("JFA5 sentinel proof bytes or hash"));
    }
    if proof_line_boundaries(&proof).map_err(app_error)?.len() != JFA_SENTINEL_PROOF_LINES {
        return Err(app_error("JFA5 sentinel proof line count"));
    }
    Ok(JfaSentinelInputs { formula, proof })
}

fn jfa_sentinel_report_matches(report: &JfaProofControlReport) -> bool {
    report.formula_sha256 == JFA_SENTINEL_FORMULA_SHA256
        && report.formula_bytes == JFA_SENTINEL_FORMULA_BYTES
        && report.proof_sha256 == JFA_SENTINEL_PROOF_SHA256
        && report.proof_bytes == JFA_SENTINEL_PROOF_BYTES
        && report.proof_lines == JFA_SENTINEL_PROOF_LINES
        && report.mode == Some(JfaProofMode::ProofDependent)
        && report.full_accepted
        && !report.full_rejected
        && !report.empty_accepted
        && report.empty_rejected
        && report.empty_unit_propagation_marker_count == 0
        && report.first_accepted_line_boundary == Some(JFA_SENTINEL_FIRST_ACCEPTED)
        && report.rejected_immediate_predecessor == Some(JFA_SENTINEL_REJECTED_PREDECESSOR)
        && report.admitted
}

fn run_jfa_proof_boundary_sentinel(
    inputs: &JfaSentinelInputs,
    drat_trim: &Path,
    output: &Path,
) -> AppResult<JfaProofControlReport> {
    fs::create_dir_all(output)?;
    let formula_path = output.join("formula.cnf");
    let proof_path = output.join("proof.drat");
    fs::write(&formula_path, &inputs.formula)?;
    fs::write(&proof_path, &inputs.proof)?;
    let report = jfa_proof_control(&formula_path, &proof_path, drat_trim, output)?;
    if !jfa_sentinel_report_matches(&report) {
        return Err(app_error("JFA5 proof-boundary sentinel"));
    }
    Ok(report)
}

#[derive(Clone, Copy)]
struct JfaFrozenCeiling {
    final_count: &'static str,
    strict_width: usize,
    exact_table_operations: u128,
    scalar_additions: u128,
    scalar_multiplications: u128,
    maximum_coefficient_bits: usize,
    peak_live_table_entries: usize,
    peak_live_payload_bits: u128,
    maximum_canonical_separator_rank: usize,
    maximum_width_attaining_best_balanced_rank: usize,
}

fn jfa_frozen_baseline(width: usize) -> Result<JfaFrozenCeiling, String> {
    match width {
        3 => Ok(JfaFrozenCeiling {
            final_count: "64",
            strict_width: 8,
            exact_table_operations: 5_986,
            scalar_additions: 5_506,
            scalar_multiplications: 9_533,
            maximum_coefficient_bits: 7,
            peak_live_table_entries: 481,
            peak_live_payload_bits: 474,
            maximum_canonical_separator_rank: 8,
            maximum_width_attaining_best_balanced_rank: 2,
        }),
        4 => Ok(JfaFrozenCeiling {
            final_count: "256",
            strict_width: 12,
            exact_table_operations: 72_542,
            scalar_additions: 71_582,
            scalar_multiplications: 117_815,
            maximum_coefficient_bits: 9,
            peak_live_table_entries: 6_920,
            peak_live_payload_bits: 4_680,
            maximum_canonical_separator_rank: 18,
            maximum_width_attaining_best_balanced_rank: 2,
        }),
        _ => Err("JFA5 frozen baseline width".to_owned()),
    }
}

fn jfa_frozen_predecessor(width: usize) -> Result<JfaFrozenCeiling, String> {
    match width {
        3 => Ok(JfaFrozenCeiling {
            final_count: "64",
            strict_width: 8,
            exact_table_operations: 5_964,
            scalar_additions: 5_488,
            scalar_multiplications: 9_512,
            maximum_coefficient_bits: 7,
            peak_live_table_entries: 477,
            peak_live_payload_bits: 389,
            maximum_canonical_separator_rank: 8,
            maximum_width_attaining_best_balanced_rank: 2,
        }),
        4 => Ok(JfaFrozenCeiling {
            final_count: "256",
            strict_width: 12,
            exact_table_operations: 57_640,
            scalar_additions: 56_684,
            scalar_multiplications: 91_618,
            maximum_coefficient_bits: 9,
            peak_live_table_entries: 6_343,
            peak_live_payload_bits: 6_143,
            maximum_canonical_separator_rank: 13,
            maximum_width_attaining_best_balanced_rank: 2,
        }),
        _ => Err("JFA5 frozen predecessor width".to_owned()),
    }
}

fn jfa_matches_frozen(
    report: &StrictReport,
    audit: &ExactResourceAudit,
    frozen: JfaFrozenCeiling,
) -> bool {
    report.strict_width == frozen.strict_width
        && report.strict_table_operations_exact == frozen.exact_table_operations
        && audit.final_count == frozen.final_count
        && audit.scalar_additions_raw == frozen.scalar_additions
        && audit.scalar_multiplications_raw == frozen.scalar_multiplications
        && audit.maximum_coefficient_bits == frozen.maximum_coefficient_bits
        && audit.peak_live_table_entries == frozen.peak_live_table_entries
        && audit.peak_live_payload_bits_raw == frozen.peak_live_payload_bits
        && audit.maximum_canonical_separator_rank == frozen.maximum_canonical_separator_rank
        && audit.maximum_width_attaining_best_balanced_rank
            == frozen.maximum_width_attaining_best_balanced_rank
        && !audit.width_attaining_rank_audit_censored
}

fn compare_jfa_structural(left: &StrictReport, right: &StrictReport) -> Ordering {
    left.strict_width
        .cmp(&right.strict_width)
        .then_with(|| {
            left.strict_table_operations_exact
                .cmp(&right.strict_table_operations_exact)
        })
        .then_with(|| left.strict_edges.cmp(&right.strict_edges))
        .then_with(|| left.strict_maximum_degree.cmp(&right.strict_maximum_degree))
        .then_with(|| {
            left.live_nonconstant_gates
                .cmp(&right.live_nonconstant_gates)
        })
        .then_with(|| left.strict_order.cmp(&right.strict_order))
}

fn jfa_order_gate(
    candidate_audit: &DeterministicOrderAudit,
    candidate_report: &StrictReport,
    baseline_audit: &DeterministicOrderAudit,
    baseline_report: &StrictReport,
) -> bool {
    compare_order_scores(
        &candidate_audit.min_fill.champion,
        &baseline_audit.min_fill.champion,
    )
    .is_le()
        && compare_order_scores(
            &candidate_audit.min_degree.champion,
            &baseline_audit.min_degree.champion,
        )
        .is_le()
        && compare_jfa_structural(candidate_report, baseline_report).is_lt()
}

fn jfa_screen_regressions(
    width: usize,
    screen: &ExactResourceScreen,
) -> Result<Vec<&'static str>, String> {
    let ceiling = jfa_frozen_baseline(width)?;
    let mut regressions = Vec::new();
    if screen.final_count != ceiling.final_count {
        regressions.push("FINAL_COUNT");
    }
    if screen.scalar_additions_raw > ceiling.scalar_additions {
        regressions.push("SCALAR_ADDITIONS");
    }
    if screen.scalar_multiplications_raw > ceiling.scalar_multiplications {
        regressions.push("SCALAR_MULTIPLICATIONS");
    }
    if screen.maximum_coefficient_bits > ceiling.maximum_coefficient_bits {
        regressions.push("MAXIMUM_COEFFICIENT_BITS");
    }
    if screen.peak_live_table_entries > ceiling.peak_live_table_entries {
        regressions.push("PEAK_LIVE_TABLE_ENTRIES");
    }
    if screen.peak_live_payload_bits_raw > ceiling.peak_live_payload_bits {
        regressions.push("PEAK_LIVE_PAYLOAD_BITS");
    }
    Ok(regressions)
}

fn jfa_full_regressions(
    width: usize,
    audit: &ExactResourceAudit,
) -> Result<Vec<&'static str>, String> {
    let ceiling = jfa_frozen_baseline(width)?;
    let mut regressions = jfa_screen_regressions(width, &ExactResourceScreen::from(audit))?;
    if audit.maximum_canonical_separator_rank > ceiling.maximum_canonical_separator_rank {
        regressions.push("MAXIMUM_CANONICAL_SEPARATOR_RANK");
    }
    if audit.maximum_width_attaining_best_balanced_rank
        > ceiling.maximum_width_attaining_best_balanced_rank
    {
        regressions.push("MAXIMUM_WIDTH_ATTAINING_BEST_BALANCED_RANK");
    }
    if audit.width_attaining_rank_audit_censored {
        regressions.push("RANK_AUDIT_CENSORED");
    }
    Ok(regressions)
}

#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd, Serialize)]
struct JfaGadgetLabel {
    gate_count: usize,
    canonical_sha256: String,
    canonical_hex: String,
    gadget: JfaGadget,
}

#[derive(Clone)]
struct PreparedJfaCandidate {
    pair_sha256: String,
    labels: Vec<JfaGadgetLabel>,
    candidates: BTreeMap<usize, Candidate>,
    candidate_sha256_by_width: BTreeMap<usize, String>,
    normalization_by_width: BTreeMap<usize, NormalizationStats>,
}

#[derive(Clone, Debug, Serialize)]
struct JfaPreparedCandidateRecord {
    pair_sha256: String,
    labels: Vec<JfaGadgetLabel>,
    candidate_sha256_by_width: BTreeMap<usize, String>,
    normalization_by_width: BTreeMap<usize, NormalizationStats>,
    exhaustive_assignments_by_width: BTreeMap<usize, u64>,
}

fn jfa_pair_sha256(candidate_sha256_by_width: &BTreeMap<usize, String>) -> String {
    let mut hasher = Sha256::new();
    hasher.update(b"BTMS1 JFA5 normalized width pair v1\0");
    for (&width, digest) in candidate_sha256_by_width {
        hasher.update((width as u64).to_le_bytes());
        hasher.update((digest.len() as u64).to_le_bytes());
        hasher.update(digest.as_bytes());
    }
    format!("{:x}", hasher.finalize())
}

fn prepare_jfa_candidates(
    gadgets_by_k: &BTreeMap<usize, Vec<JfaGadget>>,
) -> AppResult<Vec<PreparedJfaCandidate>> {
    let mut unique = Vec::<PreparedJfaCandidate>::new();
    let mut pair_indices = BTreeMap::<String, usize>::new();
    for (&gate_count, gadgets) in gadgets_by_k {
        for gadget in gadgets {
            let canonical_bytes = gadget.canonical_bytes().map_err(app_error)?;
            let label = JfaGadgetLabel {
                gate_count,
                canonical_sha256: hex_digest(&canonical_bytes),
                canonical_hex: hex_bytes(&canonical_bytes),
                gadget: gadget.clone(),
            };
            let mut candidates = BTreeMap::new();
            let mut candidate_sha256_by_width = BTreeMap::new();
            let mut normalization_by_width = BTreeMap::new();
            for width in JFA_WIDTHS {
                let raw = registered_joint_full_adder_control(width, gadget).map_err(app_error)?;
                if let Some(counterexample) = raw.first_counterexample().map_err(app_error)? {
                    return Err(app_error(format!(
                        "JFA5 raw multiplier replay failed for width {width}: {}",
                        serde_json::to_string(&counterexample)?
                    )));
                }
                let (candidate, normalization) = raw.semantic_normalization().map_err(app_error)?;
                if let Some(counterexample) = candidate.first_counterexample().map_err(app_error)? {
                    return Err(app_error(format!(
                        "JFA5 normalized multiplier replay failed for width {width}: {}",
                        serde_json::to_string(&counterexample)?
                    )));
                }
                let digest = serialized_sha256(&candidate).map_err(app_error)?;
                candidates.insert(width, candidate);
                candidate_sha256_by_width.insert(width, digest);
                normalization_by_width.insert(width, normalization);
            }
            let pair_sha256 = jfa_pair_sha256(&candidate_sha256_by_width);
            if let Some(&index) = pair_indices.get(&pair_sha256) {
                if unique[index].candidates != candidates
                    || unique[index].candidate_sha256_by_width != candidate_sha256_by_width
                {
                    return Err(app_error("JFA5 normalized pair digest collision"));
                }
                unique[index].labels.push(label);
                unique[index].labels.sort();
            } else {
                let index = unique.len();
                pair_indices.insert(pair_sha256.clone(), index);
                unique.push(PreparedJfaCandidate {
                    pair_sha256,
                    labels: vec![label],
                    candidates,
                    candidate_sha256_by_width,
                    normalization_by_width,
                });
            }
        }
    }
    unique.sort_by(|left, right| left.pair_sha256.cmp(&right.pair_sha256));
    Ok(unique)
}

fn prepared_jfa_record(candidate: &PreparedJfaCandidate) -> JfaPreparedCandidateRecord {
    JfaPreparedCandidateRecord {
        pair_sha256: candidate.pair_sha256.clone(),
        labels: candidate.labels.clone(),
        candidate_sha256_by_width: candidate.candidate_sha256_by_width.clone(),
        normalization_by_width: candidate.normalization_by_width.clone(),
        exhaustive_assignments_by_width: JFA_WIDTHS
            .into_iter()
            .map(|width| (width, 1u64 << (2 * width)))
            .collect(),
    }
}

#[derive(Clone, Debug, Serialize)]
struct JfaAnchorArm {
    candidate_sha256: String,
    normalization: NormalizationStats,
    compatibility_order_audit: DeterministicOrderAudit,
    compatibility_strict_report: StrictReport,
    deep_order_audit: DeterministicOrderAudit,
    deep_strict_report: StrictReport,
    resource_audit: ExactResourceAudit,
}

#[derive(Clone, Debug, Serialize)]
struct JfaMultiplierMutationControl {
    width: usize,
    kind: &'static str,
    candidate_sha256: String,
    first_counterexample: Counterexample,
    detected: bool,
}

#[derive(Clone, Debug, Serialize)]
struct JfaAnchorWidth {
    width: usize,
    exhaustive_assignments: u64,
    baseline: JfaAnchorArm,
    sum_only_predecessor: JfaAnchorArm,
    outer_and_mutation: JfaMultiplierMutationControl,
    planted_final_and_mutation: JfaMultiplierMutationControl,
    baseline_matches_frozen: bool,
    predecessor_matches_frozen: bool,
    passed: bool,
}

struct JfaBaselineWorking {
    compatibility_order_audit: DeterministicOrderAudit,
    compatibility_strict_report: StrictReport,
    deep_order_audit: DeterministicOrderAudit,
    deep_strict_report: StrictReport,
}

fn planted_multiplier_mutant(width: usize) -> Result<Candidate, String> {
    let mut candidate = registered_joint_full_adder_control(width, &planted_gadget())?;
    let final_gate_slot = width
        .checked_mul(width)
        .and_then(|value| value.checked_add(6))
        .ok_or_else(|| "JFA5 planted mutation slot".to_owned())?;
    let gate = candidate
        .slots
        .get_mut(final_gate_slot)
        .ok_or_else(|| "JFA5 planted mutation gate range".to_owned())?;
    if gate.op != GateOp::Or2 {
        return Err("JFA5 planted mutation gate identity".to_owned());
    }
    gate.op = GateOp::And2;
    candidate.validate()?;
    Ok(candidate)
}

fn jfa_mutation_control(
    width: usize,
    kind: &'static str,
    candidate: Candidate,
) -> AppResult<JfaMultiplierMutationControl> {
    let candidate_sha256 = serialized_sha256(&candidate).map_err(app_error)?;
    let first_counterexample = candidate
        .first_counterexample()
        .map_err(app_error)?
        .ok_or_else(|| app_error(format!("JFA5 {kind} mutation was not detected")))?;
    Ok(JfaMultiplierMutationControl {
        width,
        kind,
        candidate_sha256,
        first_counterexample,
        detected: true,
    })
}

fn build_jfa_anchors(
    output: &Path,
) -> AppResult<(BTreeMap<usize, JfaBaselineWorking>, Vec<JfaAnchorWidth>)> {
    fs::create_dir_all(output)?;
    let mut working = BTreeMap::new();
    let mut records = Vec::new();
    for width in JFA_WIDTHS {
        let width_directory = output.join(format!("w{width}"));
        fs::create_dir_all(&width_directory)?;
        let raw_baseline = registered_control(width).map_err(app_error)?;
        let raw_predecessor =
            registered_role_transfer_control(width, GateOp::Xor2).map_err(app_error)?;
        let raw_outer_mutation =
            registered_role_transfer_control(width, GateOp::And2).map_err(app_error)?;
        let raw_planted_mutation = planted_multiplier_mutant(width).map_err(app_error)?;
        let (baseline, baseline_normalization) =
            raw_baseline.semantic_normalization().map_err(app_error)?;
        let (predecessor, predecessor_normalization) = raw_predecessor
            .semantic_normalization()
            .map_err(app_error)?;
        if baseline
            .first_semantic_difference(&predecessor)
            .map_err(app_error)?
            .is_some()
            || baseline
                .first_counterexample()
                .map_err(app_error)?
                .is_some()
            || predecessor
                .first_counterexample()
                .map_err(app_error)?
                .is_some()
        {
            return Err(app_error("JFA5 baseline or predecessor semantic anchor"));
        }
        let (outer_mutation, _) = raw_outer_mutation
            .semantic_normalization()
            .map_err(app_error)?;
        let outer_and_mutation =
            jfa_mutation_control(width, "SUM_ONLY_OUTER_AND", outer_mutation.clone())?;
        let planted_final_and_mutation =
            jfa_mutation_control(width, "PLANTED_FINAL_AND", raw_planted_mutation.clone())?;

        write_json(&width_directory.join("baseline-candidate.json"), &baseline)?;
        write_json(
            &width_directory.join("sum-only-predecessor.json"),
            &predecessor,
        )?;
        write_json(
            &width_directory.join("outer-and-mutation.json"),
            &outer_mutation,
        )?;
        write_json(
            &width_directory.join("planted-final-and-mutation.json"),
            &raw_planted_mutation,
        )?;

        let mut baseline_meter = role_audit_meter();
        let baseline_instance = baseline.strict_instance(&mut baseline_meter)?;
        let mut predecessor_meter = role_audit_meter();
        let predecessor_instance = predecessor.strict_instance(&mut predecessor_meter)?;
        let compatibility_order_audit =
            deterministic_order_audit(&baseline_instance.strict, ROLE_COMPATIBILITY_RESTARTS)
                .map_err(app_error)?;
        let compatibility_strict_report = strict_report_from_champion(
            &baseline,
            &baseline_instance,
            &compatibility_order_audit.pooled_champion,
        )?;
        let predecessor_compatibility_order_audit =
            deterministic_order_audit(&predecessor_instance.strict, ROLE_COMPATIBILITY_RESTARTS)
                .map_err(app_error)?;
        let predecessor_compatibility_strict_report = strict_report_from_champion(
            &predecessor,
            &predecessor_instance,
            &predecessor_compatibility_order_audit.pooled_champion,
        )?;
        let deep_order_audit =
            deterministic_order_audit(&baseline_instance.strict, ROLE_DEEP_RESTARTS)
                .map_err(app_error)?;
        let deep_strict_report = strict_report_from_champion(
            &baseline,
            &baseline_instance,
            &deep_order_audit.pooled_champion,
        )?;
        let predecessor_deep_order_audit =
            deterministic_order_audit(&predecessor_instance.strict, ROLE_DEEP_RESTARTS)
                .map_err(app_error)?;
        let predecessor_deep_strict_report = strict_report_from_champion(
            &predecessor,
            &predecessor_instance,
            &predecessor_deep_order_audit.pooled_champion,
        )?;
        let mut baseline_resource_meter = role_audit_meter();
        let resource_audit = exact_resource_audit(
            &baseline_instance.canonical,
            &deep_order_audit.pooled_champion.order,
            deep_strict_report.strict_width,
            &mut baseline_resource_meter,
        )?;
        let mut predecessor_resource_meter = role_audit_meter();
        let predecessor_resource_audit = exact_resource_audit(
            &predecessor_instance.canonical,
            &predecessor_deep_order_audit.pooled_champion.order,
            predecessor_deep_strict_report.strict_width,
            &mut predecessor_resource_meter,
        )?;
        let baseline_matches_frozen = jfa_matches_frozen(
            &deep_strict_report,
            &resource_audit,
            jfa_frozen_baseline(width).map_err(app_error)?,
        );
        let predecessor_matches_frozen = jfa_matches_frozen(
            &predecessor_deep_strict_report,
            &predecessor_resource_audit,
            jfa_frozen_predecessor(width).map_err(app_error)?,
        );
        let passed = baseline_matches_frozen
            && predecessor_matches_frozen
            && outer_and_mutation.detected
            && planted_final_and_mutation.detected;
        if !passed {
            return Err(app_error(format!("JFA5 frozen width-{width} anchor")));
        }
        let baseline_candidate_sha256 = serialized_sha256(&baseline).map_err(app_error)?;
        let predecessor_candidate_sha256 = serialized_sha256(&predecessor).map_err(app_error)?;
        records.push(JfaAnchorWidth {
            width,
            exhaustive_assignments: 1u64 << (2 * width),
            baseline: JfaAnchorArm {
                candidate_sha256: baseline_candidate_sha256,
                normalization: baseline_normalization,
                compatibility_order_audit: compatibility_order_audit.clone(),
                compatibility_strict_report: compatibility_strict_report.clone(),
                deep_order_audit: deep_order_audit.clone(),
                deep_strict_report: deep_strict_report.clone(),
                resource_audit: resource_audit.clone(),
            },
            sum_only_predecessor: JfaAnchorArm {
                candidate_sha256: predecessor_candidate_sha256,
                normalization: predecessor_normalization,
                compatibility_order_audit: predecessor_compatibility_order_audit,
                compatibility_strict_report: predecessor_compatibility_strict_report,
                deep_order_audit: predecessor_deep_order_audit,
                deep_strict_report: predecessor_deep_strict_report,
                resource_audit: predecessor_resource_audit,
            },
            outer_and_mutation,
            planted_final_and_mutation,
            baseline_matches_frozen,
            predecessor_matches_frozen,
            passed,
        });
        working.insert(
            width,
            JfaBaselineWorking {
                compatibility_order_audit,
                compatibility_strict_report,
                deep_order_audit,
                deep_strict_report,
            },
        );
    }
    write_json(&output.join("anchors.json"), &records)?;
    Ok((working, records))
}

#[derive(Clone, Debug, Serialize)]
struct JfaCandidateWidthRecord {
    width: usize,
    candidate_sha256: String,
    canonical_network_sha256: String,
    exhaustive_assignments: u64,
    compatibility_order_audit: DeterministicOrderAudit,
    compatibility_strict_report: StrictReport,
    compatibility_pass: bool,
    deep_order_audit: Option<DeterministicOrderAudit>,
    deep_strict_report: Option<StrictReport>,
    deep_pass: bool,
    resource_screen: Option<ExactResourceScreen>,
    nonrank_regressions: Vec<&'static str>,
    nonrank_pass: bool,
    resource_audit: Option<ExactResourceAudit>,
    rank_regressions: Vec<&'static str>,
    qualifies: bool,
}

#[derive(Clone, Debug, Serialize)]
struct JfaCandidateScoreRecord {
    pair_sha256: String,
    labels: Vec<JfaGadgetLabel>,
    widths: BTreeMap<usize, JfaCandidateWidthRecord>,
    compatibility_survivor: bool,
    deep_survivor: bool,
    nonrank_survivor: bool,
    qualifies: bool,
}

struct JfaCandidateWidthWorking {
    instance: StrictInstance,
    compatibility_order_audit: DeterministicOrderAudit,
    compatibility_strict_report: StrictReport,
    compatibility_pass: bool,
    deep_order_audit: Option<DeterministicOrderAudit>,
    deep_strict_report: Option<StrictReport>,
    deep_pass: bool,
    resource_screen: Option<ExactResourceScreen>,
    nonrank_regressions: Vec<&'static str>,
    nonrank_pass: bool,
    resource_audit: Option<ExactResourceAudit>,
    rank_regressions: Vec<&'static str>,
    qualifies: bool,
}

#[derive(Clone, Debug, Serialize)]
struct JfaScoringReport {
    labeled_gadgets: usize,
    unique_normalized_pairs: usize,
    compatibility_survivors: usize,
    deep_survivors: usize,
    nonrank_survivors: usize,
    qualified_candidates: usize,
    champion_pair_sha256: Option<String>,
    champion_gadget_sha256: Option<String>,
    candidates: Vec<JfaCandidateScoreRecord>,
    verdict: &'static str,
}

fn jfa_width_record(
    width: usize,
    candidate_sha256: String,
    working: JfaCandidateWidthWorking,
) -> JfaCandidateWidthRecord {
    JfaCandidateWidthRecord {
        width,
        candidate_sha256,
        canonical_network_sha256: working.compatibility_strict_report.canonical_sha256.clone(),
        exhaustive_assignments: 1u64 << (2 * width),
        compatibility_order_audit: working.compatibility_order_audit,
        compatibility_strict_report: working.compatibility_strict_report,
        compatibility_pass: working.compatibility_pass,
        deep_order_audit: working.deep_order_audit,
        deep_strict_report: working.deep_strict_report,
        deep_pass: working.deep_pass,
        resource_screen: working.resource_screen,
        nonrank_regressions: working.nonrank_regressions,
        nonrank_pass: working.nonrank_pass,
        resource_audit: working.resource_audit,
        rank_regressions: working.rank_regressions,
        qualifies: working.qualifies,
    }
}

fn jfa_candidate_width(record: &JfaCandidateScoreRecord, width: usize) -> &JfaCandidateWidthRecord {
    record
        .widths
        .get(&width)
        .expect("JFA5 scored candidate has both frozen widths")
}

fn compare_jfa_qualified(
    left: &JfaCandidateScoreRecord,
    right: &JfaCandidateScoreRecord,
) -> Ordering {
    let left_w4 = jfa_candidate_width(left, 4);
    let right_w4 = jfa_candidate_width(right, 4);
    let left_w4_report = left_w4
        .deep_strict_report
        .as_ref()
        .expect("qualified JFA5 width-four report");
    let right_w4_report = right_w4
        .deep_strict_report
        .as_ref()
        .expect("qualified JFA5 width-four report");
    let left_w4_audit = left_w4
        .resource_audit
        .as_ref()
        .expect("qualified JFA5 width-four audit");
    let right_w4_audit = right_w4
        .resource_audit
        .as_ref()
        .expect("qualified JFA5 width-four audit");
    let left_w3_report = jfa_candidate_width(left, 3)
        .deep_strict_report
        .as_ref()
        .expect("qualified JFA5 width-three report");
    let right_w3_report = jfa_candidate_width(right, 3)
        .deep_strict_report
        .as_ref()
        .expect("qualified JFA5 width-three report");
    compare_jfa_structural(left_w4_report, right_w4_report)
        .then_with(|| {
            left_w4_audit
                .peak_live_payload_bits_raw
                .cmp(&right_w4_audit.peak_live_payload_bits_raw)
        })
        .then_with(|| {
            left_w4_audit
                .peak_live_table_entries
                .cmp(&right_w4_audit.peak_live_table_entries)
        })
        .then_with(|| {
            left_w4_audit
                .maximum_coefficient_bits
                .cmp(&right_w4_audit.maximum_coefficient_bits)
        })
        .then_with(|| {
            left_w4_audit
                .scalar_multiplications_raw
                .cmp(&right_w4_audit.scalar_multiplications_raw)
        })
        .then_with(|| {
            left_w4_audit
                .scalar_additions_raw
                .cmp(&right_w4_audit.scalar_additions_raw)
        })
        .then_with(|| compare_jfa_structural(left_w3_report, right_w3_report))
        .then_with(|| {
            left.labels
                .first()
                .expect("JFA5 candidate label")
                .canonical_hex
                .cmp(
                    &right
                        .labels
                        .first()
                        .expect("JFA5 candidate label")
                        .canonical_hex,
                )
        })
}

fn score_jfa_candidates(
    prepared: &[PreparedJfaCandidate],
    baselines: &BTreeMap<usize, JfaBaselineWorking>,
    output: &Path,
) -> AppResult<JfaScoringReport> {
    fs::create_dir_all(output)?;
    let mut records = Vec::with_capacity(prepared.len());
    for prepared_candidate in prepared {
        let candidate_directory = output.join(&prepared_candidate.pair_sha256);
        fs::create_dir(&candidate_directory)?;
        let mut width_working = BTreeMap::<usize, JfaCandidateWidthWorking>::new();
        for width in JFA_WIDTHS {
            let candidate = prepared_candidate
                .candidates
                .get(&width)
                .ok_or_else(|| app_error("JFA5 prepared candidate width"))?;
            write_json(
                &candidate_directory.join(format!("w{width}-candidate.json")),
                candidate,
            )?;
            let mut instance_meter = role_audit_meter();
            let instance = candidate.strict_instance(&mut instance_meter)?;
            let compatibility_order_audit =
                deterministic_order_audit(&instance.strict, ROLE_COMPATIBILITY_RESTARTS)
                    .map_err(app_error)?;
            let compatibility_strict_report = strict_report_from_champion(
                candidate,
                &instance,
                &compatibility_order_audit.pooled_champion,
            )?;
            if !compatibility_strict_report.canonical_roundtrip {
                return Err(app_error("JFA5 candidate canonical roundtrip"));
            }
            let baseline = baselines
                .get(&width)
                .ok_or_else(|| app_error("JFA5 baseline width"))?;
            let compatibility_pass = jfa_order_gate(
                &compatibility_order_audit,
                &compatibility_strict_report,
                &baseline.compatibility_order_audit,
                &baseline.compatibility_strict_report,
            );
            width_working.insert(
                width,
                JfaCandidateWidthWorking {
                    instance,
                    compatibility_order_audit,
                    compatibility_strict_report,
                    compatibility_pass,
                    deep_order_audit: None,
                    deep_strict_report: None,
                    deep_pass: false,
                    resource_screen: None,
                    nonrank_regressions: Vec::new(),
                    nonrank_pass: false,
                    resource_audit: None,
                    rank_regressions: Vec::new(),
                    qualifies: false,
                },
            );
        }
        let compatibility_survivor = JFA_WIDTHS.iter().all(|width| {
            width_working
                .get(width)
                .is_some_and(|record| record.compatibility_pass)
        });
        if compatibility_survivor {
            for width in JFA_WIDTHS {
                let candidate = prepared_candidate
                    .candidates
                    .get(&width)
                    .ok_or_else(|| app_error("JFA5 deep candidate width"))?;
                let baseline = baselines
                    .get(&width)
                    .ok_or_else(|| app_error("JFA5 deep baseline width"))?;
                let state = width_working
                    .get_mut(&width)
                    .ok_or_else(|| app_error("JFA5 deep state width"))?;
                let deep_order_audit =
                    deterministic_order_audit(&state.instance.strict, ROLE_DEEP_RESTARTS)
                        .map_err(app_error)?;
                let deep_strict_report = strict_report_from_champion(
                    candidate,
                    &state.instance,
                    &deep_order_audit.pooled_champion,
                )?;
                state.deep_pass = jfa_order_gate(
                    &deep_order_audit,
                    &deep_strict_report,
                    &baseline.deep_order_audit,
                    &baseline.deep_strict_report,
                );
                state.deep_order_audit = Some(deep_order_audit);
                state.deep_strict_report = Some(deep_strict_report);
            }
        }
        let deep_survivor = compatibility_survivor
            && JFA_WIDTHS.iter().all(|width| {
                width_working
                    .get(width)
                    .is_some_and(|record| record.deep_pass)
            });
        if deep_survivor {
            for width in JFA_WIDTHS {
                let state = width_working
                    .get_mut(&width)
                    .ok_or_else(|| app_error("JFA5 resource state width"))?;
                let deep = state
                    .deep_order_audit
                    .as_ref()
                    .ok_or_else(|| app_error("JFA5 missing deep order"))?;
                let report = state
                    .deep_strict_report
                    .as_ref()
                    .ok_or_else(|| app_error("JFA5 missing deep report"))?;
                let mut meter = role_audit_meter();
                let screen = exact_resource_screen(
                    &state.instance.canonical,
                    &deep.pooled_champion.order,
                    report.strict_width,
                    &mut meter,
                )?;
                let regressions = jfa_screen_regressions(width, &screen).map_err(app_error)?;
                state.nonrank_pass = regressions.is_empty();
                state.nonrank_regressions = regressions;
                state.resource_screen = Some(screen);
            }
        }
        let nonrank_survivor = deep_survivor
            && JFA_WIDTHS.iter().all(|width| {
                width_working
                    .get(width)
                    .is_some_and(|record| record.nonrank_pass)
            });
        if nonrank_survivor {
            for width in JFA_WIDTHS {
                let state = width_working
                    .get_mut(&width)
                    .ok_or_else(|| app_error("JFA5 rank state width"))?;
                let deep = state
                    .deep_order_audit
                    .as_ref()
                    .ok_or_else(|| app_error("JFA5 rank deep order"))?;
                let report = state
                    .deep_strict_report
                    .as_ref()
                    .ok_or_else(|| app_error("JFA5 rank deep report"))?;
                let mut meter = role_audit_meter();
                let audit = exact_resource_audit(
                    &state.instance.canonical,
                    &deep.pooled_champion.order,
                    report.strict_width,
                    &mut meter,
                )?;
                if audit.width_attaining_rank_audit_censored {
                    return Err(app_error("CENSORED: JFA5 rank width cap"));
                }
                if state.resource_screen.as_ref() != Some(&ExactResourceScreen::from(&audit)) {
                    return Err(app_error("JFA5 screen/full divergence"));
                }
                let regressions = jfa_full_regressions(width, &audit).map_err(app_error)?;
                state.qualifies = regressions.is_empty();
                state.rank_regressions = regressions;
                state.resource_audit = Some(audit);
            }
        }
        let qualifies = nonrank_survivor
            && JFA_WIDTHS.iter().all(|width| {
                width_working
                    .get(width)
                    .is_some_and(|record| record.qualifies)
            });
        let widths = width_working
            .into_iter()
            .map(|(width, state)| {
                let candidate_sha256 = prepared_candidate
                    .candidate_sha256_by_width
                    .get(&width)
                    .cloned()
                    .ok_or_else(|| app_error("JFA5 candidate digest width"))?;
                Ok((width, jfa_width_record(width, candidate_sha256, state)))
            })
            .collect::<AppResult<BTreeMap<_, _>>>()?;
        let record = JfaCandidateScoreRecord {
            pair_sha256: prepared_candidate.pair_sha256.clone(),
            labels: prepared_candidate.labels.clone(),
            widths,
            compatibility_survivor,
            deep_survivor,
            nonrank_survivor,
            qualifies,
        };
        write_json(&candidate_directory.join("score.json"), &record)?;
        records.push(record);
    }
    let compatibility_survivors = records
        .iter()
        .filter(|record| record.compatibility_survivor)
        .count();
    let deep_survivors = records.iter().filter(|record| record.deep_survivor).count();
    let nonrank_survivors = records
        .iter()
        .filter(|record| record.nonrank_survivor)
        .count();
    let qualified_candidates = records.iter().filter(|record| record.qualifies).count();
    let champion = records
        .iter()
        .filter(|record| record.qualifies)
        .min_by(|left, right| compare_jfa_qualified(left, right));
    let champion_pair_sha256 = champion.map(|record| record.pair_sha256.clone());
    let champion_gadget_sha256 = champion.and_then(|record| {
        record
            .labels
            .first()
            .map(|label| label.canonical_sha256.clone())
    });
    let verdict = if qualified_candidates > 0 {
        "ADVANCE_JOINT_FULL_ADDER"
    } else if deep_survivors == 0 {
        "ORDER_GADGET_CORPUS_EXHAUSTED"
    } else if nonrank_survivors == 0 {
        "RESOURCE_GADGET_CORPUS_EXHAUSTED"
    } else {
        "RANK_GADGET_CORPUS_EXHAUSTED"
    };
    let report = JfaScoringReport {
        labeled_gadgets: prepared
            .iter()
            .map(|candidate| candidate.labels.len())
            .sum(),
        unique_normalized_pairs: prepared.len(),
        compatibility_survivors,
        deep_survivors,
        nonrank_survivors,
        qualified_candidates,
        champion_pair_sha256,
        champion_gadget_sha256,
        candidates: records,
        verdict,
    };
    write_json(&output.join("scores.json"), &report)?;
    Ok(report)
}

#[derive(Clone, Debug, Serialize)]
struct JfaToolchainReceipt {
    runner_sha256: String,
    runner_bytes: usize,
    cadical_sha256: String,
    drat_trim_sha256: String,
    threads: usize,
    address_space_bytes: u64,
    process_wall_seconds: usize,
    diagnostic_wall_milliseconds: usize,
}

#[derive(Debug, Serialize)]
struct JfaCompleteReport {
    schema: &'static str,
    protocol: &'static str,
    pcc_verdict: &'static str,
    toolchain: JfaToolchainReceipt,
    proof_boundary_sentinel: JfaProofControlReport,
    sat_census: JfaSatCensus,
    native_census: NativeJfaCorpus,
    census_agreement: JfaCensusAgreement,
    blocker_mutation_control: JfaBlockerMutationControl,
    anchors: Vec<JfaAnchorWidth>,
    normalized_candidate_corpus: Vec<JfaPreparedCandidateRecord>,
    scoring: JfaScoringReport,
    no_secret_material_entered: bool,
    verdict: &'static str,
}

#[derive(Clone, Debug, Serialize)]
struct JfaSummary {
    schema: &'static str,
    pcc_verdict: &'static str,
    proof_boundary_sentinel_passed: bool,
    sat_counts_by_k: BTreeMap<usize, usize>,
    native_counts_by_k: BTreeMap<usize, usize>,
    aggregate_corpus_sha256: String,
    raw_topological_serializations: usize,
    native_extensions_examined: u64,
    census_agreement_passed: bool,
    blocker_mutation_passed: bool,
    anchor_widths_passed: usize,
    labeled_gadgets: usize,
    unique_normalized_pairs: usize,
    compatibility_survivors: usize,
    deep_survivors: usize,
    nonrank_survivors: usize,
    qualified_candidates: usize,
    champion_pair_sha256: Option<String>,
    champion_gadget_sha256: Option<String>,
    verdict: &'static str,
}

#[derive(Debug, Serialize)]
struct JfaArtifactEntry {
    path: String,
    bytes: u64,
    sha256: String,
}

#[derive(Debug, Serialize)]
struct JfaArtifactManifest {
    schema: &'static str,
    self_excluded: &'static str,
    files: Vec<JfaArtifactEntry>,
}

fn jfa_artifact_entries(root: &Path, directory: &Path) -> AppResult<Vec<JfaArtifactEntry>> {
    let mut paths = fs::read_dir(directory)?
        .map(|entry| entry.map(|entry| entry.path()))
        .collect::<Result<Vec<_>, _>>()?;
    paths.sort();
    let mut entries = Vec::new();
    for path in paths {
        let metadata = fs::symlink_metadata(&path)?;
        if metadata.file_type().is_symlink() {
            return Err(app_error("JFA5 artifact tree contains a symbolic link"));
        }
        if metadata.is_dir() {
            entries.extend(jfa_artifact_entries(root, &path)?);
        } else if metadata.is_file() {
            let relative = path
                .strip_prefix(root)
                .map_err(|_| app_error("JFA5 artifact relative path"))?
                .to_string_lossy()
                .into_owned();
            if relative == "artifact-manifest.json" {
                continue;
            }
            let bytes = fs::read(&path)?;
            entries.push(JfaArtifactEntry {
                path: relative,
                bytes: u64::try_from(bytes.len())
                    .map_err(|_| app_error("JFA5 artifact byte count"))?,
                sha256: hex_digest(&bytes),
            });
        } else {
            return Err(app_error("JFA5 artifact tree contains a special file"));
        }
    }
    Ok(entries)
}

fn write_jfa_artifact_manifest(output: &Path) -> AppResult<()> {
    let files = jfa_artifact_entries(output, output)?;
    write_json(
        &output.join("artifact-manifest.json"),
        &JfaArtifactManifest {
            schema: "isogeny-labs/btms1-jfa5-artifact-manifest/v1",
            self_excluded: "artifact-manifest.json",
            files,
        },
    )
}

fn run_joint_full_adder_complete(
    cadical: &Path,
    drat_trim: &Path,
    output: &Path,
    toolchain: JfaToolchainReceipt,
    proof_boundary_sentinel: JfaProofControlReport,
) -> AppResult<JfaSummary> {
    let proof_boundary_sentinel_passed = jfa_sentinel_report_matches(&proof_boundary_sentinel);
    if !proof_boundary_sentinel_passed {
        return Err(app_error("JFA5 proof-boundary sentinel handoff"));
    }
    let sat_census = run_sat_census(cadical, drat_trim, &output.join("sat"))?;
    let native_census = native_census().map_err(app_error)?;
    write_json(&output.join("sat-census.json"), &sat_census)?;
    write_json(&output.join("native-census.json"), &native_census)?;
    write_json(&output.join("sat-gadgets.json"), &sat_census.gadgets_by_k)?;
    write_json(
        &output.join("native-gadgets.json"),
        &native_census.gadgets_by_k,
    )?;
    let census_agreement = jfa_census_agreement(&sat_census, &native_census).map_err(app_error)?;
    write_json(&output.join("census-agreement.json"), &census_agreement)?;
    if !census_agreement.passed {
        return Err(app_error("JFA5 SAT/native census disagreement"));
    }
    let blocker_mutation_control =
        run_blocker_mutation_control(cadical, &sat_census, &output.join("blocker-mutation"))?;
    if !blocker_mutation_control.passed {
        return Err(app_error("JFA5 blocker mutation control"));
    }
    let (baselines, anchors) = build_jfa_anchors(&output.join("anchors"))?;
    let prepared = prepare_jfa_candidates(&sat_census.gadgets_by_k)?;
    let prepared_records = prepared.iter().map(prepared_jfa_record).collect::<Vec<_>>();
    write_json(
        &output.join("normalized-candidate-corpus.json"),
        &prepared_records,
    )?;
    let scoring = score_jfa_candidates(&prepared, &baselines, &output.join("candidates"))?;
    let summary = JfaSummary {
        schema: "isogeny-labs/btms1-joint-full-adder-rank-rewrite-repair1-summary/v1",
        pcc_verdict: "[pcc:unverified]",
        proof_boundary_sentinel_passed,
        sat_counts_by_k: sat_census.counts_by_k.clone(),
        native_counts_by_k: native_census.counts_by_k.clone(),
        aggregate_corpus_sha256: sat_census.aggregate_sha256.clone(),
        raw_topological_serializations: sat_census.raw_topological_serializations,
        native_extensions_examined: native_census.native_extensions_examined,
        census_agreement_passed: census_agreement.passed,
        blocker_mutation_passed: blocker_mutation_control.passed,
        anchor_widths_passed: anchors.iter().filter(|anchor| anchor.passed).count(),
        labeled_gadgets: scoring.labeled_gadgets,
        unique_normalized_pairs: scoring.unique_normalized_pairs,
        compatibility_survivors: scoring.compatibility_survivors,
        deep_survivors: scoring.deep_survivors,
        nonrank_survivors: scoring.nonrank_survivors,
        qualified_candidates: scoring.qualified_candidates,
        champion_pair_sha256: scoring.champion_pair_sha256.clone(),
        champion_gadget_sha256: scoring.champion_gadget_sha256.clone(),
        verdict: scoring.verdict,
    };
    let report = JfaCompleteReport {
        schema: JFA_SCHEMA,
        protocol: JFA_REPAIR_PROTOCOL,
        pcc_verdict: "[pcc:unverified]",
        toolchain,
        proof_boundary_sentinel,
        sat_census,
        native_census,
        census_agreement,
        blocker_mutation_control,
        anchors,
        normalized_candidate_corpus: prepared_records,
        scoring,
        no_secret_material_entered: true,
        verdict: summary.verdict,
    };
    write_json(&output.join("report.json"), &report)?;
    write_json(&output.join("summary.json"), &summary)?;
    Ok(summary)
}

fn jfa_termination_classification(error: &dyn std::error::Error) -> &'static str {
    if error.to_string().starts_with("CENSORED:") {
        "CENSORED"
    } else {
        "INVALID"
    }
}

pub(super) fn command(arguments: &[String]) -> AppResult<()> {
    let toolchain_directory = PathBuf::from(
        arguments
            .get(2)
            .ok_or_else(|| app_error("missing JFA5 toolchain directory"))?,
    );
    let sentinel_formula_path = PathBuf::from(
        arguments
            .get(3)
            .ok_or_else(|| app_error("missing JFA5 sentinel formula"))?,
    );
    let sentinel_proof_path = PathBuf::from(
        arguments
            .get(4)
            .ok_or_else(|| app_error("missing JFA5 sentinel proof"))?,
    );
    let output = PathBuf::from(
        arguments
            .get(5)
            .ok_or_else(|| app_error("missing JFA5 output directory"))?,
    );
    if output.exists() && fs::read_dir(&output)?.next().is_some() {
        return Err(app_error("JFA5 output directory is not empty"));
    }
    let cadical = fs::canonicalize(toolchain_directory.join("bin/cadical"))?;
    let drat_trim = fs::canonicalize(toolchain_directory.join("bin/drat-trim"))?;
    let cadical_sha256 = hex_digest(&fs::read(&cadical)?);
    let drat_trim_sha256 = hex_digest(&fs::read(&drat_trim)?);
    if cadical_sha256 != JFA_CADICAL_SHA256 || drat_trim_sha256 != JFA_DRAT_TRIM_SHA256 {
        return Err(app_error("JFA5 toolchain executable hash"));
    }
    let sentinel_inputs = jfa_load_sentinel_inputs(&sentinel_formula_path, &sentinel_proof_path)?;
    let runner = fs::canonicalize(env::current_exe()?)?;
    let runner_bytes = fs::read(runner)?;
    let toolchain = JfaToolchainReceipt {
        runner_sha256: hex_digest(&runner_bytes),
        runner_bytes: runner_bytes.len(),
        cadical_sha256,
        drat_trim_sha256,
        threads: 1,
        address_space_bytes: 2_147_483_648,
        process_wall_seconds: 120,
        diagnostic_wall_milliseconds: 0,
    };
    fs::create_dir_all(&output)?;
    let output = fs::canonicalize(output)?;
    let complete = run_jfa_proof_boundary_sentinel(
        &sentinel_inputs,
        &drat_trim,
        &output.join("proof-boundary-sentinel"),
    )
    .and_then(|sentinel| {
        run_joint_full_adder_complete(&cadical, &drat_trim, &output, toolchain, sentinel)
    });
    let summary = match complete {
        Ok(summary) => summary,
        Err(error) => {
            let classification = jfa_termination_classification(error.as_ref());
            let termination = serde_json::json!({
                "schema": "isogeny-labs/btms1-joint-full-adder-rank-rewrite-repair1-termination/v1",
                "pcc_verdict": "[pcc:unverified]",
                "classification": classification,
                "reason": error.to_string(),
                "verdict": classification,
            });
            write_json(&output.join("report.json"), &termination)?;
            write_json(&output.join("summary.json"), &termination)?;
            write_jfa_artifact_manifest(&output)?;
            println!("{}", serde_json::to_string_pretty(&termination)?);
            return Ok(());
        }
    };
    write_jfa_artifact_manifest(&output)?;
    println!("{}", serde_json::to_string_pretty(&summary)?);
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn self_certifying_tuple() -> JfaProofTruthTuple {
        JfaProofTruthTuple {
            full_accepted: true,
            full_rejected: false,
            empty_accepted: true,
            empty_rejected: false,
            empty_unit_propagation_marker_count: 1,
            first_accepted_line_boundary: None,
            rejected_immediate_predecessor: None,
        }
    }

    fn proof_dependent_tuple() -> JfaProofTruthTuple {
        JfaProofTruthTuple {
            full_accepted: true,
            full_rejected: false,
            empty_accepted: false,
            empty_rejected: true,
            empty_unit_propagation_marker_count: 0,
            first_accepted_line_boundary: Some(JFA_SENTINEL_FIRST_ACCEPTED),
            rejected_immediate_predecessor: Some(JFA_SENTINEL_REJECTED_PREDECESSOR),
        }
    }

    #[test]
    fn unit_propagation_marker_is_exact_after_frozen_cr_normalization() {
        let marker = std::str::from_utf8(JFA_UNIT_PROPAGATION_MARKER).unwrap();
        assert_eq!(
            jfa_unit_propagation_marker_count(format!("header\n{marker}\n").as_bytes()),
            1
        );
        assert_eq!(
            jfa_unit_propagation_marker_count(format!("\r{marker}\r\n").as_bytes()),
            1
        );
        assert_eq!(jfa_unit_propagation_marker_count(b"header\n"), 0);
        assert_eq!(
            jfa_unit_propagation_marker_count(format!("{marker}\n{marker}\n").as_bytes()),
            2
        );
        assert_eq!(
            jfa_unit_propagation_marker_count(format!(" {marker}\n").as_bytes()),
            0
        );
        assert_eq!(
            jfa_unit_propagation_marker_count(format!("{marker} \n").as_bytes()),
            0
        );
        assert_eq!(
            jfa_unit_propagation_marker_count(format!("\r\r{marker}\r\r\n").as_bytes()),
            0
        );
        assert_eq!(
            jfa_unit_propagation_marker_count(
                b"c unsat via unit propagation on the input instance\n"
            ),
            0
        );
    }

    #[test]
    fn proof_control_modes_admit_only_the_frozen_truth_tuples() {
        assert_eq!(
            jfa_classify_proof_control(self_certifying_tuple()),
            (Some(JfaProofMode::SelfCertifyingInput), true)
        );
        assert_eq!(
            jfa_classify_proof_control(proof_dependent_tuple()),
            (Some(JfaProofMode::ProofDependent), true)
        );

        for marker_count in [0, 2] {
            assert!(
                !jfa_classify_proof_control(JfaProofTruthTuple {
                    empty_unit_propagation_marker_count: marker_count,
                    ..self_certifying_tuple()
                })
                .1
            );
        }
        assert!(
            !jfa_classify_proof_control(JfaProofTruthTuple {
                full_accepted: false,
                full_rejected: true,
                ..self_certifying_tuple()
            })
            .1
        );
        assert!(
            !jfa_classify_proof_control(JfaProofTruthTuple {
                full_rejected: true,
                ..self_certifying_tuple()
            })
            .1
        );
        assert!(
            !jfa_classify_proof_control(JfaProofTruthTuple {
                full_accepted: false,
                ..self_certifying_tuple()
            })
            .1
        );
        assert_eq!(
            jfa_classify_proof_control(JfaProofTruthTuple {
                empty_rejected: true,
                ..self_certifying_tuple()
            }),
            (None, false)
        );
        assert!(
            !jfa_classify_proof_control(JfaProofTruthTuple {
                first_accepted_line_boundary: Some(1),
                rejected_immediate_predecessor: Some(0),
                ..self_certifying_tuple()
            })
            .1
        );
        assert!(
            !jfa_classify_proof_control(JfaProofTruthTuple {
                rejected_immediate_predecessor: Some(181),
                ..proof_dependent_tuple()
            })
            .1
        );
        assert!(
            !jfa_classify_proof_control(JfaProofTruthTuple {
                empty_unit_propagation_marker_count: 1,
                ..proof_dependent_tuple()
            })
            .1
        );
    }

    #[test]
    fn sentinel_bytes_hashes_and_boundary_are_frozen() {
        let formula = include_bytes!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../research/bounded_treewidth_multiplier_sat_20261208/results/w1-k1/round-00/formula.cnf"
        ));
        let proof = include_bytes!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/../../research/bounded_treewidth_multiplier_sat_20261208/results/w1-k1/round-00/proof.drat"
        ));
        assert_eq!(formula.len(), JFA_SENTINEL_FORMULA_BYTES);
        assert_eq!(hex_digest(formula), JFA_SENTINEL_FORMULA_SHA256);
        assert_eq!(proof.len(), JFA_SENTINEL_PROOF_BYTES);
        assert_eq!(hex_digest(proof), JFA_SENTINEL_PROOF_SHA256);
        assert_eq!(
            proof_line_boundaries(proof).unwrap().len(),
            JFA_SENTINEL_PROOF_LINES
        );
        assert_eq!(JFA_SENTINEL_REJECTED_PREDECESSOR, 182);
        assert_eq!(JFA_SENTINEL_FIRST_ACCEPTED, 183);
    }

    #[test]
    fn failed_admission_is_returned_only_after_recording() {
        let mut recorded = false;
        let result = jfa_admit_after_record(false, || {
            recorded = true;
            Ok(())
        });
        assert!(result.is_err());
        assert!(recorded);
    }

    #[test]
    fn planted_gadget_has_frozen_bytes_and_mutation_fails() {
        let planted = planted_gadget();
        planted.validate().unwrap();
        assert_eq!(
            planted.canonical_bytes().unwrap(),
            vec![b'J', b'F', b'A', b'5', 0, 5, 0, 1, 2, 0, 0, 3, 1, 1, 2, 1, 0, 3, 2, 5, 6, 4, 7,]
        );
        let mut mutant = planted;
        mutant.gates[4].op = GateOp::And2;
        assert!(mutant.validate().is_err());
        let mut malformed = planted_gadget();
        malformed.sum = u8::MAX;
        assert!(malformed.validate().is_err());
    }

    #[test]
    fn canonicalization_quotients_topological_numberings() {
        let planted = planted_gadget();
        let serializations = topological_serializations(&planted).unwrap();
        let reordered = serializations
            .values()
            .find(|gadget| *gadget != &planted)
            .expect("planted gadget has another valid topological numbering");
        assert_eq!(
            canonical_gadget(&planted).unwrap(),
            canonical_gadget(reordered).unwrap()
        );
    }

    #[test]
    fn native_planted_control_is_independent_and_byte_equal() {
        let sat = canonical_gadget(&planted_gadget()).unwrap();
        let native = native_canonical_gadget(&native_planted_gadget()).unwrap();
        assert_eq!(
            sat.canonical_bytes().unwrap(),
            native_gadget_bytes(&native).unwrap()
        );
        let mut native_mutant = native_planted_gadget();
        native_mutant.gates[4].op = GateOp::And2;
        assert!(native_validate(&native_mutant).is_err());
    }

    #[test]
    fn formula_and_planted_blocker_are_deterministic() {
        let first = JfaFormula::build(5).unwrap();
        let second = JfaFormula::build(5).unwrap();
        assert_eq!(first.bytes(), second.bytes());
        assert_eq!(first.manifest().cnf_sha256, second.manifest().cnf_sha256);
        assert_eq!(first.cnf.names, second.cnf.names);
        let blocker = first.blocker(&planted_gadget()).unwrap();
        assert_eq!(blocker.len(), 17);
        assert!(blocker.iter().all(|literal| *literal < 0));
        assert_eq!(blocker.iter().copied().collect::<BTreeSet<_>>().len(), 17);
    }

    #[test]
    fn planted_multiplier_replays_and_final_and_is_detected() {
        for width in JFA_WIDTHS {
            let candidate = registered_joint_full_adder_control(width, &planted_gadget()).unwrap();
            assert_eq!(candidate.first_counterexample().unwrap(), None);
            let mutant = planted_multiplier_mutant(width).unwrap();
            assert!(mutant.first_counterexample().unwrap().is_some());
        }
    }

    #[test]
    fn checker_timing_normalizer_changes_exactly_one_decimal_line() {
        let input = b"c parsed\n\rc verification time: 0.125 seconds\r\ns VERIFIED\n";
        let expected = b"c parsed\n\rc verification time: <normalized>\r\ns VERIFIED\n";
        assert_eq!(normalize_checker_stdout(input).unwrap(), expected);
        assert!(normalize_checker_stdout(b"s VERIFIED\n").is_err());
        assert!(normalize_checker_stdout(
            b"c verification time: 1 seconds\nc verification time: 2 seconds\n"
        )
        .is_err());
        assert!(normalize_checker_stdout(b"c verification time: 1..2 seconds\n").is_err());
        assert!(normalize_checker_stdout(b"c verification time: .2 seconds\n").is_err());
        assert!(normalize_checker_stdout(b"c verification time: 2. seconds\n").is_err());
    }
}
