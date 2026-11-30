//! Exact finite-domain elimination for the balanced Kummer relation.
//!
//! This module deliberately exposes construction work.  A small final
//! relation or decision diagram does not erase the messages evaluated while
//! compiling it.

use crate::algebra::{AffinePoint, Curve};
use crate::circuit::SelectorWitness;
use crate::ir::RelationSpec;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::{BTreeMap, HashMap};
use std::mem::size_of;
use std::time::Instant;

pub const KUMMER_TENSOR_SEARCH_SCHEMA: &str = "prime31.kummer-tensor-search/v1";
pub const KUMMER_TENSOR_RUN_SCHEMA: &str = "prime31.kummer-tensor-run/v1";
pub const KUMMER_DD_SEARCH_SCHEMA: &str = "prime31.kummer-mtdd-search/v1";
pub const KUMMER_DD_RUN_SCHEMA: &str = "prime31.kummer-mtdd-run/v1";
pub const KUMMER_GENERIC_CONTROL_SCHEMA: &str = "prime31.signed-mitm-control/v1";

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum MergeTree {
    Leaf { slot: usize },
    Merge { left: Box<Self>, right: Box<Self> },
}

impl MergeTree {
    fn branch(left: Self, right: Self) -> Self {
        if left.canonical() <= right.canonical() {
            Self::Merge {
                left: Box::new(left),
                right: Box::new(right),
            }
        } else {
            Self::Merge {
                left: Box::new(right),
                right: Box::new(left),
            }
        }
    }

    pub fn canonical(&self) -> String {
        match self {
            Self::Leaf { slot } => slot.to_string(),
            Self::Merge { left, right } => {
                format!("({},{})", left.canonical(), right.canonical())
            }
        }
    }

    pub fn slot_mask(&self) -> Result<u8, String> {
        match self {
            Self::Leaf { slot } => {
                if *slot >= 8 {
                    return Err(format!("slot {slot} is outside 0..8"));
                }
                Ok(1u8 << slot)
            }
            Self::Merge { left, right } => {
                let left = left.slot_mask()?;
                let right = right.slot_mask()?;
                if left & right != 0 {
                    return Err("merge tree repeats a slot".into());
                }
                Ok(left | right)
            }
        }
    }

    pub fn slots(&self) -> Result<Vec<usize>, String> {
        let mask = self.slot_mask()?;
        Ok((0..8).filter(|slot| mask & (1 << slot) != 0).collect())
    }
}

#[derive(Clone, Debug, Deserialize, Eq, PartialEq, Serialize)]
#[serde(deny_unknown_fields)]
pub struct RootTopology {
    pub left: MergeTree,
    pub right: MergeTree,
}

impl RootTopology {
    pub fn canonical(&self) -> String {
        let left = self.left.canonical();
        let right = self.right.canonical();
        if left <= right {
            format!("({left},{right})")
        } else {
            format!("({right},{left})")
        }
    }

    pub fn validate_balanced(&self) -> Result<(), String> {
        let left = self.left.slot_mask()?;
        let right = self.right.slot_mask()?;
        if left & right != 0 || left | right != u8::MAX {
            return Err("root topology must partition all eight slots".into());
        }
        if left.count_ones() != 4 || right.count_ones() != 4 {
            return Err("root topology must be a balanced 4+4 split".into());
        }
        Ok(())
    }
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct MessageStatistics {
    pub slots_mask: u8,
    pub slots: Vec<usize>,
    pub topology: String,
    pub left_entries: usize,
    pub right_entries: usize,
    pub child_pair_probes: u64,
    pub point_add_calls: u64,
    pub local_outputs: u64,
    pub duplicate_outputs: u64,
    pub unique_entries: usize,
    pub retained_bytes: u64,
    pub output_buffer_bytes: u64,
    pub elapsed_ns: u64,
    pub support_sha256: String,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct SupportEntry {
    /// Zero is infinity; a finite state is encoded as x + 1.
    key: u64,
    /// Canonical ordinate of a representative. Zero for infinity.
    y: u64,
    /// One byte per slot, storing selector index + 1.
    witness: u64,
}

impl SupportEntry {
    fn point(self) -> Option<AffinePoint> {
        if self.key == 0 {
            None
        } else {
            Some(AffinePoint {
                x: self.key - 1,
                y: self.y,
            })
        }
    }
}

#[derive(Debug)]
struct Message {
    mask: u8,
    tree: MergeTree,
    entries: Vec<SupportEntry>,
    construction_cost: u128,
    stats: Vec<MessageStatistics>,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct SubsetSummary {
    pub slots_mask: u8,
    pub slots: Vec<usize>,
    pub entries: usize,
    pub optimal_probe_cost: String,
    pub selected_topology: String,
    pub support_sha256: String,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct TopologySearchReport {
    pub schema: &'static str,
    pub case_id: String,
    pub base_size: usize,
    pub balanced_splits: usize,
    pub rooted_trees_per_half: usize,
    pub topologies_scored: usize,
    pub subset_messages_built: usize,
    pub search_pair_probes: u64,
    pub search_retained_entries: usize,
    pub search_retained_bytes: u64,
    pub elapsed_ns: u64,
    pub selected_execution_probes: String,
    pub selected: RootTopology,
    pub selected_canonical: String,
    pub subsets: Vec<SubsetSummary>,
    pub pcc: &'static str,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct QueryReport {
    pub target: AffinePoint,
    pub iterated_side: String,
    pub compatibility_probes: u64,
    pub compatible_outputs: u64,
    pub lookup_hits: u64,
    pub relation_present: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub witness: Option<SelectorWitness>,
    pub sign_vectors_tested: u16,
    pub replay_ok: bool,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct TensorRunReport {
    pub schema: &'static str,
    pub case_id: String,
    pub base_size: usize,
    pub topology: RootTopology,
    pub topology_canonical: String,
    pub left_entries: usize,
    pub right_entries: usize,
    pub peak_live_entries: usize,
    pub retained_bytes: u64,
    pub construction_pair_probes: u64,
    pub construction_point_add_calls: u64,
    pub construction_local_outputs: u64,
    pub construction_elapsed_ns: u64,
    pub messages: Vec<MessageStatistics>,
    pub query: QueryReport,
    pub pcc: &'static str,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct ReusableTensorSetupReport {
    pub schema: &'static str,
    pub case_id: String,
    pub base_size: usize,
    pub topology: RootTopology,
    pub topology_canonical: String,
    pub left_entries: usize,
    pub right_entries: usize,
    pub peak_live_entries: usize,
    pub retained_bytes: u64,
    pub construction_pair_probes: u64,
    pub construction_point_add_calls: u64,
    pub construction_local_outputs: u64,
    pub construction_elapsed_ns: u64,
    pub messages: Vec<MessageStatistics>,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct ReusableQueryReport {
    pub target: AffinePoint,
    pub iterated_side: String,
    pub compatibility_probes: u64,
    pub compatible_outputs: u64,
    pub root_point_add_calls: u64,
    pub binary_searches: u64,
    pub lookup_hits: u64,
    pub verified_witnesses: u64,
    pub sign_vectors_tested: u64,
    pub sign_replay_point_add_calls: u64,
    pub stopped_early: bool,
    pub relation_present: bool,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub first_witness: Option<SelectorWitness>,
    pub elapsed_ns: u64,
}

#[derive(Debug)]
pub struct ReusableKummerIndex {
    relation: RelationSpec,
    left: Message,
    right: Message,
    setup: ReusableTensorSetupReport,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct DdOrderReport {
    pub slots: [usize; 4],
    pub alphabet_size: usize,
    pub root_id: u64,
    pub unique_nonterminal_nodes: usize,
    pub unique_terminals: usize,
    pub retained_edges: u64,
    pub transition_evaluations: u64,
    pub point_add_calls: u64,
    pub memo_hits: u64,
    pub unique_prefix_states_by_level: [usize; 5],
    pub unique_nodes_by_level: [usize; 4],
    pub full_tree_words: u64,
    pub control_executed: bool,
    pub control_words: u64,
    pub control_point_add_calls: u64,
    pub control_mismatches: u64,
    pub estimated_bytes: u64,
    pub elapsed_ns: u64,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct DdHalfSearchReport {
    pub half: String,
    pub topology_slots: Vec<usize>,
    pub orders_scored: usize,
    pub selected: DdOrderReport,
    pub orders: Vec<DdOrderReport>,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct DdSearchReport {
    pub schema: &'static str,
    pub case_id: String,
    pub base_size: usize,
    pub topology: RootTopology,
    pub halves: Vec<DdHalfSearchReport>,
    pub pcc: &'static str,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct GenericHalfReport {
    pub half: String,
    pub slots: Vec<usize>,
    pub ordered_words: u64,
    pub distinct_affine_states: usize,
    pub duplicate_words: u64,
    pub point_add_calls: u64,
    pub retained_bytes: u64,
    pub support_sha256: String,
    pub elapsed_ns: u64,
    pub kummer_projection_entries: usize,
    pub candidate_projection_equal: bool,
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct GenericControlReport {
    pub schema: &'static str,
    pub case_id: String,
    pub base_size: usize,
    pub topology: RootTopology,
    pub halves: Vec<GenericHalfReport>,
    pub query: QueryReport,
    pub pcc: &'static str,
}

fn elapsed_ns(start: Instant) -> u64 {
    start.elapsed().as_nanos().try_into().unwrap_or(u64::MAX)
}

fn slot_mask_slots(mask: u8) -> Vec<usize> {
    (0..8).filter(|slot| mask & (1 << slot) != 0).collect()
}

fn pack_index(slot: usize, index: usize) -> Result<u64, String> {
    if slot >= 8 || index >= 255 {
        return Err("selector index packing requires slot < 8 and index < 255".into());
    }
    let shift = (7 - slot) * 8;
    Ok(((index + 1) as u64) << shift)
}

fn unpack_indices(witness: u64) -> Result<[usize; 8], String> {
    let mut indices = [0usize; 8];
    for (slot, index) in indices.iter_mut().enumerate() {
        let shift = (7 - slot) * 8;
        let byte = ((witness >> shift) & 0xff) as usize;
        if byte == 0 {
            return Err(format!("witness omits slot {slot}"));
        }
        *index = byte - 1;
    }
    Ok(indices)
}

fn canonical_point(curve: Curve, point: Option<AffinePoint>) -> Option<AffinePoint> {
    point.map(|point| {
        let negative_y = curve.neg(point.y);
        if negative_y < point.y {
            AffinePoint {
                x: point.x,
                y: negative_y,
            }
        } else {
            point
        }
    })
}

fn support_entry(curve: Curve, point: Option<AffinePoint>, witness: u64) -> SupportEntry {
    match canonical_point(curve, point) {
        None => SupportEntry {
            key: 0,
            y: 0,
            witness,
        },
        Some(point) => SupportEntry {
            key: point.x + 1,
            y: point.y,
            witness,
        },
    }
}

fn support_digest(entries: &[SupportEntry]) -> String {
    let mut digest = Sha256::new();
    for entry in entries {
        digest.update(entry.key.to_le_bytes());
        digest.update(entry.y.to_le_bytes());
        digest.update(entry.witness.to_le_bytes());
    }
    format!("{:x}", digest.finalize())
}

fn combine_points(
    curve: Curve,
    left: SupportEntry,
    right: SupportEntry,
    witness: u64,
) -> ([Option<SupportEntry>; 2], u64) {
    match (left.point(), right.point()) {
        (None, None) => ([Some(support_entry(curve, None, witness)), None], 0),
        (None, point) | (point, None) => ([Some(support_entry(curve, point, witness)), None], 0),
        (Some(left), Some(right)) => {
            let sum = support_entry(curve, curve.point_add(Some(left), Some(right)), witness);
            let difference = support_entry(
                curve,
                curve.point_add(Some(left), curve.point_neg(Some(right))),
                witness,
            );
            if sum.key == difference.key {
                ([Some(sum), None], 2)
            } else {
                ([Some(sum), Some(difference)], 2)
            }
        }
    }
}

fn singleton_message(relation: &RelationSpec, slot: usize) -> Result<Message, String> {
    let start = Instant::now();
    let mask = 1u8 << slot;
    let mut entries = relation.slots[slot]
        .points
        .iter()
        .copied()
        .enumerate()
        .map(|(index, point)| {
            pack_index(slot, index)
                .map(|witness| support_entry(relation.curve, Some(point), witness))
        })
        .collect::<Result<Vec<_>, _>>()?;
    entries.sort_unstable_by_key(|entry| (entry.key, entry.witness));
    entries.dedup_by_key(|entry| entry.key);
    let tree = MergeTree::Leaf { slot };
    let stats = MessageStatistics {
        slots_mask: mask,
        slots: vec![slot],
        topology: tree.canonical(),
        left_entries: 0,
        right_entries: 0,
        child_pair_probes: 0,
        point_add_calls: 0,
        local_outputs: entries.len() as u64,
        duplicate_outputs: relation.slots[slot].points.len() as u64 - entries.len() as u64,
        unique_entries: entries.len(),
        retained_bytes: (entries.len() * size_of::<SupportEntry>()) as u64,
        output_buffer_bytes: (entries.capacity() * size_of::<SupportEntry>()) as u64,
        elapsed_ns: elapsed_ns(start),
        support_sha256: support_digest(&entries),
    };
    Ok(Message {
        mask,
        tree,
        entries,
        construction_cost: 0,
        stats: vec![stats],
    })
}

fn merge_messages(
    relation: &RelationSpec,
    left: &Message,
    right: &Message,
) -> Result<Message, String> {
    if left.mask & right.mask != 0 {
        return Err("cannot merge overlapping slot messages".into());
    }
    let start = Instant::now();
    let pair_probes = (left.entries.len() as u64)
        .checked_mul(right.entries.len() as u64)
        .ok_or("message pair-probe count overflow")?;
    let maximum_outputs = (pair_probes as usize)
        .checked_mul(2)
        .ok_or("message output capacity overflow")?;
    let mut entries = Vec::new();
    entries
        .try_reserve(maximum_outputs)
        .map_err(|error| format!("reserve message outputs: {error}"))?;
    let mut point_add_calls = 0u64;
    let mut local_outputs = 0u64;
    for left_entry in &left.entries {
        for right_entry in &right.entries {
            let witness = left_entry.witness | right_entry.witness;
            let (outputs, additions) =
                combine_points(relation.curve, *left_entry, *right_entry, witness);
            point_add_calls += additions;
            for output in outputs.into_iter().flatten() {
                local_outputs += 1;
                entries.push(output);
            }
        }
    }
    let output_buffer_bytes = (entries.capacity() * size_of::<SupportEntry>()) as u64;
    entries.sort_unstable_by_key(|entry| (entry.key, entry.witness));
    entries.dedup_by_key(|entry| entry.key);
    let tree = MergeTree::branch(left.tree.clone(), right.tree.clone());
    let mask = left.mask | right.mask;
    let stats = MessageStatistics {
        slots_mask: mask,
        slots: slot_mask_slots(mask),
        topology: tree.canonical(),
        left_entries: left.entries.len(),
        right_entries: right.entries.len(),
        child_pair_probes: pair_probes,
        point_add_calls,
        local_outputs,
        duplicate_outputs: local_outputs - entries.len() as u64,
        unique_entries: entries.len(),
        retained_bytes: (entries.len() * size_of::<SupportEntry>()) as u64,
        output_buffer_bytes,
        elapsed_ns: elapsed_ns(start),
        support_sha256: support_digest(&entries),
    };
    let mut all_stats = left.stats.clone();
    all_stats.extend(right.stats.clone());
    all_stats.push(stats);
    Ok(Message {
        mask,
        tree,
        entries,
        construction_cost: left.construction_cost
            + right.construction_cost
            + u128::from(pair_probes),
        stats: all_stats,
    })
}

fn proper_splits(mask: u8) -> Vec<(u8, u8)> {
    let anchor = 1u8 << mask.trailing_zeros();
    let mut result = Vec::new();
    let mut left = (mask - 1) & mask;
    while left != 0 {
        let right = mask ^ left;
        if right != 0 && left & anchor != 0 {
            result.push((left, right));
        }
        left = left.wrapping_sub(1) & mask;
    }
    result
}

fn build_subset_messages(relation: &RelationSpec) -> Result<Vec<Option<Message>>, String> {
    let mut messages = (0..256).map(|_| None).collect::<Vec<Option<Message>>>();
    for slot in 0..8 {
        messages[1usize << slot] = Some(singleton_message(relation, slot)?);
    }
    for cardinality in 2..=4 {
        for mask in 1u8..=u8::MAX {
            if mask.count_ones() != cardinality {
                continue;
            }
            let mut best: Option<(u128, String, u8, u8)> = None;
            for (left, right) in proper_splits(mask) {
                let left_message = messages[left as usize]
                    .as_ref()
                    .ok_or("left subset was not built")?;
                let right_message = messages[right as usize]
                    .as_ref()
                    .ok_or("right subset was not built")?;
                let pair = (left_message.entries.len() as u128)
                    .checked_mul(right_message.entries.len() as u128)
                    .ok_or("subset score overflow")?;
                let cost = left_message.construction_cost + right_message.construction_cost + pair;
                let tree = MergeTree::branch(left_message.tree.clone(), right_message.tree.clone())
                    .canonical();
                let key = (cost, tree, left, right);
                if best
                    .as_ref()
                    .is_none_or(|current| (key.0, &key.1) < (current.0, &current.1))
                {
                    best = Some(key);
                }
            }
            let (_, _, left, right) = best.ok_or("subset has no split")?;
            let message = merge_messages(
                relation,
                messages[left as usize].as_ref().expect("selected left"),
                messages[right as usize].as_ref().expect("selected right"),
            )?;
            messages[mask as usize] = Some(message);
        }
    }
    Ok(messages)
}

pub fn search_balanced_topologies(relation: &RelationSpec) -> Result<TopologySearchReport, String> {
    relation.validate().map_err(|error| error.to_string())?;
    let start = Instant::now();
    let messages = build_subset_messages(relation)?;
    let mut best: Option<(u128, String, u8, u8)> = None;
    let mut balanced_splits = 0usize;
    for left in 1u8..u8::MAX {
        if left.count_ones() != 4 || left & 1 == 0 {
            continue;
        }
        let right = !left;
        let left_message = messages[left as usize].as_ref().expect("four-slot left");
        let right_message = messages[right as usize].as_ref().expect("four-slot right");
        let cost = left_message.construction_cost
            + right_message.construction_cost
            + left_message.entries.len().min(right_message.entries.len()) as u128;
        let topology = RootTopology {
            left: left_message.tree.clone(),
            right: right_message.tree.clone(),
        };
        let key = (cost, topology.canonical(), left, right);
        if best
            .as_ref()
            .is_none_or(|current| (key.0, &key.1) < (current.0, &current.1))
        {
            best = Some(key);
        }
        balanced_splits += 1;
    }
    let (selected_cost, _, selected_left, selected_right) = best.ok_or("no balanced split")?;
    let selected = RootTopology {
        left: messages[selected_left as usize]
            .as_ref()
            .expect("selected left")
            .tree
            .clone(),
        right: messages[selected_right as usize]
            .as_ref()
            .expect("selected right")
            .tree
            .clone(),
    };
    selected.validate_balanced()?;

    let mut subsets = Vec::new();
    let mut search_pair_probes = 0u64;
    let mut search_retained_entries = 0usize;
    for message in messages.iter().flatten() {
        search_retained_entries += message.entries.len();
        if let Some(last) = message.stats.last() {
            search_pair_probes = search_pair_probes
                .checked_add(last.child_pair_probes)
                .ok_or("search probe total overflow")?;
        }
        subsets.push(SubsetSummary {
            slots_mask: message.mask,
            slots: slot_mask_slots(message.mask),
            entries: message.entries.len(),
            optimal_probe_cost: message.construction_cost.to_string(),
            selected_topology: message.tree.canonical(),
            support_sha256: support_digest(&message.entries),
        });
    }
    subsets.sort_by_key(|summary| (summary.slots.len(), summary.slots_mask));
    Ok(TopologySearchReport {
        schema: KUMMER_TENSOR_SEARCH_SCHEMA,
        case_id: relation.case_id.clone(),
        base_size: relation.base_size(),
        balanced_splits,
        rooted_trees_per_half: 15,
        topologies_scored: balanced_splits * 15 * 15,
        subset_messages_built: subsets.len(),
        search_pair_probes,
        search_retained_entries,
        search_retained_bytes: (search_retained_entries * size_of::<SupportEntry>()) as u64,
        elapsed_ns: elapsed_ns(start),
        selected_execution_probes: selected_cost.to_string(),
        selected_canonical: selected.canonical(),
        selected,
        subsets,
        pcc: "unverified",
    })
}

fn build_tree(relation: &RelationSpec, tree: &MergeTree) -> Result<Message, String> {
    match tree {
        MergeTree::Leaf { slot } => singleton_message(relation, *slot),
        MergeTree::Merge { left, right } => {
            let left = build_tree(relation, left)?;
            let right = build_tree(relation, right)?;
            merge_messages(relation, &left, &right)
        }
    }
}

fn lookup_support(entries: &[SupportEntry], key: u64) -> Option<SupportEntry> {
    entries
        .binary_search_by_key(&key, |entry| entry.key)
        .ok()
        .map(|index| entries[index])
}

fn recover_signs(relation: &RelationSpec, packed: u64) -> Result<(SelectorWitness, u16), String> {
    let indices = unpack_indices(packed)?;
    for mask in 0u16..256 {
        let mut signs = [false; 8];
        for (slot, sign) in signs.iter_mut().enumerate() {
            *sign = mask & (1 << slot) != 0;
        }
        if relation.replay(&indices, &signs) == Some(relation.target) {
            return Ok((SelectorWitness { indices, signs }, mask + 1));
        }
    }
    Err("Kummer root hit has no affine sign replay".into())
}

fn query_messages(
    relation: &RelationSpec,
    left: &Message,
    right: &Message,
) -> Result<QueryReport, String> {
    let target = support_entry(relation.curve, Some(relation.target), 0);
    let (iterated_side, small, other) = if left.entries.len() <= right.entries.len() {
        ("left", left, right)
    } else {
        ("right", right, left)
    };
    let mut compatibility_probes = 0u64;
    let mut compatible_outputs = 0u64;
    let mut lookup_hits = 0u64;
    let mut recovery = None;
    for entry in &small.entries {
        compatibility_probes += 1;
        let (outputs, _) = combine_points(relation.curve, *entry, target, 0);
        for output in outputs.into_iter().flatten() {
            compatible_outputs += 1;
            if let Some(matched) = lookup_support(&other.entries, output.key) {
                lookup_hits += 1;
                if recovery.is_none() {
                    recovery = Some(recover_signs(relation, entry.witness | matched.witness)?);
                }
            }
        }
    }
    let (witness, sign_vectors_tested, replay_ok) = match recovery {
        Some((witness, tested)) => {
            let replay_ok =
                relation.replay(&witness.indices, &witness.signs) == Some(relation.target);
            (Some(witness), tested, replay_ok)
        }
        None => (None, 0, false),
    };
    Ok(QueryReport {
        target: relation.target,
        iterated_side: iterated_side.into(),
        compatibility_probes,
        compatible_outputs,
        lookup_hits,
        relation_present: witness.is_some(),
        witness,
        sign_vectors_tested,
        replay_ok,
    })
}

impl ReusableKummerIndex {
    pub fn build(relation: &RelationSpec, topology: &RootTopology) -> Result<Self, String> {
        relation.validate().map_err(|error| error.to_string())?;
        topology.validate_balanced()?;
        let start = Instant::now();
        let left = build_tree(relation, &topology.left)?;
        let right = build_tree(relation, &topology.right)?;
        let construction_elapsed_ns = elapsed_ns(start);
        let mut messages = left.stats.clone();
        messages.extend(right.stats.clone());
        let construction_pair_probes = messages.iter().map(|row| row.child_pair_probes).sum();
        let construction_point_add_calls = messages.iter().map(|row| row.point_add_calls).sum();
        let construction_local_outputs = messages.iter().map(|row| row.local_outputs).sum();
        let retained_bytes =
            ((left.entries.len() + right.entries.len()) * size_of::<SupportEntry>()) as u64;
        let peak_buffer_entries = messages
            .iter()
            .map(|row| row.output_buffer_bytes as usize / size_of::<SupportEntry>())
            .max()
            .unwrap_or(0);
        let setup = ReusableTensorSetupReport {
            schema: "prime31.kummer-reusable-setup/v1",
            case_id: relation.case_id.clone(),
            base_size: relation.base_size(),
            topology: topology.clone(),
            topology_canonical: topology.canonical(),
            left_entries: left.entries.len(),
            right_entries: right.entries.len(),
            peak_live_entries: left
                .entries
                .len()
                .saturating_add(right.entries.len())
                .max(peak_buffer_entries),
            retained_bytes,
            construction_pair_probes,
            construction_point_add_calls,
            construction_local_outputs,
            construction_elapsed_ns,
            messages,
        };
        Ok(Self {
            relation: relation.clone(),
            left,
            right,
            setup,
        })
    }

    pub const fn setup(&self) -> &ReusableTensorSetupReport {
        &self.setup
    }

    pub fn visit_witnesses<F>(
        &self,
        target: AffinePoint,
        mut visitor: F,
    ) -> Result<ReusableQueryReport, String>
    where
        F: FnMut(&SelectorWitness) -> Result<bool, String>,
    {
        if !self.relation.curve.on_curve(target) {
            return Err("reusable Kummer query target is off curve".into());
        }
        let mut query_relation = self.relation.clone();
        query_relation.target = target;
        let target_entry = support_entry(self.relation.curve, Some(target), 0);
        let (iterated_side, small, other) = if self.left.entries.len() <= self.right.entries.len() {
            ("left", &self.left, &self.right)
        } else {
            ("right", &self.right, &self.left)
        };
        let start = Instant::now();
        let mut compatibility_probes = 0u64;
        let mut compatible_outputs = 0u64;
        let mut root_point_add_calls = 0u64;
        let mut binary_searches = 0u64;
        let mut lookup_hits = 0u64;
        let mut verified_witnesses = 0u64;
        let mut sign_vectors_tested = 0u64;
        let mut first_witness = None;
        let mut stopped_early = false;

        'entries: for entry in &small.entries {
            compatibility_probes += 1;
            let (outputs, additions) = combine_points(self.relation.curve, *entry, target_entry, 0);
            root_point_add_calls += additions;
            for output in outputs.into_iter().flatten() {
                compatible_outputs += 1;
                binary_searches += 1;
                if let Some(matched) = lookup_support(&other.entries, output.key) {
                    lookup_hits += 1;
                    let (witness, tested) =
                        recover_signs(&query_relation, entry.witness | matched.witness)?;
                    sign_vectors_tested += u64::from(tested);
                    verified_witnesses += 1;
                    if first_witness.is_none() {
                        first_witness = Some(witness.clone());
                    }
                    if visitor(&witness)? {
                        stopped_early = true;
                        break 'entries;
                    }
                }
            }
        }
        Ok(ReusableQueryReport {
            target,
            iterated_side: iterated_side.into(),
            compatibility_probes,
            compatible_outputs,
            root_point_add_calls,
            binary_searches,
            lookup_hits,
            verified_witnesses,
            sign_vectors_tested,
            sign_replay_point_add_calls: sign_vectors_tested.saturating_mul(8),
            stopped_early,
            relation_present: first_witness.is_some(),
            first_witness,
            elapsed_ns: elapsed_ns(start),
        })
    }

    pub fn query_first(&self, target: AffinePoint) -> Result<ReusableQueryReport, String> {
        self.visit_witnesses(target, |_| Ok(true))
    }
}

pub fn run_topology(
    relation: &RelationSpec,
    topology: &RootTopology,
) -> Result<TensorRunReport, String> {
    relation.validate().map_err(|error| error.to_string())?;
    topology.validate_balanced()?;
    let start = Instant::now();
    let left = build_tree(relation, &topology.left)?;
    let right = build_tree(relation, &topology.right)?;
    let construction_elapsed_ns = elapsed_ns(start);
    let query = query_messages(relation, &left, &right)?;
    let mut messages = left.stats.clone();
    messages.extend(right.stats.clone());
    let construction_pair_probes = messages.iter().map(|stats| stats.child_pair_probes).sum();
    let construction_point_add_calls = messages.iter().map(|stats| stats.point_add_calls).sum();
    let construction_local_outputs = messages.iter().map(|stats| stats.local_outputs).sum();
    let retained_bytes =
        ((left.entries.len() + right.entries.len()) * size_of::<SupportEntry>()) as u64;
    let peak_buffer_entries = messages
        .iter()
        .map(|stats| stats.output_buffer_bytes as usize / size_of::<SupportEntry>())
        .max()
        .unwrap_or(0);
    Ok(TensorRunReport {
        schema: KUMMER_TENSOR_RUN_SCHEMA,
        case_id: relation.case_id.clone(),
        base_size: relation.base_size(),
        topology: topology.clone(),
        topology_canonical: topology.canonical(),
        left_entries: left.entries.len(),
        right_entries: right.entries.len(),
        peak_live_entries: left
            .entries
            .len()
            .saturating_add(right.entries.len())
            .max(peak_buffer_entries),
        retained_bytes,
        construction_pair_probes,
        construction_point_add_calls,
        construction_local_outputs,
        construction_elapsed_ns,
        messages,
        query,
        pcc: "unverified",
    })
}

fn affine_key(point: Option<AffinePoint>) -> u64 {
    match point {
        None => 0,
        Some(point) => ((point.x + 1) << 32) | point.y,
    }
}

fn affine_from_key(key: u64) -> Option<AffinePoint> {
    if key == 0 {
        None
    } else {
        Some(AffinePoint {
            x: (key >> 32) - 1,
            y: key & 0xffff_ffff,
        })
    }
}

fn kummer_key_from_affine(key: u64) -> u64 {
    if key == 0 {
        0
    } else {
        key >> 32
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
struct AffineEntry {
    key: u64,
    witness: u64,
    signs: u8,
}

fn enumerate_affine_half(
    relation: &RelationSpec,
    slots: &[usize],
) -> Result<(Vec<AffineEntry>, u64, u64, u64), String> {
    if slots.len() != 4 {
        return Err("generic half must have four slots".into());
    }
    let base_size = relation.base_size();
    let expected_words = (2u64 * base_size as u64).pow(4);
    let mut entries = Vec::new();
    entries
        .try_reserve(expected_words as usize)
        .map_err(|error| format!("reserve generic half: {error}"))?;
    struct Enumerator<'a> {
        relation: &'a RelationSpec,
        slots: &'a [usize],
        additions: u64,
        entries: &'a mut Vec<AffineEntry>,
    }
    impl Enumerator<'_> {
        fn visit(
            &mut self,
            depth: usize,
            sum: Option<AffinePoint>,
            witness: u64,
            signs: u8,
        ) -> Result<(), String> {
            if depth == self.slots.len() {
                self.entries.push(AffineEntry {
                    key: affine_key(sum),
                    witness,
                    signs,
                });
                return Ok(());
            }
            let slot = self.slots[depth];
            for (index, point) in self.relation.slots[slot].points.iter().copied().enumerate() {
                let packed = witness | pack_index(slot, index)?;
                for negate in [false, true] {
                    let point = if negate {
                        self.relation.curve.point_neg(Some(point))
                    } else {
                        Some(point)
                    };
                    self.additions += 1;
                    self.visit(
                        depth + 1,
                        self.relation.curve.point_add(sum, point),
                        packed,
                        signs | if negate { 1 << slot } else { 0 },
                    )?;
                }
            }
            Ok(())
        }
    }
    let additions = {
        let mut enumerator = Enumerator {
            relation,
            slots,
            additions: 0,
            entries: &mut entries,
        };
        enumerator.visit(0, None, 0, 0)?;
        enumerator.additions
    };
    if entries.len() as u64 != expected_words {
        return Err("generic half enumeration count mismatch".into());
    }
    entries.sort_unstable_by_key(|entry| (entry.key, entry.witness, entry.signs));
    entries.dedup_by_key(|entry| entry.key);
    let distinct = entries.len() as u64;
    Ok((entries, expected_words, distinct, additions))
}

fn generic_digest(entries: &[AffineEntry]) -> String {
    let mut digest = Sha256::new();
    for entry in entries {
        digest.update(entry.key.to_le_bytes());
        digest.update(entry.witness.to_le_bytes());
        digest.update([entry.signs]);
    }
    format!("{:x}", digest.finalize())
}

fn projected_keys(entries: &[AffineEntry]) -> Vec<u64> {
    let mut keys = entries
        .iter()
        .map(|entry| kummer_key_from_affine(entry.key))
        .collect::<Vec<_>>();
    keys.sort_unstable();
    keys.dedup();
    keys
}

fn message_keys(message: &Message) -> Vec<u64> {
    message.entries.iter().map(|entry| entry.key).collect()
}

fn lookup_affine(entries: &[AffineEntry], key: u64) -> Option<AffineEntry> {
    entries
        .binary_search_by_key(&key, |entry| entry.key)
        .ok()
        .map(|index| entries[index])
}

fn query_generic(
    relation: &RelationSpec,
    left: &[AffineEntry],
    right: &[AffineEntry],
) -> Result<QueryReport, String> {
    let mut lookup_hits = 0u64;
    let mut recovery = None;
    for left_entry in left {
        let left_point = affine_from_key(left_entry.key);
        let needed = relation
            .curve
            .point_add(Some(relation.target), relation.curve.point_neg(left_point));
        if let Some(right_entry) = lookup_affine(right, affine_key(needed)) {
            lookup_hits += 1;
            if recovery.is_none() {
                let indices = unpack_indices(left_entry.witness | right_entry.witness)?;
                let mut signs = [false; 8];
                let sign_mask = left_entry.signs | right_entry.signs;
                for (slot, sign) in signs.iter_mut().enumerate() {
                    *sign = sign_mask & (1 << slot) != 0;
                }
                let witness = SelectorWitness { indices, signs };
                if relation.replay(&witness.indices, &witness.signs) != Some(relation.target) {
                    return Err("generic MITM witness failed replay".into());
                }
                recovery = Some(witness);
            }
        }
    }
    Ok(QueryReport {
        target: relation.target,
        iterated_side: "left".into(),
        compatibility_probes: left.len() as u64,
        compatible_outputs: left.len() as u64,
        lookup_hits,
        relation_present: recovery.is_some(),
        replay_ok: recovery.is_some(),
        witness: recovery,
        sign_vectors_tested: 0,
    })
}

pub fn run_generic_control(
    relation: &RelationSpec,
    topology: &RootTopology,
) -> Result<GenericControlReport, String> {
    relation.validate().map_err(|error| error.to_string())?;
    topology.validate_balanced()?;
    let left_message = build_tree(relation, &topology.left)?;
    let right_message = build_tree(relation, &topology.right)?;
    let left_slots = topology.left.slots()?;
    let right_slots = topology.right.slots()?;

    let left_start = Instant::now();
    let (left, left_words, left_distinct, left_additions) =
        enumerate_affine_half(relation, &left_slots)?;
    let left_elapsed = elapsed_ns(left_start);
    let right_start = Instant::now();
    let (right, right_words, right_distinct, right_additions) =
        enumerate_affine_half(relation, &right_slots)?;
    let right_elapsed = elapsed_ns(right_start);

    let left_projection = projected_keys(&left);
    let right_projection = projected_keys(&right);
    let left_equal = left_projection == message_keys(&left_message);
    let right_equal = right_projection == message_keys(&right_message);
    if !left_equal || !right_equal {
        return Err("generic affine projection disagrees with Kummer message".into());
    }
    let query = query_generic(relation, &left, &right)?;
    Ok(GenericControlReport {
        schema: KUMMER_GENERIC_CONTROL_SCHEMA,
        case_id: relation.case_id.clone(),
        base_size: relation.base_size(),
        topology: topology.clone(),
        halves: vec![
            GenericHalfReport {
                half: "left".into(),
                slots: left_slots,
                ordered_words: left_words,
                distinct_affine_states: left_distinct as usize,
                duplicate_words: left_words - left_distinct,
                point_add_calls: left_additions,
                retained_bytes: (left.len() * size_of::<AffineEntry>()) as u64,
                support_sha256: generic_digest(&left),
                elapsed_ns: left_elapsed,
                kummer_projection_entries: left_projection.len(),
                candidate_projection_equal: left_equal,
            },
            GenericHalfReport {
                half: "right".into(),
                slots: right_slots,
                ordered_words: right_words,
                distinct_affine_states: right_distinct as usize,
                duplicate_words: right_words - right_distinct,
                point_add_calls: right_additions,
                retained_bytes: (right.len() * size_of::<AffineEntry>()) as u64,
                support_sha256: generic_digest(&right),
                elapsed_ns: right_elapsed,
                kummer_projection_entries: right_projection.len(),
                candidate_projection_equal: right_equal,
            },
        ],
        query,
        pcc: "unverified",
    })
}

#[derive(Clone, Copy)]
struct SignedChoice {
    point: Option<AffinePoint>,
}

struct DdCompiler {
    curve: Curve,
    choices: Vec<Vec<SignedChoice>>,
    memo: HashMap<(usize, u64), u64>,
    unique: HashMap<(usize, Vec<u64>), u64>,
    nodes: HashMap<u64, Vec<u64>>,
    terminals: BTreeMap<u64, u64>,
    terminal_values: HashMap<u64, u64>,
    next_id: u64,
    transition_evaluations: u64,
    point_add_calls: u64,
    memo_hits: u64,
    prefix_states: [usize; 5],
    nodes_by_level: [usize; 4],
}

impl DdCompiler {
    fn new(relation: &RelationSpec, order: &[usize; 4]) -> Self {
        let choices = order
            .iter()
            .map(|slot| {
                relation.slots[*slot]
                    .points
                    .iter()
                    .copied()
                    .flat_map(|point| {
                        [
                            SignedChoice { point: Some(point) },
                            SignedChoice {
                                point: relation.curve.point_neg(Some(point)),
                            },
                        ]
                    })
                    .collect()
            })
            .collect();
        Self {
            curve: relation.curve,
            choices,
            memo: HashMap::new(),
            unique: HashMap::new(),
            nodes: HashMap::new(),
            terminals: BTreeMap::new(),
            terminal_values: HashMap::new(),
            next_id: 1,
            transition_evaluations: 0,
            point_add_calls: 0,
            memo_hits: 0,
            prefix_states: [0; 5],
            nodes_by_level: [0; 4],
        }
    }

    fn terminal(&mut self, value: u64) -> u64 {
        if let Some(id) = self.terminals.get(&value) {
            return *id;
        }
        let id = self.next_id;
        self.next_id += 1;
        self.terminals.insert(value, id);
        self.terminal_values.insert(id, value);
        id
    }

    fn compile(&mut self, level: usize, prefix: Option<AffinePoint>) -> u64 {
        let prefix_key = affine_key(prefix);
        if let Some(id) = self.memo.get(&(level, prefix_key)) {
            self.memo_hits += 1;
            return *id;
        }
        self.prefix_states[level] += 1;
        if level == self.choices.len() {
            let id = self.terminal(kummer_key_from_affine(prefix_key));
            self.memo.insert((level, prefix_key), id);
            return id;
        }
        let choices = self.choices[level].clone();
        let mut children = Vec::with_capacity(choices.len());
        for choice in choices {
            self.transition_evaluations += 1;
            self.point_add_calls += 1;
            let next = self.curve.point_add(prefix, choice.point);
            children.push(self.compile(level + 1, next));
        }
        let key = (level, children.clone());
        let id = if let Some(id) = self.unique.get(&key) {
            *id
        } else {
            let id = self.next_id;
            self.next_id += 1;
            self.unique.insert(key, id);
            self.nodes.insert(id, children);
            self.nodes_by_level[level] += 1;
            id
        };
        self.memo.insert((level, prefix_key), id);
        id
    }

    fn evaluate(&self, root: u64, choices: &[usize; 4]) -> Result<u64, String> {
        let mut id = root;
        for choice in choices {
            let children = self
                .nodes
                .get(&id)
                .ok_or("decision diagram ended before four choices")?;
            id = *children
                .get(*choice)
                .ok_or("decision diagram choice outside alphabet")?;
        }
        self.terminal_values
            .get(&id)
            .copied()
            .ok_or_else(|| "decision diagram did not end at a terminal".into())
    }
}

fn compile_dd_order(
    relation: &RelationSpec,
    order: [usize; 4],
    run_control: bool,
) -> Result<DdOrderReport, String> {
    let start = Instant::now();
    let base_size = relation.base_size();
    let alphabet_size = 2 * base_size;
    let full_tree_words = (alphabet_size as u64).pow(4);
    let mut compiler = DdCompiler::new(relation, &order);
    let root = compiler.compile(0, None);
    let mut control_words = 0u64;
    let mut control_point_add_calls = 0u64;
    let mut control_mismatches = 0u64;
    if run_control {
        for a in 0..alphabet_size {
            for b in 0..alphabet_size {
                for c in 0..alphabet_size {
                    for d in 0..alphabet_size {
                        let choices = [a, b, c, d];
                        let mut sum = None;
                        for (level, choice) in choices.iter().copied().enumerate() {
                            sum = relation
                                .curve
                                .point_add(sum, compiler.choices[level][choice].point);
                            control_point_add_calls += 1;
                        }
                        let expected = kummer_key_from_affine(affine_key(sum));
                        let actual = compiler.evaluate(root, &choices)?;
                        control_words += 1;
                        if expected != actual {
                            control_mismatches += 1;
                        }
                    }
                }
            }
        }
        if control_words != full_tree_words || control_mismatches != 0 {
            return Err(format!(
                "decision diagram control failed: words={control_words}, mismatches={control_mismatches}"
            ));
        }
    }
    let retained_edges = compiler
        .nodes
        .values()
        .map(|children| children.len() as u64)
        .sum();
    let estimated_bytes = retained_edges * size_of::<u64>() as u64
        + compiler.nodes.len() as u64 * size_of::<(u64, Vec<u64>)>() as u64
        + compiler.terminals.len() as u64 * 2 * size_of::<u64>() as u64;
    Ok(DdOrderReport {
        slots: order,
        alphabet_size,
        root_id: root,
        unique_nonterminal_nodes: compiler.nodes.len(),
        unique_terminals: compiler.terminals.len(),
        retained_edges,
        transition_evaluations: compiler.transition_evaluations,
        point_add_calls: compiler.point_add_calls,
        memo_hits: compiler.memo_hits,
        unique_prefix_states_by_level: compiler.prefix_states,
        unique_nodes_by_level: compiler.nodes_by_level,
        full_tree_words,
        control_executed: run_control,
        control_words,
        control_point_add_calls,
        control_mismatches,
        estimated_bytes,
        elapsed_ns: elapsed_ns(start),
    })
}

fn permutations4(mut values: [usize; 4]) -> Vec<[usize; 4]> {
    values.sort_unstable();
    let mut result = Vec::with_capacity(24);
    fn visit(
        values: &[usize; 4],
        used: &mut [bool; 4],
        prefix: &mut Vec<usize>,
        result: &mut Vec<[usize; 4]>,
    ) {
        if prefix.len() == 4 {
            result.push([prefix[0], prefix[1], prefix[2], prefix[3]]);
            return;
        }
        for index in 0..4 {
            if !used[index] {
                used[index] = true;
                prefix.push(values[index]);
                visit(values, used, prefix, result);
                prefix.pop();
                used[index] = false;
            }
        }
    }
    visit(&values, &mut [false; 4], &mut Vec::new(), &mut result);
    result
}

fn array4(slots: Vec<usize>) -> Result<[usize; 4], String> {
    slots
        .try_into()
        .map_err(|_| "expected exactly four slots".into())
}

fn search_dd_half(
    relation: &RelationSpec,
    half: &str,
    slots: Vec<usize>,
) -> Result<DdHalfSearchReport, String> {
    let orders = permutations4(array4(slots.clone())?)
        .into_iter()
        .map(|order| compile_dd_order(relation, order, true))
        .collect::<Result<Vec<_>, _>>()?;
    let selected = orders
        .iter()
        .min_by_key(|report| {
            (
                report.transition_evaluations,
                report.retained_edges,
                report.unique_nonterminal_nodes,
                report.slots,
            )
        })
        .cloned()
        .ok_or("no DD orders")?;
    Ok(DdHalfSearchReport {
        half: half.into(),
        topology_slots: slots,
        orders_scored: orders.len(),
        selected,
        orders,
    })
}

pub fn search_decision_diagrams(
    relation: &RelationSpec,
    topology: &RootTopology,
) -> Result<DdSearchReport, String> {
    relation.validate().map_err(|error| error.to_string())?;
    topology.validate_balanced()?;
    Ok(DdSearchReport {
        schema: KUMMER_DD_SEARCH_SCHEMA,
        case_id: relation.case_id.clone(),
        base_size: relation.base_size(),
        topology: topology.clone(),
        halves: vec![
            search_dd_half(relation, "left", topology.left.slots()?)?,
            search_dd_half(relation, "right", topology.right.slots()?)?,
        ],
        pcc: "unverified",
    })
}

fn run_dd_half(
    relation: &RelationSpec,
    half: &str,
    topology_slots: Vec<usize>,
    order: [usize; 4],
) -> Result<DdHalfSearchReport, String> {
    let mut expected = topology_slots.clone();
    expected.sort_unstable();
    let mut actual = order.to_vec();
    actual.sort_unstable();
    if actual != expected {
        return Err(format!(
            "{half} DD order {order:?} does not match topology slots {topology_slots:?}"
        ));
    }
    let selected = compile_dd_order(relation, order, false)?;
    Ok(DdHalfSearchReport {
        half: half.into(),
        topology_slots,
        orders_scored: 1,
        orders: vec![selected.clone()],
        selected,
    })
}

pub fn run_decision_diagrams(
    relation: &RelationSpec,
    topology: &RootTopology,
    left_order: [usize; 4],
    right_order: [usize; 4],
) -> Result<DdSearchReport, String> {
    relation.validate().map_err(|error| error.to_string())?;
    topology.validate_balanced()?;
    Ok(DdSearchReport {
        schema: KUMMER_DD_RUN_SCHEMA,
        case_id: relation.case_id.clone(),
        base_size: relation.base_size(),
        topology: topology.clone(),
        halves: vec![
            run_dd_half(relation, "left", topology.left.slots()?, left_order)?,
            run_dd_half(relation, "right", topology.right.slots()?, right_order)?,
        ],
        pcc: "unverified",
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::ir::{SlotDomain, RELATION_SCHEMA};
    use crate::kummer::{direct_kummer_outputs, KummerState};

    fn toy_relation(p: u64) -> RelationSpec {
        let curve = Curve {
            p,
            a: 2,
            b: 3,
            order: None,
        };
        let base = curve.canonical_base(2).unwrap();
        let slots = (0..8)
            .map(|slot| SlotDomain {
                label: format!("toy-{p}-{slot}"),
                points: vec![base[slot % 2], base[(slot + 1) % 2]],
            })
            .collect::<Vec<_>>();
        let mut target = None;
        for slot in &slots {
            target = curve.point_add(target, Some(slot.points[0]));
        }
        RelationSpec {
            schema: RELATION_SCHEMA.into(),
            case_id: format!("toy-tensor-p{p}-b2"),
            curve,
            target: target.expect("finite toy target"),
            slots,
        }
    }

    fn all_classes(curve: Curve) -> Vec<KummerState> {
        let mut classes = vec![KummerState::infinity()];
        for x in 0..curve.p {
            if curve.sqrt(curve.rhs(x)).is_some() {
                classes.push(KummerState::finite(x));
            }
        }
        classes
    }

    fn fixed_index_kummer_classes(relation: &RelationSpec, indices: &[usize; 8]) -> Vec<u64> {
        fn leaf(relation: &RelationSpec, slot: usize, index: usize) -> Message {
            let witness = pack_index(slot, index).unwrap();
            let entry = support_entry(
                relation.curve,
                Some(relation.slots[slot].points[index]),
                witness,
            );
            let tree = MergeTree::Leaf { slot };
            Message {
                mask: 1 << slot,
                tree: tree.clone(),
                entries: vec![entry],
                construction_cost: 0,
                stats: vec![MessageStatistics {
                    slots_mask: 1 << slot,
                    slots: vec![slot],
                    topology: tree.canonical(),
                    left_entries: 0,
                    right_entries: 0,
                    child_pair_probes: 0,
                    point_add_calls: 0,
                    local_outputs: 1,
                    duplicate_outputs: 0,
                    unique_entries: 1,
                    retained_bytes: size_of::<SupportEntry>() as u64,
                    output_buffer_bytes: size_of::<SupportEntry>() as u64,
                    elapsed_ns: 0,
                    support_sha256: support_digest(&[entry]),
                }],
            }
        }

        let leaves = (0..8)
            .map(|slot| leaf(relation, slot, indices[slot]))
            .collect::<Vec<_>>();
        let k01 = merge_messages(relation, &leaves[0], &leaves[1]).unwrap();
        let k23 = merge_messages(relation, &leaves[2], &leaves[3]).unwrap();
        let k45 = merge_messages(relation, &leaves[4], &leaves[5]).unwrap();
        let k67 = merge_messages(relation, &leaves[6], &leaves[7]).unwrap();
        let k03 = merge_messages(relation, &k01, &k23).unwrap();
        let k47 = merge_messages(relation, &k45, &k67).unwrap();
        merge_messages(relation, &k03, &k47)
            .unwrap()
            .entries
            .iter()
            .map(|entry| entry.key)
            .collect()
    }

    fn fixed_index_affine_classes(relation: &RelationSpec, indices: &[usize; 8]) -> Vec<u64> {
        let mut keys = Vec::new();
        for mask in 0u16..256 {
            let mut sum = None;
            for (slot, index) in indices.iter().copied().enumerate() {
                let point = relation.slots[slot].points[index];
                let point = if mask & (1 << slot) == 0 {
                    Some(point)
                } else {
                    relation.curve.point_neg(Some(point))
                };
                sum = relation.curve.point_add(sum, point);
            }
            keys.push(kummer_key_from_affine(affine_key(sum)));
        }
        keys.sort_unstable();
        keys.dedup();
        keys
    }

    #[test]
    fn local_kummer_relation_is_symmetric_on_toy_mersenne_ladder() {
        for p in [7, 31, 127] {
            let relation = toy_relation(p);
            let classes = all_classes(relation.curve);
            for left in &classes {
                for right in &classes {
                    let outputs = direct_kummer_outputs(relation.curve, *left, *right);
                    for target in &classes {
                        let forward = outputs.contains(target);
                        let reverse =
                            direct_kummer_outputs(relation.curve, *left, *target).contains(right);
                        assert_eq!(forward, reverse, "p={p}, {left:?}, {right:?}, {target:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn sparse_messages_equal_independent_signed_affine_supports() {
        for p in [7, 31, 127] {
            let relation = toy_relation(p);
            let report = search_balanced_topologies(&relation).unwrap();
            let control = run_generic_control(&relation, &report.selected).unwrap();
            assert!(control
                .halves
                .iter()
                .all(|half| half.candidate_projection_equal));
            assert!(control.query.relation_present);
            assert!(control.query.replay_ok);
            let candidate = run_topology(&relation, &report.selected).unwrap();
            assert!(candidate.query.relation_present);
            assert!(candidate.query.replay_ok);
        }
    }

    #[test]
    fn every_toy_b2_index_word_matches_all_256_sign_vectors() {
        for p in [7, 31, 127] {
            let relation = toy_relation(p);
            for word in 0usize..256 {
                let mut indices = [0usize; 8];
                for (slot, index) in indices.iter_mut().enumerate() {
                    *index = word >> slot & 1;
                }
                assert_eq!(
                    fixed_index_kummer_classes(&relation, &indices),
                    fixed_index_affine_classes(&relation, &indices),
                    "p={p}, word={word}"
                );
            }
        }
    }

    #[test]
    fn reduced_dd_matches_every_signed_half_word() {
        for p in [7, 31, 127] {
            let relation = toy_relation(p);
            let topology = search_balanced_topologies(&relation).unwrap().selected;
            let report = search_decision_diagrams(&relation, &topology).unwrap();
            assert_eq!(report.halves.len(), 2);
            for half in &report.halves {
                assert_eq!(half.orders_scored, 24);
                assert!(half
                    .orders
                    .iter()
                    .all(|order| order.control_executed && order.control_mismatches == 0));
            }
            let selected = run_decision_diagrams(
                &relation,
                &topology,
                report.halves[0].selected.slots,
                report.halves[1].selected.slots,
            )
            .unwrap();
            assert_eq!(selected.schema, KUMMER_DD_RUN_SCHEMA);
            assert!(selected.halves.iter().all(|half| {
                half.orders_scored == 1
                    && half.orders.len() == 1
                    && !half.selected.control_executed
                    && half.selected.control_words == 0
                    && half.selected.control_point_add_calls == 0
            }));
        }
    }

    #[test]
    fn deleted_support_entry_and_changed_target_are_rejected() {
        let relation = toy_relation(31);
        let topology = search_balanced_topologies(&relation).unwrap().selected;
        let mut left = build_tree(&relation, &topology.left).unwrap();
        let right = build_tree(&relation, &topology.right).unwrap();
        let original = query_messages(&relation, &left, &right).unwrap();
        assert!(original.relation_present);
        let witness = original.witness.unwrap();
        let left_key = {
            let packed = (0..8)
                .filter(|slot| left.mask & (1 << slot) != 0)
                .try_fold(0u64, |packed, slot| {
                    pack_index(slot, witness.indices[slot]).map(|value| packed | value)
                })
                .unwrap();
            left.entries
                .iter()
                .find(|entry| entry.witness == packed)
                .map(|entry| entry.key)
        };
        if let Some(key) = left_key {
            left.entries.retain(|entry| entry.key != key);
            let changed = query_messages(&relation, &left, &right).unwrap();
            assert!(changed.lookup_hits < original.lookup_hits || !changed.relation_present);
        }

        let mut changed_relation = relation.clone();
        changed_relation.target = changed_relation.slots[0].points[1];
        let changed = query_messages(&changed_relation, &left, &right).unwrap();
        if let Some(witness) = changed.witness {
            assert_eq!(
                changed_relation.replay(&witness.indices, &witness.signs),
                Some(changed_relation.target)
            );
        }
    }

    #[test]
    fn reusable_index_stops_only_after_a_verified_witness() {
        let relation = toy_relation(31);
        let topology = search_balanced_topologies(&relation).unwrap().selected;
        let index = ReusableKummerIndex::build(&relation, &topology).unwrap();
        let report = index.query_first(relation.target).unwrap();
        assert!(report.relation_present);
        assert!(report.stopped_early);
        assert_eq!(report.verified_witnesses, 1);
        assert!(
            report.compatibility_probes
                <= index.setup().left_entries.max(index.setup().right_entries) as u64
        );
        let witness = report.first_witness.unwrap();
        assert_eq!(
            relation.replay(&witness.indices, &witness.signs),
            Some(relation.target)
        );
    }
}
