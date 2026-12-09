//! Deterministic Catalan enumeration of the eight-leaf candidate corpus.

use crate::formula::sha256_hex;
use serde::Serialize;

#[derive(Clone, Debug, Eq, Ord, PartialEq, PartialOrd)]
pub enum Tree {
    Leaf(u8),
    Node(Box<Tree>, Box<Tree>),
}

#[derive(Clone, Debug, Eq, PartialEq, Serialize)]
pub struct TopologyRecord {
    pub id: String,
    pub canonical_text: String,
    pub sha256: String,
    pub sequential: bool,
}

impl Tree {
    pub fn is_leaf(&self) -> bool {
        matches!(self, Self::Leaf(_))
    }

    pub fn canonical_text(&self) -> String {
        match self {
            Self::Leaf(slot) => format!("L{slot}"),
            Self::Node(left, right) => {
                format!("({}+{})", left.canonical_text(), right.canonical_text())
            }
        }
    }

    pub fn digest(&self) -> String {
        sha256_hex(self.canonical_text().as_bytes())
    }

    pub fn leaves(&self) -> Vec<u8> {
        let mut leaves = Vec::new();
        self.push_leaves(&mut leaves);
        leaves
    }

    fn push_leaves(&self, leaves: &mut Vec<u8>) {
        match self {
            Self::Leaf(slot) => leaves.push(*slot),
            Self::Node(left, right) => {
                left.push_leaves(leaves);
                right.push_leaves(leaves);
            }
        }
    }

    pub fn is_left_sequential(&self) -> bool {
        *self == left_sequential_tree()
    }
}

pub fn ordered_eight_leaf_trees() -> Vec<Tree> {
    let trees = enumerate_interval(0, 8);
    debug_assert_eq!(trees.len(), 429);
    trees
}

pub fn topology_records() -> Vec<TopologyRecord> {
    ordered_eight_leaf_trees()
        .into_iter()
        .enumerate()
        .map(|(index, tree)| {
            let canonical_text = tree.canonical_text();
            TopologyRecord {
                id: format!("RCB-TREE-{index:03}"),
                sha256: sha256_hex(canonical_text.as_bytes()),
                sequential: tree.is_left_sequential(),
                canonical_text,
            }
        })
        .collect()
}

pub fn topology_manifest() -> String {
    topology_records()
        .into_iter()
        .map(|record| {
            format!(
                "{}\t{}\t{}\n",
                record.id, record.canonical_text, record.sha256
            )
        })
        .collect()
}

pub fn topology_manifest_sha256() -> String {
    sha256_hex(topology_manifest().as_bytes())
}

pub fn left_sequential_tree() -> Tree {
    let mut tree = Tree::Leaf(0);
    for slot in 1..8 {
        tree = Tree::Node(Box::new(tree), Box::new(Tree::Leaf(slot)));
    }
    tree
}

fn enumerate_interval(start: u8, end: u8) -> Vec<Tree> {
    if end == start + 1 {
        return vec![Tree::Leaf(start)];
    }
    let mut trees = Vec::new();
    for split in start + 1..end {
        for left in enumerate_interval(start, split) {
            for right in enumerate_interval(split, end) {
                trees.push(Tree::Node(Box::new(left.clone()), Box::new(right)));
            }
        }
    }
    trees
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::collections::BTreeSet;

    #[test]
    fn enumerates_all_429_ordered_full_trees_once() {
        let trees = ordered_eight_leaf_trees();
        assert_eq!(trees.len(), 429);
        assert!(trees
            .iter()
            .all(|tree| tree.leaves() == (0..8).collect::<Vec<_>>()));
        assert_eq!(
            trees
                .iter()
                .map(Tree::canonical_text)
                .collect::<BTreeSet<_>>()
                .len(),
            429
        );
        assert_eq!(
            trees
                .iter()
                .filter(|tree| tree.is_left_sequential())
                .count(),
            1
        );
    }

    #[test]
    fn manifest_is_deterministic_and_self_hashed() {
        let first = topology_manifest();
        let second = topology_manifest();
        assert_eq!(first, second);
        assert_eq!(first.lines().count(), 429);
        assert_eq!(topology_manifest_sha256(), sha256_hex(first.as_bytes()));
    }
}
