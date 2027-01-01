// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Enumerates all unordered pairs `(i, j)` with `i < j` over `0..count`.
#[track_caller]
pub fn get_all_pairs_l3(count: uint) -> (Vec<uint>, Vec<uint>) {
    let mut indexes1 = Vec::new();
    let mut indexes2 = Vec::new();
    for i in 0..count {
        for j in i + 1..count {
            indexes1.push(i);
            indexes2.push(j);
        }
    }
    (indexes1, indexes2)
}

/// Enumerates the full Cartesian product of indices from two sets of given sizes.
#[track_caller]
pub fn get_all_pairs_l18(count1: uint, count2: uint) -> (Vec<uint>, Vec<uint>) {
    let mut indexes1 = Vec::new();
    let mut indexes2 = Vec::new();
    for i in 0..count1 {
        for j in 0..count2 {
            indexes1.push(i);
            indexes2.push(j);
        }
    }
    (indexes1, indexes2)
}

/// Returns up to `target_pair_count` random (or all) pairs from two index ranges.
#[track_caller]
pub fn get_pairs(count1: uint, count2: uint, target_pair_count: uint) -> (Vec<uint>, Vec<uint>) {
    // 64-bit: upstream's `unsigned` products wrap for large pair counts.
    let all_pair_count = uint64::from(count1) * uint64::from(count2);
    if target_pair_count == uint::MAX || all_pair_count < uint64::from(target_pair_count) * 3 / 2 {
        return get_all_pairs_l18(count1, count2);
    }

    let mut pair_set = std::collections::BTreeSet::new();
    let max_counter = uint64::from(target_pair_count) * 10;
    let mut counter = 0;
    while counter < max_counter && (pair_set.len() as uint) < target_pair_count {
        counter += 1;
        let i = randu32() % count1;
        let j = randu32() % count2;
        if i == j {
            continue;
        }
        pair_set.insert((i, j));
    }

    let pair_count = pair_set.len() as uint;
    if pair_count <= target_pair_count / 2 {
        // The indexes belong to different profiles, so that a pair of equal ones
        // is valid, and the only one if both have one sequence (MUSCLE-B058).
        // Upstream never draws it and stops here.
        if target_pair_count > 0 {
            return get_all_pairs_l18(count1, count2);
        }
        myassertfail("PairCount > TargetPairCount/2", "getpairs.cpp", 60);
    }
    pair_set.into_iter().unzip()
}

/// Number of unordered pairs of `seq_count` items, `n * (n - 1) / 2`
/// (0 for `n < 2`). Computed in `u64`: upstream's `unsigned` product wraps
/// for more than 65536 sequences. Dies when the count does not fit in
/// `uint` (more than 92682 sequences), which upstream cannot index (D151).
#[track_caller]
#[must_use]
pub fn pair_count_of(seq_count: usize) -> uint {
    let n = seq_count as u64;
    let pair_count = n.saturating_mul(n.saturating_sub(1)) / 2;
    uint::try_from(pair_count).unwrap_or_else(|_| {
        die(&format!(
            "Too many sequences ({seq_count}), pair count {pair_count} exceeds 32 bits"
        ))
    })
}
