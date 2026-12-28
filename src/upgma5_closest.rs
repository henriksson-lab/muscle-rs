//! Rust only: the closest-pair variant of `UPGMA5::Run` (D230, U238).
#[allow(unused_imports)]
use crate::*;

/// For each active row a distance that is not above its smallest one, and the
/// neighbor it belonged to; if it does belong to it, the row is up to date.
struct Rows {
    min_dist: Vec<f32>,
    nearest: Vec<uint>,
}

/// A closest pair `(distance, j, k)` of the active clusters, `None` if no
/// distance is below `f32::MAX`. Only rows that could have it are searched.
fn upgma5_closest_pair(u: &UPGMA5, rows: &mut Rows) -> Option<(f32, uint, uint)> {
    let n = u.leaf_count as usize;
    let active = |k: &usize| u.node_index[*k] != uint::MAX;
    let dist = |a: usize, b: usize| {
        let (lo, hi) = (a.min(b), a.max(b));
        u.dist[lo + hi * (hi - 1) / 2]
    };
    loop {
        let (mut min_dist, mut row) = (f32::MAX, n);
        for j in (0..n).filter(active) {
            if rows.min_dist[j] < min_dist {
                (min_dist, row) = (rows.min_dist[j], j);
            }
        }
        if row == n {
            return None;
        }
        let nearest = rows.nearest[row];
        if dist(row, nearest as usize) <= min_dist {
            return Some((min_dist, row as uint, nearest));
        }
        let (mut min_dist, mut nearest) = (f32::MAX, uint::MAX);
        for k in (0..n).filter(active).filter(|&k| k != row) {
            if dist(row, k) < min_dist {
                (min_dist, nearest) = (dist(row, k), k as uint);
            }
        }
        (rows.min_dist[row], rows.nearest[row]) = (min_dist, nearest);
    }
}

/// `UPGMA5::Run` with every join of a closest pair, for the commands that write
/// the tree; not in upstream. [`upgma5_run_l75`] is the translation, which the
/// aligners use (D230).
///
/// After a join, upstream keeps the old, too small distance for rows whose
/// nearest neighbor was one of the two joined clusters, and may later join
/// clusters that are not the closest (U238; not with linkage `min`). Here the
/// closest pair is joined instead from then on; until then the joins, and so
/// the order of the children, are upstream's.
#[track_caller]
pub fn upgma5_run_closest(u: &mut UPGMA5, linkage: &str, tree: &mut Tree) {
    u.leaf_count = u.labels.len() as uint;
    assert_eq!(u.dist_mx.len() as uint, u.leaf_count);
    for i in 0..u.leaf_count as usize {
        assert_eq!(u.dist_mx[i].len() as uint, u.leaf_count);
    }
    if u.leaf_count == 0 {
        die("UPGMA5, empty distance matrix");
    }
    if u.leaf_count == 1 {
        // C++ runs zero joins and Tree::Create(1, uRoot=-1) wraps the root
        // index to 0: a one-node tree.
        tree_create(tree, 1, uint::MAX, &[], &[], &[], &[], &[0], &u.labels);
        return;
    }

    let triangle_subscript = |leaf_count: uint, index1: uint, index2: uint| -> uint {
        let v = if index1 >= index2 {
            index2 + (index1 * (index1 - 1)) / 2
        } else {
            index1 + (index2 * (index2 - 1)) / 2
        };
        assert!(v < (leaf_count * (leaf_count - 1)) / 2);
        v
    };

    u.triangle_size = (u.leaf_count * (u.leaf_count - 1)) / 2;
    u.internal_node_count = u.leaf_count - 1;
    u.dist = vec![0.0; u.triangle_size as usize];
    u.node_index = vec![uint::MAX; u.leaf_count as usize];
    u.nearest_neighbor = vec![uint::MAX; u.leaf_count as usize];
    u.min_dist = vec![f32::MAX; u.leaf_count as usize];
    let leaf_ids = (0..u.leaf_count).collect::<Vec<_>>();
    let leaf_names = u.labels.clone();
    u.left = vec![uint::MAX; u.internal_node_count as usize];
    u.right = vec![uint::MAX; u.internal_node_count as usize];
    u.height = vec![f32::MAX; u.internal_node_count as usize];
    u.left_length = vec![f32::MAX; u.internal_node_count as usize];
    u.right_length = vec![f32::MAX; u.internal_node_count as usize];

    for i in 0..u.leaf_count as usize {
        u.min_dist[i] = f32::MAX;
        u.node_index[i] = i as uint;
        u.nearest_neighbor[i] = uint::MAX;
    }

    for i in 1..u.leaf_count {
        let mut base = triangle_subscript(u.leaf_count, i, 0);
        for j in 0..i {
            let mut d = u.dist_mx[i as usize][j as usize];
            if d < 0.0 {
                d = 0.0;
                u.dist_mx[i as usize][j as usize] = 0.0;
                u.dist_mx[j as usize][i as usize] = 0.0;
            }
            u.dist[base as usize] = d;
            base += 1;
            if d < u.min_dist[i as usize] {
                u.min_dist[i as usize] = d;
                u.nearest_neighbor[i as usize] = j;
            }
            if d < u.min_dist[j as usize] {
                u.min_dist[j as usize] = d;
                u.nearest_neighbor[j as usize] = i;
            }
        }
        assert!(base <= u.triangle_size);
    }

    let join_count = u.leaf_count - 1;
    let mut rows = Rows {
        min_dist: u.min_dist.clone(),
        nearest: u.nearest_neighbor.clone(),
    };
    let mut as_upstream = true;
    for internal_node_index in 0..join_count {
        u.internal_node_index = internal_node_index;
        let _ = progress_step(internal_node_index, join_count, "UPGMA5");
        let mut lmin = uint::MAX;
        let mut rmin = uint::MAX;
        let mut dt_min_dist = f32::MAX;
        if as_upstream {
            for j in 0..u.leaf_count {
                if u.node_index[j as usize] == uint::MAX {
                    continue;
                }
                let d = u.min_dist[j as usize];
                if d < dt_min_dist {
                    dt_min_dist = d;
                    lmin = j;
                    rmin = u.nearest_neighbor[j as usize];
                    assert_ne!(rmin, uint::MAX);
                    assert_ne!(u.node_index[rmin as usize], uint::MAX);
                }
            }
        }
        if as_upstream {
            // C++ upgma5.cpp:197-199 (plain assert): reachable when the input
            // distance matrix has missing pairs (FLT_MAX).
            if lmin == uint::MAX {
                myassertfail("Lmin != UINT_MAX", "upgma5.cpp", 197);
            }
            if rmin == uint::MAX {
                myassertfail("Rmin != UINT_MAX", "upgma5.cpp", 198);
            }
            if dt_min_dist == f32::MAX {
                myassertfail("dtMinDist != FLT_MAX", "upgma5.cpp", 199);
            }
        }
        match upgma5_closest_pair(u, &mut rows) {
            Some((d, j, k)) => {
                let upstream_is_right = as_upstream
                    && u.dist[triangle_subscript(u.leaf_count, lmin, rmin) as usize] <= d;
                if !upstream_is_right {
                    as_upstream = false;
                    (lmin, rmin) = (j, k);
                }
            }
            None if as_upstream => {}
            None => die("UPGMA5: a distance is missing or too large"),
        }

        let mut dt_new_min_dist = f32::MAX;
        let mut new_nearest_neighbor = uint::MAX;
        for j in 0..u.leaf_count {
            if j == lmin || j == rmin {
                continue;
            }
            if u.node_index[j as usize] == uint::MAX {
                continue;
            }

            let vl = triangle_subscript(u.leaf_count, lmin, j);
            let vr = triangle_subscript(u.leaf_count, rmin, j);
            let dl = u.dist[vl as usize];
            let dr = u.dist[vr as usize];
            let dt_new_dist = match linkage {
                "avg" => avg(dl, dr),
                "min" => dl.min(dr),
                "max" => dl.max(dr),
                "biased" => 0.1 * avg(dl, dr) + (1.0 - 0.1) * dl.min(dr),
                _ => die(&format!("UPGMA5: Invalid LINKAGE_{linkage}")),
            };

            if u.nearest_neighbor[j as usize] == rmin {
                u.nearest_neighbor[j as usize] = lmin;
            }
            if rows.nearest[j as usize] == rmin {
                rows.nearest[j as usize] = lmin;
            }
            u.dist[vl as usize] = dt_new_dist;
            if dt_new_dist < dt_new_min_dist {
                dt_new_min_dist = dt_new_dist;
                new_nearest_neighbor = j;
            }
        }

        let v = triangle_subscript(u.leaf_count, lmin, rmin);
        let dlr = u.dist[v as usize];
        let height_new = dlr / 2.0;
        let left = u.node_index[lmin as usize];
        let right = u.node_index[rmin as usize];
        let height_left = if left < u.leaf_count {
            0.0
        } else {
            u.height[(left - u.leaf_count) as usize]
        };
        let height_right = if right < u.leaf_count {
            0.0
        } else {
            u.height[(right - u.leaf_count) as usize]
        };

        let ini = internal_node_index as usize;
        u.left[ini] = left;
        u.right[ini] = right;
        u.left_length[ini] = height_new - height_left;
        u.right_length[ini] = height_new - height_right;
        u.height[ini] = height_new;

        u.node_index[lmin as usize] = u.leaf_count + internal_node_index;
        u.nearest_neighbor[lmin as usize] = new_nearest_neighbor;
        u.min_dist[lmin as usize] = dt_new_min_dist;
        rows.nearest[lmin as usize] = new_nearest_neighbor;
        rows.min_dist[lmin as usize] = dt_new_min_dist;
        u.node_index[rmin as usize] = uint::MAX;
    }

    let root = u.leaf_count - 2;
    tree_create(
        tree,
        u.leaf_count,
        root,
        &u.left,
        &u.right,
        &u.left_length,
        &u.right_length,
        &leaf_ids,
        &leaf_names,
    );

    u.internal_node_index = join_count;
    u.dist.clear();
    u.node_index.clear();
    u.nearest_neighbor.clear();
    u.min_dist.clear();
    u.height.clear();
    u.left.clear();
    u.right.clear();
    u.left_length.clear();
    u.right_length.clear();
}
