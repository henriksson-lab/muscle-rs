// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

#[derive(Clone, Debug, Default)]
pub struct UPGMA5 {
    pub leaf_count: uint,
    pub triangle_size: uint,
    pub internal_node_count: uint,
    pub internal_node_index: uint,
    pub dist: Vec<f32>,
    pub min_dist: Vec<f32>,
    pub nearest_neighbor: Vec<uint>,
    pub node_index: Vec<uint>,
    pub left: Vec<uint>,
    pub right: Vec<uint>,
    pub height: Vec<f32>,
    pub left_length: Vec<f32>,
    pub right_length: Vec<f32>,
    pub labels: Vec<String>,
    pub dist_mx: Vec<Vec<f32>>,
    pub label_to_index: std::collections::BTreeMap<String, uint>,
} // original: UPGMA5 (muscle/src/upgma5.h)

/// Return the arithmetic mean of `x` and `y`.
#[track_caller]
pub fn avg(x: f32, y: f32) -> f32 {
    (x + y) / 2.0
}

fn upgma5_format_g(d: f32, precision: usize) -> String {
    c_fmt_g(f64::from(d), precision)
}

/// Render the current distance matrix, nearest-neighbor table, and join history for logging.
#[track_caller]
pub fn upgma5_log_me(u: &UPGMA5) -> String {
    let triangle_subscript = |index1: uint, index2: uint| -> uint {
        let v = if index1 >= index2 {
            index2 + (index1 * (index1 - 1)) / 2
        } else {
            index1 + (index2 * (index2 - 1)) / 2
        };
        assert!(v < (u.leaf_count * (u.leaf_count - 1)) / 2);
        v
    };
    let format_g2 = |d: f32| -> String { c_fmt_g(f64::from(d), 2) };

    let mut out = String::new();
    out.push_str("Dist matrix\n");
    out.push_str("     ");
    for i in 0..u.leaf_count as usize {
        if u.node_index[i] == uint::MAX {
            continue;
        }
        out.push_str(&format!("  {:5}", u.node_index[i]));
    }
    out.push('\n');

    for i in 0..u.leaf_count as usize {
        if u.node_index[i] == uint::MAX {
            continue;
        }
        out.push_str(&format!("{:5}  ", u.node_index[i]));
        for j in 0..u.leaf_count as usize {
            if u.node_index[j] == uint::MAX {
                continue;
            }
            if i == j {
                out.push_str("       ");
            } else {
                let v = triangle_subscript(i as uint, j as uint);
                out.push_str(&format!("{:>5}  ", format_g2(u.dist[v as usize])));
            }
        }
        out.push_str(&format!("  {}", u.labels[i]));
        out.push('\n');
    }

    out.push('\n');
    out.push_str("    i   Node   NrNb      Dist\n");
    out.push_str("-----  -----  -----  --------\n");
    for i in 0..u.leaf_count as usize {
        if u.node_index[i] == uint::MAX {
            continue;
        }
        out.push_str(&format!(
            "{:5}  {:5}  {:5}  {:8.3}\n",
            i, u.node_index[i], u.nearest_neighbor[i], u.min_dist[i]
        ));
    }

    out.push('\n');
    out.push_str(" Node      L      R  Height  LLength  RLength\n");
    out.push_str("-----  -----  -----  ------  -------  -------\n");
    for i in 0..=u.internal_node_index as usize {
        out.push_str(&format!(
            "{:5}  {:5}  {:5}  {:>6}  {:>6}  {:>6}\n",
            i,
            u.left[i],
            u.right[i],
            format_g2(u.height[i]),
            format_g2(u.left_length[i]),
            format_g2(u.right_length[i])
        ));
    }
    out
}

/// Dispatch UPGMA5 with the requested linkage name (`min`, `max`, `avg`, `biased`).
#[track_caller]
pub fn upgma5_run_l75(u: &mut UPGMA5, linkage: &str, tree: &mut Tree) {
    match linkage {
        "min" | "max" | "avg" | "biased" => upgma5_run_l87(u, linkage, tree),
        _ => die(&format!("UPGMA5::Run(Linkage={linkage})")),
    }
}

/// As [`upgma5_run_l75`], but every join is of the closest pair (U238).
#[track_caller]
pub fn upgma5_run_closest(u: &mut UPGMA5, linkage: &str, tree: &mut Tree) {
    upgma5_join(u, linkage, tree, true);
}

/// Core UPGMA5 join loop as upstream has it; see [`upgma5_join`].
#[track_caller]
pub fn upgma5_run_l87(u: &mut UPGMA5, linkage: &str, tree: &mut Tree) {
    upgma5_join(u, linkage, tree, false);
}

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

/// Repeatedly merges the closest pair under the selected linkage.
///
/// After a join, upstream keeps the old, too small distance for rows whose
/// nearest neighbor was one of the two joined clusters, and may later join
/// clusters that are not the closest (U238; not with linkage `min`). With
/// `closest` the closest pair is joined instead from then on; until then the
/// joins, and so the order of the children, are upstream's. The aligners keep
/// upstream's trees (D230).
#[track_caller]
fn upgma5_join(u: &mut UPGMA5, linkage: &str, tree: &mut Tree, closest: bool) {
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
    let mut rows = closest.then(|| Rows {
        min_dist: u.min_dist.clone(),
        nearest: u.nearest_neighbor.clone(),
    });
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
        if let Some(rows) = &mut rows {
            match upgma5_closest_pair(u, rows) {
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
            if let Some(rows) = &mut rows
                && rows.nearest[j as usize] == rmin
            {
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
        if let Some(rows) = &mut rows {
            rows.nearest[lmin as usize] = new_nearest_neighbor;
            rows.min_dist[lmin as usize] = dt_new_min_dist;
        }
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

/// Reset labels, distance matrix, and label index.
#[track_caller]
pub fn upgma5_clear(u: &mut UPGMA5) {
    u.labels.clear();
    u.dist_mx.clear();
    u.label_to_index.clear();
}

/// Initialize the UPGMA state from existing `labels` and a full distance matrix.
#[track_caller]
pub fn upgma5_init(u: &mut UPGMA5, labels: &[String], dist_mx: &[Vec<f32>]) {
    upgma5_clear(u);
    u.dist_mx = dist_mx.to_vec();
    u.labels = labels.to_vec();
    for i in 0..labels.len() {
        let label = &labels[i];
        if u.label_to_index.contains_key(label) {
            die(&format!("UPGMA5::Init(), duplicate label >{label}"));
        }
        u.label_to_index.insert(label.clone(), i as uint);
    }
    u.leaf_count = u.labels.len() as uint;
}

/// Register `label`, assigning it the next free index if unseen.
#[track_caller]
pub fn upgma5_add_label(u: &mut UPGMA5, label: &str) {
    if label.is_empty() {
        myassertfail("!Label.empty()", "upgma5.cpp", 370);
    }
    if u.label_to_index.contains_key(label) {
        return;
    }
    let index = u.labels.len() as uint;
    u.labels.push(label.to_string());
    u.label_to_index.insert(label.to_string(), index);
}

/// Return the numeric index of a previously added label.
#[track_caller]
pub fn upgma5_get_label_index(u: &UPGMA5, label: &str) -> uint {
    *u.label_to_index
        .get(label)
        .unwrap_or_else(|| myassertfail("p != m_LabelToIndex.end()", "upgma5.cpp", 381))
}

/// Load a tab-separated `label1\tlabel2\tdist` distance matrix from disk.
#[track_caller]
pub fn upgma5_read_dist_mx(u: &mut UPGMA5, file_name: &str) {
    let _ = progress("Reading dist mx...");
    let bytes = read_whole_file(file_name);
    // ReadLineStdioFile drops every '\r', not only a trailing one.
    let text = bytes_to_text(&bytes).replace('\r', "");
    u.labels.clear();
    u.label_to_index.clear();
    for line in text.lines() {
        let fields = split(line, '\t');
        if fields.len() != 3 {
            myassertfail("SIZE(Fields) == 3", "upgma5.cpp", 399);
        }
        upgma5_add_label(u, &fields[0]);
        upgma5_add_label(u, &fields[1]);
    }

    u.leaf_count = u.labels.len() as uint;
    u.dist_mx = vec![vec![f32::MAX; u.leaf_count as usize]; u.leaf_count as usize];

    let mut line_nr = 0;
    for line in text.lines() {
        line_nr += 1;
        let fields = split(line, '\t');
        if fields.len() != 3 {
            myassertfail("SIZE(Fields) == 3", "upgma5.cpp", 419);
        }
        let index1 = upgma5_get_label_index(u, &fields[0]);
        let index2 = upgma5_get_label_index(u, &fields[1]);
        let dist = str_to_float_l1204(&fields[2], false) as f32;
        // D17: a NaN distance dies (upstream's min/max linkage lets it
        // through to a Tree assert, or writes a tree with nan lengths).
        if dist.is_nan() {
            die(&format!(
                "UPGMA5::ReadDistMx, distance matrix contains NaN (line {line_nr})"
            ));
        }
        if index1 == index2 {
            die(&format!(
                "Line {line_nr} Index1={index1} Index2={index2} Label1='{}' Label2='{}'",
                fields[0], fields[1]
            ));
        }
        u.dist_mx[index1 as usize][index2 as usize] = dist;
        u.dist_mx[index2 as usize][index1 as usize] = dist;
    }
    let _ = progress(" done.\n");
}

/// Load a distance matrix in the reseek header/index/triples format.
#[track_caller]
pub fn upgma5_read_dist_mx2(u: &mut UPGMA5, file_name: &str) {
    let _ = progress("Reading dist mx (reseek format)...");
    let bytes = read_whole_file(file_name);
    // ReadLineStdioFile drops every '\r', not only a trailing one.
    let text = bytes_to_text(&bytes).replace('\r', "");
    let mut lines = text.lines();

    let hdr = lines
        .next()
        .unwrap_or_else(|| myassertfail("Ok", "upgma5.cpp", 450));
    let hdr_fields = split(hdr, '\t');
    if hdr_fields.len() != 2 {
        myassertfail("SIZE(HdrFields) == 2", "upgma5.cpp", 452);
    }
    if hdr_fields[0] != "distmx" {
        myassertfail("HdrFields[0] == \"distmx\"", "upgma5.cpp", 453);
    }
    u.leaf_count = str_to_uint_l1278(&hdr_fields[1], false);
    if u.leaf_count <= 2 {
        myassertfail("m_LeafCount > 2", "upgma5.cpp", 455);
    }

    u.labels.clear();
    u.label_to_index.clear();
    for idx in 0..u.leaf_count {
        let line = lines
            .next()
            .unwrap_or_else(|| myassertfail("Ok", "upgma5.cpp", 464));
        let fields = split(line, '\t');
        if fields.len() != 2 {
            myassertfail("SIZE(Fields) == 2", "upgma5.cpp", 466);
        }
        if str_to_uint_l1278(&fields[0], false) != idx {
            myassertfail("StrToUint(Fields[0]) == Idx", "upgma5.cpp", 468);
        }
        upgma5_add_label(u, &fields[1]);
    }
    if u.labels.len() != u.leaf_count as usize {
        myassertfail("SIZE(m_Labels) == m_LeafCount", "upgma5.cpp", 472);
    }

    u.dist_mx = vec![vec![0.0; u.leaf_count as usize]; u.leaf_count as usize];
    let mut dist_count = 0;
    for line in lines {
        let fields = split(line, '\t');
        if fields.len() != 3 {
            myassertfail("SIZE(Fields) == 3", "upgma5.cpp", 484);
        }
        let index1 = str_to_uint_l1278(&fields[0], false);
        let index2 = str_to_uint_l1278(&fields[1], false);
        if index1 >= u.leaf_count {
            myassertfail("Index1 < m_LeafCount", "upgma5.cpp", 487);
        }
        if index2 >= u.leaf_count {
            myassertfail("Index2 < m_LeafCount", "upgma5.cpp", 488);
        }
        if index1 == index2 {
            continue;
        }
        let dist = str_to_float_l1204(&fields[2], false) as f32;
        // D17: a NaN distance dies, as in upgma5_read_dist_mx.
        if dist.is_nan() {
            die("UPGMA5::ReadDistMx2, distance matrix contains NaN");
        }
        u.dist_mx[index1 as usize][index2 as usize] = dist;
        u.dist_mx[index2 as usize][index1 as usize] = dist;
        dist_count += 1;
    }
    let _ = progress_log(&format!("{dist_count} pair-wise distances\n"));
    if dist_count < u.leaf_count {
        die("Distance matrix too sparse");
    }
    let _ = progress(" done.\n");
}

/// Convert an expected-accuracy similarity matrix into a distance matrix in place.
#[track_caller]
pub fn upgma5_fix_ea_dist_mx(u: &mut UPGMA5) {
    for i in 0..u.leaf_count as usize {
        u.dist_mx[i][i] = 0.0;
        for j in 0..i {
            let d = u.dist_mx[i][j];
            if !(0.0..=1.0).contains(&d) {
                myassertfail("d >= 0 && d <= 1", "upgma5.cpp", 512);
            }
            let new_dist = 1.0 - d;
            u.dist_mx[i][j] = new_dist;
            u.dist_mx[j][i] = new_dist;
        }
    }
}

/// Linearly rescale the distance matrix to `[0, 10]`, flipping orientation if it is a similarity matrix.
#[track_caller]
pub fn upgma5_scale_dist_mx(u: &mut UPGMA5, input_is_similarity: bool) {
    const SCALE: f32 = 10.0;
    // C++ reads m_DistMx[0][1] unconditionally (out of bounds for one leaf);
    // with fewer than two leaves there is nothing to scale. For one leaf
    // upstream still logs both lines; its out-of-bounds read gives 0 there.
    if u.leaf_count < 2 {
        if u.leaf_count == 1 {
            let _ = progress_log("Re-scaling, min 0, max 0\n");
            let _ = progress_log(&format!(
                "Scaled min dist {}, max {}. scale\n",
                upgma5_format_g(f32::MAX, 3),
                upgma5_format_g(f32::MAX, 3)
            ));
        }
        return;
    }
    let mut min_dist = u.dist_mx[0][1];
    let mut max_dist = u.dist_mx[0][1];
    for i in 0..u.leaf_count as usize {
        for j in 0..i {
            let d = u.dist_mx[i][j];
            if d.is_nan() {
                die("UPGMA5::ScaleDistMx, distance matrix contains NaN");
            }
            assert_eq!(u.dist_mx[j][i], d);
            min_dist = min_dist.min(d);
            max_dist = max_dist.max(d);
        }
    }
    let _ = progress_log(&format!(
        "Re-scaling, min {}, max {}\n",
        upgma5_format_g(min_dist, 4),
        upgma5_format_g(max_dist, 4)
    ));

    let mut min_new_dist = f32::MAX;
    let mut max_new_dist = f32::MAX;
    for i in 0..u.leaf_count as usize {
        for j in 0..i {
            let d = u.dist_mx[i][j];
            // C++ divides by MaxDist - MinDist == 0 here (NaN distances, then
            // an assert in Run); all-equal distances scale to 0 instead.
            let new_dist = if max_dist == min_dist {
                0.0
            } else if input_is_similarity {
                SCALE * (max_dist - d) / (max_dist - min_dist)
            } else {
                SCALE * (d - min_dist) / (max_dist - min_dist)
            };
            if min_new_dist == f32::MAX || new_dist < min_new_dist {
                min_new_dist = new_dist;
            }
            if max_new_dist == f32::MAX || new_dist > max_new_dist {
                max_new_dist = new_dist;
            }
            u.dist_mx[i][j] = new_dist;
            u.dist_mx[j][i] = new_dist;
        }
    }
    let _ = progress_log(&format!(
        "Scaled min dist {}, max {}. scale\n",
        upgma5_format_g(min_new_dist, 3),
        upgma5_format_g(max_new_dist, 3)
    ));
}

/// CLI entry: read a distance matrix, optionally rescale, build the UPGMA tree, and save it.
#[track_caller]
pub fn cmd_upgma5<FRunUpgma>(
    input_file_name: &str,
    output_file_name: &str,
    reseek: bool,
    scale_dist: bool,
    ea_dist: bool,
    linkage: Option<&str>,
    mut run_upgma: FRunUpgma,
) -> (UPGMA5, Tree, String)
where
    FRunUpgma: FnMut(&mut UPGMA5, &str) -> Tree,
{
    let mut u = UPGMA5::default();
    if reseek {
        upgma5_read_dist_mx2(&mut u, input_file_name);
        // C++ `U.ScaleDistMx()` uses the default `InputIsSimilarity = true`
        // (upgma5.h:58). The `reseek` path treats input as a similarity score.
        upgma5_scale_dist_mx(&mut u, true);
    } else {
        upgma5_read_dist_mx(&mut u, input_file_name);
        if scale_dist {
            // Same default — input is treated as similarity.
            upgma5_scale_dist_mx(&mut u, true);
        } else if ea_dist {
            upgma5_fix_ea_dist_mx(&mut u);
        }
    }

    let s_link = linkage.unwrap_or("avg");
    match s_link {
        "avg" | "min" | "max" | "biased" => {}
        _ => die(&format!("Invalid -linkage {s_link}")),
    }
    let mut log = format!("UPGMA5({s_link})\n");
    progress_log(&log);
    let tree = run_upgma(&mut u, s_link);
    tree_to_text_file(&tree, output_file_name);
    log.push_str("All done.\n");
    progress_log("All done.\n");
    (u, tree, log)
}
