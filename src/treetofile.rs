// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Return the index of any internal (non-leaf) node, or `NULL_NEIGHBOR` if none.
#[track_caller]
pub fn tree_get_any_non_leaf_node(t: &Tree) -> uint {
    for node_index in 0..t.node_count {
        let i = node_index as usize;
        let neighbor_count = (t.neighbor1[i] != NULL_NEIGHBOR) as uint
            + (t.neighbor2[i] != NULL_NEIGHBOR) as uint
            + (t.neighbor3[i] != NULL_NEIGHBOR) as uint;
        if !(t.node_count == 1 || neighbor_count == 1) {
            return node_index;
        }
    }
    NULL_NEIGHBOR
}

/// `name` as written to a Newick file: quoted, with quotes doubled, if it
/// would not be read back as it is. Upstream never quotes.
pub fn newick_label(name: &str) -> std::borrow::Cow<'_, str> {
    let plain = !name.is_empty()
        && !name.starts_with(['\'', '"', '['])
        && !name
            .bytes()
            .any(|c| b"():;,".contains(&c) || is_c_space(c));
    if plain {
        name.into()
    } else {
        format!("'{}'", name.replace('\'', "''")).into()
    }
}

/// Write tree `t` to `file_name` in Newick format.
#[track_caller]
pub fn tree_to_file_l13(t: &Tree, file_name: &str) {
    if file_name.is_empty() {
        return;
    }
    let mut file = TextFile::default();
    tree_to_file_l22(t, &mut file);
    text_file_write_output(file_name, &file.data);
}

/// Write tree `t` as upstream `TextFile TF(FileName, true); t.ToFile(TF)`
/// does (`-upgma5`, `-upgma5_msa`). Unlike `Tree::ToFile(FileName)`, an
/// empty name is not skipped: `fopen("")` fails and `TextFile` dies.
#[track_caller]
pub fn tree_to_text_file(t: &Tree, file_name: &str) {
    if file_name.is_empty() {
        die("Cannot open '' errno=2\n");
    }
    let mut file = TextFile::default();
    tree_to_file_l22(t, &mut file);
    if file_name == "-" {
        text_file_write_output(file_name, &file.data);
        return;
    }
    if let Err(e) = std::fs::write(os_path(file_name), text_to_bytes(&file.data)) {
        die(&format!(
            "Cannot open '{}' errno={}\n",
            file_name,
            e.raw_os_error().unwrap_or(0)
        ));
    }
}

/// Serialize tree `t` to `file` in Newick format (rooted or unrooted).
#[track_caller]
pub fn tree_to_file_l22(t: &Tree, file: &mut TextFile) {
    if t.rooted {
        tree_to_file_node_rooted(t, file, t.root_node_index);
        text_file_put_string(file, ";\n");
        return;
    }

    let node_index = tree_get_any_non_leaf_node(t);
    // An unrooted tree read from e.g. "a:1,b:2;" has no internal node; C++
    // indexes the neighbour arrays with UINT_MAX (U171).
    if node_index == NULL_NEIGHBOR {
        die(&format!(
            "Cannot write unrooted tree with {} nodes and no internal node",
            t.node_count
        ));
    }
    text_file_put_string(file, "(\n");
    tree_to_file_node_unrooted(t, file, t.neighbor1[node_index as usize], node_index);
    text_file_put_string(file, ",\n");
    tree_to_file_node_unrooted(t, file, t.neighbor2[node_index as usize], node_index);
    text_file_put_string(file, ",\n");
    tree_to_file_node_unrooted(t, file, t.neighbor3[node_index as usize], node_index);
    text_file_put_string(file, ");\n");
}

/// Recursively emit Newick syntax for an unrooted-tree node, treating `parent` as the incoming edge.
#[track_caller]
pub fn tree_to_file_node_unrooted(t: &Tree, file: &mut TextFile, node_index: uint, parent: uint) {
    assert!(!t.rooted);
    let format_g = |d: f64| -> String { c_fmt_g(d, 6) };

    let i = node_index as usize;
    let neighbor_count = (t.neighbor1[i] != NULL_NEIGHBOR) as uint
        + (t.neighbor2[i] != NULL_NEIGHBOR) as uint
        + (t.neighbor3[i] != NULL_NEIGHBOR) as uint;
    let group = !(t.node_count == 1 || neighbor_count == 1);
    if group {
        text_file_put_string(file, "(\n");
    }

    if t.node_count == 1 || neighbor_count == 1 {
        text_file_put_string(file, &newick_label(t.names[i].as_deref().unwrap_or("")));
    } else {
        tree_to_file_node_unrooted(
            t,
            file,
            tree_get_first_neighbor(t, node_index, parent),
            node_index,
        );
        text_file_put_string(file, ",\n");
        tree_to_file_node_unrooted(
            t,
            file,
            tree_get_second_neighbor(t, node_index, parent),
            node_index,
        );
    }

    if group {
        text_file_put_string(file, ")");
    }

    if tree_has_edge_length(t, node_index, parent) {
        text_file_put_string(
            file,
            &format!(":{}", format_g(tree_get_edge_length(t, node_index, parent))),
        );
    }
    text_file_put_string(file, "\n");
}

/// Recursively emit Newick syntax for a rooted-tree node.
#[track_caller]
pub fn tree_to_file_node_rooted(t: &Tree, file: &mut TextFile, node_index: uint) {
    assert!(t.rooted);
    let format_g = |d: f64| -> String { c_fmt_g(d, 6) };

    let i = node_index as usize;
    let neighbor_count = (t.neighbor1[i] != NULL_NEIGHBOR) as uint
        + (t.neighbor2[i] != NULL_NEIGHBOR) as uint
        + (t.neighbor3[i] != NULL_NEIGHBOR) as uint;
    let is_leaf = t.node_count == 1 || neighbor_count == 1;
    let is_root = node_index == t.root_node_index;
    let group = !is_leaf || is_root;
    if group {
        text_file_put_string(file, "(\n");
    }

    if is_leaf {
        text_file_put_string(file, &newick_label(t.names[i].as_deref().unwrap_or("")));
    } else {
        tree_to_file_node_rooted(t, file, t.neighbor2[i]);
        text_file_put_string(file, ",\n");
        tree_to_file_node_rooted(t, file, t.neighbor3[i]);
    }

    if group {
        text_file_put_string(file, ")");
    }

    if !is_root {
        let parent = t.neighbor1[i];
        if tree_has_edge_length(t, node_index, parent) {
            text_file_put_string(
                file,
                &format!(":{}", format_g(tree_get_edge_length(t, node_index, parent))),
            );
        }
    }
    text_file_put_string(file, "\n");
}
