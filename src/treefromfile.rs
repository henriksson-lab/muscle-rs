// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Return the printable name of a Newick token type.
#[track_caller]
pub fn tree_ntt_str(ntt: NEWICKTOKENTYPE) -> &'static str {
    match ntt {
        NEWICKTOKENTYPE::NTT_Unknown => "Unknown",
        NEWICKTOKENTYPE::NTT_Lparen => "Lparen",
        NEWICKTOKENTYPE::NTT_Rparen => "Rparen",
        NEWICKTOKENTYPE::NTT_Colon => "Colon",
        NEWICKTOKENTYPE::NTT_Comma => "Comma",
        NEWICKTOKENTYPE::NTT_Semicolon => "Semicolon",
        NEWICKTOKENTYPE::NTT_String => "String",
        NEWICKTOKENTYPE::NTT_SingleQuotedString => "SingleQuotedString",
        NEWICKTOKENTYPE::NTT_DoubleQuotedString => "DoubleQuotedString",
        NEWICKTOKENTYPE::NTT_Comment => "Comment",
    }
}

/// Read the next Newick token from `file` (handles strings, quotes, comments, punctuation).
#[track_caller]
pub fn tree_get_token(file: &mut TextFile, bytes: uint) -> (NEWICKTOKENTYPE, String) {
    // C++ recurses after each `[comment]`; loop instead.
    'token: loop {
        text_file_skip_white(file);

        let mut c = text_file_get_char_x(file);
        match c {
            b'(' => return (NEWICKTOKENTYPE::NTT_Lparen, "(".to_string()),
            b')' => return (NEWICKTOKENTYPE::NTT_Rparen, ")".to_string()),
            b':' => return (NEWICKTOKENTYPE::NTT_Colon, ":".to_string()),
            b';' => return (NEWICKTOKENTYPE::NTT_Semicolon, ";".to_string()),
            b',' => return (NEWICKTOKENTYPE::NTT_Comma, ",".to_string()),
            _ => {}
        }

        let tt = match c {
            b'\'' | b'"' => return tree_get_quoted_token(file, c, bytes),
            b'[' => NEWICKTOKENTYPE::NTT_Comment,
            _ => NEWICKTOKENTYPE::NTT_String,
        };

        let mut token = Vec::new();
        loop {
            if tt != NEWICKTOKENTYPE::NTT_Comment {
                if token.len() < bytes as usize - 2 {
                    token.push(c);
                } else {
                    die(&format!(
                        "Tree::GetToken: input buffer too small, token so far='{}'",
                        bytes_to_text(&token)
                    ));
                }
            }

            let Some(next) = text_file_get_char(file) else {
                return (tt, bytes_to_text(&token).into_owned());
            };
            c = next;

            match tt {
                NEWICKTOKENTYPE::NTT_String => {
                    if b"():;,".contains(&c) {
                        file.pushed_back = Some(c);
                        return (
                            NEWICKTOKENTYPE::NTT_String,
                            bytes_to_text(&token).into_owned(),
                        );
                    }
                    if is_c_space(c) {
                        return (
                            NEWICKTOKENTYPE::NTT_String,
                            bytes_to_text(&token).into_owned(),
                        );
                    }
                }
                NEWICKTOKENTYPE::NTT_Comment => {
                    if c == b']' {
                        continue 'token;
                    }
                }
                _ => die(&format!("Tree::GetToken, invalid TT={:?}", tt)),
            }
        }
    }
}

/// Read the rest of a token that started with `quote`. A doubled quote stands
/// for the quote itself, and the token may be empty; upstream has neither.
#[track_caller]
fn tree_get_quoted_token(
    file: &mut TextFile,
    quote: u8,
    bytes: uint,
) -> (NEWICKTOKENTYPE, String) {
    let mut token = Vec::new();
    loop {
        let Some(c) = text_file_get_char(file) else {
            die(&format!(
                "Tree::GetToken: missing closing quote, token so far='{}'",
                c_truncate_bytes(&bytes_to_text(&token), 64)
            ));
        };
        if c == quote {
            match text_file_get_char(file) {
                Some(next) if next == quote => {}
                next => {
                    file.pushed_back = next;
                    return (
                        NEWICKTOKENTYPE::NTT_String,
                        bytes_to_text(&token).into_owned(),
                    );
                }
            }
        }
        if token.len() >= bytes as usize - 2 {
            die(&format!(
                "Tree::GetToken: input buffer too small, token so far='{}'",
                bytes_to_text(&token)
            ));
        }
        token.push(c);
    }
}

/// Load a Newick tree from the given file path into `tree`.
#[track_caller]
pub fn tree_from_file_l143(tree: &mut Tree, file_name: &str) {
    let mut file = text_file_text_file_l5(file_name, false);
    tree_from_file_l150(tree, &mut file);
    text_file_destructor_text_file(&mut file);
}

/// Parse a Newick tree from `file` into `tree`, converting to unrooted if a third group is present.
#[track_caller]
pub fn tree_from_file_l150(tree: &mut Tree, file: &mut TextFile) {
    tree_create_rooted(tree);

    let root_edge_length = tree_get_group_from_file(tree, file, 0);
    let (ntt, token) = tree_get_token(file, 16);

    if ntt == NEWICKTOKENTYPE::NTT_Semicolon {
        if root_edge_length.is_some() {
            log(&format!(
                " *** Warning *** edge length on root group in Newick file {}\n",
                file.name
            ));
        }
        tree_validate(tree);
        return;
    }

    if ntt != NEWICKTOKENTYPE::NTT_Comma {
        die(&format!(
            "Tree::FromFile, expected ';' or ',', got '{token}'"
        ));
    }

    let third_node = tree_unroot_from_file(tree);
    let third_edge_length = tree_get_group_from_file(tree, file, third_node);
    if let Some(edge_length) = third_edge_length {
        tree_set_edge_length(tree, 0, third_node, edge_length);
    }
    tree_validate(tree);
}

/// Parse one Newick group (leaf or `(left,right)`) into `node_index`; returns its edge length if present.
///
/// C++ `Tree::GetGroupFromFile` recurses once per nesting level (with a
/// 1 KB token buffer per frame), which overflows the stack on deep trees.
/// This is the same parse with an explicit stack.
#[track_caller]
pub fn tree_get_group_from_file(
    tree: &mut Tree,
    file: &mut TextFile,
    node_index: uint,
) -> Option<f64> {
    // A '(' group whose left (`right_pending == false`) or right sub-group
    // is being parsed.
    struct Frame {
        node_index: uint,
        left: uint,
        right_pending: bool,
    }
    let mut stack: Vec<Frame> = Vec::new();
    let mut node_index = node_index;
    'group: loop {
        // Upstream allows 1022 bytes, less than some of the labels it writes.
        let (ntt, token) = tree_get_token(file, 1 << 20);

        // Group is either leaf name or (left, right).
        let mut ret = if ntt == NEWICKTOKENTYPE::NTT_String {
            tree_set_leaf_name(tree, node_index, &token);
            tree_get_edge_length_from_file(file)
        } else if ntt == NEWICKTOKENTYPE::NTT_Lparen {
            let left = tree_append_branch(tree, node_index);
            stack.push(Frame {
                node_index,
                left,
                right_pending: false,
            });
            node_index = left;
            continue 'group;
        } else {
            die(&format!(
                "Tree::GetGroupFromFile, expected '(' or leaf name, got '{token}'"
            ));
        };

        // A sub-group is complete: hand its edge length to the parent.
        loop {
            let Some(frame) = stack.last_mut() else {
                return ret;
            };
            if !frame.right_pending {
                if let Some(edge_length) = ret {
                    tree_set_edge_length(tree, frame.node_index, frame.left, edge_length);
                }
                let (ntt, token) = tree_get_token(file, 1024);
                if ntt != NEWICKTOKENTYPE::NTT_Comma {
                    die(&format!(
                        "Tree::GetGroupFromFile, expected ',', got '{token}'"
                    ));
                }
                frame.right_pending = true;
                node_index = frame.left + 1;
                continue 'group;
            }
            let frame = stack.pop().unwrap();
            if let Some(edge_length) = ret {
                tree_set_edge_length(tree, frame.node_index, frame.left + 1, edge_length);
            }
            let (ntt, token) = tree_get_token(file, 1024);
            ret = if ntt == NEWICKTOKENTYPE::NTT_Rparen {
                tree_get_edge_length_from_file(file)
            } else if ntt == NEWICKTOKENTYPE::NTT_Comma {
                file.pushed_back = Some(b',');
                None
            } else {
                die(&format!(
                    "Tree::GetGroupFromFile, expected ')' or ',', got '{token}'"
                ));
            };
        }
    }
}

/// Tail of C++ `GetGroupFromFile`: a group may be followed by `:length`.
#[track_caller]
fn tree_get_edge_length_from_file(file: &mut TextFile) -> Option<f64> {
    if text_file_skip_white_x(file) {
        return None;
    }
    let c = text_file_get_char_x(file);
    if c == b':' {
        let (edge_ntt, edge_token) = tree_get_token(file, 1024);
        if edge_ntt != NEWICKTOKENTYPE::NTT_String {
            die(&format!(
                "Tree::GetGroupFromFile, expected edge length, got '{edge_token}'"
            ));
        }
        // C++ atof(): longest numeric prefix, 0 if none.
        return Some(c_atof(&edge_token));
    }
    file.pushed_back = Some(c);
    None
}
