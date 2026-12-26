// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// `relabel` command: rewrite FASTA labels using a TSV mapping of old to new labels.
#[track_caller]
pub fn cmd_relabel(
    input_file_name: &str,
    labels2_file_name: &str,
    output_file_name: &str,
) -> String {
    let mut m = MultiSequence::default();
    multi_sequence_load_mfa_l8(&mut m, input_file_name, false);

    let mut labels_file = open_stdio_file(labels2_file_name);
    let mut labels_bytes = Vec::new();
    if let Err(e) = std::io::Read::read_to_end(&mut labels_file, &mut labels_bytes) {
        die(&format!("Read error {labels2_file_name}: {e}"));
    }
    close_stdio_file(Some(labels_file));
    let labels_text = String::from_utf8_lossy(&labels_bytes);
    let mut old_label_to_new_label = std::collections::BTreeMap::<String, String>::new();
    let mut _label_count = 0_u32;
    for line in labels_text.lines() {
        let fields = split(line, '\t');
        if fields.len() != 2 {
            die(&format!("Expected 2 fields in line '{}'", line));
        }
        let old_label = fields[0].clone();
        let new_label = fields[1].clone();
        if old_label_to_new_label.contains_key(&old_label) {
            die(&format!("Dupe label >{}", old_label));
        }
        old_label_to_new_label.insert(old_label, new_label);
        _label_count += 1;
    }

    let mut _not_found = 0_u32;
    let mut _found = 0_u32;
    let mut out = String::new();
    for seq in &m.seqs {
        if let Some(new_label) = old_label_to_new_label.get(&seq.label) {
            out.push_str(&seq_to_fasta_l2561(
                &sequence_get_seq_as_string(seq),
                new_label,
            ));
            _found += 1;
        } else {
            out.push_str(&seq_to_fasta_l2561(
                &sequence_get_seq_as_string(seq),
                &seq.label,
            ));
            _not_found += 1;
            if _not_found < 10 {
                progress_log(&format!("Not found >{}\n", seq.label));
            } else if _not_found == 10 {
                progress_log("10+ Not found\n");
            }
        }
    }

    if !output_file_name.is_empty() {
        write_output_file(output_file_name, &out);
    }
    out
}
