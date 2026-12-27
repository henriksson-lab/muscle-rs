// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Drop rows whose gap fraction exceeds `max_gap_fract` and write the
/// surviving sequences to `output_file_name`; returns the number of dropped rows.
#[track_caller]
pub fn cmd_strip_gappy_rows(
    input_file_name: &str,
    output_file_name: &str,
    max_gap_fract: f64,
) -> uint {
    let aln = msa_from_fasta_file_l95(input_file_name);
    let seq_count = aln.seqs.len() as uint;
    let col_count = multi_sequence_get_col_count(&aln);
    progress_log(&format!(
        "{seq_count} seqs, {col_count} cols, max gaps {}\n",
        c_fmt_f(max_gap_fract, 4)
    ));
    let mut discard_count = 0_u32;
    let mut out = String::new();
    for (seq_index, seq) in aln.seqs.iter().enumerate() {
        let _ = progress_step(
            seq_index as uint,
            seq_count,
            &format!("Writing {output_file_name}"),
        );
        let mut gap_count = 0_u32;
        for &c in &seq.char_vec {
            if c == '-' || c == '.' {
                gap_count += 1;
            }
        }
        let gap_fract = f64::from(gap_count) / f64::from(col_count);
        if gap_fract > max_gap_fract {
            discard_count += 1;
            continue;
        }
        let seq_string = sequence_get_seq_as_string(seq);
        out.push_str(&seq_to_fasta_l2561(&seq_string, &seq.label));
    }
    assert!(discard_count <= seq_count);
    write_output_file(output_file_name, &out);
    progress_log(&format!(
        "Discarded {discard_count} / {seq_count} seqs ({}%)\n",
        c_fmt_f(get_pct(discard_count as f64, seq_count as f64), 1)
    ));
    discard_count
}
