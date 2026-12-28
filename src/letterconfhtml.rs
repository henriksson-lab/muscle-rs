// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// The confidence of each column of a row as a digit, or `-` for a gap.
///
/// Upstream accepts only digits, but `-letterconf` writes the symbols
/// "___.,/:=@*^" (tenths 0..10): `-letterconf -html` always died with
/// "Bad conf", and `-jalview` took `.` (0.3) for a gap and wrote feature types
/// it does not define. The three '_' tenths become 0, '^' = 1.0 becomes 9.
/// Whether a `.` is a gap is decided by the reference row.
#[track_caller]
pub fn conf_digits(ref_seq: &Sequence, conf_seq: &Sequence) -> Vec<byte> {
    let digit = |(&letter, &conf): (&char, &char)| match conf {
        '0'..='9' => conf as byte,
        '-' => b'-',
        _ if letter == '-' || letter == '.' => b'-',
        '_' => b'0',
        '.' => b'3',
        ',' => b'4',
        '/' => b'5',
        ':' => b'6',
        '=' => b'7',
        '@' => b'8',
        '*' | '^' => b'9',
        _ => die(&format!("Bad conf={conf}")),
    };
    ref_seq
        .char_vec
        .iter()
        .zip(&conf_seq.char_vec)
        .map(digit)
        .collect()
}

/// Returns the length of the intersection between two inclusive integer ranges.
pub fn get_overlap(lo1: uint, hi1: uint, lo2: uint, hi2: uint) -> uint {
    let max_lo = lo1.max(lo2);
    let min_hi = hi1.min(hi2);
    if max_lo > min_hi {
        0
    } else {
        min_hi - max_lo + 1
    }
}

/// Groups a confidence-coded sequence into runs of equal confidence using gapped column indices.
#[track_caller]
pub fn get_conf_ranges_gapped(seq: &[byte], l: uint) -> (Vec<byte>, Vec<uint>, Vec<uint>) {
    let mut confs = Vec::new();
    let mut los = Vec::new();
    let mut his = Vec::new();

    let mut curr_conf = seq[0];
    let mut lo = 0_u32;
    for i in 1..=l as usize {
        let conf = if i == l as usize { 0 } else { seq[i] };
        if conf != curr_conf {
            let hi = i as uint - 1;
            let n = his.len();
            if n > 0 {
                assert!(lo == his[n - 1] + 1);
            }

            confs.push(curr_conf);
            los.push(lo);
            his.push(hi);

            lo = i as uint;
            curr_conf = conf;
        }
    }
    (confs, los, his)
}

/// Returns the HTML document head and CSS styles used by the letter-confidence viewer.
#[track_caller]
pub fn html_head() -> String {
    let mut out = String::new();
    out.push_str("<!DOCTYPE html>\n");
    out.push_str("<html lang=\"en\">\n");
    out.push_str("<head>\n");
    out.push_str("    <meta charset=\"utf-8\">\n");
    out.push_str("    <title>Muscle5 alignment</title>\n");
    out.push_str("    <style>\n");
    out.push_str(
        "        .MonoBold {font-family: monospace; font-weight: bold; font-size: 16px;}\n",
    );

    for (i, color) in HEATMAP_COLORS_HTML.iter().enumerate() {
        out.push_str(&format!(
            "        .Style{i} {{background-color: #{color};}}\n"
        ));
    }

    out.push_str("        .StyleG {background-color: #e6e6e6;}\n");
    out.push_str("        .StyleL {font-weight: normal; }\n");
    out.push_str("        }\n");
    out.push_str("    </style>\n");
    out.push_str("</head>\n");
    out.push_str("<body>\n");
    out.push_str("<span class=\"MonoBold\">\n");
    out.push_str("        <br />\n");
    out.push_str("        <br />\n");
    out
}

/// Returns the HTML legend and closing tags for the letter-confidence viewer.
#[track_caller]
pub fn html_foot() -> String {
    let mut out = String::new();
    out.push_str("        <br />\n");
    out.push_str(
        "        <span style=\"font-family:serif; font-weight:normal\">Confidence high</span>\n",
    );

    out.push_str("        ");
    for i in (0..=9).rev() {
        out.push_str(&format!(
            "<span class=\"Style{}\">{}</span>",
            char::from(b'0' + i as byte),
            char::from(b'0' + i as byte)
        ));
    }
    out.push_str("        <span style=\"font-family:serif; font-weight:normal\">low</span>\n");
    out.push('\n');
    out.push_str("        </span>\n");
    out.push_str("    </body>\n");
    out.push_str("</html>\n");
    out
}

/// Writes a heatmap-colored HTML view of the reference MSA annotated with letter confidences.
#[track_caller]
pub fn write_letter_conf_html(file_name: &str, ref_msa: &MultiSequence, conf_aln: &MultiSequence) {
    if file_name.is_empty() {
        return;
    }

    let col_count_of = |msa: &MultiSequence| -> uint {
        if msa.seqs.is_empty() {
            return 0;
        }
        if !multi_sequence_is_aligned(msa) {
            die("MSA not aligned");
        }
        multi_sequence_get_col_count(msa)
    };
    let seq_count = conf_aln.seqs.len();
    let col_count = col_count_of(conf_aln);
    if ref_msa.seqs.len() != seq_count || col_count_of(ref_msa) != col_count {
        die("-ref has different number of rows or columns");
    }

    let mut labels = Vec::new();
    let mut max_label_length = 0_usize;
    for seq_index in 0..seq_count {
        let label = conf_aln.seqs[seq_index].label.clone();
        let ref_label = ref_msa.seqs[seq_index].label.clone();
        if label != ref_label {
            die(&format!(
                "-ref labels do not match, seq {} input={} ref={}",
                seq_index + 1,
                label,
                ref_label
            ));
        }
        max_label_length = max_label_length.max(text_to_bytes(label.as_bytes()).len());
        labels.push(label);
    }

    let mut out = html_head();
    let rowlen = 80_u32;
    let block_count = col_count.div_ceil(rowlen);
    for block_index in 0..block_count {
        let block_lo = block_index * rowlen;
        let block_hi = block_lo + rowlen - 1;
        for seq_index in 0..seq_count {
            let label = &labels[seq_index];
            out.push_str("<span class=\"StyleL\">");
            for _k in text_to_bytes(label.as_bytes()).len()..max_label_length {
                out.push_str("&nbsp;");
            }
            out.push_str(&html_text(label));
            out.push_str("</span>&nbsp;&nbsp;");
            let conf_seq = conf_digits(&ref_msa.seqs[seq_index], &conf_aln.seqs[seq_index]);
            let (confs, los, his) = get_conf_ranges_gapped(&conf_seq, col_count);

            let range_count = confs.len();
            assert!(his.len() == range_count);
            assert!(los.len() == range_count);
            for i in 0..range_count {
                let conf = confs[i];
                let lo = los[i];
                let hi = his[i];

                let overlap = get_overlap(block_lo, block_hi, lo, hi);
                if overlap == 0 {
                    continue;
                }

                if i > 0 {
                    assert!(lo == his[i - 1] + 1);
                }
                if conf == b'-' {
                    out.push_str("<span class=\"StyleG\">");
                } else {
                    out.push_str(&format!("<span class=\"Style{}\">", conf as char));
                }

                for pos in lo..=hi {
                    if pos < block_lo || pos > block_hi {
                        continue;
                    }
                    out.push(ref_msa.seqs[seq_index].char_vec[pos as usize]);
                }

                out.push_str("</span>");
            }
            out.push_str("<br />\n");
        }
        out.push_str("<br />\n");
        out.push_str("<br />\n");
    }
    out.push_str(&html_foot());
    write_output_file(file_name, out);
}

/// Implements `cmd_letterconf_html`: loads conf and ref MSAs and writes the HTML view.
#[track_caller]
pub fn cmd_letterconf_html(letterconf_html: &str, ref_file_name: &str, output_file_name: &str) {
    // Keep the confidence symbols (D14) and, like C++ `MSA::FromFASTAFile`,
    // duplicate labels.
    let mut conf_aln = MultiSequence {
        dupe_labels_ok: true,
        ..Default::default()
    };
    multi_sequence_load_mfa_l8(&mut conf_aln, letterconf_html, false);
    // Upstream tests opt(output) here (copy-paste slip); test -ref.
    if ref_file_name.is_empty() {
        die("Must set -ref");
    }
    if output_file_name.is_empty() {
        die("Must set -output");
    }
    let ref_msa = msa_from_fasta_file_preserve_case(ref_file_name);
    write_letter_conf_html(output_file_name, &ref_msa, &conf_aln);
}
