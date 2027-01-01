// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Encodes a confidence value (0.0..=1.0) as a single decimal digit, or `+` for 1.0.
pub fn conf_to_char1(conf: f64) -> char {
    // C++ asserta (myassertfail): NaN, e.g. from a one-row MSA, fails it.
    if !(0.0..=1.0).contains(&conf) {
        myassertfail("Conf >= 0 && Conf <= 1", "addconfseq.cpp", 7);
    }
    let tenth = (conf * 10.0 + 1e-7) as uint;
    assert!(tenth <= 10);
    if tenth == 10 {
        '+'
    } else {
        char::from(b'0' + tenth as byte)
    }
}

/// Encodes the hundredths digit of a confidence value, or `+` for 1.0.
pub fn conf_to_char2(conf: f64) -> char {
    // C++ asserta (myassertfail): NaN, e.g. from a one-row MSA, fails it.
    if !(0.0..=1.0).contains(&conf) {
        myassertfail("Conf >= 0 && Conf <= 1", "addconfseq.cpp", 17);
    }
    let h = (conf * 100.0 + 1e-6) as uint;
    assert!(h <= 100);
    if h == 100 {
        '+'
    } else {
        char::from(b'0' + (h % 10) as byte)
    }
}

/// Maps a confidence value to one of 11 symbolic glyphs from `___.,/:=@*^`.
pub fn conf_to_char_1(conf: f64) -> char {
    // C++ asserta (myassertfail): NaN, e.g. from a one-row MSA, fails it.
    if !(0.0..=1.0).contains(&conf) {
        myassertfail("Conf >= 0 && Conf <= 1", "addconfseq.cpp", 27);
    }
    let tenth = (conf * 10.0 + 1e-7) as usize;
    assert!(tenth <= 10);
    char::from(b"___.,/:=@*^"[tenth])
}

/// Builds a FASTA record encoding per-column confidences using the chosen encoding (`dec`).
#[track_caller]
pub fn do1(confidences: &[f64], conf_label: &str, dec: i32) -> String {
    let mut conf_seq = String::new();
    for conf in confidences {
        let c = match dec {
            -1 => conf_to_char_1(*conf),
            1 => conf_to_char1(*conf),
            2 => conf_to_char2(*conf),
            _ => panic!("invalid confidence decimal mode {dec}"),
        };
        conf_seq.push(c);
    }
    format!(">{conf_label}\n{conf_seq}\n")
}

/// Returns `label`, or the first of `label dupelabel1`, `label dupelabel2` ...
/// that is not in `labels`. Duplicates in FASTA files are renamed in the same way.
fn unused_label(label: &str, labels: &[String]) -> String {
    let mut new_label = label.to_string();
    let mut i = 0;
    while labels.contains(&new_label) {
        i += 1;
        new_label = format!("{label} dupelabel{i}");
    }
    new_label
}

/// `addconfseq` subcommand: emits each MSA in the ensemble with confidence pseudo-sequences prepended.
#[track_caller]
pub fn cmd_addconfseq(
    input_file_name: &str,
    output_file_name: &str,
    ref_file_name: Option<&str>,
    conf_label: Option<&str>,
    confseq1: bool,
) -> String {
    let conf_label = conf_label.unwrap_or("_conf_");

    let mut ref_msa = ref_file_name.map(msa_from_fasta_file_preserve_case);

    let mut e = Ensemble::default();
    ensemble_from_file(&mut e, input_file_name);
    if let Some(ref mut ref_msa) = ref_msa {
        ensemble_sort_msa(&e, ref_msa);
    }

    // Upstream writes the same label twice if the input already has it.
    let new_labels = [conf_label.to_string(), format!("{conf_label}2")]
        .map(|label| (unused_label(&label, &e.labels0), label));
    for (new_label, label) in &new_labels[..if confseq1 { 1 } else { 2 }] {
        if new_label != label {
            warning(&format!(
                "Input already has a sequence >{label}, confidences are written as >{new_label}"
            ));
        }
    }
    let [(conf_label, _), (conf_label2, _)] = &new_labels;

    let msa_count = e.msas.len() as uint;
    let seq_count = ensemble_get_seq_count(&e);
    let mut out = String::new();
    for msa_index in 0..msa_count {
        let msa_name = ensemble_get_msa_name(&e, msa_index);
        out.push('<');
        out.push_str(msa_name);
        out.push('\n');
        let m = ensemble_get_msa(&e, msa_index);

        let col_count = multi_sequence_get_col_count(m);
        let msa_seq_count = m.seqs.len() as uint;
        assert_eq!(msa_seq_count, seq_count);

        let confidences = (0..col_count)
            .map(|col_index| ensemble_get_conf_msa_col(&e, msa_index, col_index))
            .collect::<Vec<_>>();
        if confseq1 {
            out.push_str(&do1(&confidences, conf_label, -1));
        } else {
            out.push_str(&do1(&confidences, conf_label, 1));
            out.push_str(&do1(&confidences, conf_label2, 2));
        }

        for seq_index in 0..seq_count {
            let seq = &m.seqs[seq_index as usize];
            out.push('>');
            out.push_str(&seq.label);
            out.push('\n');
            for col in 0..col_count {
                out.push(seq.char_vec[col as usize]);
            }
            out.push('\n');
        }
    }

    if !output_file_name.is_empty() {
        write_output_file(output_file_name, &out);
    }
    out
}
