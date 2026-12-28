// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Map a feature letter index to a display character: the amino letter for
/// the AA feature, A-Z then a-z otherwise. Upstream indexes the AA feature
/// with `g_CharToLetterAmino` (a char-to-letter table, so every residue
/// became 0xFF) and maps letters 26..51 to `'a' + Letter`; muscle-rs uses
/// the letter-to-char table and `'a' + Letter - 26` (D132).
#[track_caller]
pub fn get_feature_char(is_aa: bool, letter: uint) -> byte {
    if is_aa {
        return letter_to_char_amino(letter as usize) as byte;
    }
    if letter < 26 {
        b'A' + letter as byte
    } else if letter < 26 * 2 {
        b'a' + (letter - 26) as byte
    } else {
        myassertfail("false", "mega_msas.cpp", 11)
    }
}

/// Command implementation: write a per-feature FASTA MSA for every Mega feature.
/// `load_input` reads FASTA unless `mega` is set or the name ends in `.mega`,
/// so a FASTA argument dies with "No features in FILE".
#[track_caller]
pub fn cmd_mega_msas(
    input_file_name: &str,
    mega: bool,
    fasta_file_name: Option<&str>,
    output_prefix: &str,
) -> Vec<(String, Vec<byte>)> {
    let fasta_file_name =
        fasta_file_name.unwrap_or_else(|| myassertfail("optset_input", "mega_msas.cpp", 17));
    let aln = msa_from_fasta_file_preserve_case(fasta_file_name);
    let _input_seqs = load_input(input_file_name, mega);
    mega_msas_from_aln(&aln, input_file_name, output_prefix)
}

/// Writes the per-feature MSAs for `aln` from the loaded Mega profiles;
/// `mega_name` names the Mega input in the "No features" message.
#[track_caller]
pub fn mega_msas_from_aln(
    aln: &MultiSequence,
    mega_name: &str,
    output_prefix: &str,
) -> Vec<(String, Vec<byte>)> {
    let seq_count = aln.seqs.len() as uint;
    let col_count = multi_sequence_get_col_count(aln);
    let feature_count = MEGA_STATE
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner)
        .feature_count;
    if feature_count == 0 {
        die(&format!("No features in {mega_name}"));
    }

    let mut outputs = Vec::new();
    for feature_idx in 0..feature_count {
        let feature_name = mega_get_feature_name(feature_idx);
        let is_aa = feature_name == "AA";
        let output_file_name = format!("{output_prefix}{feature_name}");

        let mut out = Vec::new();
        for seq_idx in 0..seq_count {
            let row = sequence_get_seq_as_string(&aln.seqs[seq_idx as usize]);
            let label = msa_get_seq_label(aln, seq_idx);
            let profile = mega_get_profile_by_label(&label);
            let mut pos = 0_usize;
            let mut feature_row = Vec::new();
            for c in row.chars().take(col_count as usize) {
                if c == '-' || c == '.' {
                    feature_row.push(c as byte);
                } else {
                    // Upstream reads past the profile here (heap overflow).
                    if pos >= profile.len() {
                        die(&format!(
                            "Sequence >{label} has more residues than its Mega profile ({})",
                            profile.len()
                        ));
                    }
                    if profile[pos].len() != feature_count as usize {
                        myassertfail("SIZE(Profile[Pos]) == FeatureCount", "mega_msas.cpp", 55);
                    }
                    let feature_letter = profile[pos][feature_idx as usize] as uint;
                    feature_row.push(get_feature_char(is_aa, feature_letter));
                    pos += 1;
                }
            }

            out.push(b'>');
            out.extend_from_slice(label.as_bytes());
            out.push(b'\n');
            let rowlen = 80;
            let block_count = feature_row.len().div_ceil(rowlen);
            for block_index in 0..block_count {
                let from = block_index * rowlen;
                let mut to = from + rowlen;
                if to >= feature_row.len() {
                    to = feature_row.len();
                }
                out.extend_from_slice(&feature_row[from..to]);
                out.push(b'\n');
            }
        }

        write_output_file(&output_file_name, &out);
        outputs.push((output_file_name, out));
    }
    outputs
}
