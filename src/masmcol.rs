// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

#[derive(Clone, Debug, Default, PartialEq)]
pub struct MASMCol {
    pub masm: Option<Box<MASM>>,
    pub col_index: uint,
    pub gap_open: f32,
    pub gap_ext: f32,
    pub gap_close: f32,
    pub letter_freq: f32,
    pub gap_open_freq: f32,
    pub gap_ext_freq: f32,
    pub gap_close_freq: f32,
    pub freqs_vec: Vec<Vec<f32>>,
    pub scores_vec: Vec<Vec<f32>>,
} // original: MASMCol (muscle/src/masmcol.h)

/// Return the consensus amino-acid character for a MASM column (lowercase if ambiguous, '-' if gap).
#[track_caller]
pub fn masm_col_get_consensus_aa_char(col: &MASMCol) -> char {
    let masm = col
        .masm
        .as_ref()
        .expect("MASMCol::GetConsensusAAChar, m_MASM is null");
    let fi = masm.aa_feature_idx as usize;
    if fi >= col.freqs_vec.len() {
        myassertfail("FI < SIZE(m_FreqsVec)", "masmcol.cpp", 10);
    }
    let freqs = &col.freqs_vec[fi];
    if freqs.len() != 20 {
        myassertfail("SIZE(Freqs) == 20", "masmcol.cpp", 12);
    }
    let mut max_freq = 0.0_f32;
    let mut sum_freq = 0.0_f32;
    let mut max_letter = 0_usize;
    for letter in 0..20 {
        let freq = freqs[letter];
        if freq > max_freq {
            max_freq = freq;
            max_letter = letter;
        }
        sum_freq += freq;
    }
    if sum_freq < 0.5 {
        return '-';
    }
    // C++ uses the constant g_LetterToCharAmino, not the current alphabet.
    let c = AMINO_ALPHA.as_bytes()[max_letter] as char;
    if max_freq < 0.5 {
        return c.to_ascii_lowercase();
    }
    c
}

/// Compute per-letter log-odds scores for each feature from the column's letter frequencies.
#[track_caller]
pub fn masm_col_set_score_vec(col: &mut MASMCol) {
    let feature_count = col.freqs_vec.len();
    col.scores_vec.clear();
    col.scores_vec.resize(feature_count, Vec::new());
    let mega = MEGA_STATE
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    for feature_idx in 0..feature_count {
        assert!(feature_idx < mega.alpha_sizes.len());
        assert!(feature_idx < mega.log_odds_mx_vec.len());
        let alpha_size = mega.alpha_sizes[feature_idx] as usize;
        let score_mx = &mega.log_odds_mx_vec[feature_idx];
        assert_eq!(score_mx.len(), alpha_size);
        let freqs = &col.freqs_vec[feature_idx];
        assert_eq!(freqs.len(), alpha_size);
        for letter in 0..alpha_size {
            assert_eq!(score_mx[letter].len(), alpha_size);
            let mut total = 0.0_f32;
            for letter2 in 0..alpha_size {
                let freq2 = freqs[letter2];
                total += freq2 * score_mx[letter][letter2];
            }
            col.scores_vec[feature_idx].push(total);
        }
    }
}

/// Return the per-letter score vector for the AA feature.
#[track_caller]
pub fn masm_col_get_aa_scores(col: &MASMCol) -> &[f32] {
    let masm = col
        .masm
        .as_ref()
        .expect("MASMCol::GetAAScores, m_MASM is null");
    let aa_feature_idx = masm.aa_feature_idx as usize;
    if aa_feature_idx >= col.scores_vec.len() {
        myassertfail("AAFeatureIdx < SIZE(m_ScoresVec)", "masmcol.cpp", 66);
    }
    &col.scores_vec[aa_feature_idx]
}

/// C++ `g_LetterToCharAmino[Letter]`: the constant amino table, '?' past it.
pub(crate) fn letter_to_char_amino(letter: usize) -> char {
    b"ACDEFGHIKLMNPQRSTVWY*"
        .get(letter)
        .map_or('?', |&c| c as char)
}

/// Return a human-readable dump of one MASM column for logging.
#[track_caller]
pub fn masm_col_log_me(col: &MASMCol) -> String {
    let mut out = format!("  MSAMCol[{}]", col.col_index);
    let format_g3 = |d: f32| -> String { c_fmt_g(f64::from(d), 3) };
    let feature_count = col.freqs_vec.len();
    let mega = MEGA_STATE
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    if feature_count == 1 {
        let feature_idx = 0_usize;
        assert!(feature_idx < mega.alpha_sizes.len());
        assert!(feature_idx < mega.feature_names.len());
        assert!(feature_idx < col.scores_vec.len());
        let alpha_size = mega.alpha_sizes[feature_idx] as usize;
        let name = &mega.feature_names[feature_idx];
        let scores = &col.scores_vec[feature_idx];
        out.push_str(&format!("  | {name} |"));
        for letter in 0..alpha_size {
            out.push_str(&format!(
                " {}={}",
                letter_to_char_amino(letter),
                format_g3(scores[letter])
            ));
        }
        out.push('\n');
        return out;
    }

    out.push('\n');
    for feature_idx in 0..feature_count {
        assert!(feature_idx < mega.alpha_sizes.len());
        assert!(feature_idx < mega.feature_names.len());
        assert!(feature_idx < col.scores_vec.len());
        let alpha_size = mega.alpha_sizes[feature_idx] as usize;
        let name = &mega.feature_names[feature_idx];
        let scores = &col.scores_vec[feature_idx];
        out.push_str(&format!("  | {} |", c_fmt_s(name, 8, 8)));
        for letter in 0..alpha_size {
            out.push_str(&format!(
                " {}={}",
                letter_to_char_amino(letter),
                format_g3(scores[letter])
            ));
        }
        out.push('\n');
    }
    out
}

/// Write one MASM column (frequencies and scores per feature) to an open text file.
#[track_caller]
pub fn masm_col_to_file(col: &MASMCol, file: &mut TextFile) {
    let feature_count = col.freqs_vec.len();
    assert_eq!(col.scores_vec.len(), feature_count);
    text_file_put_format(file, &format!("col\t{}\n", col.col_index));
    let mega = MEGA_STATE
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    let format_g3 = |d: f32| -> String { c_fmt_g(f64::from(d), 3) };
    for feature_idx in 0..feature_count {
        assert!(feature_idx < mega.alpha_sizes.len());
        let alpha_size = mega.alpha_sizes[feature_idx] as usize;
        text_file_put_format(file, &format!("colfeature\t{feature_idx}\n"));

        let freqs = &col.freqs_vec[feature_idx];
        text_file_put_string(file, "freqs");
        for freq in freqs.iter().take(alpha_size) {
            text_file_put_format(file, &format!("\t{}", format_g3(*freq)));
        }
        text_file_put_char(file, b'\n');

        let scores = &col.scores_vec[feature_idx];
        text_file_put_string(file, "scores");
        for score in scores.iter().take(alpha_size) {
            text_file_put_format(file, &format!("\t{}", format_g3(*score)));
        }
        text_file_put_char(file, b'\n');
    }
}

/// Read one MASM column (frequencies and scores per feature) from an open text file.
#[track_caller]
pub fn masm_col_from_file(col: &mut MASMCol, file: &mut TextFile) {
    let masm = col
        .masm
        .as_ref()
        .expect("MASMCol::FromFile, m_MASM is null");
    let feature_count = masm.feature_count as usize;
    let fields = masm_read_tabbed_line(file, 2);
    if fields[0] != "col" {
        myassertfail("Fields[0] == \"col\"", "masmcol.cpp", 142);
    }
    col.col_index = str_to_uint_l1278(&fields[1], false);
    col.freqs_vec.clear();
    col.scores_vec.clear();
    col.freqs_vec.resize(feature_count, Vec::new());
    col.scores_vec.resize(feature_count, Vec::new());
    for feature_idx in 0..feature_count {
        let fields = masm_read_tabbed_line(file, 2);
        if fields[0] != "colfeature" {
            myassertfail("Fields[0] == \"colfeature\"", "masmcol.cpp", 151);
        }
        if str_to_uint_l1278(&fields[1], false) != feature_idx as uint {
            myassertfail("StrToUint(Fields[1]) == FeatureIdx", "masmcol.cpp", 152);
        }
        assert!(feature_idx < masm.alpha_sizes.len());
        let alpha_size = masm.alpha_sizes[feature_idx] as usize;

        let fields = masm_read_tabbed_line(file, (alpha_size as uint).wrapping_add(1));
        if fields[0] != "freqs" {
            myassertfail("Fields[0] == \"freqs\"", "masmcol.cpp", 158);
        }
        let mut sum_freqs = 0.0_f32;
        for letter in 0..alpha_size {
            let freq = str_to_float_l1204(&fields[letter + 1], false) as f32;
            col.freqs_vec[feature_idx].push(freq);
            sum_freqs += freq;
        }
        // -masm_train writes 3 digits, each up to 0.5% too high. Upstream allows
        // 0.1% and so rejects some of its own files.
        if sum_freqs.is_nan() || f64::from(sum_freqs) >= 1.006 {
            myassertfail("SumFreqs < 1.006", "masmcol.cpp", 166);
        }

        let fields = masm_read_tabbed_line(file, (alpha_size as uint).wrapping_add(1));
        if fields[0] != "scores" {
            myassertfail("Fields[0] == \"scores\"", "masmcol.cpp", 169);
        }
        for letter in 0..alpha_size {
            col.scores_vec[feature_idx].push(str_to_float_l1204(&fields[letter + 1], false) as f32);
        }
    }
}

/// Sum per-feature scores for matching this MASM column against one position of a Mega profile.
#[track_caller]
pub fn masm_col_get_match_score_mega_profile_pos(col: &MASMCol, prof_pos: &[byte]) -> f32 {
    let masm = col
        .masm
        .as_ref()
        .expect("MASMCol::GetMatchScore_MegaProfilePos, m_MASM is null");
    let feature_count = prof_pos.len();
    assert_eq!(feature_count, masm.feature_count as usize);
    assert_eq!(col.scores_vec.len(), feature_count);
    let mut total = 0.0_f32;
    for (feature_idx, letter) in prof_pos.iter().enumerate() {
        total += col.scores_vec[feature_idx][*letter as usize];
    }
    total
}

/// Read one line like C++ `ReadLineStdioFile(FILE *, string &)`: `\r` is
/// skipped, and a last line without `\n` still counts. `None` at end of file.
pub(crate) fn masm_read_line(file: &mut TextFile) -> Option<String> {
    let mut line = Vec::new();
    loop {
        match text_file_get_char(file) {
            None => {
                if line.is_empty() {
                    return None;
                }
                break;
            }
            Some(b'\r') => {}
            Some(b'\n') => break,
            Some(c) => line.push(c),
        }
    }
    Some(bytes_to_text(&line).into_owned())
}

/// C++ `ReadTabbedLine`: read one line and split it on tabs; die unless it
/// has exactly `field_count` fields (`uint::MAX` = any number).
#[track_caller]
pub(crate) fn masm_read_tabbed_line(file: &mut TextFile, field_count: uint) -> Vec<String> {
    let line = masm_read_line(file).unwrap_or_else(|| die("Unxpected end-of-file in tabbed text"));
    let fields = split(&line, '\t');
    let n = fields.len() as uint;
    if field_count != uint::MAX && n != field_count {
        log("\n");
        log(&format!("Line='{line}'\n"));
        die(&format!("Expected {field_count} tabbed fields, got {n}"));
    }
    fields
}
