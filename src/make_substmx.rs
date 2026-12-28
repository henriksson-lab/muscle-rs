// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct MakeSubstMxState {
    pub aln_count: uint,
    pub pct_id_counts: Vec<uint>,
    pub letter_counts: Vec<uint64>,
    pub total_letters: uint64,
    pub letter_pair_counts: Vec<Vec<uint64>>,
    pub total_pairs: uint64,
    pub min_pct_id: uint,
    pub max_pct_id: uint,
}

pub static MAKE_SUBST_MX_STATE: std::sync::Mutex<MakeSubstMxState> =
    std::sync::Mutex::new(MakeSubstMxState {
        aln_count: 0,
        pct_id_counts: Vec::new(),
        letter_counts: Vec::new(),
        total_letters: 0,
        letter_pair_counts: Vec::new(),
        total_pairs: 0,
        min_pct_id: 0,
        max_pct_id: 100,
    });

/// Rows are shared: a copy per pair took gigabytes for a few MB of input.
pub static MAKE_SUBST_MX_LABEL_PAIR_TO_ROWS: std::sync::Mutex<
    std::collections::BTreeMap<
        (String, String),
        (std::sync::Arc<str>, std::sync::Arc<str>),
    >,
> = std::sync::Mutex::new(std::collections::BTreeMap::new());

/// The rows of `msa` reduced to its aligned letters: insert columns (lower-case
/// letters only) are dropped, and all that is not an upper-case letter is `-`.
///
/// Upstream (`DeleteNotUpper`) removes '.' and lower-case letters from each row
/// on its own, which shifts the rows against each other.
pub fn upper_case_rows(msa: &MultiSequence) -> Vec<String> {
    let mut rows = vec![String::new(); msa.seqs.len()];
    let col_count = msa.seqs.first().map_or(0, |seq| seq.char_vec.len());
    for col in 0..col_count {
        let letters = || msa.seqs.iter().map(|seq| seq.char_vec[col]);
        let is_insert = letters().any(|c| c.is_ascii_lowercase())
            && !letters().any(|c| c.is_ascii_uppercase());
        if is_insert {
            continue;
        }
        for (row, c) in rows.iter_mut().zip(letters()) {
            row.push(if c.is_ascii_uppercase() { c } else { '-' });
        }
    }
    rows
}

/// Accumulate global letter and pair counts for one residue pair.
pub fn add_pair(a: char, b: char) {
    if a == '-' || b == 'b' {
        return;
    }
    let letter = |c: char| -> uint {
        match c {
            'A' | 'a' => 0,
            'C' | 'c' => 1,
            'D' | 'd' => 2,
            'E' | 'e' => 3,
            'F' | 'f' => 4,
            'G' | 'g' => 5,
            'H' | 'h' => 6,
            'I' | 'i' => 7,
            'K' | 'k' => 8,
            'L' | 'l' => 9,
            'M' | 'm' => 10,
            'N' | 'n' => 11,
            'P' | 'p' => 12,
            'Q' | 'q' => 13,
            'R' | 'r' => 14,
            'S' | 's' => 15,
            'T' | 't' => 16,
            'V' | 'v' => 17,
            'W' | 'w' => 18,
            'Y' | 'y' => 19,
            _ => uint::MAX,
        }
    };
    let lettera = letter(a);
    let letterb = letter(b);
    if lettera >= 20 || letterb >= 20 {
        return;
    }

    let mut state = MAKE_SUBST_MX_STATE
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    state.total_letters += 2;
    state.letter_counts[lettera as usize] += 1;
    state.letter_counts[letterb as usize] += 1;

    state.total_pairs += 2;
    state.letter_pair_counts[lettera as usize][letterb as usize] += 1;
    state.letter_pair_counts[letterb as usize][lettera as usize] += 1;
}

/// Update global counts from a pair of aligned rows, gated by the percent-identity filter.
pub fn add_rows(a: &str, b: &str) {
    let col_count = a.len();
    assert_eq!(b.len(), col_count);
    let a_bytes = a.as_bytes();
    let b_bytes = b.as_bytes();
    let mut n = 0;
    let mut big_n = 0;
    for col in 0..col_count {
        let ac = char::from(a_bytes[col]);
        let bc = char::from(b_bytes[col]);
        // Upstream also calls AddPair here, before the identity filter, so
        // excluded pairs are counted too.
        if ac.is_ascii_uppercase() || bc.is_ascii_uppercase() {
            big_n += 1;
            if ac == bc {
                n += 1;
            }
        }
    }
    if big_n == 0 {
        return;
    }

    let (min_pct_id, max_pct_id) = {
        let mut state = MAKE_SUBST_MX_STATE
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        state.aln_count += 1;
        (state.min_pct_id, state.max_pct_id)
    };
    let pct_id = (n * 100) / big_n;
    assert!(pct_id <= 100);
    if pct_id < min_pct_id || pct_id > max_pct_id {
        return;
    }
    {
        let mut state = MAKE_SUBST_MX_STATE
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        state.pct_id_counts[pct_id as usize] += 1;
    }

    for col in 0..col_count {
        add_pair(char::from(a_bytes[col]), char::from(b_bytes[col]));
    }
}

/// Command implementation: build an amino-acid substitution matrix from a set of MSAs.
#[track_caller]
pub fn cmd_make_substmx(
    input_file_name: &str,
    output_file_name: &str,
    label: Option<&str>,
    min_pct_id: Option<uint>,
    max_pct_id: Option<uint>,
) -> String {
    let (min_pct_id, max_pct_id) = if let Some(min_pct_id) = min_pct_id {
        // C++ reads opt(maxpctid) only with -minpctid.
        set_cmd_opt_used("maxpctid");
        (
            min_pct_id,
            max_pct_id.unwrap_or_else(|| myassertfail("optset_maxpctid", "make_substmx.cpp", 88)),
        )
    } else {
        (0, 100)
    };
    {
        let mut state = MAKE_SUBST_MX_STATE
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        *state = MakeSubstMxState {
            aln_count: 0,
            pct_id_counts: vec![0; 101],
            letter_counts: vec![0; 20],
            total_letters: 0,
            letter_pair_counts: vec![vec![0; 20]; 20],
            total_pairs: 0,
            min_pct_id,
            max_pct_id,
        };
        if state.min_pct_id > state.max_pct_id {
            myassertfail("g_MinPctId <= g_MaxPctId", "make_substmx.cpp", 91);
        }
    }

    let mx_name = label.unwrap_or("MX");
    let msa_file_names = read_strings_from_file(input_file_name);
    {
        let mut label_pair_to_rows = MAKE_SUBST_MX_LABEL_PAIR_TO_ROWS
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        label_pair_to_rows.clear();
    }
    let msa_count = msa_file_names.len();
    for (msa_index, file_name) in msa_file_names.iter().enumerate() {
        let _ = progress_step(
            msa_index as uint,
            msa_count as uint,
            &format!("Reading MSA {file_name}"),
        );
        // C++ MultiSequence::LoadMFA: case kept, duplicate labels renamed.
        let mut msa = MultiSequence::default();
        multi_sequence_load_mfa_l8(&mut msa, file_name, false);
        let seq_count = msa.seqs.len();
        if !multi_sequence_is_aligned(&msa) {
            myassertfail("IsAligned()", "multisequence.cpp", 144);
        }
        let col_count = multi_sequence_get_col_count(&msa) as usize;
        let rows: Vec<std::sync::Arc<str>> =
            upper_case_rows(&msa).into_iter().map(Into::into).collect();
        for i in 0..seq_count {
            let label_i = msa.seqs[i].label.clone();
            let row_i = rows[i].clone();
            for j in 0..i {
                let label_j = msa.seqs[j].label.clone();
                let row_j = rows[j].clone();
                // Upstream takes (a, b) and (b, a) for different pairs, so the
                // sequence order in the files changed the matrix.
                let (key, row_i, row_j) = if label_i <= label_j {
                    ((label_i.clone(), label_j), row_i.clone(), row_j)
                } else {
                    ((label_j, label_i.clone()), row_j, row_i.clone())
                };
                let mut label_pair_to_rows = MAKE_SUBST_MX_LABEL_PAIR_TO_ROWS
                    .lock()
                    .unwrap_or_else(std::sync::PoisonError::into_inner);
                if let Some((curr_row_i, _curr_row_j)) = label_pair_to_rows.get(&key) {
                    // Keep the longest alignment of the pair. Upstream compares
                    // with the full column count of the file, inserts included.
                    if curr_row_i.len() < row_i.len() {
                        label_pair_to_rows.insert(key, (row_i, row_j));
                    }
                } else {
                    label_pair_to_rows.insert(key, (row_i, row_j));
                }
            }
        }
    }

    let label_pair_to_rows = MAKE_SUBST_MX_LABEL_PAIR_TO_ROWS
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    let aln_count = label_pair_to_rows.len();
    for (counter, (_label_pair, rows)) in label_pair_to_rows.iter().enumerate() {
        let _ = progress_step(counter as uint, aln_count as uint, "Counting letters");
        add_rows(&rows.0, &rows.1);
    }
    drop(label_pair_to_rows);

    let state = MAKE_SUBST_MX_STATE
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner);
    if state.total_letters == 0 && (min_pct_id, max_pct_id) != (0, 100) {
        die(&format!(
            "No sequence pairs with identity {min_pct_id}% to {max_pct_id}%"
        ));
    }
    let mut log = String::new();
    let mut freqs = vec![0.0_f64; 20];
    let mut sum = 0.0_f64;
    for i in 0..20 {
        let c = AMINO_ALPHA.as_bytes()[i] as char;
        let n = state.letter_counts[i];
        let freq = n as f64 / state.total_letters as f64;
        freqs[i] = freq;
        sum += freq;
        log.push_str(&format!("{c}  {:>8}  {n}\n", c_fmt_f(freq, 6)));
    }
    log.push_str(&format!("Sum = {:>8}\n", c_fmt_f(sum, 6)));
    if !myfeq(sum, 1.0) {
        crate::log(&log);
        myassertfail("feq(Sum, 1.0)", "make_substmx.cpp", 170);
    }
    log.push_str("\n\n");

    for i in 0..20 {
        let ci = AMINO_ALPHA.as_bytes()[i] as char;
        log.push_str(&format!("{ci}:  "));
        for j in 0..20 {
            let cj = AMINO_ALPHA.as_bytes()[j] as char;
            log.push_str(&format!("  {cj}={:10}", state.letter_pair_counts[i][j]));
        }
        log.push('\n');
    }

    log.push_str("\nPctId distribution\n");
    let format_g4 = |d: f64| -> String { c_fmt_g(d, 4) };
    for pct_id in (0..=100).rev() {
        let n = state.pct_id_counts[pct_id];
        let freq = f64::from(n) / f64::from(state.aln_count);
        log.push_str(&format!("{pct_id}\t{n}\t{}\n", format_g4(freq)));
    }

    log.push_str("\nPair frequencies\n ");
    for i in 0..20 {
        let ci = AMINO_ALPHA.as_bytes()[i] as char;
        log.push_str(&format!("{ci:>10}"));
    }
    log.push('\n');
    for i in 0..20 {
        let ci = AMINO_ALPHA.as_bytes()[i] as char;
        log.push(ci);
        for j in 0..=i {
            // C++ logs the value stored in a float matrix (PairFreqMx).
            let freq_ij = f64::from(
                (state.letter_pair_counts[i][j] as f64 / state.total_pairs as f64) as f32,
            );
            log.push_str(&format!("{freq_ij:10.5}"));
        }
        log.push('\n');
    }

    log.push_str("\nScore matrix\n ");
    for i in 0..20 {
        let ci = AMINO_ALPHA.as_bytes()[i] as char;
        log.push_str(&format!("{ci:>10}"));
    }
    log.push('\n');
    for i in 0..20 {
        let ci = AMINO_ALPHA.as_bytes()[i] as char;
        log.push(ci);
        for j in 0..=i {
            let freq_ij = state.letter_pair_counts[i][j] as f64 / state.total_pairs as f64;
            let score = (freq_ij / (freqs[i] * freqs[j])).log2();
            log.push_str(&format!("{:>10}", c_fmt_f(score, 6)));
        }
        log.push('\n');
    }

    if !output_file_name.is_empty() {
        let mut out = String::new();
        out.push_str(mx_name);
        for i in 0..20 {
            let ci = AMINO_ALPHA.as_bytes()[i] as char;
            out.push('\t');
            out.push(ci);
        }
        out.push('\n');
        for i in 0..20 {
            let ci = AMINO_ALPHA.as_bytes()[i] as char;
            out.push(ci);
            for j in 0..20 {
                let freq_ij =
                    state.letter_pair_counts[i][j] as f64 / state.total_pairs as f64;
                let score = (freq_ij / (freqs[i] * freqs[j])).log2();
                out.push_str(&format!("\t{}", c_fmt_f(score, 3)));
            }
            out.push('\n');
        }
        write_output_file(output_file_name, out);
    }
    crate::log(&log);
    log
}
