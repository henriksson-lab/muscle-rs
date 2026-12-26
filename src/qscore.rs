// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// O(NL) computation of PREFAB Q score and Balibase TC score. Each reference
/// column is annotated with the test column where the same letter appears; a
/// pair of identical column indices in the same ref column means a correctly
/// aligned pair. Returns `(Q, TC)`.
#[track_caller]
pub fn cmd_qscore(test_file_name: &str, ref_file_name: &str, by_sequence: bool) -> (f64, f64) {
    cmd_qscore_with_options(test_file_name, ref_file_name, by_sequence, false)
}

fn is_gap_char(c: char) -> bool {
    c == '-' || c == '.'
}

/// C++ `MSA::GetUngappedSeqStr`: gaps removed, letters upper-cased.
fn ungapped_seq_str(seq: &Sequence) -> String {
    seq.char_vec
        .iter()
        .filter(|c| !is_gap_char(**c))
        .map(|c| c.to_ascii_uppercase())
        .collect()
}

/// C++ `MSA::GetChar`, which dies on an out-of-range index.
fn get_char(msa: &MultiSequence, seq_index: uint, col: uint) -> char {
    let seq_count = msa.seqs.len() as uint;
    let col_count = multi_sequence_get_col_count(msa);
    if seq_index >= seq_count || col >= col_count {
        die(&format!(
            "MSA::GetChar({seq_index}/{seq_count},{col}/{col_count})"
        ));
    }
    msa.seqs[seq_index as usize].char_vec[col as usize]
}

/// `cmd_qscore` with C++ `opt(verbose)`: when set, a per-column table and
/// totals are written to the log (qscore.cpp).
#[track_caller]
pub fn cmd_qscore_with_options(
    test_file_name: &str,
    ref_file_name: &str,
    by_sequence: bool,
    verbose: bool,
) -> (f64, f64) {
    // C++ loads the test MSA with the default g_FASTA_Upper=true and the
    // reference with case preserved.
    let msa_test = msa_from_fasta_file_l95(test_file_name);
    let msa_ref = msa_from_fasta_file_preserve_case(ref_file_name);

    if verbose {
        log("RefCol  RefAln  NonGapped  TestAll  CorrCols  Ref\n");
        log("------  ------  ---------  -------  --------  ---\n");
    }

    let ref_seq_count = msa_ref.seqs.len() as uint;
    let test_seq_count = msa_test.seqs.len() as uint;
    let ref_col_count = multi_sequence_get_col_count(&msa_ref);
    let test_col_count = multi_sequence_get_col_count(&msa_test);

    let mut ref_seq_name_to_index = std::collections::BTreeMap::new();
    let mut ref_seq_to_index = std::collections::BTreeMap::new();
    let mut ref_to_test_seq_index = vec![uint::MAX; ref_seq_count as usize];
    for ref_seq_index in 0..ref_seq_count {
        let ref_seq = &msa_ref.seqs[ref_seq_index as usize];
        ref_seq_name_to_index.insert(ref_seq.label.clone(), ref_seq_index);
        ref_seq_to_index.insert(ungapped_seq_str(ref_seq), ref_seq_index);
    }

    let mut found_count = 0;
    for test_seq_index in 0..test_seq_count {
        let test_seq = &msa_test.seqs[test_seq_index as usize];
        let found = if by_sequence {
            ref_seq_to_index.get(&ungapped_seq_str(test_seq))
        } else {
            ref_seq_name_to_index.get(&test_seq.label)
        };
        if let Some(ref_seq_index) = found {
            ref_to_test_seq_index[*ref_seq_index as usize] = test_seq_index;
            found_count += 1;
        }
    }
    let what = if by_sequence { "seqs" } else { "labels" };
    if found_count < 2 {
        die(&format!("{found_count} ref {what} found in test MSA"));
    }
    if found_count < ref_seq_count {
        warning(&format!(
            "{found_count} / {ref_seq_count} ref {what} found in test MSA"
        ));
    }

    // C++ sizes this by TestSeqCount and indexes it by test seq index.
    let mut test_col_index = vec![0; test_seq_count as usize];
    let mut test_col_index_count = vec![0; test_col_count as usize + 1];
    let mut test_col_indexes = Vec::new();

    let mut ref_aligned_col_count = 0;
    let mut correct_col_count = 0;
    let mut seq_diff_count = 0;
    let mut correct_pair_count: uint64 = 0;
    let mut ref_aligned_pair_count: uint64 = 0;
    if verbose {
        log("RefCol  RefAln  NonGapped  TestAll  CorrCols  Ref\n");
        log("------  ------  ---------  -------  --------  ---\n");
    }

    for ref_col_index in 0..ref_col_count {
        test_col_indexes.clear();
        test_col_indexes.reserve(ref_seq_count as usize);

        let mut non_gapped_count: uint = 0;
        let mut first_test_col_index = uint::MAX;
        let mut ref_col_is_aligned = false;
        let mut test_col_all_correct = true;
        let mut test_all_aligned = true;
        for ref_seq_index in 0..ref_seq_count {
            let test_seq_index = ref_to_test_seq_index[ref_seq_index as usize];
            if test_seq_index == uint::MAX {
                continue;
            }

            let c_ref = msa_ref.seqs[ref_seq_index as usize].char_vec[ref_col_index as usize];
            if !is_gap_char(c_ref) {
                let mut col = test_col_index[test_seq_index as usize];
                let mut c_test;
                loop {
                    c_test = get_char(&msa_test, test_seq_index, col);
                    col += 1;
                    if !is_gap_char(c_test) {
                        break;
                    }
                }
                if !c_ref.eq_ignore_ascii_case(&c_test) {
                    seq_diff_count += 1;
                    warning(&format!(
                        "Test seq {} ({}) differs from ref seq {} ({}), ref col {}={}, test={}",
                        test_seq_index,
                        msa_test.seqs[test_seq_index as usize].label,
                        ref_seq_index,
                        msa_ref.seqs[ref_seq_index as usize].label,
                        ref_col_index,
                        c_ref,
                        c_test
                    ));
                }
                if c_ref.is_ascii_alphabetic() && c_ref.is_ascii_uppercase() {
                    ref_col_is_aligned = true;
                    non_gapped_count += 1;
                    if c_test.is_ascii_uppercase() {
                        test_col_indexes.push(col);
                        test_col_index_count[col as usize] += 1;
                        if first_test_col_index == uint::MAX {
                            first_test_col_index = col;
                        } else if first_test_col_index != col {
                            test_col_all_correct = false;
                        }
                    } else {
                        test_all_aligned = false;
                    }
                } else if ref_col_is_aligned {
                    log("\n");
                    log("Ref col: ");
                    let col_str: String = msa_ref
                        .seqs
                        .iter()
                        .map(|seq| seq.char_vec[ref_col_index as usize])
                        .collect();
                    log(&col_str);
                    log("\n");
                    die(&format!(
                        "Ref col {ref_col_index} has both upper- and lower-case letters"
                    ));
                }
                test_col_index[test_seq_index as usize] = col;
            }
        }

        if ref_col_is_aligned && non_gapped_count > 1 {
            ref_aligned_col_count += 1;
            if test_col_all_correct && test_all_aligned {
                correct_col_count += 1;
            }
        }

        let mut col_pair_count: uint = 0;
        for col in &test_col_indexes {
            let count: uint = test_col_index_count[*col as usize];
            if count > 0 {
                col_pair_count = col_pair_count.wrapping_add(count * (count - 1) / 2);
            }
            test_col_index_count[*col as usize] = 0;
        }

        correct_pair_count += col_pair_count as uint64;
        if non_gapped_count > 0 {
            ref_aligned_pair_count += (non_gapped_count * (non_gapped_count - 1) / 2) as uint64;
        }

        if verbose {
            let mut line = format!(
                "{:6}  {:>6}  {:9}  {:>7}  {:8}  ",
                ref_col_index,
                if ref_col_is_aligned { 'T' } else { 'F' },
                non_gapped_count,
                if test_col_all_correct { 'T' } else { 'F' },
                correct_col_count
            );
            for ref_seq_index in 0..ref_seq_count {
                if ref_to_test_seq_index[ref_seq_index as usize] == uint::MAX {
                    continue;
                }
                line.push(msa_ref.seqs[ref_seq_index as usize].char_vec[ref_col_index as usize]);
            }
            line.push('\n');
            log(&line);
        }
    }

    let q = if ref_aligned_pair_count == 0 {
        0.0
    } else {
        correct_pair_count as f64 / ref_aligned_pair_count as f64
    };

    let tc = if ref_aligned_col_count == 0 {
        warning(&format!(
            "reference alignment {ref_file_name} has no aligned (upper-case) columns\n"
        ));
        0.0
    } else {
        correct_col_count as f64 / ref_aligned_col_count as f64
    };

    if verbose {
        log("        ------                      --------\n");
        log(&format!(
            "{:6.6}  {:6}  {:9.9}  {:7.7}  {:8}\n",
            "", ref_aligned_col_count, "", "", correct_col_count
        ));
        log("\n");
        // C++ passes uint64 values to %u: the low 32 bits are printed.
        log(&format!(
            "CorrectPairCount     {}\n",
            correct_pair_count as u32
        ));
        log(&format!(
            "RefAlignedPairCount  {}\n",
            ref_aligned_pair_count as u32
        ));
        log(&format!("CorrectColCount      {correct_col_count}\n"));
        log(&format!("RefAlignedColCount   {ref_aligned_col_count}\n"));
        log(&format!("Q                    {q:.4}\n"));
        log(&format!("TC                   {tc:.4}\n"));
    }

    if seq_diff_count > 0 {
        warning(&format!("{seq_diff_count} seq diffs ignored"));
    }
    (q, tc)
}
