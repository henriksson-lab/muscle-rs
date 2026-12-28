// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

fn format_eadistmx_g4(d: f32) -> String {
    c_fmt_g(f64::from(d), 4)
}

/// Compute the full EA-distance matrix for all sequence pairs (via `align_pair`); also returns labeled TSV rows.
#[track_caller]
pub fn calc_ea_dist_mx<FAlignPair>(
    sequences: &MultiSequence,
    mut sparse_post_vec: Option<&mut Vec<MySparseMx>>,
    align_pair: FAlignPair,
) -> (Vec<Vec<f32>>, String)
where
    FAlignPair: Fn(&str, &str, &mut String) -> (f32, Option<MySparseMx>) + Sync,
{
    let seq_count = sequences.seqs.len() as uint;
    // Dies above 92682 seqs: check before the n^2 matrix and the pair
    // vectors are allocated.
    let pair_count2 = pair_count_of(seq_count as usize);
    let mut dist_mx = vec![vec![0.0; seq_count as usize]; seq_count as usize];
    for i in 0..seq_count {
        dist_mx[i as usize][i as usize] = 1.0;
    }
    if let Some(vec) = sparse_post_vec.as_ref() {
        assert!(vec.is_empty());
    }

    let (seq_indexes1, seq_indexes2) = get_all_pairs_l3(seq_count);
    let pair_count = seq_indexes1.len() as uint;
    assert_eq!(seq_indexes2.len() as uint, pair_count);
    assert_eq!(pair_count, pair_count2);
    // The progress shows the mean over the pairs that are done.
    let label = |indexes: &[uint], i: usize| &sequences.seqs[indexes[i] as usize].label;
    let done = std::sync::Mutex::new((0_u32, 0.0_f32));
    let results = par_map(
        pair_count as usize,
        get_requested_thread_count() as usize,
        |pair_index| {
            let (n, sum_ea) = *done.lock().unwrap();
            let mean_ea = if n == 0 { 0.0 } else { sum_ea / n as f32 };
            let _ = progress_step(
                pair_index as uint,
                pair_count,
                &format!(
                    "{seq_count} consensus seqs, mean EE {}",
                    c_fmt_g(1.0 - f64::from(mean_ea), 2)
                ),
            );
        },
        |i| {
            let mut path = String::new();
            let result = align_pair(label(&seq_indexes1, i), label(&seq_indexes2, i), &mut path);
            let mut done = done.lock().unwrap();
            done.0 += 1;
            done.1 += result.0;
            result
        },
    );

    let mut rows = String::new();
    for (i, (ea, sparse_post)) in results.into_iter().enumerate() {
        if let Some(vec) = sparse_post_vec.as_deref_mut() {
            vec.push(sparse_post.expect("CalcEADistMx sparse post expected"));
        }
        let (seq_index1, seq_index2) = (seq_indexes1[i] as usize, seq_indexes2[i] as usize);
        dist_mx[seq_index1][seq_index2] = ea;
        dist_mx[seq_index2][seq_index1] = ea;
        rows.push_str(&format!(
            "{}\t{}\t{}\n",
            label(&seq_indexes1, i),
            label(&seq_indexes2, i),
            format_eadistmx_g4(ea)
        ));
    }
    (dist_mx, rows)
}

/// C++-literal test sidecar for `CalcEADistMx`.
///
/// The normal Rust helper preserves `GetAllPairs` order. This helper replays an
/// explicit OpenMP-visible pair completion order for progress, row writes,
/// matrix commits, and sparse-posterior append order.
#[track_caller]
pub fn calc_ea_dist_mx_cpp_literal_with_pair_schedule<FAlignPair>(
    sequences: &MultiSequence,
    mut sparse_post_vec: Option<&mut Vec<MySparseMx>>,
    write_rows: bool,
    pair_schedule: &[uint],
    align_pair: FAlignPair,
) -> (Vec<Vec<f32>>, String)
where
    FAlignPair: Fn(&str, &str, &mut String) -> (f32, Option<MySparseMx>) + Sync,
{
    let seq_count = sequences.seqs.len() as uint;
    // Dies above 92682 seqs: check before the n^2 matrix and the pair
    // vectors are allocated.
    let pair_count2 = pair_count_of(seq_count as usize);
    let mut dist_mx = vec![vec![0.0; seq_count as usize]; seq_count as usize];
    for i in 0..seq_count {
        dist_mx[i as usize][i as usize] = 1.0;
    }
    if let Some(vec) = sparse_post_vec.as_ref() {
        assert!(vec.is_empty());
    }

    let (seq_indexes1, seq_indexes2) = get_all_pairs_l3(seq_count);
    let pair_count = seq_indexes1.len() as uint;
    assert_eq!(seq_indexes2.len() as uint, pair_count);
    assert_eq!(pair_count, pair_count_of(seq_count as usize));
    // C++ eadistmx.cpp:30 reads the thread count (marks -threads used).
    let _ = get_requested_thread_count();

    let mut pair_done = vec![false; pair_count as usize];
    let mut pair_counter = 0_u32;
    let mut sum_ea = 0.0_f32;
    let mut rows = String::new();

    let mut run_pair = |pair_index: uint,
                        pair_done: &mut [bool],
                        pair_counter: &mut uint,
                        sum_ea: &mut f32,
                        rows: &mut String| {
        if pair_index >= pair_count || pair_done[pair_index as usize] {
            return;
        }
        pair_done[pair_index as usize] = true;
        let seq_index1 = seq_indexes1[pair_index as usize];
        let seq_index2 = seq_indexes2[pair_index as usize];
        let seq1 = &sequences.seqs[seq_index1 as usize];
        let seq2 = &sequences.seqs[seq_index2 as usize];
        let label1 = &seq1.label;
        let label2 = &seq2.label;

        let mean_ea = if *pair_counter == 0 {
            0.0
        } else {
            *sum_ea / *pair_counter as f32
        };
        let _ = progress_step(
            *pair_counter,
            pair_count,
            &format!(
                "{seq_count} consensus seqs, mean EE {}",
                c_fmt_g(1.0 - f64::from(mean_ea), 2)
            ),
        );
        *pair_counter += 1;

        let mut path = String::new();
        let (ea, sparse_post) = align_pair(label1, label2, &mut path);
        if let Some(vec) = sparse_post_vec.as_deref_mut() {
            vec.push(sparse_post.expect("CalcEADistMx sparse post expected"));
        }

        dist_mx[seq_index1 as usize][seq_index2 as usize] = ea;
        dist_mx[seq_index2 as usize][seq_index1 as usize] = ea;
        if write_rows {
            rows.push_str(&format!("{label1}\t{label2}\t{}\n", format_eadistmx_g4(ea)));
        }
        *sum_ea += ea;
    };

    for &pair_index in pair_schedule {
        run_pair(
            pair_index,
            &mut pair_done,
            &mut pair_counter,
            &mut sum_ea,
            &mut rows,
        );
    }
    for pair_index in 0..pair_count {
        run_pair(
            pair_index,
            &mut pair_done,
            &mut pair_counter,
            &mut sum_ea,
            &mut rows,
        );
    }

    (dist_mx, rows)
}

/// Driver: load sequences, set up alphabet/ProbCons, compute the EA distance matrix, and write it to disk.
#[track_caller]
pub fn cmd_eadistmx<FAlignPair>(
    input_file_name: &str,
    output_file_name: &str,
    align_pair: FAlignPair,
) -> Vec<Vec<f32>>
where
    FAlignPair: Fn(&str, &str, &mut String) -> (f32, Option<MySparseMx>) + Sync,
{
    assert!(!output_file_name.is_empty());
    let mut sequences = MultiSequence::default();
    multi_sequence_load_mfa_l8(&mut sequences, input_file_name, true);
    // Same input checks as -align (show_seq_stats); upstream divides by
    // zero or asserts on these.
    if sequences.seqs.is_empty() {
        die("No sequences in input file");
    }
    if let Some(seq) = sequences.seqs.iter().find(|s| s.char_vec.is_empty()) {
        die(&format!("Empty sequence >{}", seq.label));
    }
    let _ = progress_log_input_summary(input_file_name, &sequences);
    set_global_input_ms(&sequences);
    let is_nucleo = multi_sequence_guess_is_nucleo(&sequences);
    if is_nucleo {
        set_alpha_l209(ALPHA::ALPHA_Nucleo);
    } else {
        set_alpha_l209(ALPHA::ALPHA_Amino);
    }
    init_probcons();

    let (dist_mx, rows) = calc_ea_dist_mx(&sequences, None, |label1, label2, path| {
        align_pair(label1, label2, path)
    });
    write_output_file(output_file_name, rows);
    dist_mx
}

/// C++-literal test sidecar for `cmd_eadistmx`.
///
/// Preserves the command body's original setup shape and delegates the
/// scheduler-visible pair order to `calc_ea_dist_mx_cpp_literal_with_pair_schedule`.
#[track_caller]
pub fn cmd_eadistmx_cpp_literal_with_pair_schedule<FAlignPair>(
    input_file_name: &str,
    output_file_name: &str,
    pair_schedule: &[uint],
    align_pair: FAlignPair,
) -> Vec<Vec<f32>>
where
    FAlignPair: Fn(&str, &str, &mut String) -> (f32, Option<MySparseMx>) + Sync,
{
    assert!(!output_file_name.is_empty());
    let mut sequences = MultiSequence::default();
    multi_sequence_load_mfa_l8(&mut sequences, input_file_name, true);
    let _ = progress_log_input_summary(input_file_name, &sequences);
    init_probcons();

    let (dist_mx, rows) = calc_ea_dist_mx_cpp_literal_with_pair_schedule(
        &sequences,
        None,
        true,
        pair_schedule,
        |label1, label2, path| align_pair(label1, label2, path),
    );
    write_output_file(output_file_name, rows);
    dist_mx
}
