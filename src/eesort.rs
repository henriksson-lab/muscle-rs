// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

struct ScopedGlobalInput {
    saved: GlobalInputState,
}

impl ScopedGlobalInput {
    fn new() -> Self {
        let saved = global_input_state_lock().clone();
        Self { saved }
    }
}

impl Drop for ScopedGlobalInput {
    fn drop(&mut self) {
        *global_input_state_lock() = self.saved.clone();
    }
}

/// Sort database sequences by EA score against query sequences and emit ranked TSV/FASTA outputs.
#[track_caller]
pub fn cmd_eesort<FAlignPairFlat>(
    query_file_name: &str,
    db_file_name: &str,
    output_file_name: &str,
    tsv_out_file_name: &str,
    align_pair_flat: FAlignPairFlat,
) -> (Vec<f64>, Vec<uint>, String, String)
where
    FAlignPairFlat: Fn(&str, &str, &mut String) -> f64 + Sync,
{
    let mut query = MultiSequence::default();
    let mut db = MultiSequence::default();

    multi_sequence_load_mfa_l8(&mut query, query_file_name, true);
    let _ = progress(&format!("Reading {db_file_name} ..."));
    multi_sequence_load_mfa_l8(&mut db, db_file_name, true);
    let _ = progress("done\n");
    // Upstream asserts in the flat aligner on an empty (or, after gap
    // stripping, all-gap) sequence; die cleanly instead.
    die_on_empty_seq(&query);
    die_on_empty_seq(&db);
    let mut global = MultiSequence::default();
    global.seqs.extend(query.seqs.iter().cloned());
    global
        .owners
        .extend(std::iter::repeat(false).take(query.seqs.len()));
    global.seqs.extend(db.seqs.iter().cloned());
    global
        .owners
        .extend(std::iter::repeat(false).take(db.seqs.len()));
    let _global_input_guard = ScopedGlobalInput::new();
    set_global_input_ms(&global);

    let is_nucleo = multi_sequence_guess_is_nucleo(&db);
    if is_nucleo {
        set_alpha_l209(ALPHA::ALPHA_Nucleo);
    } else {
        set_alpha_l209(ALPHA::ALPHA_Amino);
    }
    init_probcons();

    let query_seq_count = query.seqs.len() as uint;
    let db_seq_count = db.seqs.len() as uint;
    // C++ leaves every EA at DBL_MAX and fails asserta(EA != DBL_MAX).
    if query_seq_count == 0 {
        die(&format!("No sequences in {query_file_name}"));
    }
    let mut eas = vec![f64::MAX; db_seq_count as usize];

    let thread_count = get_requested_thread_count().max(1);
    if thread_count == 1 {
        for db_seq_index in 0..db_seq_count {
            let _ = progress_step(db_seq_index, db_seq_count, "Calculating");
            let db_label = db.seqs[db_seq_index as usize].label.clone();
            for query_seq_index in 0..query_seq_count {
                let q_label = query.seqs[query_seq_index as usize].label.clone();
                let mut path = String::new();
                let ea = align_pair_flat(&q_label, &db_label, &mut path);
                // Rank by the best query; upstream keeps only the first.
                if query_seq_index == 0 || ea > eas[db_seq_index as usize] {
                    eas[db_seq_index as usize] = ea;
                }
            }
        }
    } else {
        let progress_counter = std::sync::Mutex::new(0);
        // Workers report panics like the calling thread (library API).
        let panics_quiet = crate::api::panics_quiet();
        std::thread::scope(|scope| {
            let mut handles = Vec::new();
            for thread_index in 0..thread_count {
                let (start, end) = chunk_bounds(db_seq_count, thread_index, thread_count);
                let query = &query;
                let db = &db;
                let progress_counter = &progress_counter;
                let align_pair_flat = &align_pair_flat;
                handles.push(scope.spawn(move || {
                    crate::api::set_panics_quiet(panics_quiet);
                    let mut thread_eas = Vec::new();
                    for db_seq_index in start..end {
                        {
                            let mut counter = progress_counter
                                .lock()
                                .unwrap_or_else(std::sync::PoisonError::into_inner);
                            let _ = progress_step(*counter, db_seq_count, "Calculating");
                            *counter += 1;
                        }
                        let db_label = db.seqs[db_seq_index as usize].label.clone();
                        let mut best_ea = f64::MAX;
                        for query_seq_index in 0..query_seq_count {
                            let q_label = query.seqs[query_seq_index as usize].label.clone();
                            let mut path = String::new();
                            let ea = align_pair_flat(&q_label, &db_label, &mut path);
                            if query_seq_index == 0 || ea > best_ea {
                                best_ea = ea;
                            }
                        }
                        thread_eas.push((db_seq_index, best_ea));
                    }
                    thread_eas
                }));
            }
            for handle in handles {
                for (db_seq_index, ea) in handle
                    .join()
                    .unwrap_or_else(|payload| std::panic::resume_unwind(payload))
                {
                    eas[db_seq_index as usize] = ea;
                }
            }
        });
    }

    // C++ uses unstable QuickSortOrderDesc here (eesort.cpp:65); match it
    // so tied EA values land in the same order the C++ binary produces.
    let order = quick_sort_order_desc_by(db_seq_count as usize, |a, b| {
        eas[a]
            .partial_cmp(&eas[b])
            .unwrap_or(std::cmp::Ordering::Equal)
    });

    let format_g3 = |d: f64| -> String { c_fmt_g(d, 3) };

    let mut tsv_out = String::new();
    let mut fa_out = String::new();
    let writing_msg = format!("Writing {}", output_file_name);
    for (k, db_seq_index) in order.iter().enumerate() {
        let _ = progress_step(k as uint, db_seq_count, &writing_msg);
        let db_seq = &db.seqs[*db_seq_index as usize];
        let ea = eas[*db_seq_index as usize];
        assert_ne!(ea, f64::MAX);
        tsv_out.push_str(&format!("{}\t{}\n", format_g3(ea), db_seq.label));
        fa_out.push_str(&seq_to_fasta_l2561(
            &sequence_get_seq_as_string(db_seq),
            &db_seq.label,
        ));
    }

    if !tsv_out_file_name.is_empty() {
        write_output_file(tsv_out_file_name, &tsv_out);
    }
    if !output_file_name.is_empty() {
        write_output_file(output_file_name, &fa_out);
    }
    (eas, order, tsv_out, fa_out)
}
