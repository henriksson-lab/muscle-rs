// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

fn format_searchpd_dist_g3(d: f64) -> String {
    c_fmt_g(d, 3)
}

fn searchpd_setup(
    input_file_name: &str,
    db_file_name: &str,
    max_pd: f64,
) -> (MultiSequence, MultiSequence) {
    let mut query = MultiSequence::default();
    multi_sequence_load_mfa_l8(&mut query, input_file_name, true);
    die_on_empty_seq(&query);

    let mut db = MultiSequence::default();
    multi_sequence_load_mfa_l8(&mut db, db_file_name, true);
    die_on_empty_seq(&db);

    let is_nucleo = multi_sequence_guess_is_nucleo(&query);
    if is_nucleo {
        rna_to_dna(&mut query);
        rna_to_dna(&mut db);
    }
    set_alpha_l209(if is_nucleo {
        ALPHA::ALPHA_Nucleo
    } else {
        ALPHA::ALPHA_Amino
    });
    let query_seq_count = query.seqs.len() as uint;
    let _ = progress_log(&format!(
        "{query_seq_count} query seqs, maxpd {}\n",
        c_fmt_f(max_pd, 2)
    ));
    (query, db)
}

/// Run pair Viterbi alignment and return the protein distance between the aligned rows.
#[track_caller]
pub fn align_and_prot_dist<FViterbi, FDist>(
    seqi: &[byte],
    li: uint,
    seqj: &[byte],
    lj: uint,
    mut viterbi_fast_mem: FViterbi,
    mut get_prot_dist: FDist,
) -> f64
where
    FViterbi: FnMut(&[byte], uint, &[byte], uint) -> PathInfo,
    FDist: FnMut(&str, &str, uint) -> f64,
{
    let pi = viterbi_fast_mem(seqi, li, seqj, lj);
    let (row_x, row_y) = make_aln_rows_l45(seqi, li, seqj, lj, &pi);
    let col_count = pi.path.len() as uint;
    assert_eq!(row_x.len() as uint, col_count);
    assert_eq!(row_y.len() as uint, col_count);
    get_prot_dist(&row_x, &row_y, col_count)
}

/// `searchpd` command: align each query against a database and report hits
/// within MaxPD protein distance.
///
/// C++ writes each hit from OpenMP workers under a lock, so hit row order is
/// scheduler-dependent across queries. Rust keeps work parallel but merges
/// per-query rows in input order; database order remains stable within a query.
#[track_caller]
pub fn cmd_searchpd(
    input_file_name: &str,
    db_file_name: &str,
    max_pd: f64,
    tsv_out_file_name: &str,
    threads: Option<uint>,
) -> String {
    let (query, db) = searchpd_setup(input_file_name, db_file_name, max_pd);
    let query_seq_count = query.seqs.len() as uint;
    if query_seq_count == 0 {
        if !tsv_out_file_name.is_empty() {
            write_output_file(tsv_out_file_name, "");
        }
        return String::new();
    }

    let thread_count = threads
        .unwrap_or_else(get_requested_thread_count)
        .min(query_seq_count)
        .max(1);
    let progress_counter = std::sync::Mutex::new(0);
    let mut results = vec![String::new(); query_seq_count as usize];

    // Workers report panics like the calling thread (library API).

    let panics_quiet = crate::api::panics_quiet();

    std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for thread_index in 0..thread_count {
            let (start, end) = chunk_bounds(query_seq_count, thread_index, thread_count);
            let query = &query;
            let db = &db;
            let progress_counter = &progress_counter;
            handles.push(scope.spawn(move || {
                crate::api::set_panics_quiet(panics_quiet);
                let mut thread_results = Vec::new();
                for query_seq_index in start..end {
                    {
                        let mut counter = progress_counter
                            .lock()
                            .unwrap_or_else(std::sync::PoisonError::into_inner);
                        let _ = progress_step(*counter, query_seq_count, "Searching");
                        *counter += 1;
                    }
                    let q = &query.seqs[query_seq_index as usize];
                    let seq_q = sequence_get_seq_as_string(q).into_bytes();
                    let lq = seq_q.len() as uint;
                    let mut query_out = String::new();
                    for t in &db.seqs {
                        let seq_t = sequence_get_seq_as_string(t).into_bytes();
                        let lt = seq_t.len() as uint;
                        let d = align_and_prot_dist(
                            &seq_q,
                            lq,
                            &seq_t,
                            lt,
                            |seqi, li, seqj, lj| {
                                let mut mem = XDPMem::default();
                                let mut pi = PathInfo::default();
                                viterbi_fast_mem(&mut mem, seqi, li, seqj, lj, &mut pi);
                                pi
                            },
                            |row_x, row_y, col_count| {
                                get_prot_dist_l42(row_x.as_bytes(), row_y.as_bytes(), col_count)
                            },
                        );
                        if prot_dist_is_hit(d, max_pd) {
                            query_out.push_str(&format!(
                                "{}\t{}\t{}\n",
                                q.label,
                                t.label,
                                format_searchpd_dist_g3(d)
                            ));
                        }
                    }
                    thread_results.push((query_seq_index, query_out));
                }
                thread_results
            }));
        }
        for handle in handles {
            for (query_seq_index, query_out) in handle
                .join()
                .unwrap_or_else(|payload| std::panic::resume_unwind(payload))
            {
                results[query_seq_index as usize] = query_out;
            }
        }
    });

    let out = results.concat();
    if !tsv_out_file_name.is_empty() {
        write_output_file(tsv_out_file_name, &out);
    }
    out
}
