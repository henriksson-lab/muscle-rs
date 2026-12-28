// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// `-m3select`. Upstream `Muscle3::Run` needs the global input, which
/// `cmd_m3select` never sets, so upstream always dies with
/// `GetGSIByLabel(...)`; like `-muscle3`, the Rust port installs the input
/// and works. The selected MSA goes only to `-output`.
#[track_caller]
pub fn cmd_m3select(
    input_file_name: &str,
    output_file_name: &str,
    replicates: Option<uint>,
    threads: Option<uint>,
) -> String {
    with_quiet(true, || {
        cmd_m3select_quiet(input_file_name, output_file_name, replicates, threads)
    });
    String::new()
}

/// Like [`cmd_m3select`], but also returns the selected MSA as FASTA text.
#[track_caller]
pub fn cmd_m3select_reusable(
    input_file_name: &str,
    output_file_name: &str,
    replicates: Option<uint>,
    threads: Option<uint>,
) -> String {
    with_quiet(true, || {
        cmd_m3select_quiet(input_file_name, output_file_name, replicates, threads)
    })
}

#[track_caller]
fn cmd_m3select_quiet(
    input_file_name: &str,
    output_file_name: &str,
    replicates: Option<uint>,
    threads: Option<uint>,
) -> String {
    let mut input_seqs = MultiSequence::default();
    multi_sequence_load_mfa_l8(&mut input_seqs, input_file_name, true);
    // Upstream asserts (Sequence::GetChar) on a sequence with no letters,
    // e.g. a header-only record; die like -align.
    die_on_empty_seq(&input_seqs);
    // As -muscle3 (M3AlnParams::SetFromCmdLine): these parameters are for
    // amino acids. Upstream scores nucleotides as amino acids here.
    die_if_nucleo(&input_seqs);
    set_global_input_ms(&input_seqs);
    if input_seqs.seqs.len() == 1 {
        // Nothing to align (upstream asserts), as in -muscle3.
        if !output_file_name.is_empty() {
            multi_sequence_write_mfa(&input_seqs, output_file_name);
        }
        return msa_to_fasta_file_l112(&input_seqs);
    }

    let mut master_ap = M3AlnParams {
        linkage: "min".to_string(),
        tree_iters: 1,
        kmer_dist: "66".to_string(),
        ..M3AlnParams::default()
    };
    m3_aln_params_set_blosum(&mut master_ap, 62, 0, f32::MAX, f32::MAX, 0, 0.0, 0.0, 0.0);
    master_ap.linkage = "min".to_string();
    master_ap.tree_iters = 1;
    master_ap.kmer_dist = "66".to_string();
    let master_subst_mx_letter = master_ap.subst_mx_letter;
    let master_gap_open = master_ap.gap_open;

    let delta = 0.1_f32;
    let replicates = replicates.unwrap_or(64);
    if replicates == 0 {
        myassertfail("Replicates > 0", "m3select.cpp", 46);
    }
    let thread_count = threads.unwrap_or_else(get_requested_thread_count).max(1);

    let next_replicate = std::sync::atomic::AtomicU32::new(0);
    // Upstream starts at score 0 and dies if no replicate exceeds it.
    // (score, replicate index, MSA). Ties go to the lowest replicate index, so
    // the result does not depend on thread scheduling and equals the
    // single-threaded upstream order (D152).
    let best = std::sync::Mutex::new((f32::NEG_INFINITY, uint::MAX, None::<MultiSequence>));
    // Workers report panics like the calling thread (library API).
    let panics_quiet = crate::api::panics_quiet();
    std::thread::scope(|scope| {
        let mut handles = Vec::new();
        for _thread_index in 0..thread_count {
            let next_replicate = &next_replicate;
            let best = &best;
            let input_seqs = &input_seqs;
            let master_subst_mx_letter = &master_subst_mx_letter;
            handles.push(scope.spawn(move || {
                crate::api::set_panics_quiet(panics_quiet);
                loop {
                    let ii = next_replicate.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    if ii >= replicates {
                        break;
                    }
                    let (final_msa, self_score) = m3select_run_replicate(
                        input_seqs,
                        master_subst_mx_letter,
                        master_gap_open,
                        delta,
                        ii,
                    );
                    let mut best = best
                        .lock()
                        .unwrap_or_else(std::sync::PoisonError::into_inner);
                    if self_score > best.0
                        || (best.2.is_some() && self_score == best.0 && ii < best.1)
                    {
                        *best = (self_score, ii, Some(final_msa));
                    }
                }
            }));
        }
        for handle in handles {
            // Re-raise a worker's die() with its original message.
            handle
                .join()
                .unwrap_or_else(|payload| std::panic::resume_unwind(payload));
        }
    });
    let (_best_self_score, _best_index, best_msa) = best.into_inner().unwrap();
    let best_msa = best_msa.unwrap_or_else(|| myassertfail("BestMSA != 0", "m3select.cpp", 83));
    let out = msa_to_fasta_file_l112(&best_msa);
    if !output_file_name.is_empty() {
        multi_sequence_write_mfa(&best_msa, output_file_name);
    }
    out
}

#[track_caller]
fn m3select_run_replicate(
    input_seqs: &MultiSequence,
    master_subst_mx_letter: &[[f32; 20]; 20],
    master_gap_open: f32,
    delta: f32,
    perturb_seed: uint,
) -> (MultiSequence, f32) {
    let param_group = 0;
    let pct_id = 62;

    let perturb_subst_mx_delta = 0.0_f32;
    let perturb_gap_params_delta = 0.0_f32;
    let perturb_dist_mx_delta = delta;

    let mut ap = M3AlnParams {
        linkage: "min".to_string(),
        tree_iters: 1,
        kmer_dist: "66".to_string(),
        ..M3AlnParams::default()
    };
    m3_aln_params_set_blosum(
        &mut ap,
        pct_id,
        param_group,
        f32::MAX,
        f32::MAX,
        perturb_seed,
        perturb_subst_mx_delta,
        perturb_gap_params_delta,
        perturb_dist_mx_delta,
    );
    ap.linkage = "min".to_string();
    ap.tree_iters = 1;
    ap.kmer_dist = "66".to_string();

    let mut m3 = Muscle3::default();
    let final_msa = muscle3_run(
        &mut m3,
        &ap,
        input_seqs,
        |u, linkage, tree| upgma5_run_l75(u, linkage, tree),
        |pp, input, weights, tree| {
            p_prog3_run(
                pp,
                input,
                weights,
                tree,
                |cm, prof_a, prof_b| nw_small3(cm, prof_a, prof_b).1,
                |prof_a, weight_a, prof_b, weight_b, subst_mx_letter, gap_open, path| {
                    align_two_profs_given_path(
                        prof_a,
                        weight_a,
                        prof_b,
                        weight_b,
                        subst_mx_letter,
                        gap_open,
                        path,
                    )
                },
            );
            pp.msa.clone()
        },
    );
    let mut prof = Profile3::default();
    profile3_from_msa(
        &mut prof,
        &final_msa,
        master_subst_mx_letter,
        master_gap_open,
        &m3.input_seq_weights,
    );
    let self_score = profile3_get_self_score(&prof);
    (final_msa, self_score)
}
