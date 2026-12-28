// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Builds an ensemble of MUSCLE3 alignments by varying BLOSUM, parameter group,
/// perturbation seed, and delta; concatenates labeled FASTA replicates to disk.
#[track_caller]
pub fn cmd_m3ensemble(
    input_file_name: &str,
    output_file_name: &str,
    replicates: Option<uint>,
) -> String {
    // C++ sets opt_quiet = true.
    with_quiet(true, || {
        cmd_m3ensemble_quiet(input_file_name, output_file_name, replicates)
    })
}

#[track_caller]
fn cmd_m3ensemble_quiet(
    input_file_name: &str,
    output_file_name: &str,
    replicates: Option<uint>,
) -> String {
    assert!(!output_file_name.is_empty());
    let mut input_seqs = MultiSequence::default();
    multi_sequence_load_mfa_l8(&mut input_seqs, input_file_name, true);
    // Upstream asserts (Sequence::GetChar) on a sequence with no letters,
    // e.g. a header-only record; die like -align.
    die_on_empty_seq(&input_seqs);
    // As -muscle3 (M3AlnParams::SetFromCmdLine): these parameters are for
    // amino acids. Upstream scores nucleotides as amino acids here.
    die_if_nucleo(&input_seqs);
    set_global_input_ms(&input_seqs);

    let replicates = replicates.unwrap_or(16);
    // C++ converts with int(), so values >= 2^31 become negative and fail
    // the same assert.
    if replicates == 0 || replicates > i32::MAX as uint {
        myassertfail("Replicates > 0", "cmd_m3ensemble.cpp", 40);
    }
    let delta = 0.1_f32;
    let mut replicate_params = Vec::new();
    let format_g3 = |d: f32| -> String { c_fmt_g(f64::from(d), 3) };
    for ii in 0..replicates {
        let perturb_seed = ii / 4;
        let param_group = if replicates == 4 { 0 } else { (ii * 7) % 4 };
        let pct_id = match ii % 4 {
            0 => 90,
            1 => 80,
            2 => 70,
            3 => 62,
            _ => unreachable!(),
        };

        let mut ap = M3AlnParams {
            linkage: "min".to_string(),
            tree_iters: 1,
            kmer_dist: "66".to_string(),
            ..M3AlnParams::default()
        };
        let _ = m3_aln_params_set_blosum_with_log(
            &mut ap,
            pct_id,
            param_group,
            f32::MAX,
            f32::MAX,
            perturb_seed,
            delta,
            delta,
            delta,
            true,
        );
        ap.linkage = "min".to_string();
        ap.tree_iters = 1;
        ap.kmer_dist = "66".to_string();

        let name = format!(
            "blosum{pct_id}:{param_group}.perturb{perturb_seed}.delta{}",
            format_g3(delta)
        );
        replicate_params.push((name, std::sync::Mutex::new(ap)));
    }

    let threads = get_requested_thread_count() as usize;
    let msas = par_map(
        replicate_params.len(),
        threads,
        |_| {},
        |i| {
            let ap = replicate_params[i].1.lock().unwrap();
            let mut m3 = Muscle3::default();
            muscle3_run(
                &mut m3,
                &ap,
                &input_seqs,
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
            )
        },
    );
    let mut out = String::new();
    for ((name, _), msa) in replicate_params.iter().zip(&msas) {
        out.push_str(&format!("<{name}\n{}", msa_to_fasta_file_l112(msa)));
    }
    write_output_file(output_file_name, &out);
    out
}
