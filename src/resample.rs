// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// `resample` command: generate bootstrap MSA replicates by resampling high-quality columns from an ensemble.
#[track_caller]
pub fn cmd_resample(
    file_name: &str,
    output_pattern: &str,
    max_gap_fract: f64,
    min_conf: f64,
    replicate_count: uint,
) -> Vec<(String, MultiSequence)> {
    if output_pattern.is_empty() {
        die("Must set -output");
    }

    let mut e = Ensemble::default();
    ensemble_from_file(&mut e, file_name);

    let site_count = ensemble_get_median_hi_qual_col_count(&e, max_gap_fract, min_conf);
    if site_count == 0 {
        let format_g3 = |d: f64| -> String {
            c_fmt_g(d, 3)
        };
        die(&format!(
            "All columns low qual (max fract {}, min conf {})",
            format_g3(max_gap_fract),
            format_g3(min_conf)
        ));
    }
    progress_log(&format!("Site count {site_count}\n"));
    if site_count < 20 {
        warning("Very low hi qual site count");
    }

    let non_gappy_unique_ixs = ensemble_get_hi_qual_unique_ixs(&e, max_gap_fract, min_conf);
    let n = non_gappy_unique_ixs.len() as uint;
    if n == 0 {
        die("No hi qual unique columns");
    }

    let output_wildcard = output_pattern.contains('@');
    let mut combined_out = String::new();
    let mut reps = Vec::<(String, MultiSequence)>::new();
    for rep_index in 0..replicate_count {
        if replicate_count > 1 {
            let _ = progress_step(rep_index, replicate_count, "Resampling");
        }
        let mut resampled_unique_ixs = Vec::<uint>::new();
        for _ in 0..site_count {
            let r = randu32() % n;
            let unique_ix = non_gappy_unique_ixs[r as usize];
            resampled_unique_ixs.push(unique_ix);
        }

        let rep_aln = ensemble_make_resampled_msa(&e, &resampled_unique_ixs);
        if output_wildcard {
            let output_file_name = make_replicate_file_name_n(output_pattern, rep_index + 1);
            // C++ RepAln.ToFASTAFile(fOut): 80-column FASTA.
            let text = msa_to_fasta_file_l112(&rep_aln);
            if let Err(e) = std::fs::write(&output_file_name, text) {
                die_cannot_create(&output_file_name, &e);
            }
            reps.push((output_file_name, rep_aln));
        } else {
            combined_out.push_str(&format!("<resampled.{}\n", rep_index + 1));
            combined_out.push_str(&msa_to_fasta_file_l112(&rep_aln));
            reps.push((format!("resampled.{}", rep_index + 1), rep_aln));
        }
    }

    if !output_wildcard {
        if let Err(e) = std::fs::write(output_pattern, combined_out) {
            die_cannot_create(output_pattern, &e);
        }
    }
    reps
}
