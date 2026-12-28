// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Build a full pairwise distance matrix and label list from an aligned MSA.
#[track_caller]
pub fn make_dist_mx<FDist>(
    aln: &MultiSequence,
    get_prot_dist: FDist,
) -> (Vec<Vec<f32>>, Vec<String>)
where
    FDist: Fn(&str, &str, uint) -> f64 + Sync,
{
    let seq_count = aln.seqs.len();
    let col_count = multi_sequence_get_col_count(aln);
    let mut dist_mx = vec![vec![f32::MAX; seq_count]; seq_count];
    let mut labels = Vec::with_capacity(seq_count);

    for i in 0..seq_count {
        dist_mx[i][i] = 0.0;
        labels.push(aln.seqs[i].label.clone());
    }

    let rows: Vec<String> = aln.seqs.iter().map(sequence_get_seq_as_string).collect();
    let pairs: Vec<(usize, usize)> = (1..seq_count)
        .flat_map(|i| (0..i).map(move |j| (i, j)))
        .collect();
    let dists = par_map(
        pairs.len(),
        get_requested_thread_count() as usize,
        |pair_index| {
            let _ = progress_step(pair_index as uint, pairs.len() as uint, "Protdists");
        },
        |pair_index| {
            let (i, j) = pairs[pair_index];
            get_prot_dist(&rows[i], &rows[j], col_count) as f32
        },
    );
    for ((i, j), dij) in pairs.into_iter().zip(dists) {
        dist_mx[i][j] = dij;
        dist_mx[j][i] = dij;
    }

    (dist_mx, labels)
}

/// CLI entry: compute pairwise distances over an MSA, then run UPGMA5 and save the tree.
#[track_caller]
pub fn cmd_upgma5_msa<FDist, FRunUpgma>(
    input_file_name: &str,
    output_file_name: &str,
    linkage: Option<&str>,
    get_prot_dist: FDist,
    mut run_upgma: FRunUpgma,
) -> (UPGMA5, Tree, String)
where
    FDist: Fn(&str, &str, uint) -> f64 + Sync,
    FRunUpgma: FnMut(&mut UPGMA5, &str) -> Tree,
{
    let mut aln = MultiSequence::default();
    multi_sequence_load_mfa_l8(&mut aln, input_file_name, false);
    // Upstream asserts (Sequence::GetChar) on a sequence with no letters,
    // e.g. a header-only record; die like -align.
    die_on_empty_seq(&aln);
    let is_nucleo = multi_sequence_guess_is_nucleo(&aln);
    if is_nucleo {
        rna_to_dna(&mut aln);
    }
    set_alpha_l209(if is_nucleo {
        ALPHA::ALPHA_Nucleo
    } else {
        ALPHA::ALPHA_Amino
    });

    let (mut dist_mx, labels) = make_dist_mx(&aln, |seqi, seqj, col_count| {
        get_prot_dist(seqi, seqj, col_count)
    });
    replace_unknown_prot_dists(&mut dist_mx);
    let mut u = UPGMA5::default();
    upgma5_init(&mut u, &labels, &dist_mx);

    let s_link = linkage.unwrap_or("avg");
    match s_link {
        "avg" | "min" | "max" | "biased" => {}
        _ => die(&format!("Invalid -linkage {s_link}")),
    }
    let mut log = format!("UPGMA5({s_link})\n");
    let _ = progress_log(&log);
    let tree = run_upgma(&mut u, s_link);
    tree_to_text_file(&tree, output_file_name);
    log.push_str("All done.\n");
    let _ = progress_log("All done.\n");
    (u, tree, log)
}
