// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Fast Smith-Waterman of a MASM against a mega-profile column matrix `b`,
/// using the MASM's gap parameters.
#[track_caller]
pub fn sw_fast_masm(
    mem: &mut XDPMem,
    a: &MASM,
    b: &[Vec<byte>],
) -> (f32, uint, uint, uint, uint, String) {
    let open = a.gap_open;
    let ext = a.gap_ext;
    let smx = masm_make_s_mx(a, b);
    sw_fast_s_mx(mem, &smx, -open, -ext)
}

/// CLI entry point: align one MASM against every mega-profile loaded from
/// `mega_file_name` and emit score table plus traceback output. Returns the
/// text logged; the local alignments are included only while a log file
/// is open (as upstream, which writes them to the log only).
#[track_caller]
pub fn cmd_swmasm<FLoadMega>(
    masm_file_name: &str,
    mega_file_name: &str,
    output_file_name: &str,
    mut load_mega: FLoadMega,
) -> String
where
    FLoadMega: FnMut(&str),
{
    load_mega(mega_file_name);

    let mut m = MASM::default();
    masm_from_file(&mut m, masm_file_name);
    let label_m = m.label.clone();

    let query_profile_count = {
        let mega = MEGA_STATE
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        // Every Mega letter must index the MASM's score tables (upstream reads
        // freed / out-of-bounds memory otherwise, U71).
        let ok = m.feature_count == mega.feature_count
            && m.alpha_sizes.len() == mega.alpha_sizes.len()
            && m.cols
                .iter()
                .all(|c| c.scores_vec.len() == mega.alpha_sizes.len())
            && m.alpha_sizes
                .iter()
                .zip(&mega.alpha_sizes)
                .all(|(a, b)| a >= b);
        if !ok {
            die(&format!(
                "MASM {masm_file_name} does not match the features of {mega_file_name}"
            ));
        }
        mega.profiles.len() as uint
    };
    let mut mem = XDPMem::default();
    let mut out = String::new();
    let mut tab = String::new();
    let format_g3 = |d: f32| -> String { c_fmt_g(f64::from(d), 3) };
    for i in 0..query_profile_count {
        let _ = progress_step(i, query_profile_count, "Aligning");
        let q = mega_get_profile(i);
        let label_q = mega_get_label(i);
        let (score, loi, loj, _leni, _lenj, path) = sw_fast_masm(&mut mem, &m, &q);
        // C++ WriteLocalAln_MASM(g_fLog, ...) returns at once without a log
        // file, so the consensus strings (and their asserts) are only built
        // when one is open. The returned text then has the Score lines only.
        if !path.is_empty() && log_file_is_open() {
            let aln_log = write_local_aln_masm(&label_m, &m, &label_q, &q, loi, loj, &path);
            log(&aln_log);
            out.push_str(&aln_log);
        }
        let score_s = format_g3(score);
        let score_log = format!("Score = {score_s}\n\n");
        log(&score_log);
        out.push_str(&score_log);
        tab.push_str(&format!("{}\t{}\t{}\n", label_m, label_q, score_s));
    }
    if !output_file_name.is_empty() {
        write_output_file(output_file_name, &tab);
    }
    out
}
