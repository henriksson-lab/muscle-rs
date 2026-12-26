// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Compute and report the LP and column dispersion metrics of an ensemble FASTA.
#[track_caller]
pub fn cmd_disperse(file_name: &str, max_gap_fract: f64) -> String {
    let format_g4 = |d: f64| -> String {
        c_fmt_g(d, 4)
    };
    let mut e = Ensemble::default();
    ensemble_from_file(&mut e, file_name);

    let (d_lp, d_cols) = ensemble_get_dispersion(&e, max_gap_fract);
    let d_lp_s = format_g4(d_lp);
    let d_cols_s = format_g4(d_cols);
    format!("@disperse file={file_name} D_LP={d_lp_s} D_Cols={d_cols_s}\n")
}
