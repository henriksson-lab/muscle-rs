// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Command implementation: build a Profile3 from an MSA and report its self-score.
#[track_caller]
pub fn cmd_msaselfscore3(
    input_file_name: &str,
    subst_mx_letter: &[[f32; 20]; 20],
    gap_open: f32,
) -> (Profile3, f32, String) {
    cmd_msaselfscore3_with(input_file_name, |_| (*subst_mx_letter, gap_open))
}

/// As [`cmd_msaselfscore3`], but the scoring parameters come from
/// `set_params(is_nucleo)`, called after the MSA is loaded and the alphabet
/// guessed, where C++ calls `AP.SetFromCmdLine(IsNucleo)`.
#[track_caller]
pub fn cmd_msaselfscore3_with<F>(input_file_name: &str, set_params: F) -> (Profile3, f32, String)
where
    F: FnOnce(bool) -> ([[f32; 20]; 20], f32),
{
    let mut msa = MultiSequence::default();
    multi_sequence_load_mfa_l8(&mut msa, input_file_name, false);
    // Upstream crashes on an empty file.
    if msa.seqs.is_empty() {
        die(&format!("No sequences in {input_file_name}"));
    }
    // Upstream asserts (Sequence::GetChar) on a zero-length row.
    die_on_empty_seq(&msa);
    let is_nucleo = multi_sequence_guess_is_nucleo(&msa);
    set_alpha_l209(if is_nucleo {
        ALPHA::ALPHA_Nucleo
    } else {
        ALPHA::ALPHA_Amino
    });
    let (subst_mx_letter, gap_open) = set_params(is_nucleo);
    let subst_mx_letter = &subst_mx_letter;

    let seq_count = msa.seqs.len() as uint;
    let w = 1.0_f32 / seq_count as f32;
    let seq_weights = vec![w; seq_count as usize];

    let mut prof = Profile3::default();
    profile3_from_msa(&mut prof, &msa, subst_mx_letter, gap_open, &seq_weights);
    profile3_validate(&prof);
    let self_score = profile3_get_self_score(&prof);
    let score_s = c_fmt_g(f64::from(self_score), 5);
    let log = format!(
        "MSASelfScore3={}, MSA={}\n",
        score_s,
        base_name(input_file_name)
    );
    progress_log(&log);
    (prof, self_score, log)
}
