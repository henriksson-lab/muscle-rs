// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Report input sequence count and length statistics (C++ `ShowSeqStats`,
/// called from `SetGlobalInputMS`); aborts if any sequence is too long for
/// global alignment.
///
/// Also rejects inputs upstream cannot handle: no sequences, or an empty
/// (e.g. all-gap) sequence. C++ divides by zero / asserts on those
/// (`MultiSequence::GuessIsNucleo`).
#[track_caller]
pub fn show_seq_stats(input_seqs: &MultiSequence) -> String {
    let input_seq_count = input_seqs.seqs.len() as uint;
    if input_seq_count == 0 {
        die("No sequences in input file");
    }
    die_on_empty_seq(input_seqs);
    let mean_seq_length = multi_sequence_get_mean_seq_length(input_seqs);
    let max_seq_length = multi_sequence_get_max_seq_length(input_seqs);
    let min_seq_length = multi_sequence_get_min_seq_length(input_seqs);
    let out = progress_log(&format!(
        "Input: {} seqs, avg length {:.0}, max {}, min {}\n\n",
        input_seq_count, mean_seq_length, max_seq_length, min_seq_length
    ));
    if max_seq_length > 100000 {
        die("Too long, not appropriate for global alignment");
    }
    if max_seq_length > 20000 {
        warning("Long sequences, likey to crash / not globally alignable, max length is ~21k");
    }
    out
}

/// Die with "Empty sequence >label" if any sequence has no letters (upstream
/// asserts in `Sequence::GetChar` or reads out of bounds, U02).
#[track_caller]
pub fn die_on_empty_seq(seqs: &MultiSequence) {
    for seq in &seqs.seqs {
        if seq.char_vec.is_empty() {
            die(&format!("Empty sequence >{}", seq.label));
        }
    }
}
