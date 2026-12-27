// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// C++ `opt(mega)` as read by `LoadInput`: set once per CLI run from the
/// `-mega` flag, so every command that loads through `LoadInput` honours it.
static LOAD_INPUT_MEGA_OPT: std::sync::atomic::AtomicBool =
    std::sync::atomic::AtomicBool::new(false);

/// Publishes the `-mega` flag for [`load_input`] / [`load_input_seqs`].
pub fn set_load_input_mega_opt(mega: bool) {
    LOAD_INPUT_MEGA_OPT.store(mega, std::sync::atomic::Ordering::SeqCst);
}

/// Loads the input sequences from a FASTA or `.mega` profile file.
#[track_caller]
pub fn load_input(input_file_name: &str, mega: bool) -> MultiSequence {
    let input_seqs = load_input_seqs(input_file_name, mega);
    set_global_input_ms(&input_seqs);
    show_seq_stats(&input_seqs);
    input_seqs
}

/// The loading part of [`load_input`]: reads a FASTA file, or a Mega profile
/// when `mega` is set, `-mega` was given ([`set_load_input_mega_opt`]) or the
/// name ends in `.mega`, without installing it as the global input or
/// checking it.
#[track_caller]
pub fn load_input_seqs(input_file_name: &str, mega: bool) -> MultiSequence {
    let mut input_seqs = MultiSequence::default();
    let mega = mega || LOAD_INPUT_MEGA_OPT.load(std::sync::atomic::Ordering::SeqCst);
    if mega || ends_with(input_file_name, ".mega") {
        mega_from_file(input_file_name);
        let (labels, seqs) = {
            let mega_state = MEGA_STATE
                .lock()
                .unwrap_or_else(std::sync::PoisonError::into_inner);
            (mega_state.labels.clone(), mega_state.seqs.clone())
        };
        multi_sequence_from_strings(&mut input_seqs, &labels, &seqs);
    } else {
        multi_sequence_load_mfa_l8(&mut input_seqs, input_file_name, true);
    }
    input_seqs
}
