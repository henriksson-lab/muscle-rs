use crate::*;
use std::cell::Cell;
use std::path::PathBuf;
use std::sync::{Arc, Mutex};

thread_local! {
    /// Set on the thread running [`MuscleBuilder::build`] and inherited by
    /// the worker threads it spawns: the panic hook installed by `build()`
    /// keeps panics on these threads off stderr (they come back as
    /// [`MuscleError`]).
    static PANICS_QUIET: Cell<bool> = const { Cell::new(false) };
}

/// Whether panics on this thread are reported only through the library
/// result. Worker-spawning code passes this on with [`set_panics_quiet`].
pub(crate) fn panics_quiet() -> bool {
    // try_with: the hook may run while thread-locals are being destroyed.
    PANICS_QUIET.try_with(Cell::get).unwrap_or(false)
}

/// Marks this thread's panics as reported through the library result.
pub(crate) fn set_panics_quiet(quiet: bool) {
    // try_with: build() may run from a thread-local destructor.
    let _ = PANICS_QUIET.try_with(|q| q.set(quiet));
}

type PanicHook = Box<dyn Fn(&std::panic::PanicHookInfo<'_>) + Sync + Send + 'static>;

/// For the duration of one `build()` (called with `API_LOCK` held): panics
/// on the build thread and its workers (die() and internal errors alike)
/// print nothing; their message becomes the `MuscleError`. Panics on other
/// threads still go to the hook that was installed before. Dropping the
/// guard restores that hook.
struct QuietPanicHookGuard {
    previous: Option<Arc<PanicHook>>,
}

impl QuietPanicHookGuard {
    fn install() -> Self {
        // The panic hook cannot be changed from a thread that is already
        // panicking (e.g. build() called from a Drop during unwinding):
        // take_hook/set_hook would panic and abort the process. Leave the
        // host's hook in place then; errors still come back as MuscleError.
        if std::thread::panicking() {
            return Self { previous: None };
        }
        let previous: Arc<PanicHook> = Arc::new(std::panic::take_hook());
        let forward = Arc::clone(&previous);
        std::panic::set_hook(Box::new(move |info| {
            if crate::runthreads::failures_unreported() {
                return;
            }
            if !panics_quiet() {
                forward(info);
                return;
            }
            // Debug aid, as in the CLI hook: with RUST_BACKTRACE set an
            // internal error (not a die() message) still gets the full report.
            if std::env::var_os("RUST_BACKTRACE").is_some()
                && !panic_message_of(info.payload()).contains("---Fatal error---")
            {
                forward(info);
            }
        }));
        set_panics_quiet(true);
        Self {
            previous: Some(previous),
        }
    }
}

impl Drop for QuietPanicHookGuard {
    fn drop(&mut self) {
        set_panics_quiet(false);
        let Some(previous) = self.previous.take() else {
            return;
        };
        if std::thread::panicking() {
            // Cannot restore from a panicking thread; the quiet hook stays
            // but, with this thread no longer quiet, only forwards.
            return;
        }
        // Drops the quiet hook and with it its clone of `previous`.
        drop(std::panic::take_hook());
        match Arc::try_unwrap(previous) {
            Ok(hook) => std::panic::set_hook(hook),
            Err(shared) => std::panic::set_hook(Box::new(move |info| shared(info))),
        }
    }
}

/// Serializes every in-process MUSCLE run (builder and `main_with_args`):
/// the translated core keeps C++ process-global state.
pub(crate) static API_LOCK: Mutex<()> = Mutex::new(());

/// Restores the process-global state that a fresh C++ `muscle` process starts
/// with, so repeated in-process runs are independent of earlier ones.
pub(crate) fn reset_process_globals() {
    // C++ never calls srand(): libc rand() starts from seed 1 in each process.
    libc_srand(1);
    reset_rand_state_to_uninit();
    set_pending_rand_seed(None);
    set_perturb_seed(None);
    set_guidetreeout_path(None);
    set_hmmin_path(None);
    set_load_input_mega_opt(false);
    set_hmmout_path(None);
    set_hmm_cmd_line_update(None, None, None, None, None, None);
    set_randomchaintree_enabled(false);
    set_input_order_enabled(false);
    set_qscorer_bysequence(false);
    set_sequence_accs(false);
    set_ensemble_path_opts(false, false);
    set_pprog_savedir(None);
    set_hmm_params_anchor_letter(None);
    set_super4_calnout(None);
    set_log_file_name("");
    set_quiet(false);
    progress_prefix(true);
    *FASTA_UPPER
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner) = true;
    reset_cmd_opt_state();
    set_requested_threads(None);
    crate::myutils::reset_progress_step_range_warning();
    crate::myalloc::reset_alloc_accounting();
    // HMM set up by an earlier run (alphabet, -perturb, -hmmin) and loaded
    // Mega profiles must not leak into this one.
    *crate::pairhmm::INIT_PROBCONS_DONE
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner) = false;
    crate::mega::mega_reset_process_state();
    // C++ file-scope statics: each process starts with the alphabet
    // undefined, the -cmp_msa colour state unset and the -newbench_selectpfams
    // tables empty.
    crate::alpha::reset_alpha_state();
    crate::cmp_ref_msas::reset_cmp_msa_color_state();
    crate::cmd_newbench_selectpfams::reset_newbench_select_pfams_state();
}

/// High-level library entry point for MUSCLE alignment.
///
/// The translated core preserves several C++ process-global settings
/// (`-threads`, alphabet state, HMM parameters, progress flags). The builder
/// serializes calls so library users can call the API safely without racing
/// those globals.
#[derive(Clone, Debug, Default)]
pub struct Muscle;

/// Builder for in-process MUSCLE alignment.
#[derive(Clone, Debug)]
pub struct MuscleBuilder {
    input: InputSource,
    threads: Option<uint>,
    input_order: bool,
    consistency_iters: Option<uint>,
    refine_iters: Option<uint>,
    perturb_seed: Option<uint>,
    tree_perm: Option<TREEPERM>,
    quiet: bool,
}

#[derive(Clone, Debug, Default)]
enum InputSource {
    #[default]
    None,
    Fasta(String),
    File(PathBuf),
}

/// Result of a high-level alignment run.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Alignment {
    fasta: String,
}

/// Error returned by the high-level library API.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct MuscleError {
    message: String,
}

impl Muscle {
    /// Start a builder-style in-process alignment.
    pub fn builder() -> MuscleBuilder {
        MuscleBuilder::default()
    }
}

impl Default for MuscleBuilder {
    fn default() -> Self {
        Self {
            input: InputSource::None,
            threads: None,
            input_order: false,
            consistency_iters: None,
            refine_iters: None,
            perturb_seed: None,
            tree_perm: None,
            quiet: true,
        }
    }
}

impl MuscleBuilder {
    /// Use FASTA text as the input sequence set. The text is parsed exactly
    /// like a file given to [`input_file`](Self::input_file) (and like the
    /// CLI's `-align` input): same label rules, duplicate labels renamed
    /// `<label> dupelabel<N>`, gaps stripped.
    pub fn input_fasta(mut self, fasta: impl Into<String>) -> Self {
        self.input = InputSource::Fasta(fasta.into());
        self
    }

    /// Use a FASTA file as the input sequence set; like the CLI's `-align`,
    /// a name ending in `.mega` is loaded as a Mega profile. `-` reads
    /// standard input.
    pub fn input_file(mut self, path: impl Into<PathBuf>) -> Self {
        self.input = InputSource::File(path.into());
        self
    }

    /// Set the number of worker threads. The default is the number of CPU
    /// cores, which is also the maximum; 0 means 1.
    pub fn threads(mut self, threads: uint) -> Self {
        self.threads = Some(threads.max(1));
        self
    }

    /// Preserve input order in the final alignment where the core algorithm supports it.
    pub fn input_order(mut self, input_order: bool) -> Self {
        self.input_order = input_order;
        self
    }

    /// Override the number of consistency iterations.
    pub fn consistency_iters(mut self, iters: uint) -> Self {
        self.consistency_iters = Some(iters);
        self
    }

    /// Override the number of refinement iterations.
    pub fn refine_iters(mut self, iters: uint) -> Self {
        self.refine_iters = Some(iters);
        self
    }

    /// Set the HMM perturbation seed.
    pub fn perturb_seed(mut self, seed: uint) -> Self {
        self.perturb_seed = Some(seed);
        self
    }

    /// Set the guide-tree permutation.
    pub fn tree_perm(mut self, perm: TREEPERM) -> Self {
        self.tree_perm = Some(perm);
        self
    }

    /// Enable or disable progress output while the alignment runs. Warnings,
    /// e.g. about duplicate labels, are printed on stderr in either case.
    pub fn quiet(mut self, quiet: bool) -> Self {
        self.quiet = quiet;
        self
    }

    /// Run the alignment and return aligned FASTA text.
    ///
    /// Errors (bad input, and internal errors) are returned as
    /// [`MuscleError`]; nothing is printed for them on stderr. While this
    /// runs, a temporary panic hook is installed (and the previous one
    /// restored afterwards); panics on threads other than this one and its
    /// workers are passed on to the previous hook. A hook the host installs
    /// with [`std::panic::set_hook`] while a `build()` is running is replaced
    /// when that previous hook is restored. Called from a thread that is
    /// already panicking (e.g. from a `Drop` during unwinding), `build()`
    /// leaves the panic hook alone, so the host's hook sees its errors.
    pub fn build(self) -> Result<Alignment, MuscleError> {
        let _guard = API_LOCK
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        // Before anything can die() (including loading `input_file`): fresh
        // process state, and die() must unwind rather than exit the host.
        reset_process_globals();
        set_die_process_exit_enabled(false);
        let quiet_hook = QuietPanicHookGuard::install();
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| self.build_inner()));
        drop(quiet_hook);
        match result {
            Ok(result) => result,
            Err(payload) => Err(MuscleError::new(panic_message(payload))),
        }
    }

    fn build_inner(self) -> Result<Alignment, MuscleError> {
        let mut input_seqs = match &self.input {
            InputSource::None => return Err(MuscleError::new("missing input FASTA")),
            // Same TextFile parser as a file (C++ MultiSequence::LoadMFA).
            InputSource::Fasta(fasta) => {
                let mut ms = MultiSequence::default();
                multi_sequence_load_mfa_bytes(&mut ms, fasta.as_bytes(), "input_fasta", true);
                ms
            }
            // As the CLI's -align (C++ LoadInput): FASTA, or Mega for .mega.
            InputSource::File(path) => {
                let path = path
                    .to_str()
                    .ok_or_else(|| MuscleError::new("input path is not valid UTF-8"))?;
                load_input_seqs(path, false)
            }
        };
        let fasta = run_alignment(&mut input_seqs, &self)?;
        Ok(Alignment { fasta })
    }
}

impl Alignment {
    /// Return the aligned FASTA text.
    pub fn as_fasta(&self) -> &str {
        &self.fasta
    }

    /// Consume the result and return the aligned FASTA text.
    pub fn into_fasta(self) -> String {
        self.fasta
    }
}

impl MuscleError {
    fn new(message: impl Into<String>) -> Self {
        Self {
            message: message.into(),
        }
    }
}

impl std::fmt::Display for MuscleError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str(&self.message)
    }
}

impl std::error::Error for MuscleError {}

fn run_alignment(
    input_seqs: &mut MultiSequence,
    builder: &MuscleBuilder,
) -> Result<String, MuscleError> {
    // The builder's quiet flag applies to this run only; restore the
    // process default afterwards (also on unwind).
    struct QuietGuard(bool);
    impl Drop for QuietGuard {
        fn drop(&mut self) {
            set_quiet(self.0);
        }
    }
    let _quiet_guard = QuietGuard(set_quiet(builder.quiet));
    set_perturb_seed(builder.perturb_seed);
    {
        let mut argv = G_ARGV
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        argv.clear();
        argv.push("muscle".to_string());
        argv.push("-align".to_string());
        if let Some(threads) = builder.threads {
            argv.push("-threads".to_string());
            argv.push(threads.to_string());
        }
    }
    set_requested_threads(builder.threads);
    // Same check as the CLI (-align -perm all).
    if builder.tree_perm == Some(TREEPERM::TP_All) {
        die("-perm all not supported, use -stratified");
    }

    set_global_input_ms(input_seqs);
    // Dies (-> MuscleError) on no sequences / empty sequences / too long.
    show_seq_stats(input_seqs);

    let is_nucleo = multi_sequence_guess_is_nucleo(input_seqs);
    set_alpha_l209(if is_nucleo {
        ALPHA::ALPHA_Nucleo
    } else {
        ALPHA::ALPHA_Amino
    });

    let mut m = MPCFlat::default();
    if let Some(consistency_iter_count) = builder.consistency_iters {
        m.consistency_iter_count = consistency_iter_count;
    }
    if let Some(refine_iter_count) = builder.refine_iters {
        m.refine_iter_count = refine_iter_count;
    }

    let (_hp, fasta) = align(
        &mut m,
        input_seqs,
        builder.perturb_seed.unwrap_or(0),
        builder.tree_perm.unwrap_or(TREEPERM::TP_None),
        false,
        true,
        |hp| {
            hmm_params_cmd_line_update(hp, None, None, None, None, None, None);
        },
        |mpc, input_seqs| run_mpc_default(mpc, input_seqs, builder.input_order),
    );
    Ok(fasta)
}

fn run_mpc_default(
    mpc: &mut MPCFlat,
    input_seqs: &MultiSequence,
    input_order: bool,
) -> MultiSequence {
    mpc_flat_run(
        mpc,
        input_seqs,
        input_order,
        |mpc| mpc_flat_calc_posteriors(mpc),
        |mpc| {
            mpc_flat_calc_guide_tree(mpc, |u, guide_tree| upgma5_run_l75(u, "biased", guide_tree))
        },
        |mpc| mpc_flat_consistency_parallel_pairs(mpc),
        |mpc| {
            mpc_flat_progressive_align(mpc, |mpc, msa1, msa2| {
                mpc_flat_align_alns(mpc, msa1, msa2).0
            })
        },
        |mpc| {
            mpc_flat_refine(
                mpc,
                || libc_rand(),
                |mpc, msa1, msa2| mpc_flat_align_alns(mpc, msa1, msa2).0,
            )
        },
    );
    mpc.msa
        .as_ref()
        .expect("library alignment missing final MSA")
        .clone()
}

fn panic_message(payload: Box<dyn std::any::Any + Send>) -> String {
    panic_message_of(&*payload)
}

fn panic_message_of(payload: &(dyn std::any::Any + Send)) -> String {
    if let Some(message) = payload.downcast_ref::<String>() {
        message.clone()
    } else if let Some(message) = payload.downcast_ref::<&'static str>() {
        (*message).to_string()
    } else {
        "alignment failed".to_string()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn requested_thread_count_uses_published_value() {
        // The thread count is process-global: hold the API lock so no
        // in-process run sees the values set here.
        let _guard = API_LOCK
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        set_requested_threads(Some(1));
        assert_eq!(get_requested_thread_count(), 1);
        set_requested_threads(Some(u32::MAX));
        assert_eq!(get_requested_thread_count(), get_cpu_core_count().max(1));
        set_requested_threads(None);
        assert_eq!(get_requested_thread_count(), get_cpu_core_count().max(1));
    }
}
