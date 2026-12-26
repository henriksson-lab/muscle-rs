# Decisions to revisit

Choices made while hardening the translation that were judgement calls.
Each entry gives the decision, why it was made, and what changing it would
involve. Policy throughout: byte-identical to upstream on valid input; never
replicate upstream bugs; expensive checks go behind the opt-in
`validateinput` feature.

## Error handling

- **D1. User errors call `die()` and stop with upstream's message.**
  Upstream calls `Die`/`asserta` for these; they no longer reach a Rust
  `panic!`. In the CLI, `die()` exits with status 1. In the library,
  `die()` panics and `Muscle::build` turns the panic into a `MuscleError`.
  *Revisit:* return proper `Result`s through the core. This is a large
  refactor.
- **D2. Any panic that still escapes the CLI is reported as a fatal error.**
  A process-wide panic hook (`myutils::install_cli_panic_hook`) prints
  `---Fatal error---` / `Internal error: …` and exits 1, instead of Rust's
  panic dump and exit 101. Set `RUST_BACKTRACE=1` to also get the default
  report.
  - Many functions are `#[track_caller]`, so the reported location is often
    a caller rather than the real site.
  - *Revisit:* removing the blanket `#[track_caller]` would give better
    diagnostics.
- **D3. Internal invariant asserts were left as `assert!`.** These are the
  upstream `assert` equivalents that input can't reach; the hook above
  covers them.
- **D4. Commands upstream accepts on empty input now die at load.** Examples
  are `msastats`, `qscore2`, `core_blocks` and `cmp_msa`. Upstream either
  succeeds with zero counts or crashes, depending on the command; Rust dies
  with "Empty FASTA" / "No sequences in input file".
  *Revisit:* allow zero-count output for the commands where upstream
  succeeds.
- **D5. An unwritable `-output` is detected after the alignment has run.**
  Upstream detects it before starting.

## Input handling

- **D6. `\r` is stripped from labels.** Upstream keeps it, which writes CRLF
  junk into output labels. This is a deliberate divergence.
- **D7. Labels are Rust `String`s.** Invalid UTF-8 in labels, in both FASTA
  and mega files, becomes U+FFFD; upstream passes the raw bytes through.
  *Revisit:* store labels as `Vec<u8>`. This touches much of the code.
- **D8. Residue bytes ≥ 0x80 are rejected at load.** Upstream has undefined
  behaviour here.
- **D9. `-` means stdin for every input reader.** Upstream only does this for
  `TextFile` readers.
- **D10. The CLI runs on a 1 GiB-stack thread.** The memory is reserved but
  only committed as it is used. This keeps the recursive tree walks from
  overflowing on deep trees; the Newick parser itself is iterative.
  *Revisit:* make the remaining tree recursions iterative and drop the big
  stack.
- **D11. Very deep trees are slow in some commands.** `-divide_tree` and
  `-permute_tree` are quadratic (`make_subset_nodes`), as upstream is. Left
  as is.

## Behaviour where upstream is broken

- **D12. `Tree::Ladderize` keeps edge lengths with their children.** This
  fixes upstream bug U31. `-perm abc|acb|bca` and permutation ensembles now
  produce exactly what upstream produces with that one-line fix (verified
  against a patched C++ build). Rust also calls `Validate()` in the same
  places C++ does.
- **D13. `-cmp_ref_msas` resets the per-column counts.** It now reports the
  correct Q (0.5519 where upstream says 1.0761 and then asserts).
- **D14. `-letterconf -html` maps the confidence symbols `-letterconf`
  writes to styles.** Upstream always dies with "Bad conf=…".
- **D15. `-transaln` works when input and reference share labels.** Its
  library callback now receives internal global-input keys rather than
  FASTA labels.
- **D16. `-calnout` writes the consensus-sequence alignment.** Upstream
  always dies with `GetGSIByLabel(Cluster0)`. *Revisit:* copy the upstream
  die if strict parity matters more.
- **D17. Degenerate distance matrices are handled.**
  - When all distances are equal, they scale to 0. Upstream divides by zero
    and gets NaN.
  - A NaN distance dies.
  - With one sequence, `-swdistmx` writes `(a);`, as upstream does when it
    doesn't crash.
- **D18. A k-mer self-count of 0 dies.** This happens for sequences shorter
  than the word length. Upstream makes NaN and later asserts.
  *Revisit:* treat the distance as maximal instead of dying.
- **D19. `myipow(0, y)` returns 0.** Upstream divides by zero.
- **D20. `-qscore_oldcode X` reads `X`.** Upstream reads the `-qscore` option
  and so can't be used at all.
- **D21. `-q2` is accepted but reported as not used.** The bench code paths
  don't support QScorer2.

## Library API

- **D22. Each call resets process-global state.** `Muscle::build` and
  `app::main_with_args` call `reset_process_globals()` and take `API_LOCK`,
  so every call behaves like a fresh process (`srand(1)`, options, log,
  quiet). Calls are still serialised. *Revisit:* remove the globals.
- **D23. Global mutexes tolerate poisoning.** They use
  `unwrap_or_else(PoisonError::into_inner)`, so a caught panic doesn't
  disable the library.

## Unsafe / performance

- **D24. Some unchecked indexing stays in the DP kernels.** The forward and
  backward `get_unchecked` calls stay in the default build; their bounds are
  proven at entry. The sparse-matrix fields are now `pub(crate)`, so the
  invariants the unchecked indexing relies on can't be broken from outside
  the crate. With `--features validateinput`, every kernel access is
  bounds-checked. That costs about 0–3% and gives identical output.
- **D25. Mega profiles are cloned for each pair.** This replaces an unsound
  lifetime-erasure trick. The measured cost is within noise. *Revisit:* use
  `Arc` if profiling shows it matters.

## Testing / reference

- **D26. The C++ parity reference must be built with `-ffp-contract=off`.**
  Otherwise, on arm64, FMA contraction changes `LOG_ADD` by one ulp, and
  with it some alignments.
- **D27. Our reference builds keep `assert()` active.** Neither our reference
  nor our ASan build defines `NDEBUG`. Official upstream releases probably
  do, so some upstream failures that abort on an assert here would be
  silent out-of-bounds reads there.
