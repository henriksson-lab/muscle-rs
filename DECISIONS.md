# Decisions to revisit

Choices made while hardening the translation that were judgement calls.
Each entry gives the decision, why it was made, and what changing it would
involve. Policy throughout: byte-identical to upstream on valid input; never
replicate upstream bugs; expensive checks go behind the opt-in
`validateinput` feature.

Numbers such as U173 are the `Old ID`s in [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md). Decisions that are intended
differences from upstream are summarised in [DEVIATIONS.md](DEVIATIONS.md), which refers to the numbers here.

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
- **D7. Labels are Rust `String`s.** Bytes that are not valid UTF-8 (e.g.
  Latin-1 labels) are held as private-use characters U+10FF80..U+10FFFF and
  written as the original bytes, as upstream does (since round 16; they became
  U+FFFD before, which lost names and made different labels equal). Library
  users see those characters; `text_to_bytes` converts them.
- **D8. Residue bytes ≥ 0x80 are rejected at load.** Upstream has undefined
  behaviour here.
- **D9. `-` means stdin only for the readers that support it.** As
  upstream, the readers built on `TextFile` (FASTA, trees, most text inputs)
  read stdin for the name `-`; readers built on `OpenStdioFile` /
  `ReadAllStdioFile` die "Cannot open -" like upstream, and
  `CreateStdioFile` writers create a file named `-` (round-13 wording fix).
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
- **D18. A k-mer self-count of 0 gives the maximal distance, 3.** This happens
  for sequences shorter than the word length. Upstream makes NaN and later
  asserts. muscle-rs died until 2027-01-01 (D238).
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

## Round 2 (sweep / spatter / SW tests / trees)

- **D28 (round 2). Upstream `asserta` failures that input can reach now die
  with upstream's assert text.** This covers bad `-gridspec` sizes or equal
  bounds, a `-spatterspec` that doesn't match the grid names, `-shrink`
  outside (0,1), `-warmup_pct` outside 1..100, an empty accession list,
  a malformed `-substmx` file, `-substmx` without `-gapopen`/`-center`, and
  `-shrub -n 0`. They go through `myassertfail`, so the message is
  `file.cpp(line) assert failed: …` as upstream prints it.
- **D29 (round 2). `-sweep`/`-spatter` stdout is collected and printed at
  the end.** The score lines therefore match upstream byte for byte, apart
  from the `HH:MM N.NMb` progress prefix, which contains the memory use. If
  the run dies partway, the score lines that upstream printed before dying
  are lost. *Revisit:* write them to stdout as they are produced.
- **D30 (round 2). The `-perturb` RNG state in `M3AlnParams` is shared like
  the C++ `mutable` member.** `min_std_rand` is a `Cell`, and
  `muscle3_run` advances the caller's parameters. The state therefore
  carries over between the MSAs of one benchmark run and between `-spatter`
  evaluations, as it does upstream. Since round 19 `-batch` starts every
  set with the given seed, so each output equals that of `-muscle3 -perturb`.
  Upstream shares one state among the sets and threads (a data race), so its
  output depends on the order of the sets and on `-threads`.
- **D31 (round 2). `-blosumpct 70/80/90` still works.** Upstream has only
  the BLOSUM62 matrix and dies with `SetSubstMx_Letter_Blosum(70)`, although
  its gap-parameter table covers 70/80/90. The Rust port has all four
  matrices; since round 16 with the values of upstream's own tables, removed
  in its commit 9e5eb2b (they were twice as large before, which did not fit
  the gap parameters). Other values die with upstream's message. *Revisit:* accept
  only 62 if exact parity matters more.
- **D32 (round 2). `-sweep`/`-spatter` accept `-threads` but run the
  benchmark sequentially.** The output equals upstream with `-threads 1`.
  With more threads, upstream sums Q/TC in a nondeterministic order.
- **D33 (round 2). `-disperse` with fewer than 2 MSAs dies with "Ensemble
  needs at least 2 MSAs".** Upstream segfaults (U40) and has no message of
  its own.
- **D34 (round 2). In `-sweep`/`-spatter`/`-muscle3`, `M3AlnParams` is
  logged as upstream does it.** `SetFromCmdLine(false)` relies on the default
  `DoLog = true`, so the parameter dump goes to `-log` once per grid point
  in `-sweep`, and once per run in `-spatter` and `-muscle3`. Other commands
  that call `SetFromCmdLine` (`-bench`, `-batch`, `-m3refine`,
  `-msaselfscore3`, `-build_prof3`, `-profprof3`) still pass
  `do_log = false`. They were out of scope here.

## Round 2 (pipeline / I/O error paths)

- **D35 (round 2). Input-reachable asserts in guide-tree, UPGMA5 and
  related code die with upstream's assert text.** This covers a `-guidetreein`
  tree that is unrooted, has duplicate leaves or has fewer leaves than
  sequences (`guidetreejoinorder.cpp`, `pprog2.cpp`, `tree.cpp(1504)`);
  `-upgma5` matrices with missing pairs, bad fields or `-eadist` values
  outside [0,1]; `-divide_tree` labels whose LCA is the root; all-zero
  `-hmmin` groups (`hmmparams.cpp` sums); unaligned
  `-profalign` input; and `-make_substmx -minpctid` without `-maxpctid`.
  Some of these are plain `assert()` upstream (`upgma5.cpp:197`,
  `multisequence.cpp:144`, `guidetreejoinorder.cpp:201`), so upstream aborts
  with exit 134 or, under `NDEBUG`, reads out of bounds. Here they all go
  through `myassertfail`, as in D28.
- **D36 (round 2). `-hmmin` values must be finite and non-negative.**
  Anything else dies with "Invalid HMM file, NAME = 'value'". Upstream
  aborts in `LOGEXP1` on a negative transition (U51). It silently accepts a
  slightly negative emission and still writes an alignment. We reject both.
- **D37 (round 2). `-m3select` works.** Like `-muscle3` (U24), it now sets
  the global input before `Muscle3::Run`; upstream always dies with
  `GetGSIByLabel`. The selected MSA goes only to `-output`, never to stdout.
  It is the replicate with the highest self-score. Upstream keeps a pointer
  to a per-thread result that later replicates overwrite, so with U24 fixed
  it writes the last replicate instead (U102, see D101).
- **D38 (round 2). `-` as an output name means stdout only for writers that
  go through upstream `TextFile(name, true)`.** These are `MSA::ToFASTAFile`
  (`-trimtoref`, `-letterconf`, `-maxcc`, `-efabestconf`, `-efabestcols`,
  `-squeeze_inserts`, `-efa_explode`) and `Tree::ToFile` (`-guidetreeout`,
  `-divide_tree`, `-upgma5`, `-upgma5_msa`, `-tree_subset_nodes`,
  `-swdistmx`, …). Writers that use `CreateStdioFile`, such as `-align
  -output` or `-hmmout`, still create a file named `-`, as upstream does.

## Round 2 (kernels / myutils)

- **D39 (round 2). The CLI restores the default SIGPIPE action.** The Rust
  runtime ignores SIGPIPE, so writing to a closed pipe returned EPIPE and
  `eprint!` panicked (the panic hook then panicked too: abort, status 134).
  `install_cli_panic_hook` now sets SIGPIPE back to SIG_DFL. The process is
  then ended quietly by the signal (status 141), as C++ is. The library
  entry points do not change signal handling.
- **D40 (round 2). Write errors on the log file and stderr are ignored, as
  C `fprintf` ignores them.** `log()`, die(), the panic hook, warnings,
  progress and command-line errors no longer panic on EFBIG/ENOSPC/EPIPE.
  The fatal path takes the log mutex with `try_lock` and a bounded retry
  (about 200 ms), so it can never deadlock on it. If a thread holds the
  mutex for longer, the fatal context is left out of the log file but still
  goes to stderr. Two `eprint!` calls in `app.rs::main` (the banner and
  the relayed command stderr) still panic on a full stderr. They were left
  for a follow-up because another change was editing `app.rs` at the time.

## Round 2 (CLI, library API, small commands)

- **D41 (round 2). Text that upstream only logs never goes to stdout.**
  Commands that collected their `Log()` / `ProgressLog()` text and printed
  it on stdout (`-build_prof3`, `-profprof3`, `-msaselfscore3`, `-m3refine`,
  `-super4`, `-super6`, `-upgma5`, `-upgma5_msa`, `-transalnref`,
  `-perturbhmm`, `-profseq`, `-guide_tree_join_order`, `-m3ensemble`,
  `-super7`, `-align -replicates` / `-minsuper`, …) now emit it as it
  happens, to the log and/or stderr as upstream does. `-bench` and
  `-bench_blosums` print what upstream's code prints on stdout (upstream
  itself dies first, U24). The wall-clock "[n / N]" progress lines that
  `Bench::Run` rewrites in place are left out. The two `eprint!` calls left
  over from D40 now ignore write errors too.
- **D42 (round 2). More small commands die on empty, zero-length or
  unaligned input** (extends D4). `-strip_anchors`, `-make_a2m_refseq`,
  `-cmp_msa` and `-qscore_oldcode` now load like upstream's
  `MSA::FromFASTAFile` (duplicate labels kept, upstream case handling), but
  the loader dies with "Empty FASTA" / "MSA not aligned". Upstream asserts,
  reads out of bounds (U33), or, for `-cmp_msa`, writes an empty page and
  exits 0. *Revisit:* allow the empty page for `-cmp_msa`.
- **D43 (round 2). `-transaln` aligns the added sequences without gaps.**
  Gaps in the `-transaln` input are removed before alignment. An unaligned
  `-ref`, or a sequence without letters, dies. Upstream never gets this far
  (D15).
- **D44 (round 2). Options parse like upstream `MyCmdLine`.** A repeated
  option keeps its last value, and the argument after a value option is
  always its value, even when it starts with `-` (`-output -x`,
  `-gapopen -inf`, `-label1 -foo`). An integer that overflows 32 (or 64) bits
  dies with "Integer too large"; upstream wraps silently (U39).
- **D45 (round 2). `-trimtoref` / `-trimtoref_efa` use the reference's
  sequence count** (U38), so they work when test and reference differ in
  size. If there are no common labels, or a sequence differs between test
  and reference, they die with a message.
- **D46 (round 2). In library mode, die() never ends the process.**
  `Muscle::build` switches die() to unwinding before it loads its input, and
  `main_with_args` switches it back when it returns. A second, concurrent
  die() (two worker threads) unwinds too. Worker pools re-raise the worker's
  own panic, so the caller gets the original message. Each call also resets
  the pair-HMM init flag and any loaded Mega profiles (on top of D22).
  *Not changed:* the default Rust panic hook still prints the die() message
  to stderr before `Muscle::build` returns it as `MuscleError`. A quiet
  hook would be process-wide and would also silence the host's own panics.
  `main_with_args` still exits on fatal errors, as documented.
- **D47 (round 3). `-threads` works like upstream `GetRequestedThreadCount`
  everywhere.** The value comes from the parsed options (last one wins;
  `-threads` or `--threads`, also inside a `file:`), not from a scan of
  argv, so `-label -threads` takes `-threads` as the label. The default is the number of CPU cores, capped at the core count,
  and "CPU has N cores, running N threads" is printed once per run. The
  library builder's `threads()` sets the same value. `-uclustpd`,
  `-uclustpd2` and `-super6` now use it too (they used 1 when `-threads`
  was not given). These three pick new cluster seeds in batches of the
  thread count, so their output depends on the thread count exactly as
  upstream's does. Our reference C++ build is single-threaded (OpenMP
  stubbed, so it always runs 1 thread): compare it with `-threads 1`.
  Upstream `-super6` above one thread is not deterministic (U173, D190).
  `-protdists`, `-searchpd` and `-m3select` also cap `-threads` at the
  core count now, as upstream does; their output does not depend on it.
- **D48 (round 3). Hyphen aliases go through the upstream option parser.**
  Rust-only spellings such as `--strip-gappy-cols` or `-max-gap-fract` are
  rewritten to the underscore name first. After that, a run behaves exactly
  as if the underscore name had been typed: same errors, `-version`, log
  header, `[cmd]` line, and "not used" warnings. The `[cmd]` line and the log
  show the underscore name.
- **D49 (round 3). Log timestamps use C `ctime_r` (local time) on Unix**,
  which prints the same text as upstream's `asctime(localtime())`. Other
  platforms print UTC in the same format.
- **D50 (round 3). `-consseq` on empty input writes an empty output and
  exits 0.** This is unchanged; README now lists it as the exception to
  "empty input is rejected". Upstream never gets that far (U13).

- **D60 (round 3). HMM transitions from the command line must not be
  negative; zero transitions work.** A negative `-s_is`, `-s_il`, `-m_is`,
  `-m_il`, `-is_is` or `-il_il` dies with "Invalid -m_is -0.01" (like D36
  for `-hmmin`). NaN and infinity still die in upstream's
  `hmmparams.cpp` sum asserts. Zero is allowed, as upstream allows it. When
  two zero transitions meet (`-s_is 0 -s_il 0`, or such a `-hmmin` file),
  `LOG_ADD(-inf, -inf)` is `-inf` here, so muscle-rs writes an alignment
  where upstream aborts in `LOGEXP1` (U51). Finite inputs give exactly the
  same result as before.
- **D61 (round 3). `-muscle3` rejects NaN and infinite scores and gap
  parameters that upstream aborts on** (U60). A `-substmx` file with a
  `nan`/`inf` score, `-gapopen nan`, or a non-finite `-center` dies with a
  message. `-gapopen inf` (works upstream) and `-gapopen -inf` or a huge
  finite value (upstream dies cleanly with "BitTraceBack DA=0"/"MA=0") stay
  as upstream. The `NWSmall3` assert and the `BitTraceBack` checks now die
  with upstream's text instead of panicking.
- **D62 (round 3). `-make_substmx` loads MSAs like upstream
  `MultiSequence::LoadMFA` and its asserts die with upstream's text**
  (extends D35). Duplicate labels are renamed and warned about, and `*` and
  `~` are not warned about. `-minpctid` above `-maxpctid`, an unaligned MSA
  (U61), rows of different length after lower-case letters are removed, and
  inputs with no amino letters die with the upstream assert text. The log is
  written up to the failing assert. Non-finite scores are written as `nan`,
  `inf` and `-inf`, as C does. `-permute_tree` with an unrooted tree also
  dies with the upstream assert text.

## Round 3 (sweep / MASM / SW / clustering inputs)

- **D70 (round 3). Bad `-gridspec` / `-spatterspec` values die while the
  spec is parsed.** An empty grid spec dies with "Empty grid spec" (upstream
  segfaults, U70). A NaN or infinite number, or one that overflows `float`,
  dies with "Invalid value '...' in spec1='...'". Upstream fails later, with
  `sweeper.cpp(30) assert failed: Lo < Hi` or the `nwsmall3.cpp` assert. A
  grid whose point count overflows 32 bits dies with "Grid too large".
  Upstream wraps the count. It then trips `asserta(!Ok)`, or, if the count
  wraps to 0, evaluates nothing and exits 0. The sweeper's own
  asserts (`sweeper.cpp(30/31/80/82)`, `spatter.cpp(163)`) go through
  `myassertfail`, as in D28.
- **D71 (round 3). `-swmasm` checks that the MASM fits the `-query` Mega
  file.** The feature counts must be equal, and each MASM alphabet must be
  at least as large as the Mega alphabet for that feature. Otherwise it dies
  with "MASM X does not match the features of Y". Upstream reads freed or
  out-of-bounds memory (U71). A larger MASM alphabet is still accepted,
  because upstream handles it without error.
- **D72 (round 3). Malformed `.masm` files die with upstream's messages.**
  These are `Expected N tabbed fields, got M`, `Unxpected end-of-file in
  tabbed text` and the `masm.cpp` / `masmcol.cpp` assert texts. Like
  upstream, a last line without a newline is accepted, and a column index
  that doesn't match its position is not checked. A NaN or positive gap
  penalty in the header dies with `sw.cpp(151/152) assert failed`, as
  upstream does.
- **D73 (round 3). More commands die on an empty sequence.** `-protdists`,
  `-searchpd` (query and `-db`), `-uclustpd` and `-uclustpd2` die with
  "Empty sequence >label" after loading, as `-uclust` does (U02). Upstream
  asserts in `Sequence::GetChar`. All-gap records count as empty too, since
  D223 also in `-protdists`. `-sw` now loads through `LoadInput` as upstream does. It prints
  the "Input: N seqs" line, and it dies on duplicate labels and empty
  sequences. Like `-pprog_tree` and `-eacluster`, it reads a `.mega` input
  by its file extension and (since D163, which supersedes the earlier
  "ignores the `-mega` flag") with the `-mega` flag, as upstream.
- **D80 (round 3). `GetPairs` keeps upstream's cross-profile `i == j`
  skip** (U81). The skip leaves out valid pairs and biases
  the sample. Removing it would change which pairs are sampled, and so the
  alignments `-super4`, `-super5`, `-pprog*` and `-eadistmx_msas` write on
  valid input, so it stays. When too few pairs are found (e.g. two
  one-sequence profiles with `-paircount 1`) upstream dies with the
  `getpairs.cpp(60)` assert; muscle-rs uses all pairs instead (MUSCLE-B058). The `uint` arithmetic in `GetPairs` wraps
  as in C++.
- **D81 (round 3). `-super4` / `-super5` with `-paircount 0` die with
  "-paircount must be > 0"** (U80). Upstream uses `-paircount` as the
  maximum cluster size and allocates without bound when it is 0. The check
  is in `super4_split_big_mfa_random`, so it fires only where upstream
  would loop forever.
- **D82 (round 3). Input-reachable asserts in the M3 and PProg commands die
  with upstream's assert text** (extends D35). This covers `-m3refine` on
  unaligned input, unaligned input to
  `-profprof3`, `-msaselfscore3`, `-build_prof3`, `-upgma5_msa`, `-pprog`,
  `-eadistmx_msas` (`multisequence.cpp(144)`, `alnmsasflat.cpp(13)`), and
  the `-pprog`, `-pprogt`, `-pprog2` list and `-joins` checks (fewer than
  two MSAs, duplicate MSA names, amino mixed with nucleotide, bad join
  lines and join orders). A missing or empty `-joins` name dies like
  upstream's `OpenStdioFile`. (Since round 22 the `-pprog` and `-pprog2`
  lists are read like upstream's and the `-pprogt` list: spaces and blank
  lines count.)
- **D83 (round 3). `-eadistmx` checks its input like `-align`**: "No
  sequences in input file" and "Empty sequence >label" (upstream always
  dies in `-eadistmx`, U19).
- **D84 (round 3). `UClustPD` shows its progress live.** The "Iter [...]"
  lines are printed by `u_clust_pd_run` as they happen, between the "New
  seeds" and "Align" steps, as in upstream. They are still returned in the
  run log. `cmd_uclustpd2` now prints the stats for each pass after that
  pass, as upstream does, so callers no longer print the returned stats.

## Round 4

- **D90 (round 4). An ensemble whose replicates have different numbers of
  sequences dies with "Bad ensemble, different nr seqs"** (U90). This
  covers `-fa2efa`, `-efastats`, `-maxcc`, `-disperse` and `-resample`.
  Upstream upper-cases every replicate over the first one's count and
  overruns a smaller one before its own count check runs.
- **D91 (round 4). More input-reachable asserts die with upstream's assert
  text** (extends D35 and D82). This covers `-profprof3` and `-profseq` with
  amino mixed with nucleotide (`profprof3.cpp(22)`, `profseq.cpp(67)`),
  `-muscle3`, `-msaselfscore3` and `-build_prof3` on nucleotide input
  (`m3alnparams.cpp(141)`), and `-maxcc` when the best MSA has no columns
  (`fasta.cpp(127)`). `-msaselfscore3` and `-build_prof3` now load the MSA
  and set the alphabet before reading the M3 parameters, as upstream does,
  so the "Random number seed" log line comes first again. Upstream leaves
  an empty `-output` file on the `fasta.cpp(127)` failure; muscle-rs writes
  none.
- **D92 (round 4). `-eesort` dies with "Empty sequence >label"** when a
  query or `-db` record is empty, or all gaps (the loader strips gaps), as
  in D73. Upstream asserts in the aligner.
- **D93 (round 4). A failed `-guidetreeout` write leaves no empty `-output`
  file.** Upstream creates `-output` before it builds the tree, so a
  `-guidetreeout` path that cannot be created leaves a 0-byte `-output`.
  muscle-rs dies with the same message and writes nothing.
- **D94 (round 4). Library runs start from fresh process state for the
  alphabet, `-cmp_msa` colours and `-newbench_selectpfams` tables**
  (extends the library API decisions). C++ keeps these in file-scope
  statics that each process starts empty. Without the reset, a second
  in-process `-cmp_msa` run picked different colours.
- **D95 (round 4). `-align` marks the Super5 options used only when it
  hands over to Super5** (`-minsuper`). Small inputs warn "Option
  -paircount not used" (and the same for `-super5_minea1`, `-super4_minea1`,
  `-super4_minea2`) as upstream does. On the `-minsuper` path the options
  `-super5` reads count as used. Upstream cannot run that path (U52), so
  `-super5` is the reference. Unused-option warnings now come in
  `myopts.h` order, as in upstream `CheckUsedOpts`.
- **D96 (round 4). `muscle file: EMPTYFILE` prints the banner and exits
  0**, as upstream does. Upstream checks the raw argument count before it
  expands `file:`, so the usage text is printed only for a bare `muscle`.

## Round 5

- **D100 (round 5). `-transalnref` accepts `.` gaps in the reference and a
  gapped `-input2` sequence** (U100). The reference row's `.` counts as a
  gap, as in upstream `StripGaps`, and the `.` characters are kept in the
  output rows. The `-input2` sequence enters the extended MSA ungapped.
  Apart from those kept `.` characters, the output equals upstream's output
  for the same reference with `-` gaps and an ungapped `-input2`; upstream
  asserts in `transaln.cpp`. The remaining
  `TransAln` and `-transalnref` asserts die with upstream's assert text. An
  empty (or all-gap) reference row or `-input2` sequence dies with "Empty
  sequence >label"; upstream asserts or segfaults in `ViterbiFastMem`. An
  empty `-output` name writes nothing, as upstream `WriteMFA("")`.
- **D101 (round 5). `-m3select` writes the best replicate** (U102; extends
  D37). Its output does not match a U24-patched upstream, which writes the
  last replicate run on the thread that found the best score.
- **D102 (round 5). A successful `-guidetreeout` leaves no `-output` file**
  (extends D93). With `-guidetreeout`, `-align` writes the guide tree and
  stops ("Quitting."), as upstream does. Upstream has already created
  `-output` by then and leaves it empty (0 bytes). muscle-rs does not
  create it.
- **D103 (round 5). More empty-input checks.** An empty input file dies
  with "No sequences in input file" in `-swdistmx` (upstream asserts in
  `swdistmx.cpp`) and `-protdists` (upstream segfaults). `-msaselfscore3`,
  `-build_prof3`, `-profprof3` and `-profseq` die with "No sequences in
  FILE" (upstream segfaults).
- **D104 (round 5). `-profprof3` on nucleotide MSAs dies with
  `alpha2.cpp(17) assert failed: g_Alpha == ALPHA_Undefined`**, as upstream
  (extends D91). Upstream's `M3AlnParams::SetFromCmdLine(false)` has
  already set the amino alphabet, and `SetAlpha` in `alpha2.cpp` refuses
  to change it. No other command sets the alphabet twice in upstream.
  `set_alpha_lc` dies with the same text instead of panicking.
- **D105 (round 5). `-upgma5` and `-upgma5_msa` write the tree through
  upstream's `TextFile(name, true)`**: without `-output` (or with an empty
  name) they die with "Cannot open '' errno=2", and a failed write gives
  "Cannot open 'NAME' errno=N". The other tree writers use
  `Tree::ToFile(name)`, which skips an empty name, as before.
- **D106 (round 5). `-eadistmx_msas` reads its list like upstream
  `ReadStringsFromFile`**: lines are not trimmed and a blank line is an
  empty file name (unlike the `-pprog` lists, D82). An unreadable list dies
  like `OpenStdioFile`. Without `-output` it dies with
  `eadistmxmsas.cpp(10) assert failed: optset_output`. An empty `-output`
  name dies with "Missing output file name"; upstream writes to a null
  `FILE*`.
- **D107 (round 5). Small log and warning fixes.** `-align -replicates 0`
  warns that `-threads`, `-perm`, `-input_order` and the HMM options were
  not used, as upstream does. `-upgma5_msa` uses `-threads`. `-swmasm_seq`
  logs 0 for the start positions of a query with no hit (upstream logs its
  uninitialised values, which come out as 0). The `UClustPD` "remaining"
  count uses `IntToStr` ("12.0k"). `UPGMA5::ScaleDistMx` with one leaf logs
  "Re-scaling, min 0, max 0" and "Scaled min dist 3.4e+38, max 3.4e+38" as
  upstream does (upstream reads past the matrix there).
- **D108 (round 5). `-consseq` uses `-randseed`.** Upstream `-consseq`
  always dies (U13), so it never draws a random number and warns that
  `-randseed` was not used. muscle-rs guesses the alphabet from a random
  sample of the input, so `-randseed` can change the result and counts as
  used.

## Round 6

- **D110 (round 6). Line-list files keep their bytes.**
  `ReadStringsFromFile` readers (EFA files, `-pprog` and `-eadistmx_msas`
  lists, `-bench`/`-batch` accession lists and the other file lists) decode
  each line as lossy UTF-8, as labels are elsewhere (D7). Non-ASCII labels
  and paths pass through unchanged; an invalid byte becomes U+FFFD. Before,
  each byte became one Latin-1 character, which double-encoded UTF-8 labels
  and made non-ASCII paths unopenable.
- **D111 (round 6). Byte-based C string truncation.** Where upstream cuts a
  string by bytes (`substr(0, 20)` on the `-pprog` progress label,
  `%16.16s`, `%12.12s` and `%8.8s` in logs and one die message), muscle-rs
  also cuts by bytes and pads by bytes. A multi-byte character cut in the
  middle becomes U+FFFD instead of the raw partial bytes (and instead of a
  panic). ASCII text is unchanged.
- **D112 (round 6). `-transaln` sets the alphabet and HMM parameters**
  (guessed from the input and reference sequences) before aligning, as
  `-eadistmx` does (extends D15/D43). Before, the pair HMM was
  uninitialised and the added sequences came out scattered. Upstream never
  gets this far (U11). The guess samples at random, so `-randseed` counts
  as used (as in D108), except with an empty input file, where nothing is
  aligned and upstream succeeds.
- **D113 (round 6). `-swsimple2` traces back from the 1-based end cell**,
  as every other `TraceBackBitSW` caller does. Upstream passes the 0-based
  cell and always fails `swsimple2.cpp(367) Path == Simple_Path` (U16,
  `-swsimple2` sibling).
- **D114 (round 6). `-profseq` empty sequences.** An all-gap profile row or
  an empty query dies with "Empty sequence >label", as `-profalign` does;
  upstream asserts in `fwdflat3.cpp` (or dies earlier with `GetGSIByLabel`).
  `-profprof3` with a profile that has no columns (every row empty) dies
  the same way; upstream asserts in `sequence.h` `GetChar`.
- **D115 (round 6). Thread-count reads follow upstream.**
  `CalcEADistMx` (`-eadistmx`), `GetPostPairsAlignedFlat[_mega]` (the
  `-pprog` family and `-eadistmx_msas`) and `ProfSeq` read the requested
  thread count where upstream does, so `-threads` is no longer reported as
  unused there.

## Round 7

- **D120 (round 7). `-transaln` treats `.` as a gap** (extends D15/D100/D112).
  In the reference, `.` counts as a gap, as in `-transalnref`: the MSA
  path and the ungapped reference rows skip it, and the reference rows
  keep their `.` characters in the output. `.` and `-` are both removed
  from the sequences to add. The output equals the output for the same
  reference with `-` gaps, apart from the kept `.` characters. For one added
  sequence it usually equals `-transalnref` with that reference row; the
  two use different aligners, so the placement of equal-scoring gaps can
  differ.
  Before, `.` was aligned as a residue: added rows were shifted against
  the shipped `ref_alns` (which use `.`), and a `.` in an added sequence
  made extra columns. Upstream never gets this far (U11). A reference row
  of only `.`/`-` dies with "Empty sequence >label".
- **D121 (round 7). Command-line arguments are decoded as lossy UTF-8.**
  An invalid UTF-8 byte in an argument (a file name, label, prefix…)
  becomes U+FFFD, so such a path cannot be opened and output file names
  get U+FFFD; upstream uses the raw bytes. Valid UTF-8 (all non-ASCII
  names in practice) passes through unchanged. File names are `&str`
  throughout the code, so carrying `OsString` paths would touch most
  commands and the library API. *Revisit:* together with D7 (byte
  labels).
- **D122 (round 7). `-mega_msas` loads its input like upstream
  `LoadInput`**: the `-input` MSA first, then the `-mega_msas` file
  (Mega format only with `-mega` or a `.mega` name, else FASTA), with the
  usual "Input: …" line. A FASTA argument dies with "No features in
  FILE", naming the `-mega_msas` file, as upstream. The library function
  `mega_msas_from_aln` uses the Mega profiles already loaded.
- **D123 (round 7). `%10.10s` counts bytes** in the `-swdistmx` log and
  `LogAln` (extends D111); `LogAln` labels are right-aligned, as in C.
  `ReadTabbedLine` at end of file dies with upstream's message instead of
  panicking.

## Round 8

- **D130 (round 8). Non-ASCII residue bytes in EFA input are rejected**
  (extends D8). `Ensemble::FromEFA` dies with "Invalid non-ASCII byte 0x..
  in sequence >label", the message FASTA input gives, naming the raw byte
  in the file. Before, such bytes were kept as Unicode characters while
  alignment was checked by byte length, which gave "MSA not aligned" on
  aligned rows, a wrong `IsAligned` assert, or a panic in `Ensemble`.
  Upstream reads them as signed `char`s (U04) and aborts when writing them
  (U130). `msa_from_strings2` also rejects a non-ASCII character, for
  library callers, so byte lengths and column counts always agree. Labels
  and MSA names may still be non-ASCII (D7). The `GetFastaSeq` reader
  (aligned FASTA for `-qscore`, `-strip_gappy*`, `-make_a2m`, …) is
  unchanged: it warns "Invalid byte hex .. in FASTA sequence data,
  ignored" and drops the byte, as upstream does where `isalpha` is false
  for bytes ≥ 0x80 (the C locale on glibc; macOS's `isalpha` accepts some
  Latin-1 letters and keeps them). No EFA input that worked before is
  rejected now: every EFA with such bytes already died or panicked.
- **D131 (round 8). Small log and parser fixes.** The `SimpleCluster` log
  pads and truncates labels by bytes (`%8.8s`, as D111). `UPGMA5`
  distance files drop every '\r', as `ReadLineStdioFile` does, not only a
  trailing one. The `-transalnref` duplicate-label warning keeps the
  plain `WARNING:` form: muscle-rs never prints upstream's
  `file.cpp(line):` prefix on warnings.
- **D132 (round 8). `-mega_msas` writes amino letters in the AA feature
  file** (U132; fixes upstream garbage on valid input, like D12/U31).
  Upstream writes every residue of `<prefix>AA` as the byte 0xFF, so the
  AA file now differs from upstream on valid input; the other feature
  files are unchanged. Feature letters 26-51 map to `a`-`z` (upstream:
  `'a' + Letter`, which gives `{` and beyond). A row with more residues
  than its Mega profile dies with "Sequence >label has more residues than
  its Mega profile (N)" before any file is written (U131: upstream reads
  past the profile).


## Round 9

- **D140 (round 9). More option and input asserts die as upstream does**
  (extends D28). `-efa_bestcols -max_gap_fract` outside [0, 1], NaN
  included, dies with `efabestcols.cpp(17) assert failed: MaxGapFract >= 0
  && MaxGapFract <= 1.0`. `-m3ensemble -n` and `-replicates 0` die with
  upstream's `!optset_n` and `Replicates > 0` asserts. Upstream converts
  `-replicates` with `int()`, so values from 2^31 to 2^32-1 turn negative
  and fail the same assert; muscle-rs dies the same way instead of running
  billions of replicates. Unlike upstream, no empty `-output` file is left
  behind. Malformed `-newbench_selectpfams` TSV rows (field count, `Lo <
  Hi`, `Hi <= L`, one species and length per UniProt id, `Lo > 0`) die with
  upstream's assert text, as does a `-newbench_pfamgroups` domain field
  not starting with `PF`. `WriteLetterConfJalView` mismatches die instead
  of panicking. A hand-edited `.masm` with no `AA` feature, or an `AA`
  feature that is not 20 letters, dies in `MASMCol` with upstream's
  `masmcol.cpp` asserts (lines 10, 12, 66). Upstream reaches the line 10
  and 12 asserts only from `-swmasm -log`, whose alignment text needs the
  MASM consensus; without `-log` it never builds the consensus and scores
  such a file normally, and muscle-rs now does the same (D150). Stock
  upstream often stops earlier at its SW off-by-one assert (U16); the
  U16-patched binary prints the same assert texts.
- **D141 (round 9). `-newbench_selectpfams` reads its argument.**
  Upstream treats the argument as the output file and always reads the
  hardcoded `d:/int/afdb_swissprot_bali/out/pfam_regions_intersect.tsv`
  (it ignores `-output`). muscle-rs reads the argument as the PFAM regions
  TSV and writes the selected rows to `-output`. Given the same TSV the
  rows are identical. Likewise `-newbench_pfamgroups` writes its FASTA and
  TSV files under `<-output>/fa/` and `<-output>/tsv/` (default `.`),
  creating them as needed, where upstream uses the hardcoded
  `d:/int/newbench/fa/` and `d:/int/newbench/tsv/`; a missing input file or
  an unwritable directory dies instead of panicking. These are
  developer-only commands, and the upstream paths cannot exist outside the
  author's machine. Without `-output` (round 10) `-newbench_selectpfams`
  dies with "Must set -output" before reading anything, since the rows
  would be computed and thrown away; upstream writes them to the file
  named by the argument.
- **D142 (round 9). Log-only output and small fixes.** `-test_malloc`
  prints its lines only through `ProgressLog` (stderr and log), and
  `-swsimple2` writes its `Score` line only to the log file, as upstream's
  `Log()` does; neither writes to stdout any more. `-make_a2m`,
  `-strip_gappy_rows`, `-strip_gappy_cols` and `-strip_gappy` print a NaN
  or infinite `-max_gap_fract` as C does (`nan`, `inf`), not Rust's `NaN`.
  The EFA non-ASCII check (D130) skips lines between `<name` and the first
  `>` of that MSA, which `MSA::FromStrings` discards, so such a file is
  accepted as upstream accepts it.
- **D143 (round 9). Zero-column `-efa_bestconf` and NaN `-upgma5`
  distances die.** `-efa_bestconf` on an MSA with no columns dies with
  `fasta.cpp(127) assert failed: uColCount > 0`, as `-efa_bestcols` and
  `-maxcc` do (D91); upstream takes the median of an empty vector and
  crashes. `-upgma5` dies on a NaN distance when it reads the matrix
  ("UPGMA5::ReadDistMx, distance matrix contains NaN (line N)", or
  `ReadDistMx2` for `-reseek`), whatever the linkage (D17). Upstream's
  `std::min`/`std::max` let NaN through to a `Tree::AssertAreNeighbors`
  failure, and Rust's `f32::min`/`max` dropped it, so `-linkage min|max`
  used to exit 0. Infinite distances and valid input are unchanged.


## Round 10

- **D150 (round 10). Overflow-free work split; log-only `-swmasm` text;
  small fixes.** Rust's worker threads take contiguous chunks of the work
  items (upstream hands them out one at a time under a lock); the chunk
  bounds `count * t / threads` are now computed in 64 bits
  (`chunk_bounds`). In 32 bits they overflowed once `count * threads`
  reached 2^32 (for example 10000 sequences and 86 or more threads), which
  dropped `-protdists`/`-searchpd` rows or panicked in `-align`. Chunks for
  smaller inputs are unchanged, and output never depends on the thread
  count. The Rust-only closed-form pair index in `MPCFlat` and the progress
  throttle's divisor are also computed in 64 bits. `ViterbiFastMem`'s
  "seqs too long" check uses a 64-bit `LA*LB`, so very long sequences die
  with that message where upstream's 32-bit product wraps and skips the
  check. `-swmasm` builds the local-alignment text (MASM consensus and
  query `AA` string) only while a log file is open, as upstream's
  `WriteLocalAln_MASM` returns at once for a null `FILE*`: a query Mega
  without an `AA` feature, or a MASM without a usable `AA` feature, now
  scores and exits 0 without `-log`, and with `-log` dies with upstream's
  `logaln_masm.cpp(16) assert failed: PI != UINT_MAX` (was a panic) or the
  `masmcol.cpp` asserts (D140). The library's `cmd_swmasm` return value has
  the alignment blocks only while a log file is open. `-sw`,
  `-transalnref` and the other log writers have no such early return
  upstream, so nothing changes there. Malformed `-newbench_pfamgroups`
  rows die with upstream's `cmd_newbench_pfamgroups.cpp(184) FieldCount >=
  7` and `(186) FieldCount == 3*PFCount + 4` asserts (extends D140; the
  field count is compared in 64 bits, so a huge PF count cannot wrap).
  `-efa_bestcols` prints upstream's per-column progress line
  (`efabestcols.cpp:33`). A negative or NaN gap open/extend in the `.mega`
  header makes `-masm_train` die with upstream's `masm.cpp(103) GapOpen >= 0` / `(104) GapExt >= 0` asserts
  instead of panicking.
- **D151 (round 10). Pair counts in 64 bits.** All-pairs counts
  `n*(n-1)/2` (`-align`/MPC, `-protdists`, SW and EA distance matrices,
  k-mer distances, guide-tree nodes) are computed in 64 bits
  (`pair_count_of`). Upstream's 32-bit product wraps from 65537 sequences
  on and then indexes garbage; muscle-rs gets the exact count up to 92682
  sequences and beyond that, where the count no longer fits in 32 bits,
  dies with "Too many sequences (N), pair count P exceeds 32 bits" instead
  of wrapping. Inputs this large need far more memory than these
  all-pairs commands could use anyway; smaller inputs are unchanged.

- **D152 (round 10). `-m3select` ties go to the lowest replicate.** Exact
  self-score ties between replicates are broken by the lowest replicate
  index. Upstream keeps whichever tied replicate its OpenMP schedule finishes
  first; with one thread that is the lowest index, so single-threaded output
  is unchanged and multi-threaded output no longer depends on scheduling.
  Revisit if upstream changes its selection rule.

- **D160 (round 11). Empty sequences die in the MUSCLE3-family commands.**
  `-muscle3`, `-m3ensemble`, `-m3select`, `-batch`, `-build_prof3`,
  `-msaselfscore3` and `-upgma5_msa` die with "Empty sequence >label" (as
  `-align` does) when a loaded record has no letters, e.g. a header-only
  FASTA or a file whose only line breaks are '\r'. Upstream asserts in
  `Sequence::GetChar` (or crashes) on these inputs; muscle-rs previously
  exited 0 with an empty or trivial output. An all-gap row of an aligned
  input is not empty and is still accepted (upstream accepts it too).
  `-m3ensemble` never works upstream (U56, D31: `SetSubstMx_Letter_Blosum`
  die), so its check follows `-muscle3`, which it runs internally.

- **D161 (round 11). `-newbench_pfamgroups` reads lines like C++
  `ReadLineStdioFile`.** Every '\r' is dropped (not only a trailing one), a
  final unterminated line counts only if non-empty, and blank lines are
  passed to the line parser, which fails the upstream assert
  `cmd_newbench_pfamgroups.cpp(184) FieldCount >= 7` as C++ does (they were
  skipped before).

- **D162 (round 11). Library API input and error reporting.**
  `MuscleBuilder::input_fasta` text goes through the same `TextFile` FASTA
  loader as `input_file` and the CLI (duplicate-label renaming, label and
  line-end rules, non-ASCII rejection), so the two give identical results
  and errors. `input_file` loads through the CLI's `LoadInput` path, so a
  name ending in `.mega` is read as a Mega profile, as `-align FILE.mega`
  does. `build()` installs a panic hook for its duration (under `API_LOCK`)
  that keeps panics on the build thread and the worker threads it spawns
  (a thread-local flag passed to every worker) off stderr; die() messages
  and internal-error messages are returned unchanged as `MuscleError`.
  Panics on other threads go to the previously installed hook, which is
  restored when `build()` returns. With `RUST_BACKTRACE` set, internal
  errors (not die() messages) are still passed to the previous hook, as in
  the CLI hook. The CLI's own hook is unchanged.

- **D163 (round 11). Every `LoadInput` command honours `.mega` and
  `-mega` as upstream.** C++ `LoadInput` reads a Mega profile when
  `opt(mega)` is set or the input name ends in `.mega`. muscle-rs publishes
  `-mega` once per run (`set_load_input_mega_opt`, reset for library runs)
  and `load_input` reads it, so `-align`, `-super4`, `-super5`, `-super6`,
  `-super7`, `-uclust`, `-eacluster`, `-pprog_tree`, `-sw` and `-mega_msas`
  all behave alike. `-uclust` now loads through `load_input` (it read only
  FASTA). `-super7 -mega` runs `cmd_super7` as upstream does (upstream's
  `super7_mega` command is commented out in `cmds.h`; muscle-rs routed
  `-mega` to its translation, which dies "_mega"); `cmd_super7_mega` is no
  longer reachable from the CLI. These commands no longer warn "Option
  -mega not used". Supersedes the `-mega` part of D73. Verified against
  C++ for each command with a `.mega` name, with and without `-mega`, and a
  name without the extension, with and without `-mega`. The C++ crash for
  `-sw m1.txt -mega` is the known U101 (`-sw` without `-log` writes to a
  null `FILE*`), not a Mega bug.

- **D170 (round 12). `-align FILE.mega -minsuper N` handing over to Super5
  dies like `-align -mega`.** Upstream `cmd_align` has loaded the input
  when it calls `cmd_super5`, which loads it again: for FASTA that is U52
  (muscle-rs runs Super5), for a `.mega` name the second `Mega::FromFile`
  asserts (`mega.cpp(129)`, U52 Mega variant). Super5 cannot use Mega input,
  and upstream's own message for `-align m1.txt -mega -minsuper N` is
  "-super5 does not support -mega, use -super7"; muscle-rs now gives that
  message whenever Mega is loaded at the hand-over (`.mega` name or
  `-mega`), instead of an internal assertion. FASTA `-minsuper` output is
  unchanged. `-align`→`-super5` is the only command that hands over to
  another `LoadInput` command (checked all `LoadInput`/`Mega::FromFile`
  callers upstream and all `load_input`/`mega_from_file` callers here).
- **D171 (round 12). Library `build()` and the panic hook.** Called from a
  thread that is already panicking (e.g. from a `Drop` during unwinding),
  `build()` neither installs nor restores the quiet panic hook
  (`take_hook`/`set_hook` would panic and abort the process); its errors are
  still returned as `MuscleError` but the host's hook sees them. A hook the
  host installs with `set_hook` while a `build()` runs is replaced when the
  previous hook is restored (documented in README and `build()` docs). The
  tests in `tests/api.rs` that swap the hook are serialised with a shared
  mutex so the parallel test runner is reliable. `LOAD_INPUT_MEGA_OPT`
  staying set after a `main_with_args` run is harmless: every run (CLI and
  `build()`) resets it first.
- **D172 (round 12, revised round 13). Mega values that make the
  pair-HMM scores NaN die where upstream aborts.** `Mega::FromFile` clamps
  frequencies below `VERY_SMALL_FREQ` (negative values and `-inf`
  included) but lets NaN and `+inf` through, and takes any feature weight.
  Upstream aborts in `LOGEXP1` (U170) when a bad value is used in a scored
  pair: a NaN or `+inf` frequency of a letter (or letter pair) a profile
  uses, a NaN/infinite weight, or a finite weight so large that the
  weighted scores overflow. A bad value on a letter no aligned pair uses is
  harmless upstream (exit 0, same output). muscle-rs mirrors that exactly:
  the Mega forward and backward passes use `log_add_hack_chk`, which
  records the `LOG_ADD` inputs on which `LOGEXP1`'s `assert(x >= 0)` fails
  (`x - y` NaN; two `-inf` only when zero HMM transitions make them
  legitimate, D60) at no measurable cost, and the pass then dies with
  "Invalid mega file FILE, frequency 'nan'" / "feature weight '...'" (the
  first NaN/infinite value in the file, if any) or "scores overflow
  (frequency or feature weight too large)"; the total-probability sum does
  the same check. Loading never dies, so `-masm_train`, `-swmasm` and
  `-swmasm_seq` work with such files as upstream. Round 12 flagged the
  file at load time, which died on unused values and missed overflow.
  Valid Mega output is unchanged (`-align` parity on all `test_data/mega`
  at 1/4/18 threads).
- **D173 (round 12). `-permute_tree` on a two-leaf unrooted tree.** A
  Newick tree without parentheses such as `a:1,b:2;` is read as unrooted
  with no internal node; upstream `Tree::ToFile` then indexes with
  `UINT_MAX` (bus error, U171). muscle-rs dies in the unrooted tree writer
  with "Cannot write unrooted tree with N nodes and no internal node",
  before any output file is created (upstream leaves an empty
  `x_ABC.newick`). The parenthesised `(a:1,b:2);` and one-leaf `a;` work
  as upstream.
- **D174 (round 12). `-addconfseq` confidence range asserts.** The
  `ConfToChar1`/`ConfToChar2`/`ConfToChar_1` range checks fail through
  `myassertfail` with upstream's text and line (`addconfseq.cpp(7/17/27)
  assert failed: Conf >= 0 && Conf <= 1`), not a Rust assert ("Internal
  error"). A one-row MSA with a gap column (NaN confidence) reaches it, as
  upstream does.
- **D175 (round 12). `-m3refine` on an MSA with an all-gap row.**
  Superseded by D238: such rows are now accepted. Each of
  the 32 iterations splits the rows into three random contiguous blocks
  and projects them (all-gap columns deleted). A block of only all-gap rows
  has no columns and upstream segfaults in `NWSmall3` (U172). muscle-rs
  died at that point with "-m3refine: sub-alignment of all-gap rows has no
  columns (>label)", not up front: with a lucky split upstream completes,
  and the iterations before the failing one log as upstream. Other
  `NWSmall3` callers (`-muscle3`, `-m3select`, `-m3ensemble`, `-pprog3`,
  `-profprof3`) align whole profiles of loaded MSAs or sequences with
  letters (D160), never a projection, so an all-gap row there still has
  columns and stays accepted as in D160.
- **D176 (round 12). `-super7` multi-shrub joins run upstream's checks.**
  The shrub joins use the strict `PProg::AlignAndJoin` (the
  `AssertSeqsEq`/`AssertSameSeqsJoin`/`AssertSameLabels` checks C++ always
  runs), so a `-guidetreein` leaf repeated across shrubs dies with
  upstream's "pprog2.cpp:32 AssertSameSeqs dupe GSI1=N" instead of
  writing a sequence twice (extends D35). With one shrub upstream aligns
  the input without using the tree's leaves, and so does muscle-rs. Valid
  input output is unchanged. Since round 22 every `PProg::AlignAndJoin` runs
  the checks, as upstream.
- **D177 (round 12). Unused-option warnings for `-align -threads` and
  `-super7 -distmxin`.** `-threads` counts as used only when
  `get_requested_thread_count` runs, i.e. when MPC has two or more unique
  sequences (as upstream's `GetRequestedThreadCount`), so `-align` on one
  sequence or identical sequences warns "Option -threads not used".
  `-super7` reads `-distmxin` only when `-guidetreein` is not set, so with
  both it warns "Option -distmxin not used".

- **D180 (round 13). `-mustang_core` honours `-max_gap_fract`.** Upstream
  squeezes inserts with `GetMSAColIsAligned`, which classifies columns by
  gap fraction when `-max_gap_fract` is set (case otherwise); muscle-rs
  always used the case rule, so the output differed. The option is now
  passed through and marked used where upstream reads it; `-output` is
  marked only after the `MINCORECOLS` check, so fewer than 10 aligned
  columns warns "Option -output not used" as upstream. In
  `-newbench_selectpfams` the same call sits in `Trim()`, which upstream
  never calls (its caller is commented out), so nothing changes there.
- **D181 (round 13). M3 parameter options reach every `SetFromCmdLine`
  caller.** `-build_prof3` and `-profprof3` now pass `-blosumparamset` and
  `-kmerdist` (the gap parameters, hence the output, changed);
  `-bench` and `-batch` log the parameter block as upstream's default
  `DoLog = true` does (completes D34); `-align -minsuper` passes
  `-super4_minea1/2` to Super4 like `-super5`. With `-substmx`, upstream
  never reads `-blosumpct`/`-blosumparamset` in `SetFromCmdLine`, so they
  are reported unused (except `-blosumpct` in `-sweep`/`-spatter`, which
  read it directly).
- **D182 (round 13). Ensemble MSA-path lists apply `-basename` and
  `-intsuffix` in every command.** Upstream `Ensemble::FromFile` reads them
  in `FromMSAPaths` for any input that is not EFA, so `-efa_explode`
  file names, the `<name` lines of `-addconfseq`/`-trimtoref_efa` output
  and the names printed by `-efastats` & co. depend on them; muscle-rs
  applied them only in `-fa2efa`. They are now a process-global setting
  (reset by the library API) read by `ensemble_from_file`, marked used
  only on the paths branch after the "Empty ensemble" warning (now
  printed), and `-fa2efa` prints upstream's three progress lines.
- **D183 (round 13). `-savedir` dumps every PProg join.** Upstream
  `PProg::AlignAndJoin` and `JoinByPrecomputedPath` write
  `SAVEDIR/joinN` after each join whatever command runs them (`-super4`,
  `-super5`, `-super6`, `-super7` shrub joins, `-pprogt`, `-pprog_tree`),
  and read `opt(savedir)` only then. `-savedir` is now a process-global
  setting used by all PProg joins and marked used per join; `-align`
  (never a PProg join) still warns that it is unused, as upstream.
  Verified file-identical (join files included) against upstream and the
  U16-patched build for `-super4/5/6/7`.
- **D184 (round 13). Option sweep: "not used" warnings follow upstream's
  read paths.** All 106 `cmds.h` commands were traced for every option
  upstream reads (table in the round-13 notes, `optmatrix.txt`). Options
  read only on some paths are now marked where the read happens instead
  of in the static per-command table: `-input_order` in the MPC/Super5
  sort (so one unique sequence, or all-singleton clusters, warns),
  `-threads` in `get_requested_thread_count` (`-uclust` on one
  sequence), `-nt` per `-perturbhmm` iteration, `-guidetreeout` only on
  the non-random-order `-muscle3` path, `-maxpctid` only with
  `-minpctid`; the static table skips `-amino` with `-nt` (eacluster,
  super4/5/6), `-scaledist` with `-reseek` and `-eadist` with either
  (`-upgma5`), and `-shrub` no longer marks `-n` (upstream reads `opt_n`
  directly). Output was unaffected by these.
- **D185 (round 13). More upstream assert texts.** Missing required
  options die with upstream's assert text and order instead of "Must set
  -X": `-uclustpd`/`-uclustpd2`/`-searchpd` (`-maxpd`, then `-db`, then
  the `-output` check), `-sweep` (`-gridspec`), `-pprog_tree`
  (`-guidetreein`), `-m3ensemble` (`-output` unset; an empty value still
  says "Must set -output"), `-transalnref` (`-input2`, `-output`,
  `-label`), `-mega_msas` (`-input`); `-newbench_pfamgroups` with an
  unknown label and the three `tracebackbitmem.cpp` asserts (reachable
  through `-mega2` with huge weights or gap scores) use upstream's text
  too, not a Rust panic. `-test_sw_aa` ignores its argument and runs
  10000 iterations, as upstream.
- **D186 (round 13). Left as is: `-spatter` check order.** Upstream
  checks `-warmup_pct` first and the other `-spatter` options after
  loading the benchmark, and never checks `-spatterspec` (it then fails
  `spatter.cpp(146)`); muscle-rs checks all seven up front with "Must set
  -X". Only the error text of an invalid command line differs, and
  moving the checks would need the bench loader to run first; not worth
  the churn.
- **D187 (round 13). Labels with an embedded NUL byte are kept whole.**
  Upstream's C strings cut such a label at the NUL; muscle-rs writes it
  out unchanged (documented in the README differences). No tool writes
  such labels.
- **D190 (round 14). `-super6` cluster distances are computed serially.**
  Upstream's parallel `CalcClusterDistMx` races on its pair counters and on
  the global random generator (U173), so with `-threads` > 1 its guide tree
  changes from run to run. muscle-rs computes the pairs one after another,
  in upstream's `-threads 1` order, giving upstream's `-threads 1` matrix
  at any thread count. Revisit if this step is ever parallelised: the
  random draws would have to be taken in pair order first.
- **D200 (round 15). A private `rand()` stream.** Refinement draws from C
  `rand()` (seed 1) in upstream. muscle-rs called the platform's `rand()`,
  whose state is shared with a program using the library: the host's calls
  changed our alignments, and ours its numbers. `CRand` now implements the
  macOS, glibc, musl and Microsoft generators, so output still equals an
  upstream binary built on the same platform. Other platforms get the glibc
  stream, which may differ from their own `rand()`. *Revisit:* add their
  generator if that matters.
  Upstream's output can therefore differ between platforms: `-super7` on
  `BB11005.mega` does for macOS and Linux, so `tests/data` has a file for each.
- **D201 (round 15). Unknown protein distances (U181).** −1 is never a hit
  in `-searchpd` / `-uclustpd` / `-super6` clustering; averages skip it; and
  in distance matrices for trees (`-upgma5_msa`, `-super6`) it becomes twice
  the largest known distance (1 if none is known), so those pairs join last.
  The factor two is arbitrary and affects average-linkage heights. `-protdists` still prints −1, meaning "none".
- **D202 (round 15). Upstream bugs found in copied code are now fixed even
  where upstream runs to completion** (U180-U189). This changes output from
  upstream for `-make_substmx` with `-minpctid`, `-letterconf` with
  `-max_gap_fract` below 1, `-super5` when a cluster has members with inserts
  of different lengths (U180), `-super7` on nucleotides, `-addconfseq`
  hundredths digits such as 0.29, and inputs with unknown protein distances.
- **D203 (round 15). `main_with_args` needs a large stack for very deep
  trees.** Only `main()` starts the 1 GiB thread (D10); this is documented
  on the function rather than starting a thread inside a library call.
- **D204 (round 15). Consensus letters for nucleotides are `T`, not `U`.**
  The port followed `alpha.cpp`, where the later `U` entry wins; the upstream
  build uses `alpha2.cpp`/`alpha3.cpp`, where letter 3 is `T`. RNA input
  therefore also gives a `T` consensus in `-consseq` and `-calnout`.
  *Revisit:* write `U` when the input has `U` and no `T`.
- **D205 (round 15). `msa_get_char` checks only its own row.** It used to
  compare the lengths of all rows for each character, which made column
  commands quadratic in the number of sequences.
- **D210 (round 16). RNA is read as DNA for protein and BLOSUM62 distances**
  (U198). These commands were written for proteins; on nucleotides they score
  A, C, G and T as amino acids. That is kept, so DNA output still equals
  upstream. *Revisit:* use a nucleotide matrix, or refuse nucleotides.
- **D211 (round 16). The nucleotide guess skips gaps** (U203). Each of the 100
  random positions that hits a gap moves on to the next letter of that row, so
  the random draws, and all results on ungapped input, are unchanged.
- **D212 (round 16). `-transaln` aligns each new sequence to every reference
  row** and uses the one with the most letters expected to be aligned
  correctly, i.e. expected accuracy times the shorter length (U204); the first
  one wins a tie. Accuracy alone would pick short fragments (round 17). This costs one pair alignment per new sequence and row.
  *Revisit:* preselect rows by k-mers for large references.
- **D213 (round 16). `-eesort` ranks by the best query** (U206). Same result as
  upstream for one query.
- **D214 (round 16). More upstream bugs fixed where upstream runs to
  completion** (U209-U211). `-uclust` now clusters; `-hmmin` for the wrong
  alphabet dies; labels that Newick can't hold unquoted are quoted in guide
  trees, others are written as before.
- **D215 (round 16). Left as upstream.** `-guidetreeout` has no leaf for
  duplicate sequences, which were removed before the tree was built, so
  `-super7 -guidetreein` rejects such a tree. `-perm` breaks ties by label.
  Sequences that differ only in T/U are not duplicates. The refinement random
  stream runs on between the replicates of `-stratified`.
- **D216 (round 16). Files that are opened twice may not be pipes.** EFA input
  and the reference of `-letterconf` die with "is a pipe, a regular file is
  needed" (U213).
- **D217 (round 17). The muscle3 tools refuse nucleotides** (U207): also
  `-m3refine`, `-profprof3`, `-bench`, `-batch`, `-sweep` and `-spatter`, where
  upstream passes a constant `IsNucleo = false` to the check in `-muscle3`.
- **D218 (round 17). Command-line arguments and file names may be any bytes**
  on Unix, like labels (D7).
- **D219 (round 17). Options that upstream ignores or half applies** (U214-U218).
  `-super4 -perm all` writes four files as `-super5` does. `-input_order`
  orders the whole output of `-super4`, `-super6` and `-super7`. A `-gridspec`
  without `gapopen` or `center` uses the command-line or default value.
  `-hmmout` includes `-s_is` etc. `-build_guide_tree`, empty upstream, dies.
  `-cmp_ref_msas -max_gap_fract` had no effect until D238.
- **D220 (round 17). Scoring fixes** (U219, U220, U222). `-efastats -ref` skips
  lower-case columns (and so, like the other scoring commands, dies on a
  column with mixed case or a reference without upper-case columns), and TC skips columns with a single letter. TC of
  ordinary references with three or more sequences is unchanged.
- **D221 (round 17). `-uclustpd`, `-uclustpd2` and `-super6` compute the
  distances of one search in parallel** when the sequences are long enough to
  pay for the threads. Ties go to the first centroid, as with one thread.
- **D222 (round 18). `%g` follows the C standard.** The macOS C library prints
  an exact tie such as 1005 with `%.3g` as `1.00e+03`; muscle-rs prints
  `1e+03`, as glibc does. Seen only in progress and log text.
- **D223 (round 18). `.` is a gap everywhere** (U223, U225), and `-muscle3` and
  `-protdists` remove gaps from their input (U228). Output differs from
  upstream only for input with such gaps.
- **D224 (round 18). `-tree_subset_nodes` ladderizes only with `-right`**
  (U226). Upstream means to ladderize always, but doing so would change its
  default output, which is a correct tree.
- **D225 (round 18). `-letterconf` keeps upstream's symbols** in its FASTA
  output although upstream's help promises digits; our help lists the symbols.
  `.` means 0.3 there and cannot be told from a `.` gap of the reference.
  `-html` and `-jalview` decide by the reference row (U224).
- **D226 (round 19). Columns without letters have confidence 0** (U230). They
  still count as columns, and the alignments are written with them.
- **D227 (round 19). `-mega2` applies the feature weights once** (U232), so its
  alignments differ from upstream's. The log-odds matrices of a Mega file are
  weighted already: for A/A of the bundled files,
  weight x ln(P / (f x f)) is the value in the file. `-swmasm` uses them so.
- **D228 (round 19). The steps upstream runs in parallel are parallel here
  too**: the pairs of a profile join (`-super4/5/6/7`, `-pprog*`), the centroid
  search of `-eacluster`, `-eadistmx`, `-upgma5_msa`, `-profalign`, `-profseq`,
  `-m3ensemble` and `-batch`; also `-uclust` and `-transaln`. Results are taken
  in index order, so the output does not depend on `-threads`. The searches
  align the next few candidates ahead and drop those after the accepted one,
  which costs some CPU time. A failure among the dropped ones is ignored. If
  several items fail, the library reports the first one, as in a loop; the
  command line reports the one that fails first in time. Still serial:
  `-bench*`, `-sweep`, `-spatter` and the cluster distances of `-super6`
  (D190), which draw random numbers.
- **D229 (round 19). `muscle3_run` finds sequences by its own input**, not by
  the global input, so that several runs can work at once.
- **D230 (round 20). Only the tree commands join the closest clusters**
  (U238): `-upgma5`, `-upgma5_msa`, `-swdistmx`. Up to the first wrong join the
  tree, with the order of its children, is upstream's. The aligners
  (`-super7` too, which builds its tree like `-swdistmx`) keep upstream's
  guide trees, because changing them changes the output of `-align`
  on all bundled files without a clear gain (Q against the references:
  BB11005 0.568 to 0.547, BB11006 0.562 to 0.576, others equal).
- **D236. U81 and U238 stay as upstream in the aligners; settled.** A guide
  tree and a sample of pairs are heuristics: they are judged by the alignments,
  and nothing shows that the alignments get better with the changes. Take this
  up again only with a benchmark that does. The tree commands differ (D230),
  because there the tree is the result.
- **D231 (round 20). `-super5`, `-uclust` and `-eacluster` differ from upstream
  where the best cluster shares exactly one word** (U239). In 84 random subsets
  of the bundled families the `-super5` alignment changed for 6; Q rose for one
  and fell for none.
- **D232 (round 20). `-masm_train` finds sequences in the Mega file without
  regard to case**, an exact match first (extends D227/U234).
- **D233 (round 21). The translation keeps upstream's structure.** A
  translated function does what its C++ counterpart does, for all its callers.
  Behaviour that only one command should have goes into a function of its own,
  called from that command: `upgma5_closest.rs` for `-upgma5`, `-upgma5_msa`
  and `-swdistmx`, while `UPGMA5::Run` and `CalcGuideTree_SW_BLOSUM62` (shared
  with `-super7`, as upstream) are plain translations. Helpers that several
  modules share and upstream does not have are limited to I/O, formatting,
  options and threads, and to input checks and bug fixes that must be the same
  everywhere (`die_on_empty_seq`, `die_if_nucleo`, `rna_to_dna`,
  `pair_count_of`, `prot_dist_is_hit`, `replace_unknown_prot_dists`). Upstream's separate
  copies of code stay separate: the protein distance of a pair in
  `protdistpair.rs`, `uclustpd.rs`, `protdists.rs`, `searchpd.rs` and
  `gtbnode.rs`.
- **D234 (round 21). Kept as upstream:** `-bench_blosums`, `-m3ensemble` and
  `-m3select` use the linkage `min` of a new `M3AlnParams`, while `-muscle3`,
  `-bench` and `-batch` use `biased` and read `-linkage`. A tab in a label is
  written as it is, so tabular files with such labels cannot be read again.
- **D235 (round 23). `Muscle3::Run`, `Muscle3::RunRO` and `PProg3::Run` call
  the functions upstream calls**, instead of closures that each of eight callers
  wrote out. Copies of functions that only tests used are gone: the serial
  `cmd_searchpd` and `cmd_protdists`, `mpc_flat_cons_iter` with a closure, and
  the `_cpp_literal` variants in `eacluster.rs`, `eadistmx.rs`, `searchpd.rs` and
  `hmmparams.rs`. The tests run the functions that the commands use. The model
  of upstream's object manager in `objmgr.rs` is still used by tests only.
- **D237. SIMD is chosen at run time and is not public.** Rules for SIMD code:
  - One binary must run on every CPU of its architecture: no `target-cpu` or
    `target-feature` flags. Use `fearless_simd` (`dispatch!` on `Level::new()`);
    where it does not suit, const generics over the number of lanes with
    detection in a caller.
  - Keep it in private modules (`mod`, `pub(crate)`), with no SIMD types in
    public signatures. The translated function keeps its name and signature.
  - Results are bit-identical at every level: the same operations in the same
    order, no fused multiply-add, no reordered sums. A unit test compares every
    level of the CPU and the scalar fallback with the plain recurrence.
  - `pairhmm_simd.rs` holds the rows of `calc_fwd_flat_l12` and
    `calc_bwd_flat_l10`. IY and JY depend on the previous column and stay scalar.
- **D238 (2027-01-01). Further upstream bugs fixed** (MUSCLE-B036, B043, B053,
  B059, B060, B071, B102, B157). Output for input that upstream accepts changes
  only for `-addconfseq` with a label that exists and for `-cmp_ref_msas
  -max_gap_fract` below 1. Choices:
  - Sequences shorter than a k-mer word have the distance 3 to all others, also
    to identical ones. It is the distance without a common word, as for
    sequences with only wildcards. It is only used for the first guide tree;
    the next one (`-treeiters`) uses the alignment.
  - `-m3refine`: a group without columns (no sequences, or only gaps) has an
    empty profile, and the other group is aligned to gaps.
  - `-addconfseq`: the new row is renamed, not the one in the input, in the same
    way as duplicate labels of FASTA files. Replacing the old rows would lose
    data if they are not confidences; refusing would be stricter than needed.
  - `-cmp_ref_msas -max_gap_fract` applies to the reference only, where upstream
    uses it in the other scoring commands.
  - `-hmmdump -nt` writes the first report for amino acids as upstream does.
