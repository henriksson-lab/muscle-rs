# Deviations from upstream MUSCLE

- Format: 1
- Upstream: MUSCLE v5.3-11-ga9a2b74, commit a9a2b744ab7c
- Audited: 2026-12-29, 23 rounds
- Not covered: unknown

Intended differences that are not due to upstream bugs; those are in [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md). The fields are
explained in `INSTR_BUGS.md`, which is shared by our translations and not part of this repo. Old IDs refer to
[DECISIONS.md](DECISIONS.md), which has the other decisions, with reasons and alternatives.

### MUSCLE-D001: Empty input is refused by all commands that need sequences
- Reason: safety
- Output: none
- Upstream: some commands succeed with zero counts on an empty file (others crash), e.g. `-msastats`, `-qscore2`, `-core_blocks`; `-cmp_msa` writes an empty page
- Here: dies with "Empty FASTA" or "No sequences in input file"
- Old ID: D4, D42

`-consseq`, `-derep` and `-fa2efa` still exit 0 on empty input. The crashes are bugs; see UPSTREAM_BUGS.md.

### MUSCLE-D002: Output file is not created before there is something to write
- Reason: safety
- Output: none
- Upstream: creates `-output` at the start, so an unwritable name is found at once, but a failed run or `-guidetreeout` leaves an empty file
- Here: creates it when writing; an unwritable name is reported after the alignment has run, and no empty file is left
- Old ID: D5, D93, D102

### MUSCLE-D003: Carriage returns are removed from labels
- Reason: portability
- Output: content
- Upstream: keeps the `\r` of files with Windows line ends in output labels
- Here: removes it
- Old ID: D6

### MUSCLE-D004: NUL bytes in labels are kept
- Reason: safety
- Output: content
- Upstream: cuts the label at the NUL
- Here: writes the label unchanged
- Old ID: D187

No tool writes such labels.

### MUSCLE-D005: `-q2` is not supported
- Reason: unsupported
- Output: none
- Upstream: scores benchmarks with `QScorer2`
- Here: accepts the option and reports it as not used
- Old ID: D21

Upstream's benchmark commands stop before scoring because of another bug.

### MUSCLE-D006: State is reset before each library call
- Reason: api
- Output: none
- Upstream: a process runs one command; state is global
- Here: `Muscle::build` and `main_with_args` reset random seed, options, log, alphabet and colours, and calls are serialised
- Old ID: D22, D46, D94

Repeated calls therefore give the same result as fresh runs of the program. Errors are returned as `MuscleError` from `build()`.

### MUSCLE-D007: Labels that are not UTF-8 look different in the library API
- Reason: api
- Output: none
- Upstream: labels are bytes
- Here: labels are `String`s; other bytes are held as U+10FF80 to U+10FFFF, and written as the original bytes
- Old ID: D7

`text_to_bytes` converts them.

### MUSCLE-D008: Commands run on a thread with a 1 GiB stack
- Reason: safety
- Output: none
- Upstream: uses the stack of the main thread
- Here: `main()` starts a thread with a large stack; memory is only committed as it is used
- Old ID: D10, D203

Keeps recursive tree walks from overflowing. `main_with_args` does not start the thread.

### MUSCLE-D009: `-sweep` and `-spatter` print their scores at the end
- Reason: api
- Output: none
- Upstream: prints each score line when it is ready
- Here: collects the lines; they are lost if the run dies partway
- Old ID: D29

### MUSCLE-D010: `-bench`, `-bench_blosums`, `-sweep` and `-spatter` run the benchmark serially
- Reason: determinism
- Output: numeric
- Upstream: runs the sets in parallel and sums Q and TC in the order in which threads finish
- Here: one after another, as upstream with `-threads 1`
- Old ID: D32, D228

### MUSCLE-D011: Benchmark commands do not show `[n / N]` progress
- Reason: api
- Output: formatting
- Upstream: `Bench::Run` rewrites a progress line in place
- Here: leaves it out
- Old ID: D41

### MUSCLE-D012: Option names may use hyphens
- Reason: feature
- Output: none
- Upstream: only underscores
- Here: spellings such as `--strip-gappy-cols` are rewritten to the underscore name
- Old ID: D48

### MUSCLE-D013: Log timestamps are UTC outside Unix
- Reason: portability
- Output: formatting
- Upstream: local time
- Here: local time on Unix, UTC on other platforms
- Old ID: D49

### MUSCLE-D014: Warnings do not name the source line
- Reason: portability
- Output: formatting
- Upstream: some warnings start with `file.cpp(line):`
- Here: starts with `WARNING:` only
- Old ID: D131

### MUSCLE-D015: `-newbench_*` commands use the paths they are given
- Reason: portability
- Output: none
- Upstream: reads and writes hardcoded `d:/int/...` paths; `-newbench_selectpfams` takes its argument as the output file
- Here: `-newbench_selectpfams` reads its argument and writes to `-output`; `-newbench_pfamgroups` writes under `-output`
- Old ID: D141

Developer-only commands. The rows are identical for the same table.

### MUSCLE-D016: `-m3select` ties go to the lowest replicate
- Reason: determinism
- Output: content
- Upstream: keeps the tied replicate that finishes first
- Here: keeps the one with the lowest index, as upstream with one thread
- Old ID: D152

### MUSCLE-D017: `-spatter` checks all its options first
- Reason: api
- Output: none
- Upstream: checks some after loading the benchmark, and never checks `-spatterspec`
- Here: checks all seven at the start with "Must set -X"
- Old ID: D186

Only the error text of an invalid command line differs.

### MUSCLE-D018: `rand()` has a private stream
- Reason: api
- Output: none
- Upstream: uses the C library's `rand()`
- Here: own copies of the macOS, glibc, musl and Microsoft generators
- Old ID: D200

Output still equals an upstream program built on the same platform. Other platforms get the glibc stream, which may differ from their own.

### MUSCLE-D019: `%g` follows the C standard
- Reason: portability
- Output: formatting
- Upstream: with the macOS C library, an exact tie such as 1005 is printed with `%.3g` as `1.00e+03`
- Here: prints `1e+03`, as glibc does
- Old ID: D222

Seen only in progress and log text.

### MUSCLE-D020: Further steps run in parallel
- Reason: performance
- Output: none
- Upstream: `-uclust` and `-transaln` are serial; results can depend on which thread finishes first
- Here: both are parallel, as are the steps upstream runs in parallel; results are taken in index order
- Old ID: D221, D228

Searches align a few candidates ahead, which costs some CPU time.

### MUSCLE-D021: SIMD is chosen at run time
- Reason: performance
- Output: none
- Upstream: plain loops, left to the compiler
- Here: the pair-HMM loops use the best instruction set of the CPU, with identical results
- Old ID: D237

### MUSCLE-D022: Extra checks with the feature `validateinput`
- Reason: safety
- Output: none
- Upstream: has no such option
- Here: every access in the alignment kernels is bounds-checked if the feature is on
- Old ID: D24

Costs about 0-3%.
