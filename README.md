# muscle-rs

A Rust implementation of [MUSCLE](https://drive5.com/muscle5) (MUltiple Sequence Comparison by Log-Expectation), a widely-used multiple sequence alignment tool for biological sequences.

* 2026-12-29: Further audit/fix rounds until one found no medium+ issues: more steps run in parallel (`-super4/5/6/7`, `-eacluster`, `-profalign` and others), further upstream bugs (old IDs U219-U245 in [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md)) no longer replicated, and the code brought closer to upstream's structure
* 2026-12-27: Repeated audit/fix rounds until no medium+ issues remained: options that were silently ignored now honoured, a thread work-split overflow on many-core machines fixed, `.mega` input handled as upstream, remaining reachable panics turned into clean errors, library API errors made quiet; byte-identical to upstream on the parity set (decisions in [DECISIONS.md](DECISIONS.md))
* 2026-12-26: Audit pass: translation bugs, unsound `unsafe`, a threading race and reachable panics fixed; upstream bugs no longer replicated (see [Differences from upstream](#differences-from-upstream) and [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md)); new opt-in `validateinput` feature
* 2026-08-15: CI added, bug fixed
* 2026-05-24: Careful testing on real data now possible. But beware, there is global state that should be removed in future versions!

## This is an LLM-mediated faithful translation, not the original code

* You can [see how we approach translations here](https://github.com/henriksson-lab/rustification)
* In short, we mostly agree with [this manifesto](https://rewrites.bio/)
* **Check the original GitHub pages for information about the package**. This README is kept sparse on purpose. It is not meant to be the primary source of information.
* Translations are not endorsed by the original authors unless otherwise noted. **Do not send bug
  reports to the original developers**. Use the Rust translation GitHub issues page instead.
* If this is scientific code and you use it for your research:
  * Please cite the original authors
  * Behavior is not guaranteed to be the same as the original version. Be sure to specify the git commit hash of the Rust translation
  * If you like our translations, feel free to also cite [our preprint](https://doi.org/10.48550/arXiv.2608.13029)

## Build

```sh
cargo build --release
```

The default build is library-only. Build the optional CLI binary with:

```sh
cargo build --release --features cli-bin
```

Optional extra validation (bounds-checked indexing in the alignment DP
kernels; output is identical, a few percent slower at most):

```sh
cargo build --release --features cli-bin,validateinput
```

All input checks that are cheap (once per file or per sequence) are always
on; the feature only adds checks to the per-cell hot loops, whose bounds are
already established at entry.

The release binary is then written to `target/release/muscle_rs` on Unix-like
systems or `target/release/muscle_rs.exe` on Windows.

## CLI Usage

The binary is named `muscle_rs`, but the Clap command is configured as
`muscle` for compatibility with the original option style.

Examples:

```sh
target/release/muscle_rs -msastats muscle/test_data/ref_alns/BB11001
target/release/muscle_rs -make_a2m muscle/test_data/ref_alns/BB11001 -output out.a2m
target/release/muscle_rs -trimtoref input.afa -ref ref.afa -output trimmed.fa
target/release/muscle_rs -tree_subset_nodes tree.nwk -nodes nodes.tsv -output subset.nwk  # nodes.tsv: node number<TAB>label
target/release/muscle_rs -divide_tree tree.nwk -label1 A -label2 B -subtreeout sub.nwk -supertreeout super.nwk
```

Long double-dash forms (`--output`) work as upstream. Hyphen aliases for
many options are also accepted; they are rewritten to the underscore name
before parsing, so they behave exactly like it:

```sh
target/release/muscle_rs --strip-gappy-cols input.fa --output stripped.fa
```

On Windows, use `target\release\muscle_rs.exe` instead.

## SIMD

The pair-HMM loops use SIMD. The instruction set is chosen at run time (NEON on
64-bit ARM; SSE2, SSE4.2, AVX2 or AVX-512 on x86; plain code elsewhere), so a
binary runs on every CPU of its architecture and no `target-cpu` flags are
needed. The output is identical at every level. Library users need not do
anything: SIMD is not part of the public API.

## Library Usage

The high-level API uses a builder pattern and runs the translated MUSCLE core
in-process:

```rust
use muscle_rs::Muscle;

let aligned = Muscle::builder()
    .input_fasta(">a\nACDEFG\n>b\nACDFG\n")
    .threads(5)
    .build()?
    .into_fasta();
```

This currently exposes the normal `-align` path. `input_fasta` text is parsed
by the same loader as `input_file` and the CLI (duplicate labels are renamed
`<label> dupelabel<N>`, same label and line-end rules); `input_file` loads a
name ending in `.mega` as a Mega profile, as `-align` does. Errors, including
internal errors, are returned as `MuscleError`; `build()` installs a quiet
panic hook while it runs (restoring the previous hook afterwards), so nothing
is printed on stderr for them. Panics on unrelated host threads during a
`build()` still reach the previous hook. A hook the host installs with
`std::panic::set_hook` while a `build()` is running is replaced when the
previous hook is restored. Called from a thread that is already panicking
(e.g. from a `Drop` during unwinding), `build()` leaves the panic hook alone,
so the host's hook sees its errors (they are still returned as `MuscleError`).

Calls are serialized inside the
API because the faithful translation still uses C++-style process-global state
for options such as thread count, alphabet selection, HMM parameters and progress
flags.

Removing that global state is required future work for a fully idiomatic and
concurrently usable Rust library API. The current serialization is a
compatibility workaround, not the intended long-term design.

Library callers that need exact raw CLI behavior can call the dispatcher
directly without enabling or spawning the binary:

```rust
muscle_rs::app::main_with_args(vec![
    "muscle".into(),
    "-align".into(),
    "input.fa".into(),
    "-output".into(),
    "out.afa".into(),
    "-threads".into(),
    "5".into(),
]);
```

## Testing

Run the standard Rust checks:

```sh
cargo fmt --check
cargo clippy --all-targets --features cli-bin -- -D warnings
cargo test --features cli-bin -- --test-threads=1
```

The exact-output parity tests compare translated Rust behavior against an
in-tree build of the original MUSCLE C++ binary. The command below is for a
Unix-like shell with OpenMP-capable `g++`; on other platforms, set
`MUSCLE_CPP_BIN` to an existing original MUSCLE binary or let those tests skip.
Build it once before running the test suite. `-ffp-contract=off` matters on
CPUs with FMA (e.g. arm64): otherwise the compiler fuses multiply-adds in
`LOG_ADD` and the C++ results drift by one ulp, which can change alignments:

```sh
cd muscle/src
echo '"0"' > gitver.txt
g++ -O2 -ffp-contract=off -fopenmp -o muscle $(grep -oE 'ClCompile Include="[^"]+\.cpp"' muscle.vcxproj | sort -u | sed 's/.*"\(.*\)"/\1/')
```

The tests auto-discover the binary at `muscle/src/muscle` relative to the
crate root. Set `MUSCLE_CPP_BIN=/path/to/muscle` to override. When neither is
available, parity tests print a skip message and exit successfully.

The tests also exercise real upstream fixtures in `muscle/test_data`.

## Benchmarks

Measured 2026-12-28 on `main` (before the corrections of 1 January 2027) against vendored upstream MUSCLE commit
`a9a2b744ab7c` (`v5.3-11-ga9a2b74`), on macOS arm64 (18 cores).

These are local measurements: the median of three runs, using wall seconds
and maximum resident set size from `/usr/bin/time -l`. They are translation
sanity checks, not stable published benchmarks. The C++ binary was built from
`muscle/src` with Apple clang `-O3 -ffp-contract=off` and real OpenMP
(libomp), so `-threads` takes effect. The Rust binary is
`target/release/muscle_rs`, built with the default release profile (fat LTO).
Ratio columns are `C++ / Rust`, so values above `1.00x` mean Rust is faster or
uses less RSS.

The BB rows use fixtures from `muscle/test_data/fa`. RDRP25 is a deterministic
subset: the first 25 sequences of `muscle/test_data/rdrp/rdrp.fa` (`25`
sequences, `10059` residues, max length `471`).

| Command | Fixture | Threads | C++ time | Rust time | Speed ratio | C++ RSS | Rust RSS | RSS ratio | Same output |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `-align` | BB11005 | 5 | 0.49s | 0.45s | 1.09x | 82.9 MiB | 57.2 MiB | 1.45x | yes |
| `-align` | BB11007 | 5 | 0.19s | 0.23s | 0.83x | 73.6 MiB | 51.5 MiB | 1.43x | yes |
| `-align` | RDRP25 | 1 | 7.09s | 4.93s | 1.44x | 74.3 MiB | 69.7 MiB | 1.07x | yes |
| `-align` | RDRP25 | 5 | 1.87s | 1.28s | 1.46x | 143.5 MiB | 76.8 MiB | 1.87x | yes |
| `-super5` | BB11005 | 1 | 4.22s | 4.49s | 0.94x | 25.5 MiB | 27.3 MiB | 0.93x | yes |
| `-super5` | BB11005 | 5 | 1.97s | 1.28s | 1.54x | 56.2 MiB | 86.8 MiB | 0.65x | yes |
| `-super5` | BB11007 | 1 | 1.71s | 1.83s | 0.93x | 22.4 MiB | 23.6 MiB | 0.95x | yes |
| `-super5` | BB11007 | 5 | 0.93s | 0.62s | 1.50x | 53.9 MiB | 59.2 MiB | 0.91x | yes |
| `-super6` | BB11005 | 1 | 1.40s | 1.54s | 0.91x | 51.5 MiB | 53.5 MiB | 0.96x | yes |
| `-super6` | BB11005 | 5 | 0.45s | 0.56s | 0.80x | 94.0 MiB | 88.5 MiB | 1.06x | no |
| `-super6` | BB11007 | 1 | 0.62s | 0.68s | 0.91x | 28.4 MiB | 29.6 MiB | 0.96x | yes |
| `-super6` | BB11007 | 5 | 0.21s | 0.26s | 0.81x | 81.7 MiB | 81.6 MiB | 1.00x | yes |

Upstream `-super6` with more than
one thread is not deterministic: its cluster distance step races on shared
counters and on the random generator (MUSCLE-B072 and MUSCLE-B073 in [UPSTREAM_BUGS.md](UPSTREAM_BUGS.md)).
muscle-rs computes that step the way upstream does at `-threads 1`. That is why
`-super6 BB11005 -threads 5` differs. `-super6`, `-uclustpd` and `-uclustpd2`
pick new cluster seeds in batches of the thread count, so their output depends
on `-threads` (default: the number of CPU cores), exactly as upstream's does.

## Differences from upstream

On valid input the output is meant to be the same as that of upstream MUSCLE,
except where upstream has bugs. Some of these change ordinary results, mainly
of `-super5` (see below). Deliberate differences:

**Upstream bugs are not replicated.** Upstream crashes, reads or writes out
of bounds, divides by zero or prints garbage on a number of inputs; this
translation instead stops with a `---Fatal error---` message (exit status 1;
a `MuscleError` from the library API), or makes the command work where the
intent is clear. The verified upstream bugs, with reproducers, are listed in
[UPSTREAM_BUGS.md](UPSTREAM_BUGS.md). In particular:

- Rejected with an error: empty input (except `-consseq`, `-derep` and
  `-fa2efa`, which exit 0), empty or all-gap sequences,
  residues with bytes ≥ 0x80, unaligned FASTA given to MSA commands,
  mega files with out-of-alphabet symbols or zero-length chains,
  `-anchor_letter` values that are not one ASCII character, `-shrub` with fewer than 2
  shrubs, `-core_blocks` without `-output`, `-labels2randomchaintree` with
  fewer than 2 labels, negative, NaN or infinite values in a `-hmmin` file,
  `-upgma5` distance matrices with missing pairs, an empty or non-finite
  `-gridspec` / `-spatterspec`, malformed `.masm` files, a `-swmasm`
  MASM whose features don't match the `-query` mega file, mega
  frequencies or feature weights (NaN, infinite or too large) that make
  the pair-HMM scores of an aligned pair NaN, and `-permute_tree` on a two-leaf tree without parentheses.
- Working where upstream always fails: `-perm abc|acb|bca` and
  permutation-based ensembles (upstream `Tree::Ladderize` corrupts edge
  lengths; output equals upstream with that one-line fix), `-super7`, `-sw`,
  `-swdistmx` and other Smith-Waterman commands (off-by-one assert),
  `-super7`/`-swdistmx` on one sequence or all-equal distances, `-consseq`,
  `-eadistmx`, `-transaln`, `-letterconf -html`, `-shrub`, `-sweep`,
  `-muscle3`, `-m3select`, `-eesort`, `-usorter` hit counts, `-cmp_ref_msas`
  (Q no longer exceeds 1), `-align -minsuper N` when it switches to Super5
  (for `.mega` input it dies as `-align -mega -minsuper N` does upstream),
  `-pprog`, `-pprogt`, `-eadistmx_msas`, `-profseq`, `-m3ensemble`,
  `-bench` / `-bench_blosums` (upstream dies in `GetGSIByLabel`),
  `-trimtoref` / `-trimtoref_efa` when test and reference have different
  sequence counts, `-muscle3 -treeiters 0` on one sequence (upstream frees
  it twice), `-muscle3` and `-m3select` with sequences shorter than a word of
  the k-mer distance, `-m3refine` with one or two sequences or all-gap rows,
  `-hmmdump -nt`, `-mega_msas` (the AA feature file holds amino letters;
  upstream writes every residue as the byte 0xFF).
- Deeply nested Newick trees are parsed without stack overflow.

**Other differences** (intended ones that are not upstream bugs are listed in [DEVIATIONS.md](DEVIATIONS.md)):

- Some commands complete normally upstream with a wrong result. The largest
  differences on ordinary input: `-super5`, `-uclust` and `-eacluster` also
  find clusters that share only one word with a sequence (MUSCLE-B142), `-super5`
  puts the inserts of added sequences in the right columns (MUSCLE-B074), `-mega2` applies the feature weights once
  (MUSCLE-B135), `-upgma5`, `-upgma5_msa` and `-swdistmx` always join the closest
  clusters (MUSCLE-B141), and `-muscle3_randomorder` weights sequences equally (MUSCLE-B143).
- Carriage returns are stripped from labels (upstream keeps `\r` from CRLF
  files in output labels).
- A NUL byte inside a label is kept and written out (upstream's C strings
  cut the label at the NUL).
- Bytes in labels that are not valid UTF-8 are kept and written out as they
  are. In the library API they appear as U+10FF80 to U+10FFFF.
- `-calnout` writes the consensus alignment (upstream always dies).
- `-q2` is accepted but reported as not used.
- `-newbench_selectpfams FILE` reads `FILE` as the PFAM regions TSV and
  writes to `-output` (upstream writes to `FILE` and reads a hardcoded
  path); `-newbench_pfamgroups` writes under `-output` instead of hardcoded
  directories.
- The library API resets all process-global state (random seed, options,
  log) before each call, so repeated calls give the same result as fresh
  runs of the binary.

## Faithfulness note: unstable quicksort

The original MUSCLE C++ source uses a custom **unstable** Hoare-partition
quicksort (`QuickSortOrder` / `QuickSortOrderDesc` in `muscle/src/sort.h`) in
several hot paths — uclust, uclustpd, uclustpd2, eesort, sweeper, treesplitter,
length-ordering inside `MultiSequence::GetLengthOrder`, the `USorter` top-hit
search, and a few internal selection routines. Because the sort is unstable,
**elements with equal keys come out in an order determined by the partition
pivot, not by their input order**.

To preserve byte-for-byte parity with the C++ binary, this Rust port replays
the same Hoare partition (see `quick_sort_order_desc_by` / `quick_sort_order_by`
in `src/countsort.rs`) at the same call sites instead of using Rust's stable
`sort_by`. A stable sort would *also* be a deterministic ordering — just a
different one — which is enough to silently change cluster centroids, output
sequence ordering, and downstream computation when ties are present.

**When this can affect reproducibility:**

- **Across MUSCLE versions / builds** — the C++ quicksort's tie-break depends
  on pivot choice (here, the midpoint), so even small changes to that algorithm
  (different compiler optimisations, vectorisation, parallel sort variants) can
  reshuffle tied keys.
- **uclust / uclustpd / uclustpd2 on inputs with tied sequence lengths** —
  iteration order through `GetLengthOrder` determines which sequences become
  centroids first; ties make this order pivot-dependent.
- **`USorter` and `eesort` when several DB sequences share the top word-count
  or expected-accuracy score** — the reported "best hit" / output ordering
  depends on the unstable sort.
- **`Sweeper` parameter listings, `TreeSplitter` size ordering, and any
  benchmark CSV that ranks ties (`cmd_newbench_selectpfams`)**.

**When this is unlikely to matter:**

- Inputs whose sorted keys are all distinct (most "real" protein/DNA data with
  varied sequence lengths, distinct E-values, distinct PD scores).
- Commands that don't internally rank by a tied numerical key — `derep`,
  `make_a2m`, `squeeze_inserts`, `trimtoref`, `strip_gappy*`, basic stats, etc.
  These match the C++ binary regardless of sort behavior.
- Downstream consumers that read the output set rather than the output
  *ordering* (e.g. "the set of cluster centroids" is unaffected; "the order
  centroids are printed in" can flip).

If you care about reproducibility across MUSCLE versions or unrelated runs,
**don't rely on the order of tied elements** in MUSCLE's output — explicitly
re-sort with a stable key downstream. Parity is preserved here as a faithful
translation property, not a guarantee that the chosen order is canonical.


## Citing

>Edgar RC., Muscle5: High-accuracy alignment ensembles enable unbiased assessments of sequence homology and phylogeny. Nature Communications 13.1 (2022): 6968.
>https://www.nature.com/articles/s41467-022-34630-w.pdf

>Edgar RC. and Tolstoy I., Muscle-3D: scalable multiple protein structure alignment (2024) BioRxiv.

If you use our translation, we recommend that you also cite the precise version you use. If you link to [crates.io](http://crates.io), you can cite the version number;
but if you link to our Git repository, for reproducibility, it is better that you provide the URL to the repository and the git hash (Github lists it high up on the page as 7 letters, under the Code button, e.g. '21751cd')

In addition, we appreciate if you cite the paper below describing the translation approach. If for some reason you struggle with journal citation limits, please prioritizing citing the original software over our translation paper.

> Johan Henriksson. Static analysis-guided agentic AI translation enables Rust as a full stack bioinformatics language. arXiv:2608.13029, 2026. https://doi.org/10.48550/arXiv.2608.13029

## License

GPL-3.0, as for MUSCLE; see [LICENSE](LICENSE).
