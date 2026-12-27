# muscle-rs

A Rust implementation of [MUSCLE](https://drive5.com/muscle5) (MUltiple Sequence Comparison by Log-Expectation), a widely-used multiple sequence alignment tool for biological sequences.

* 2026-12-27: Repeated audit/fix rounds until no medium+ issues remained: options that were silently ignored now honoured, a thread work-split overflow on many-core machines fixed, `.mega` input handled as upstream, remaining reachable panics turned into clean errors, library API errors made quiet; byte-identical to upstream on the parity set (decisions in [DECISIONS.md](DECISIONS.md))
* 2026-12-26: Audit pass: translation bugs, unsound `unsafe`, a threading race and reachable panics fixed; upstream bugs no longer replicated (see [Differences from upstream](#differences-from-upstream) and [upstream-bugs/](upstream-bugs/README.md)); new opt-in `validateinput` feature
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
target/release/muscle_rs -msastats muscle/test_data/fa/BB11001
target/release/muscle_rs -make_a2m muscle/test_data/fa/BB11001 -output out.a2m
target/release/muscle_rs -trimtoref input.fa -output trimmed.fa
target/release/muscle_rs -tree_subset_nodes tree.nwk -nodes nodes.tsv -output subset.nwk
target/release/muscle_rs -divide_tree tree.nwk -label1 A -label2 B -subtreeout sub.nwk -supertreeout super.nwk
```

Long double-dash forms (`--output`) work as upstream. Hyphen aliases for
many options are also accepted; they are rewritten to the underscore name
before parsing, so they behave exactly like it:

```sh
target/release/muscle_rs --strip-gappy-cols input.fa --output stripped.fa
```

On Windows, use `target\release\muscle_rs.exe` instead.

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

Original benchmark baseline: vendored upstream MUSCLE commit `a9a2b744ab7c` (`v5.3-11-ga9a2b74-dirty`).

These are single-run local measurements using `/usr/bin/time -v` wall seconds
and maximum resident set size. They are translation sanity checks, not stable
published benchmarks. The C++ binary is `muscle/src/muscle`; the Rust binary is
`target/release/muscle_rs`.

The BAliBASE rows use fixtures from `muscle/test_data/fa`. C++ and Rust outputs
were byte-identical except for `-super6 BB11005 -threads 5`. `-super6`
(like `-uclustpd` and `-uclustpd2`) picks new cluster seeds in batches of
the thread count, so its output depends on `-threads` (default: the number
of CPU cores) exactly as upstream's does; compare the two at the same thread
count, e.g. `-threads 1`. Ratio columns are
`C++ / Rust`, so values above `1.00x` mean Rust is faster or uses less RSS.

| Command | Fixture | Threads | C++ time | Rust time | Speed ratio | C++ RSS | Rust RSS | RSS ratio | Same output |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `-align` | BB11005 | 5 | 1.38s | 0.98s | 1.41x | 104.5 MiB | 48.8 MiB | 2.14x | yes |
| `-align` | BB11007 | 5 | 0.60s | 0.50s | 1.20x | 64.9 MiB | 44.4 MiB | 1.46x | yes |
| `-super5` | BB11005 | 1 | 9.45s | 9.71s | 0.97x | 36.2 MiB | 21.4 MiB | 1.69x | yes |
| `-super5` | BB11005 | 5 | 4.97s | 9.70s | 0.51x | 128.8 MiB | 36.0 MiB | 3.58x | yes |
| `-super5` | BB11007 | 1 | 4.27s | 4.34s | 0.98x | 25.1 MiB | 17.0 MiB | 1.48x | yes |
| `-super5` | BB11007 | 5 | 2.47s | 4.63s | 0.53x | 78.8 MiB | 37.7 MiB | 2.09x | yes |
| `-super6` | BB11005 | 1 | 3.73s | 3.61s | 1.03x | 29.2 MiB | 19.9 MiB | 1.47x | yes |
| `-super6` | BB11005 | 5 | 1.36s | 3.23s | 0.42x | 107.7 MiB | 61.5 MiB | 1.75x | no |
| `-super6` | BB11007 | 1 | 1.52s | 1.49s | 1.02x | 21.8 MiB | 17.4 MiB | 1.25x | yes |
| `-super6` | BB11007 | 5 | 0.58s | 1.07s | 0.54x | 62.9 MiB | 45.3 MiB | 1.39x | yes |

The RDRP fixture is a deterministic subset containing the first 25 sequences
from `muscle/test_data/rdrp/rdrp.fa` (`25` sequences, `10059` residues, max
length `471`, average length `402.36`). C++ and Rust outputs were
byte-identical.

| Command | Fixture | Threads | C++ time | Rust time | Speed ratio | C++ RSS | Rust RSS | RSS ratio |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `-align` | RDRP25 | 1 | 19.13s | 11.13s | 1.72x | 43.0 MiB | 24.0 MiB | 1.79x |
| `-align` | RDRP25 | 5 | 5.86s | 2.96s | 1.98x | 109.9 MiB | 53.4 MiB | 2.06x |


## Differences from upstream

On valid input the output is meant to be byte-identical to upstream MUSCLE
(verified on the parity suite and on `-align`, `-super5`, `-super6` for all
`test_data/fa` sets and all `test_data/mega` sets). Deliberate differences:

**Upstream bugs are not replicated.** Upstream crashes, reads or writes out
of bounds, divides by zero or prints garbage on a number of inputs; this
translation instead stops with a `---Fatal error---` message (exit status 1;
a `MuscleError` from the library API), or makes the command work where the
intent is clear. The verified upstream bugs, with reproducers, are listed in
[upstream-bugs/README.md](upstream-bugs/README.md). In particular:

- Rejected with an error: empty input (except `-consseq`, which writes an
  empty output and exits 0), empty or all-gap sequences,
  residues with bytes ≥ 0x80, unaligned FASTA given to MSA commands,
  mega files with out-of-alphabet symbols or zero-length chains,
  `-anchor_letter` values that are not one ASCII character, k-mer distances
  on sequences shorter than the word length, `-shrub` with fewer than 2
  shrubs, `-core_blocks` without `-output`, `-labels2randomchaintree` with
  fewer than 2 labels, negative, NaN or infinite values in a `-hmmin` file,
  `-upgma5` distance matrices with missing pairs, an empty or non-finite
  `-gridspec` / `-spatterspec`, malformed `.masm` files, a `-swmasm`
  MASM whose features don't match the `-query` mega file, mega
  frequencies or feature weights (NaN, infinite or too large) that make
  the pair-HMM scores of an aligned pair NaN, `-permute_tree` on a two-leaf tree without parentheses, and
  `-m3refine` when a random block of rows is all gaps.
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
  it twice), `-mega_msas` (the AA feature file holds amino letters;
  upstream writes every residue as the byte 0xFF).
- Deeply nested Newick trees are parsed without stack overflow.

**Other differences:**

- Carriage returns are stripped from labels (upstream keeps `\r` from CRLF
  files in output labels).
- A NUL byte inside a label is kept and written out (upstream's C strings
  cut the label at the NUL).
- Labels are stored as UTF-8: bytes that are not valid UTF-8 in labels
  become U+FFFD.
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

GPL-3.0
