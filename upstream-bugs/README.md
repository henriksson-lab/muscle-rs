# Upstream MUSCLE bugs found during the muscle-rs audit

These are bugs in the **original C++ MUSCLE** (commit `a9a2b744ab7c`,
`v5.3-11-ga9a2b74`), found while auditing this Rust translation. Each one was
reproduced against an upstream binary. `repro.sh` rebuilds every input and
re-runs every case:

```sh
MUSCLE=/path/to/muscle MUSCLE_ASAN=/path/to/muscle_asan \
MUSCLE_DATA=/path/to/muscle/test_data ./upstream-bugs/repro.sh        # all cases
MUSCLE=... MUSCLE_DATA=... ./upstream-bugs/repro.sh U04 U16           # selected cases
```

**Test environment.** macOS arm64, Apple clang 21. Built from the
`muscle.vcxproj` source list with `-std=c++17 -O2 -ffp-contract=off`. OpenMP was
stubbed, so all runs are single-threaded.

**Sanitizer build.** The `MUSCLE_ASAN` binary is the same build with
`-O1 -g -fsanitize=address,undefined`.

**Asserts.** Neither build defines `NDEBUG`, so `assert()` is active. Official
release builds probably define `NDEBUG`, which turns every plain `assert()` into
a no-op while keeping `asserta()`. Bugs below whose only symptom here is an
`assert()` abort (U02, U15, U30) will instead read out of bounds without any
message in such builds.

The Rust translation does **not** replicate these bugs. Where upstream
crashes or corrupts memory, muscle-rs exits with a fatal-error message instead.
Where upstream always fails, muscle-rs makes the command work if the intent is
clear.

---

## A. Memory safety / undefined behaviour

### U01 — Empty input file: division by zero and segfault in `MultiSequence::GuessIsNucleo`
- `muscle -align empty.fa -output o.afa` with a 0-byte `empty.fa`. Also affects
  `-super5/6/7` and `-uclustpd empty.fa -maxpd 0.5 -tsvout o.tsv`,
  `-searchpd empty.fa -db X` and `-eesort X -db empty.fa`.
- Plain build: segfault (exit 139).
- UBSan: `multisequence.cpp:191:28: runtime error: division by zero`, then a
  null-pointer vector offset.
- Cause: `randu32() % SeqCount` with `SeqCount == 0`, then `GetSequence()` on
  an empty vector.
- Fix: `Die("No sequences in input")` when the input is empty.

### U02 — Empty or all-gap sequence: division by zero and out-of-range `GetChar`
- `muscle -align emptyseq.fa -output o.afa`, with
  `>a\nMKVLAAGIVALLA\n>b\n\n>c\nMKVIAAGIVLLA\n`. The same happens when record
  `b` is all gaps (`-------------`).
- Result: `Assertion failed: (i >= 0 && i < m_CharVec.size()), function GetChar, sequence.h, line 65` (exit 134).
- UBSan: `multisequence.cpp:195:21: division by zero` (`r % L` with `L == 0`).
- With `NDEBUG` this becomes a silent out-of-bounds read.
- Fix: die with an "empty sequence" message at load time.

### U03 — Unaligned FASTA silently accepted; uninitialised bytes written to output
- `muscle -strip_gappy unaligned.afa -output u.afa`, with
  `>a\nMKVLAAGIVALLAMKVLAAGIVALLA\n>b\nMK\n>c\nMKVIAAGIVLLAMKVLAAGIVALLA\n`.
- Result: exit 0. Row `b` is written as `MK` followed by 24 NUL bytes, and
  row `c` gains a trailing NUL.
- With a long first row (16,500 columns) and a short second row,
  `-msastats` triggers an ASan heap-buffer-overflow in
  `MSA::GetChar ← GetUngappedSeqLength`.
- Cause: `MSA::FromFASTAFile` / `MSA::AppendSeq` (`msa.cpp:789`) never checks
  that rows have the same length. The column count is taken from the first row
  and only re-checked when the cache grows (`msa.cpp:805`).
- Affects every command that reads an MSA with `MSA::FromFASTAFile`: qscore,
  strip_gappy*, letterconf, make_a2m, trimtoref, msastats, and others.
- Fix: `Die("MSA not aligned")` when row lengths differ.

### U04 — Residue byte ≥ 0x80 indexes score tables with a negative index
- `muscle -align highbyte.fa -output o.afa`, where one sequence contains byte
  `0xE9`.
- Plain build: exit 0, but the alignment is computed from garbage scores.
- UBSan: `fwdflat3.cpp:72:18: index -23 out of bounds for type 'const float[256]'`.
- ASan: global-buffer-overflow in `CalcFwdFlat`.
- Cause: `char x = X[i]; InsScore[x]` with signed `char`. The same pattern is
  at `fwdflat3.cpp:20-24, 86, 103, 108-109` and `bwdflat3.cpp:49, 70-71`.
- Fix: index with `unsigned char`, and reject non-ASCII residues on input.

### U05 — `-anchor_letter` with a non-ASCII byte: out-of-bounds global write
- `muscle -align three.fa -output o.afa -anchor_letter $'\xe9'`
- UBSan: `hmmparams.cpp:404:3: index -23 out of bounds for type 'float[256][256]'`.
- Cause: `m_MatchScore[c][c]` with signed `char c`.

### U06 — Deeply nested Newick overflows the stack
- `muscle -divide_tree deep.nwk -label1 L0 -label2 L1 -subtreeout s.nwk -supertreeout p.nwk`,
  where `deep.nwk` is a caterpillar tree 20,000 levels deep (`repro.sh`
  generates it).
- Result: segfault (exit 139). ASan reports stack-overflow in
  `Tree::GetGroupFromFile`.
- Cause: `Tree::GetGroupFromFile` (`treefromfile.cpp:180`) recurses once per
  level, and each frame holds `char szToken[1024]`.

### U07 — `-core_blocks` without `-output` dereferences a NULL `FILE*`
- `muscle -core_blocks ref_alns/BB11005`
- Result: segfault (exit 139) inside `fprintf`.
- Cause: `CreateStdioFile("")` returns NULL (`myutils.cpp:339-341`), and
  `core_blocks.cpp:17` uses the result without checking.

### U08 — `Shuffle` on an empty vector (`-labels2randomchaintree` with an empty file)
- `muscle -labels2randomchaintree empty.txt -output t.nwk`
- Plain build: bus error (exit 138).
- UBSan: `myutils.cpp:2611:25: division by zero`, then an out-of-bounds vector
  access.
- Cause: `Shuffle` starts at `i = N-1`, which wraps to `UINT_MAX` when
  `N == 0` (`myutils.cpp:2607`). `MakeRandomChainTree` also calls
  `resize(2*0-1)` (`randomchaintree.cpp:16`).

### U14 — Mega symbol not checked against the feature's alphabet size
- `muscle -align inputs/m_badsym.mega -output o.afa`. In this file, feature 1
  has alphabet size 4 but a sequence uses symbol `H`.
- Plain build: exit 0, with output computed from out-of-bounds data.
- ASan: heap-buffer-overflow READ in `Mega::GetInsScore` (`mega.cpp:282`),
  reached from `CalcFwdFlat_mega`.
- Cause: `mega.cpp:247` only asserts `Letter < 16`.

### U15 — Zero-length chain in a mega file
- `muscle -align inputs/m_zero.mega -output o.afa`
- Result: `sequence.h:65` GetChar assertion (exit 134).
- UBSan: `multisequence.cpp:195` division by zero.
- Same root cause as U02, reached through mega input.

### U17 — `-super7` with one sequence reads past the distance matrix
- `muscle -super7 one.fa -output o.afa`, with `>a\nMKVLAAGIVALLLAAGCS\n`.
- Plain build: exit 0.
- ASan: heap-buffer-overflow in `UPGMA5::ScaleDistMx` (`upgma5.cpp:524`,
  `m_DistMx[0][1]`).

### U21 — `-shrub` on a tree with ≤ n leaves crashes in `Tree::PruneTree`
- `muscle -shrub two_leaves.nwk -output s.nwk`, with `(A:1,B:2);`
- Result: bus error (exit 138). ASan reports BUS in `Tree::PruneTree`.

### U22 — `-sw` with no local hit: stack-buffer-overflow in `WriteARow`
- `muscle -sw sw_nohit.fa -log x.log`, with `>a\nWWW\n>b\nGGG\n`.
- Plain build without `-log`: segfault (exit 139).
- ASan with `-log`: stack-buffer-overflow in `WriteARow`.
- Cause: when the path is empty, `logaln.cpp:294` computes
  `ColHi = strlen("") - 1`, which underflows.


### U32 — Empty `-ref` for `-letterconf`, `-addletterconfseq`, `-colscore_efa`: null dereference
- `muscle -letterconf e.efa -ref empty.fa -output o.afa` (also
  `-addletterconfseq`), where `e.efa` is any ensemble.
- Result: segfault (exit 139). ASan: SEGV in `Ensemble::GetLetterConfsVec`
  (null `std::vector<unsigned>`).
- `muscle -colscore_efa e.efa -ref empty.fa`: UBSan reports a reference to a
  null `std::string` (the reference's first label).
- Cause: an empty FASTA gives an MSA with 0 sequences, and the code takes
  sequence 0 unchecked. muscle-rs dies with "Empty FASTA".

### U33 — `-make_a2m_refseq` with an all-gap reference row reads an empty vector
- `muscle -make_a2m_refseq a.afa -output o.a2m`, with
  `>a\n-----\n>b\nAC-GT\n`.
- Result: bus error (exit 138). ASan: container-overflow in
  `cmd_make_a2m_refseq` (`make_a2m_refseq.cpp:38`, `RefPosToCol[0]` of an
  empty vector).
- muscle-rs dies with "Reference sequence >a has no letters".

### U34 — `-transaln` with an empty `-ref` divides by zero and dereferences null
- `muscle -transaln three.fa -ref empty.fa -output o.afa`
- Result: segfault (exit 139). `InputSeqIndex % RefSeqCount` with
  `RefSeqCount = 0` (`transaln.cpp:778`), then ASan: SEGV in
  `MultiSequence::GetSequence`. muscle-rs dies with "No sequences in …".

### U35 — `-cmp_msa` without `-output` writes to a null `FILE*`
- `muscle -cmp_msa ref_alns/BB11001 -ref ref_alns/BB11001`
- Result: segfault (exit 139). `CreateStdioFile("")` returns null and the
  HTML is `fprintf`ed to it (as U07 for `-core_blocks`). muscle-rs computes
  the scores and writes nothing.

### U36 — `-transalnref` without `-log` writes to a null `FILE*`
- `muscle -transalnref ref_alns/BB11005 -input2 one.fa -label 1ajs_A -output o.afa`,
  where `one.fa` holds the `1ajs_A` sequence from `fa/BB11005`.
- Result: segfault (exit 139). `WriteAlnPretty(g_fLog, …)`
  (`transalnref.cpp:109`) runs with `g_fLog` null when there is no `-log`.
  With `-log` it works. muscle-rs writes the pretty alignment to the log only
  when there is one.

---

### U40 — `-disperse` on a one-MSA ensemble indexes an empty vector
- `muscle -disperse inputs/disperse_one.efa` (an EFA holding a single MSA).
- Result: segfault (exit 139). ASan: SEGV in `Ensemble::GetDispersion`
  (`ensemble.cpp:789`), reading `Qs[N/2]` with `N = 0`.
- Cause: with fewer than 2 MSAs there are no pairs, so the median is taken
  of an empty vector. muscle-rs dies with "Ensemble needs at least 2 MSAs".

### U70 — Empty `-gridspec` for `-sweep` / `-spatter`: segfault in `Sweeper::ExploreGrid`
- `muscle -sweep inputs/accs2.txt -refdir ref_alns -gridspec ""`. The same
  happens with `-spatter ... -gridspec "" -spatterspec ""`.
- Result: segfault (exit 139). ASan: SEGV in `Sweeper::ExploreGrid`
  (`sweeper.cpp:59`), reading `Sizes[0]` of an empty vector.
- Cause: `ParseGridSpec` accepts a spec with no fields, so there are no
  parameters. muscle-rs dies with "Empty grid spec".

### U71 — `-swmasm` with a MASM that doesn't match the `-query` Mega file reads freed / out-of-bounds memory
- `muscle -swmasm inputs/swmasm_alpha5.masm -query mega/BB11001.mega -output o.tsv`
  (MASM feature 0 has alphabet size 5, the Mega file has 20), or
  `inputs/swmasm_feat1.masm` (1 feature, the Mega file has 8).
- Result: exit 0 with garbage scores, or segfault (exit 139). ASan:
  heap-use-after-free / heap-buffer-overflow in `MASM::MakeSMx` (`ScorePP`).
- Cause: `ScorePP` indexes the MASM column's score vectors with the Mega
  feature count and Mega letters. Nothing checks that the two files have the
  same features and alphabet sizes. muscle-rs dies with "MASM ... does not
  match the features of ...".

### U72 — `-muscle3` with one sequence and `-treeiters 0` deletes the sequence twice
- `muscle -muscle3 one.fa -output o.afa -treeiters 0`, with
  `>a\nMKVLAAGIVALLLAAGCS\n`.
- Result: the output is written, then abort (exit 134) at exit. ASan:
  heap-use-after-free in `MultiSequence::~MultiSequence` (from
  `cmd_muscle3`).
- Cause: with one sequence the leaf is the root, so `PProg3::GetAlignedSeq`
  returns the input `Sequence` itself. `BuildMSA` adds it to `m_MSA` as owned,
  so both `m_MSA` and the input `MultiSequence` delete it. Without
  `-treeiters 0` the run dies earlier in `GetGSIByLabel` (U24). muscle-rs
  writes the one-sequence alignment and exits 0.

### U70-notes
- Non-finite `-gridspec` / `-spatterspec` values (`nan`, `-inf`, or a number
  that overflows `float`) reach the same `nwsmall3.cpp:307` assert as a
  non-finite `-substmx` cell, e.g.
  `-sweep inputs/accs2.txt -refdir ref_alns -gridspec gapopen,-,-inf,-1,2`.
  A NaN bound gives `sweeper.cpp(30) assert failed: Lo < Hi` instead.
  muscle-rs dies with "Invalid value '...' in spec1='...'".

## B. Commands that always (or usually) fail on valid input

### U16 — Smith-Waterman traceback assert is off by one (`-super7`, `-sw`, `-swdistmx`, `-swmasm`, `-swtest`, `-swsimple2`)
- Commands:
  - `muscle -super7 sw_two.fa -output o.afa`, with
    `>a\nMKVLAAGIVALLLAAGCS\n>b\nMKVLAGIVALLAAGCSW\n`
  - `muscle -sw sw_ident.fa`, with `>a\nMKVLAW\n>b\nMKVLAW\n`
- Result: `sw.cpp(73) assert failed: Besti < LA` (or `Bestj < LB`).
- This fires whenever the best local hit ends at the last residue of either
  sequence, which is common. It also fails on BB11005.
- Cause: `SWFast_SMx` passes 1-based `Besti+1, Bestj+1` to `TraceBackBitSW`
  (`sw.cpp:265/274`), but `sw.cpp:73-74` asserts `< LA` / `< LB`.
- Fix: the asserts should be `<=`.
- Sibling bug in `-swsimple2`: `SWSimple2` (`swsimple2.cpp:363`) passes the
  0-based `Besti, Bestj` to `TraceBackBitSW`, while every other caller
  passes `Besti+1, Bestj+1`. The traceback then starts one cell early.
  On a build with U16 fixed (set `MUSCLE_U16FIX`), `muscle -swsimple2
  sw_ident.fa` (any FASTA; the command uses built-in sequences) dies with
  `swsimple2.cpp(367) assert failed: Path == Simple_Path`. Stock upstream
  dies with U16 first. Fix: pass `Besti+1, Bestj+1`. muscle-rs does this
  and reports the built-in alignment (score 9.81, path `MMMM`).

### U09 — `QScorer::CmpRefMSAs` reports Q > 1
- `muscle -cmp_ref_msas bb5.afa -ref ref_alns/BB11005`, where `bb5.afa` is
  muscle's own `-align` output for `fa/BB11005`.
- Result: prints `Q=1.0761`, then `cmp_ref_msas.cpp(10) assert failed: Q >= 0 && Q <= 1`.
- Cause: `RefColToCount` (`qscorer.cpp:495`) is never cleared for each test
  column, so counts accumulate across columns.

### U10 — `-letterconf ... -html` always dies
- `muscle -letterconf e.efa -ref ref_alns/BB11001 -html o.html`
- Result: `Bad conf=.` (or `^`, depending on input).
- Cause: `ConfToChar_1` emits characters from `"___.,/:=@*^"`
  (`addconfseq.cpp:25-33`), but `WriteLetterConfHTML` accepts only `0-9` and
  `-` (`letterconfhtml.cpp:162-167`).

### U11 — `-transaln` always dies
- `muscle -transaln fa/BB11001 -ref ref_alns/BB11001 -output o.afa`
- Result: `GetGlobalInputSeqByLabel()`.
- Cause: `cmd_transaln` (`transaln.cpp:787`) calls `AlignPairFlat`, which needs
  the global input, but never sets it. The `Die` message also leaves out the
  label.

### U12 — `-qscore_oldcode` reads the wrong option
- `muscle -qscore_oldcode test.afa -ref ref.afa`
- Result: `Cannot open ''`.
- Cause: `qscore_oldcode.cpp` reads `opt(qscore)`. Passing `-qscore` as well
  fails with "More than one command", so the command can't be used at all.

### U13 — `-consseq` always asserts
- `muscle -consseq ref_alns/BB11005 -output o.fa`
- Result: `getconsseq.cpp(5) assert failed: g_AlphaSize == 4 || g_AlphaSize == 20`.
- Cause: the alphabet is never set on this path.

### U19 — `-eadistmx` always asserts
- `muscle -eadistmx fa/BB11001 -output d.tsv`
- Result: `setprobconsparams.cpp(11) assert failed: g_Alpha == ALPHA_Amino || g_Alpha == ALPHA_Nucleo`.
- Cause: `cmd_eadistmx` never calls `SetAlpha`.

### U20 — `-shrub` dies whenever the pruned tree has an internal node
- `muscle -shrub rdrp/rdrp.newick -output s.nwk`
- Result: `Invalid integer 'Shrub_25'`.
- Cause: nodes are labelled `"Shrub_N"`, and then `StrToUint` is called on the
  full label (`shrub.cpp` ~line 100).

### U24 — `-sweep` (and `-muscle3`) always die
- `muscle -sweep inputs/accs2.txt -refdir ref_alns -gridspec "gapopen,-,-2,-1,2/center,-,0,0.5,2" -output f.tsv`
- Result: `GetGSIByLabel(1aab_)`.
- Cause: `Muscle3::Run` calls `GetGSIByLabel` (`muscle3.cpp:52`), but nothing
  sets the global input. This very likely also breaks `-spatter`, `-bench` and
  `-bench_blosums` (not run).
- `-m3select` fails the same way (`GetGSIByLabel(1aab_)`); it also calls
  `Muscle3::Run` without setting the global input.

### U25 — `-eesort` always dies
- `muscle -eesort fa/BB11001 -db fa/BB11007 -output o.fa -tsvout o.tsv`
- Result: `GetGlobalInputSeqByLabel()`. The global input is never set.

### U29 — `-test_sw_aa` always dies
- `muscle -test_sw_aa 1`
- Result: `pathscorer.cpp(10) assert failed: m_LA != UINT_MAX && m_LB != UINT_MAX`.
- Cause: `m_LA` and `m_LB` are never set.

### U31 — `-perm abc|acb|bca` dies on ordinary input: `Tree::Ladderize` doesn't swap edge lengths
- `muscle -align fa/BB11005 -perm abc -threads 1 -output o.afa`. The same
  happens with `acb` and `bca`, and with `-stratified` / `-diversified`
  ensembles that use permutations.
- Result: `Tree::AssertAreNeighbors, Edge length disagrees 22-24=0.11, 24-22=0.0146`.
- Cause: `Tree::Ladderize` (`tree.cpp:879`) rotates children by swapping
  `m_uNeighbor2` and `m_uNeighbor3`. It does not swap `m_dEdgeLength2/3` or
  `m_bHasEdgeLength2/3`, so the parent→child lengths no longer match the
  child→parent lengths. The next `Tree::Copy()` then calls `Validate()` and
  dies.
- Fix: swap the edge-length arrays together with the neighbours.

### U50 — `-hmmdump DIR -nt` always asserts
- `muscle -hmmdump hd/ -nt`
- Result: `hmmdump.cpp(145) assert failed: feq(Sum, 1.0)`, after writing
  `hmm.tsv`, `params_report.txt` and part of `params_report2.txt`.
- Cause: the second parameter report sums insert and match probabilities
  over the 20 amino letters (`hmmdump.cpp:130-168`), but with `-nt` the pair
  HMM holds nucleotide parameters. muscle-rs fails with the same message.

### U52 — `-align -minsuper N` dies whenever it switches to Super5
- `muscle -align fa/BB11001 -minsuper 2 -output o.afa`
- Result: `globalinputms.cpp(70) assert failed: g_GlobalMS == 0`.
- Cause: `cmd_align` has already called `LoadInput` (which sets the global
  input) when it hands over to `cmd_super5`, and `cmd_super5` calls
  `LoadInput` again. muscle-rs runs Super5; its output equals `-super5`.
- Mega variant: `muscle -align mega/BB11001.mega -minsuper 2 -output o.afa`
  fails earlier, in the second `Mega::FromFile`:
  `mega.cpp(129) assert failed: m_FeatureNames.empty()`. muscle-rs dies with
  the message `-align m1.txt -mega -minsuper 2` gives upstream, "-super5 does
  not support -mega, use -super7" (Super5 cannot use Mega input).

### U53 — `-pprog` and `-eadistmx_msas` always die
- `muscle -pprog list.txt -output o.afa` and
  `muscle -eadistmx_msas list.txt -output d.tsv`, where `list.txt` names
  `ref_alns/BB11001` and `ref_alns/BB11002`.
- Result: `GetGlobalInputSeqByLabel()`.
- Cause: the posterior calculation looks sequences up in the global input,
  which these commands never set.

### U54 — `-pprogt` always asserts
- `muscle -pprogt list4.txt -guidetreein pt4.nwk -output o.afa`, where
  `list4.txt` names `ref_alns/BB11001`, `BB11002`, `BB11005`, `BB11007` and
  `pt4.nwk` is `((BB11001,BB11002),(BB11005,BB11007));`.
- Result: `globalinputms.cpp(97) assert failed: g_GlobalMS != 0`.
- Cause: as U53, the global input is never set.

### U55 — `-profseq` always dies
- `muscle -profseq ref_alns/BB11001 -input2 fa/BB11002`
- Result: `GetGSIByLabel(1aab_)`. The global input is never set.

### U56 — `-m3ensemble` always dies
- `muscle -m3ensemble fa/BB11001 -output o.efa`
- Result: `SetSubstMx_Letter_Blosum(90)`.
- Cause: the ensemble asks for BLOSUM90, but upstream only has BLOSUM62
  since commit `9e5eb2b` removed the others (see D31 in `DECISIONS.md`;
  muscle-rs has all four matrices).

---

## C. Wrong results / crashes on degenerate but plausible input

### U18 — `UPGMA5::ScaleDistMx` divides by zero when all distances are equal
- `muscle -super7 len1.fa -output o.afa`, with `>a\nM\n>b\nK\n>c\nW\n`
- Result: `Scaled min dist nan, max nan`, then
  `upgma5.cpp:197 Assertion (Lmin != UINT_MAX)` (exit 134).
- Cause: `ScaleDistMx` divides by `MaxDist - MinDist`, which is 0 here.
- U27 (`-swdistmx` with 2 sequences) hits the same code. Since U16 kills it
  first, it can only be seen once U16 is fixed.

### U26 — k-mer distance is NaN for sequences shorter than the k-mer length
- `muscle -muscle3 with_short.fa -output o.afa`, where `with_short.fa` is
  BB11001 plus `>short\nMKVL`.
- Result: `upgma5.cpp:197 Assertion (Lmin != UINT_MAX)` (exit 134).
- Cause: the self k-mer count is 0, so `d1 = 0/0` (`kmerdist33.cpp:63`,
  `kmerdist66.cpp:80`), and `std::min` passes the NaN through.

### U23 — `-usorter` logs a garbage hit count
- `muscle -usorter fa/BB11005 -db fa/BB11007 -log u.log`
- Result: the log shows lines like `Q>1lc5_A, 56362864 hits`.
- Cause: the format string at `usorter.cpp:137` is missing an argument.

### U30 — `-squeeze_inserts` on empty input aborts
- `muscle -squeeze_inserts empty.fa -output o.afa`
- Result: `Assertion failed: (uColCount > 0), function ToFASTAFile, fasta.cpp, line 127.`
- This is a plain `assert`, so with `NDEBUG` the code runs on with 0 columns.

### U41 — Blank line in a `-sweep` / `-spatter` / `-bench` / `-batch` name list
- `muscle -sweep inputs/accs_blank.txt -refdir ref_alns -gridspec "gapopen,-,-2,-1,2/center,-,0,0.5,2"`,
  where the list is `BB11001`, an empty line, `BB11009`.
- `muscle -batch inputs/accs_blank.txt -indir bd -outdir out -threads 1`,
  where `bd` holds copies of `fa/BB11001` and `fa/BB11009`: same assert
  (`cmd_batch.cpp` loads `InputDir + ""`).
- Only reachable once U24 is fixed (unpatched upstream dies with U24 first).
  With U24 fixed: `upgma5.cpp:197 Assertion (Lmin != UINT_MAX)` (exit 134).
- Cause: `Bench::Load` builds the path `RefDir + ""` and `LoadMFA` opens the
  directory itself, which reads as an empty MSA; `Muscle3::Run` then runs on
  zero sequences. muscle-rs dies with "Cannot open <refdir>/, errno=21 Is a
  directory".

### U51 — Negative probability in a `-hmmin` file aborts in `LOGEXP1`
- `muscle -align fa/BB11001 -output o.afa -hmmin inputs/hmm_neg.hmm -threads 1`.
  `hmm_neg.hmm` is the default amino `hmm.tsv` with line 3 changed to
  `T.START_IS\t-0.1`.
- Result: `Assertion failed: (x >= 0.00f), function LOGEXP1, scoretype.h:102`
  (exit 134). With `NDEBUG` the run would carry on with garbage scores.
- Cause: `HMMParams::FromStrings` accepts any number. NaN, inf and all-zero
  groups fail `AssertProbsValid` cleanly, but negative values get through.
  muscle-rs dies with "Invalid HMM file, T.START_IS = '-0.1'".
- The same abort happens with a negative `-s_is`, `-s_il`, `-m_is`, `-m_il`,
  `-is_is` or `-il_il` on the command line
  (`muscle -align fa/BB11001 -output o.afa -m_is -0.01 -threads 1`), which
  `CmdLineUpdate` copies in unchecked. muscle-rs dies with
  "Invalid -m_is -0.01".
- Zero is accepted, and one zero transition works. Two zeros that meet in
  one `LOG_ADD` abort the same way (`-s_is 0 -s_il 0`, `-m_is 0 -m_il 0`,
  `-is_is 0 -il_il 0`, or a `-hmmin` file with `T.START_IS` and
  `T.START_IL` both 0). Both log scores are `-inf`, `-inf - -inf` is NaN, and
  NaN fails `assert(x >= 0)` in `LOGEXP1`. muscle-rs treats
  `LOG_ADD(-inf, -inf)` as `-inf` and writes an alignment. Finite inputs give
  the same result as before.

### U57 — `-upgma5` asserts on incomplete or out-of-range distance matrices
- `muscle -upgma5 inputs/upgma5_missing.tsv -output o.nwk` (some pairs
  missing). Result: `Assertion failed: (Lmin != UINT_MAX), upgma5.cpp:197`
  (exit 134). Missing pairs stay at `FLT_MAX`, and the join loop finds no
  minimum. With `NDEBUG` this indexes with `UINT_MAX`.
- `muscle -upgma5 big.tsv -eadist -output o.nwk` with a distance > 1. Result:
  `upgma5.cpp(512) assert failed: d >= 0 && d <= 1` (a clean `asserta`, listed
  for completeness).
- muscle-rs dies with the same assert text in both cases.


### U37 — `-letterconf_html` says "Must set -ref" when `-output` is missing
- `muscle -letterconf_html ref_alns/BB11001 -ref ref_alns/BB11001`
- Result: `Must set -ref`, although `-ref` is set.
- Cause: `letterconfhtml.cpp:195-197` tests `opt(output)` under the "-ref"
  message (copy-paste slip). muscle-rs tests `-ref` and then dies with
  "Must set -output".

### U38 — `-trimtoref` / `-trimtoref_efa` assert unless test and ref have the same number of sequences
- `muscle -trimtoref ref_alns/BB11005 -ref sub3.afa -output o.afa`, where
  `sub3.afa` holds the first three rows of `ref_alns/BB11005`.
- Result: `trimtoref.cpp(56) assert failed: SIZE(RefLabels) == RefSeqCount`.
- Cause: `TrimToRef` sets `RefSeqCount = Test.GetSeqCount()`
  (`trimtoref.cpp:46`). muscle-rs uses the reference's count.

### U39 — Integer options wrap around silently
- `muscle -align fa/BB11001 -consiters 4294967297 -threads 1 -output o.afa`
- Result: runs one consistency iteration (`Consistency (1/1)`); likewise
  `-threads 4294967297` means 1 thread.
- Cause: `StrToUint` (`myutils.cpp:1278`) computes `n*10 + d` in `unsigned`
  without an overflow check. muscle-rs dies with "Integer too large".

---

## D. Suspected, not demonstrated

- `Replace()` (`myutils.cpp:1239-1254`) truncates at the match and never
  appends the replacement or the rest of the string: the loop
  `for (i = n+m; i < n; …)` never runs. It is currently unused.
- `StrToUint` wraps silently on overflow: `-consiters 4294967298` is accepted
  as 2.
- `isspace` / `isalpha` / `isalnum` are called with a negative `char`
  (`Split`, `StripWhiteSpace`, `GetAccFromLabel`, `sequence.cpp:82`). This is
  UB for bytes ≥ 0x80, though harmless on common libcs.
- `g_CharToLetter[(char)c]` uses a negative index for bytes ≥ 0x80
  (`usorter.cpp:41,54`).
- `WriteLocalAln_MASM` (`logaln_masm.cpp:36`) has the same empty-path
  underflow as U22.
- `GetProtDistPairFromMFA` (`protdistpair.cpp:46`) passes `Li` where `Lj` is
  meant. It has no callers.
- `TraceBackFlat` (`tracebackflat.cpp`) loops forever on an unexpected
  traceback byte. This can only be reached through an internal bug.

## E. Portability note (not a bug, but surprising)

On arm64, clang contracts multiply-adds into FMA by default
(`-ffp-contract=on`). This changes the last bit of `LOG_ADD` / `LOGEXP1`
(`scoretype.h:100-124`), and with it the final alignment on some inputs, e.g.
`-super5 BB11005 -perturb 3` and `-align` on a synthetic family. Alignments
therefore depend on the compiler and target. Building with `-ffp-contract=off`
gives reproducible results.

### U60 — `-muscle3` aborts on NaN or infinite scores and gap parameters
Needs a build with U24 fixed (set `MUSCLE_U24FIX`); plain upstream hits U24
first.
- `muscle -muscle3 fa/BB11001 -output o.afa -gapopen -1 -center 0 -substmx inputs/substmx_nan.smx`
  (one score is `nan`; `inf` or `-inf` behave the same).
- `muscle -muscle3 fa/BB11001 -output o.afa -gapopen nan -center 0`, or
  `-center nan`, `-center inf`, `-center -inf`.
- Result: `Assertion failed: (IM >= MM && IM >= DM), function NWSmall3,
  nwsmall3.cpp, line 307` (exit 134).
- Cause: `ReadSubstMx_Letter_FromFile` and `SetFromCmdLine` accept any
  number. With NaN every comparison in `RECURSE_M` is false. `-make_substmx`
  writes such matrices itself (`nan`, `-inf`) when a letter does not occur in
  its training MSAs.
- muscle-rs dies with "Invalid score 'nan' in substitution matrix …",
  "Invalid -gapopen nan" or "Invalid -center inf". `-gapopen inf` (works
  upstream) and `-gapopen -inf` (dies cleanly with "BitTraceBack DA=0") are
  kept as they are.

### U61 — `-make_substmx` aborts on an unaligned MSA
- `muscle -make_substmx list.txt -output o.mx`, where `list.txt` names a FASTA
  file whose sequences differ in length (`>a MKV`, `>b MK`).
- Result: `Assertion failed: (IsAligned()), function GetColCount,
  multisequence.cpp, line 144` (exit 134).
- Cause: `MultiSequence::GetColCount` checks alignment with a plain
  `assert`. muscle-rs dies with `multisequence.cpp(144) assert failed:
  IsAligned()`.

### U80 — `-super4` / `-super5` with `-paircount 0` allocates without bound
- `muscle -super4 fa/BB11001 -paircount 0 -output o.afa` (also `-super5`).
- Result: memory use grows by gigabytes per second until the process is
  killed (25–40 GB within seconds here). Not run by `repro.sh` unless asked
  for explicitly with `RUN_UNBOUNDED=1` (see the script).
- Cause: `Super4::SetOpts` (`super4.cpp:249`) sets `m_MaxClusterSize` from
  `-paircount` (probably meant to be `-maxcoarse`). With 0,
  `SplitBigMFA_Random` (`super4.cpp:43-64`) takes `N = 0` sequences per
  split and never advances, pushing empty MSAs forever.
- muscle-rs dies with "-paircount must be > 0" before the split.

### U81 — `GetPairs` skips cross-profile pairs whose indexes happen to be equal
- `muscle -pprog_tree fa/BB11001 -guidetreein t.nwk -paircount 1 -output o.afa`
  with `t.nwk` = `((1aab_:0.1,1j46_A:0.2):0.3,(1k99_A:0.4,2lef_A:0.5):0.6);`.
  `-super4 fa/BB11005 -paircount 1` and `-super5 fa/BB11005 -paircount 1`
  fail the same way.
- Result: `getpairs.cpp(60) assert failed: PairCount > TargetPairCount/2`.
- Cause: `GetPairs` (`getpairs.cpp:52`) samples `i` from profile 1 and `j`
  from profile 2 and does `if (i == j) continue;`. That check belongs to
  pairs within one set. Here `i` and `j` index different profiles, so pairs
  like (0, 0) are valid but never chosen. With two one-sequence profiles no
  pair can ever be chosen. With larger profiles the sample is biased, as
  the diagonal pairs are left out.
- muscle-rs keeps the upstream sampling: it is a heuristic, and no loss of
  accuracy has been shown (D80, D236). The failed assert dies with upstream's
  text instead of panicking.

### U82 — `-m3refine` cannot handle one or two sequences
- `muscle -m3refine two.afa` (two aligned sequences) gives
  `m3refine.cpp(7) assert failed: N > 0`. With one sequence the message is
  `profile3.cpp(75) assert failed: SumWeights > 0.9 && SumWeights < 1.1`.
- Cause: `SplitIndexes3` splits the sequences into three groups with
  `randu32()%(N-1)`. With N = 2 one group is always empty, so
  `NormalizeWeights` asserts. With N = 1 this would be `% 0`, but the
  Clustal weights of a single sequence do not sum to 1, so `Profile3::FromMSA`
  asserts first.
- muscle-rs dies with the same assert text.

### U90 — `Ensemble::ToUpper` overruns a replicate with fewer sequences
- `muscle -efastats inputs/efa_fewer_seqs.efa` (an EFA whose second MSA has
  two sequences and the first three). `-fa2efa`, `-maxcc`, `-disperse` and
  `-resample` take the same path.
- Result: the plain build happens to print "Bad ensemble, different nr seqs";
  under ASan it is a heap-buffer-overflow in `Ensemble::ToUpper` (called from
  `SetDerived` ← `FromEFA`).
- Cause: `Ensemble::ToUpper` (`ensemble.cpp:199-213`) loops over
  `GetSeqCount()`, the first MSA's count, for every MSA. The count check in
  `SortMSAs` runs only after it.
- muscle-rs upper-cases each MSA over its own count and then dies with
  "Bad ensemble, different nr seqs", as upstream means to.

### U100 — `-transalnref` asserts on `.` gaps in the reference or gaps in `-input2`
- `muscle -transalnref ref_alns/BB11001 -input2 add.fa -label 1aab_ -output o.afa -log l.txt`,
  where `add.fa` is the `1j46_A` sequence from `fa/BB11001` renamed `new`.
  `ref_alns/BB11001` uses `.` as well as `-` for gaps. (Without `-log` the
  run segfaults first, U36.)
- Result: `transaln.cpp(268) assert failed: MSAPath[MSACol] == 'G'`. The
  same reference with every `.` changed to `-` works.
- Cause: `StripGaps` (`transalnref.cpp:11`) drops both `-` and `.` before
  the pairwise alignment, but `TransAln::MakeMSAPath` (`transaln.cpp:286`)
  and `Sequence::CopyDeleteGaps` treat only `-` as a gap, so the path and
  the ungapped reference disagree.
- A gapped `-input2` sequence fails the same way:
  `transaln.cpp(275) assert failed: NF + NI == FreshL`. `StripGaps` removes
  its gaps for the alignment, but `TransAln` gets the gapped sequence.
- muscle-rs treats `.` as a gap in the reference row, like `StripGaps`, and
  keeps the `.` characters in the output rows. It hands the ungapped
  `-input2` sequence to `TransAln`. The output equals upstream's output on
  the same input with `-` gaps.

### U101 — `-sw` without `-log` writes to a null `FILE*`
- `muscle -sw sw_ident.fa` (two identical sequences), on a build with U16
  fixed (set `MUSCLE_U16FIX`). Stock upstream dies with U16 first.
- Result: segfault (exit 139). With `-log` the run works.
- Cause: `cmd_sw` calls `WriteLocalAln(g_fLog, …)` (`sw.cpp:365`) for every
  hit, with `g_fLog` null when there is no `-log`. This is the same class
  of bug as U35 and U36.
- muscle-rs writes the local alignment to the log only when there is one.

### U102 — `-m3select` writes the last replicate's MSA, not the best one
- `muscle -m3select r60.fa -output o.afa -replicates 63` and the same with
  `-replicates 64`, on a build with U24 fixed (set `MUSCLE_U24FIX`;
  stock upstream dies with `GetGSIByLabel`, D37). `r60.fa` holds the first
  60 sequences of `rdrp/rdrp.fa`. Single-threaded.
- Result: the two outputs differ, and both score lower than the best MSA
  of the first 63 replicates. `-msaselfscore3` gives 215.09 (63
  replicates) and 216.75 (64 replicates). muscle-rs picks an MSA scoring
  218.66 in both cases, so the best of 64 can be no worse than that.
- Cause: `BestMSA = M3.m_FinalMSA` (`m3select.cpp:76`) keeps a pointer to
  the thread's `Muscle3` result (`m_PP3.m_MSA`, `muscle3.cpp:72`), which
  the next replicate on that thread overwrites. The file written is that
  thread's last replicate, whatever its score. With several threads the
  result also depends on scheduling.
- muscle-rs keeps a copy of the best MSA, so `-m3select` writes the
  replicate with the highest self-score, whatever the thread count.

### U130 — `TextFile::PutChar` aborts on a byte ≥ 0x80
- `muscle -efa_bestconf inputs/efa_highbyte.efa -output o.afa` (an EFA
  whose rows contain the UTF-8 bytes of `é`). `-efa_explode`, `-maxcc`
  and `-efa_bestcols` fail the same way.
- Result: `Assertion failed: (i == c), function PutChar, file
  textfile.cpp, line 125`, exit 134. In a build with `NDEBUG` the bytes are
  written.
- Cause: `TextFile::PutChar` (`textfile.cpp:124-125`) compares the return
  value of `fputc`, which is the byte as an `unsigned char`, with the
  signed `char c`. For any byte ≥ 0x80 they differ. Labels are written with
  `PutString` and are not affected; only residues written one at a time
  are. This is part of the U04 family (signed `char` residues).
- muscle-rs rejects residue bytes ≥ 0x80 in EFA input with "Invalid
  non-ASCII byte 0x.. in sequence >label" (D8, D130).

### U131 — `-mega_msas` reads past a profile shorter than its row
- `muscle -mega_msas $DATA/mega/BB11001.mega -input inputs/mega_msas_long.afa -output x`,
  where the `1aab__A` row of `mega_msas_long.afa` has five residues more
  than the `1aab__A` profile in `BB11001.mega`.
- Result: the plain build dies with `mega_msas.cpp(55) assert failed:
  SIZE(Profile[Pos]) == FeatureCount` after reading past the profile;
  under ASan it is a heap-buffer-overflow in `cmd_mega_msas`.
- Cause: `cmd_mega_msas` (`mega_msas.cpp:55-56`) indexes `Profile[Pos]`
  for every residue in the row without checking `Pos < SIZE(Profile)`.
- muscle-rs dies with "Sequence >label has more residues than its Mega
  profile (N)" and writes no output file.

### U132 — `-mega_msas` writes the AA feature as 0xFF bytes
- `muscle -mega_msas $DATA/mega/BB11001.mega -input inputs/mega_msas_ok.afa -output x`
  (the `BB11001.mega` sequences, aligned).
- Result: exit 0, but every residue in `xAA` is the byte 0xFF; gaps are
  kept. The other feature files are fine.
- Cause: `GetFeatureChar` (`mega_msas.cpp:6`) returns
  `g_CharToLetterAmino[Letter]`, a char-to-letter table, for a letter;
  small letter values are control characters there, which map to 0xFF.
  It should be `g_LetterToCharAmino[Letter]`. The same function maps
  letters 26-51 to `'a' + Letter` instead of `'a' + Letter - 26`.
- muscle-rs writes the amino letters, so `xAA` has the input rows'
  residues (D132).

### U170 — NaN, infinite or overflowing Mega values abort in `LOGEXP1`
- `muscle -align inputs/mega_freq_nan.mega -output o.afa -threads 1`
  (`mega/BB11001.mega` with the first `freqs` value changed to `nan`);
  `-uclust` and `-eacluster` on the same file behave alike.
- Result: `Assertion failed: (x >= 0.00f), function LOGEXP1, scoretype.h:102`
  (exit 134). The same for `inf` in a `freqs` line or the joint frequency
  matrix, for an infinite or NaN feature weight, and for a finite weight so
  large (about `1e37`, line 2 field 4 of `BB11001.mega`) that the weighted
  scores overflow `f32`. With `NDEBUG` the run would carry on with NaN
  scores.
- Cause: `Mega::FromFile` accepts any number `strtod` parses. A frequency
  below `VERY_SMALL_FREQ` (also negative or `-inf`) is clamped, but NaN and
  `+inf` are not, and their logarithm reaches the pair-HMM; weights are not
  checked at all. The abort comes only when a bad score is used: a NaN or
  infinite value on a letter (or letter pair) that no aligned pair uses is
  harmless, and upstream exits 0. U51 family.
- muscle-rs dies with "Invalid mega file FILE, frequency 'nan'" (or
  "feature weight '...'", or "scores overflow (frequency or feature weight
  too large)") exactly where upstream aborts: when a NaN reaches a
  `LOG_ADD` of the Mega forward/backward pass or the total probability
  (D172). Files whose bad values are never used, and commands that do not
  run the pair-HMM (`-masm_train`, `-swmasm`, ...), work as upstream.

### U171 — `-permute_tree` on a two-leaf tree without parentheses
- `muscle -permute_tree inputs/tree_2leaf.nwk -prefix x_`, where the tree
  is `a:1,b:2;`.
- Result: bus error (exit 138); ASan: `BUS` in `Tree::ToFile(TextFile&)`
  from `cmd_permute_tree`. An empty `x_ABC.newick` is left behind.
- Cause: the tree is unrooted and has no internal node, so
  `GetAnyNonLeafNode` returns `UINT_MAX`, which `Tree::ToFile` uses as a
  node index.
- muscle-rs dies with "Cannot write unrooted tree with 2 nodes and no
  internal node" and writes no file (D173).

### U172 — `-m3refine` segfaults on an MSA with an all-gap row
- `muscle -m3refine inputs/m3refine_gaprow.afa` (`ref_alns/BB11001`-like
  MSA whose second row, `2lef_A`, is all gaps).
- Result: segmentation fault (exit 139); ASan: `SEGV` in `NWSmall3` (UBSan:
  reference binding to null pointer in `vector::operator[]`).
- Cause: `M3Refine` splits the rows into three random contiguous blocks and
  projects each, deleting all-gap columns. A block made only of all-gap
  rows has no columns, and `NWSmall3` indexes its empty profile. Distinct
  from U82 (one or two sequences).
- muscle-rs dies with "-m3refine: sub-alignment of all-gap rows has no
  columns (>label)" at the same point (D175).

### U173 — `-super6` cluster distance matrix races with more than one thread
- `muscle -super6 fa/BB11005 -output o.afa -threads 5`, run several times
  with a real OpenMP build (the stubbed build used for the other cases is
  always single-threaded, so it cannot show this).
- Result: `guide.newick` (written to the working directory) differs from
  run to run, e.g. `Cluster2:0.741423`, `0.724261`, `0.718737` in three
  runs. With `-threads 1` it is always the same.
- Cause 1: `Super6::CalcClusterDistMx` (`super6.cpp`) runs its pair loop
  with `#pragma omp parallel for` but takes the pair from the shared
  counters `ClusterIndex1`/`ClusterIndex2`, which it reads without the
  lock and advances only after the distance is computed. Threads that start
  together compute the same pair. With 4 clusters and 5 threads, an
  instrumented build computed pair (1,0) five times and (3,1) once; the
  other four pairs keep the initial `FLT_MAX`.
- Cause 2: even with the pair taken from `PairIndex`, `GetPairs`
  (`getpairs.cpp`) samples sequence pairs with the global `randu32()`, so
  the random draws go to whichever thread asks first (and the generator
  itself is shared without a lock). The distances then depend on thread
  timing.
- muscle-rs computes every pair, in the `-threads 1` order, so its
  `-super6` cluster distances and guide tree do not depend on `-threads`
  (the seed batching in `UClustPD` still does, as upstream, D47). It
  matches upstream `-threads 1` byte for byte; above one thread it matches
  an upstream build with both races fixed whenever no random sampling
  happens (D190).

### U180 — `-super5` and `-transaln` misalign added sequences when their insert lengths differ
- `muscle -super5 inputs/super5_inserts.fa -super5_minea1 .8 -output o.afa`:
  insert letters of cluster members end up in the wrong columns. In 60 random
  families the output was wrong every time, and fixing it always gave more
  identical pairs (7% more in total). With the default `-super5_minea1` it
  needs near-identical sequences with different inserts.
- `-transaln` with input `inputs/transaln_add.fa` and reference
  `inputs/transaln_ref.afa` has the same problem, hidden by U11.
- Result with U11 out of the way: `f2`, identical to reference row `r2`,
  gets its `C` in an insert column: `MKVLSAGIVWLLC-----ASTHDEFKNPQY`
  against `MKVLSAGIVWLL-----CASTHDEFKNPQY`.
- Cause: `TransAln::MakeTPath2` (`transaln.cpp`) appends the padding for
  other sequences' longer inserts after the column character, while
  `MakeMPath` puts the insert columns before it.
- muscle-rs pads before the column.

### U181 — Protein distance −1 ("no distance") counts as the closest distance
- `GetProtDist` returns −1 if two rows share no aligned letters, or if the
  estimate diverges. Callers compare or average it like a distance.
- `muscle -uclustpd inputs/protdist_allx.fa -maxpd 0.5 -tsvout o.tsv`: the
  all-`X` first sequence becomes a centroid that takes all six, mostly
  unrelated, sequences. `-searchpd` lists such pairs as hits with distance
  −1.
- `muscle -upgma5_msa inputs/protdist_nooverlap.afa -output o.nwk`: joins two
  fragments that do not overlap first, at distance 0, and writes a negative
  branch length.
- By reading, `-super6` also averages −1 into its cluster distances.
- muscle-rs: not a hit; in distance matrices, farther than every known
  distance (D201).

### U182 — `-super7 -guidetreein` silently drops sequences missing from the tree
- `muscle -super7 fa/BB11005 -guidetreein inputs/super7_13of14.nwk
  -shrub_size 4 -output o.afa` writes 13 of the 14 sequences, exit 0.
- Cause: `Super7::MapLabels` checks that each leaf has a sequence, not that
  each sequence has a leaf.
- muscle-rs dies with "Sequence not found in guide tree >label".

### U183 — `-ref` with a different number of sequences than the ensemble
- `muscle -addconfseq e.efa -ref inputs/ref_3of4.afa -output o` (also
  `-colscore_efa`), where `e.efa` holds four sequences: ASan reports a
  container-overflow; the plain build dies with an unrelated label message.
- With `inputs/ref_5of4.afa`: bus error or segfault; ASan:
  heap-buffer-overflow in `MSA::GetSeqName`.
- Cause: `Ensemble::SortMSA` loops over the ensemble's sequence count, and
  `CheckRefMSA` compares the reference's count with itself.
- muscle-rs dies with "SortMSA, different nr seqs".

### U184 — `-make_substmx -minpctid/-maxpctid` does not exclude anything
- `muscle -make_substmx list.txt -minpctid 100 -maxpctid 100 -output o` on
  `ref_alns/BB11005`, which has no such pair, writes the same matrix as
  without the filter.
- Cause: `AddRows` (`make_substmx.cpp`) calls `AddPair` for every column
  before the identity check, and again for the pairs that pass it.
- muscle-rs counts only the pairs in range, once, and dies if there are none.
  Unfiltered matrices are unchanged; the logged counts are half as large.

### U185 — `-spatter` explores only its first seed
- Found by reading `sweeper.cpp`; upstream dies earlier (U24).
- `SpatterIter` advances with `k %= K`, which never moves off 0;
  `GetDistinctTopIndexes` keeps one candidate beyond the score-drop limit;
  the minimum distance is tested with factor 0.9 but multiplied by 0.8, so
  it can fall below its end value.
- muscle-rs cycles through the seeds and applies both limits.

### U186 — `-letterconf` / `-addletterconfseq` ignore `-max_gap_fract`
- `muscle -letterconf e.efa -ref ref_alns/BB11001 -max_gap_fract 0 -output o`
  gives the same output as `-max_gap_fract 1`.
- Cause: `GetLetterConfsVec` takes the value but never sets
  `QScorer::m_MaxGapFract`.
- muscle-rs applies it. The default (1) gives upstream's output.

### U187 — `-consseq` would write `A` for an all-wildcard column
- Hidden by U13 there; the consensus sequences of `-super4` and `-super5` use
  the same code. `GetConsChar` starts with letter 0 as the best and never
  replaces it when no letter was counted.
- muscle-rs writes `X`, or `N` for nucleotides.

### U188 — `-super7` aligns nucleotides with the amino acid alphabet
- `muscle -super7 inputs/super7_nt.fa -guidetreein t.nwk -output o.afa`,
  with `t.nwk` from `-align -guidetreeout`, differs from `-align` even though
  all sequences fit in one shrub. Without `-guidetreein` it dies (U16).
- Cause: `cmd_super7` computes `Nucleo`, ignores it and calls
  `SetAlpha(ALPHA_Amino)`.
- muscle-rs uses the detected alphabet, as `-super4/5/6` do.

### U189 — Small reporting errors
- `-uclustpd` "avg size" uses integer division (`UClustPD::LogStats`).
- `-addconfseq` truncates the hundredths digit: 29 of 100 replicates is
  written as `2`, `8` (`inputs/conf_29of100.efa`; `ConfToChar2`).
- `-m3refine` logs `Path01` in place of `Path02` and `Path12`.
- `PProg::AlignNewToPending` shows the wrong MSA name in its progress line:
  it uses the position in the pending list as the MSA index.
- All four are corrected in muscle-rs.

### U190 — Input labels `Cluster0`, `Cluster1`, … break `-super4` and `-super5`
- `inputs/super4_cluster_labels.fa` and `inputs/super4_other_labels.fa` hold
  the same sequences; the first uses labels `ClusterN`.
  `muscle -super4 FILE -output o.afa` gives different alignments, exit 0.
- `inputs/super4_cluster_labels_die.fa` dies with
  `buildposterior3flat.cpp(62) assert failed: SIZE(PosToCol1) == L1`.
- Also `-align -minsuper N`. In 40 random sets of 8 sequences, `-super4`
  gave another alignment for 30 and `-super5` died on all 40.
- Cause: `Super4::GetConsensusSeqs` names the consensus sequences
  `Cluster%u` and `AddGlobalTmpSeq` stores them in the global label map,
  where they replace input sequences with the same label for the rest of the
  run.
- muscle-rs takes them out again once the consensus distances are done.

### U191 — `-uclustpd` picks a centroid by thread timing when distances tie
- `muscle -uclustpd inputs/uclustpd_race.fa -maxpd 0.3 -tsvout o.tsv
  -threads 4`, repeated with a real OpenMP build: two different outputs.
- Cause: the parallel loop in `UClustPD::Search` keeps the best centroid with
  `d < BestDist`, so the first thread to finish wins a tie.
- muscle-rs always takes the first centroid, as upstream with `-threads 1`.

### U192 — `-qscore` and `-qscore2` are wrong for 65536 or more sequences
- With 70000 sequences of which half are shifted by one column, `-qscore`
  prints a Q above 1 instead of 0.5.
- Cause: `n*(n - 1)/2` in 32 bits, in `qscore.cpp`, `qscore_oldcode.cpp` and
  `qscorer.cpp` (the last by reading; `-qscore2` does give a wrong value).
- muscle-rs counts pairs in 64 bits.

### U193 — A few bytes of Mega file can request tens of GB
- `muscle -align inputs/mega_hugecount.mega -output o.afa` (71 bytes, chain
  length 4000000000). The same for the feature and profile counts and the
  alphabet size.
- Cause: `Mega::FromFile` resizes its vectors to counts read from the file
  before reading any entries.
- muscle-rs first compares each count with the number of lines left and dies
  with "Unexpected end of mega file".

### U194 — Large `-paircount` values wrap in `GetPairs`
- `muscle -super4 FILE -super4_minea1 0.99 -paircount 1431655766 -output o`
  spins for a long time, then dies with
  `getpairs.cpp(60) assert failed: PairCount > TargetPairCount/2`.
- Cause: `TargetPairCount*3/2` and `TargetPairCount*10` in 32 bits. Larger
  than all pairs should mean all pairs, as it does for 2000000000.
- Do not run with `-paircount 0` (U80). Not in `repro.sh`.

### U195 — `-stratified -replicates N` wraps at `N*4`
- `muscle -align FILE -stratified -replicates 1073741825 -output o.efa`
  writes 4 replicates, exit 0.
- muscle-rs dies: "-replicates N is too large with -stratified".

### U196 — More null `FILE*` writes when `-output` is missing
- `muscle -make_substmx list.txt` (`make_substmx.cpp:251`) and
  `muscle -mega2 FILE.mega -output ''` (`viterbimega.cpp:251`) segfault. The
  same kind of bug as U35, U36 and U101.

### U197 — Newick files with very many comments overflow the stack
- `muscle -guide_tree_join_order FILE` on 300000 consecutive `[x]` comments:
  segfault. `GetToken` (`treefromfile.cpp`) calls itself once per comment.
  Related to U06. muscle-rs reads the file.

### U198 — Protein distances ignore `U`, so RNA and DNA give different results
- `muscle -uclustpd rna.fa -maxpd 1 -tsvout o.tsv` puts identical poly-U
  sequences at distance −1; the same file with `T` gives 0. `-searchpd`,
  `-protdists`, `-super6`, `-swdistmx` and `-upgma5_msa` are affected too,
  and so would the guide tree of `-super7` (hidden by U16) and the
  alignment of `-transalnref` (U36) be.
- Cause: `GetProtDist` and the BLOSUM62 alignment before it read nucleotides
  as the amino acids A, C, G and T, and have no letter `U`.
- muscle-rs computes these distances from a copy with `T` for `U` when the
  input is nucleotide. DNA results are unchanged.

### U199 — `-super4` on Mega input looks up profiles for consensus sequences
- `muscle -super4 FILE.mega -super4_minea1 0.95 -output o.afa` dies with
  `Mega::GetProfileByLabel(Cluster0)`. If the input chains are themselves
  called `Cluster0`, ..., it silently uses their profiles.
- muscle-rs dies with "-super4 does not support -mega, use -super7" when
  there is more than one cluster, the message upstream has for `-mega`.

### U200 — More `-make_substmx` counting errors
- Pair and letter totals are 32-bit: 900 sequences of 6000 columns die with
  `make_substmx.cpp(170) assert failed: feq(Sum, 1.0)`.
- The same two sequences in the other order in another file count as a new
  pair, so the matrix depends on sequence order.
- muscle-rs uses 64-bit counts and ignores the order.

### U201 — `-colscore_efa` prints `meantc nan`
- With a reference without upper-case columns; exit 0 (division by zero).
- muscle-rs dies with "No upper case columns in ref".

### U202 — `-addconfseq` writes a duplicate label
- When the input already has a `_conf_` row, e.g. its own output for an
  ensemble of one alignment. `-efastats` then rejects the file. muscle-rs writes the same output, with a warning.

### U203 — Nucleotide alignments with many gaps are taken for protein
- `muscle -profalign a.afa -input2 b.afa -output o.afa` on ACGT-only
  alignments with about 25% gaps or more: exit 0, aligned with the protein
  model. `-pprog` can die with `pprog.cpp(220) IsNucleo == IsNuc`, depending
  on `-randseed`. All commands that guess from aligned input are affected.
- Cause: `MultiSequence::GuessIsNucleo` samples 100 characters and wants more
  than 75 nucleotides, but counts a gap as a non-nucleotide. Its comment says
  "non-gap letters".
- muscle-rs samples letters only.

### U204 — `-transaln` aligns new sequence *i* to reference row *i* mod *N*
- Hidden by U11. `cmd_transaln` (`transaln.cpp:778`) never looks for a similar
  row, so the result depends on the order of the sequences: one identical to a
  later row is aligned to the first and gets needless insert columns.
- muscle-rs uses the most similar row.

### U205 — `-spatter -warmup_pct N` always uses the first sets
- Hidden by U24. `Bench::FromSample` (`bench.cpp:119`) shuffles the first *N*
  indexes instead of all of them. muscle-rs samples from all sets.

### U206 — `-eesort` ignores every query but the first
- Hidden by U25. `eesort.cpp:52` aligns all queries but stores the score only
  for `QuerySeqIndex == 0`. muscle-rs uses the best score over the queries.

### U207 — `-m3ensemble` and `-m3select` score nucleotides as amino acids
- Hidden by U24 and U56. Neither command checks the alphabet: with those two
  fixed, nucleotide input succeeds, whereas `-muscle3 nt.fa` dies with
  `!IsNucleo`. muscle-rs dies with the same message in all three.
- `-m3refine`, `-profprof3`, `-bench`, `-batch`, `-sweep` and `-spatter` pass
  a constant `false` as `IsNucleo` (e.g. `m3refine.cpp:156`) with the same
  result; `muscle -m3refine nt.afa -output o.afa` shows it in stock upstream.

### U208 — `-profseq` reads an empty weight vector
- Hidden by U55. `ProfSeq` never fills `MPCFlat::m_Weights`, which `BuildPost`
  reads (`buildpostflat.cpp:40`): segfault. muscle-rs sets the weights to 1.

### U209 — `-uclust` does not cluster
- `muscle -uclust inputs/uclust_similar.fa -minea 0.9 -output o.fa` on six
  sequences with at most 3 substitutions in 120: six centroids. `-eacluster`
  finds one cluster.
- Cause: `cmd_uclust` never calls `InitProbcons`, so all HMM scores are 0.
- muscle-rs finds one centroid.

### U210 — `-hmmin` accepts parameters for the wrong alphabet
- `muscle -align protein.fa -hmmin nt.hmm -output o.afa` (`nt.hmm` from
  `-hmmdump`/`-hmmout` on nucleotides): exit 0, different alignment, no
  warning. `HMMParams::FromFile` never compares with the input's alphabet.
- muscle-rs dies.

### U211 — Guide trees with unusual labels can't be read back
- `-guidetreeout` writes labels without quotes, so one with a space, comma,
  colon, semicolon or parenthesis gives a file that `-guidetreein` rejects.
  Labels over 1022 bytes are written but not read.
- muscle-rs quotes such labels.

### U212 — Average Q is NaN if one reference has no aligned pair
- `QScorer::Run` divides by `m_TotalPairs` = 0 (`-qscoredir`, `-qscore2`,
  `-bench`, `-sweep`), and one such reference spoils the average. `-qscore`
  gives 0 for the same file. muscle-rs uses 0.

### U213 — Input that is opened twice can't be a pipe
- `cat x.efa | muscle -efastats /dev/stdin` dies with "Invalid EFA, must start
  with '<'". `-letterconf` with a FIFO as `-ref` hangs.
- muscle-rs says that a regular file is needed.

### U214 — `-super4 -perm all` writes an empty file
- `muscle -super4 seqs.fa -perm all -output o.afa`: exit 0, 0 bytes. All four
  alignments are computed (`super4.cpp:315`), but `m_FinalMSA` is written.
- muscle-rs writes one file per tree and needs `@` in the name, as `-super5`.

### U215 — `-sweep`/`-spatter` use FLT_MAX for a parameter missing from the grid
- `-gridspec gapopen,-5,-4,-8,3` leaves `center` at `FLT_MAX`
  (`sweep.cpp:12`, `spatter.cpp:19`), so every grid point gets the same poor
  score. Hidden by U24. `-center` on the command line is ignored.
- muscle-rs uses the command-line or default value.

### U216 — `-hmmout` leaves out `-s_is`, `-s_il`, `-m_is`, `-m_il`, `-is_is`, `-il_il`
- `setprobconsparams.cpp:37` writes the file before `CmdLineUpdate`. Aligning
  with `-hmmin` on that file does not give the same alignment again.
- muscle-rs writes the parameters that are used.

### U217 — `-input_order` is ignored for most of the output of `-super4`, `-super6`, `-super7`
- Only the rows within each cluster or shrub are ordered, without a warning.
- `-align -input_order` puts identical sequences next to the first of them.
- muscle-rs orders the whole alignment.

### U218 — k-mer counting errors in `-muscle3`
- Hidden by U24. Counts are bytes and wrap at 256 (`kmerdist33.cpp`,
  `kmerdist66.cpp`): a 261-residue homopolymer has no k-mers. `KmerDist33`
  uses the loop limit for 6-mers and skips the last three 3-mers.
- muscle-rs uses 32-bit counts and all 3-mers (`-kmerdist 33`).

### U219 — `-efastats -ref` scores lower-case reference columns
- `cmd_efastats` (`efastats.cpp:40`) loads the reference with `FromFASTAFile`,
  which makes it upper case, so unaligned regions count as core columns. For
  the bundled `ref_alns/BB11007` it reports Q 0.683, TC 0.467 where
  `-qscore_efa` reports Q 0.841, TC 0.697 for the same ensemble.
- muscle-rs keeps the case, as the other scoring commands do.

### U220 — TC counts reference columns with a single letter as correct
- `QScorer::DoRefCol` compares 0 correct pairs with 0 possible pairs. Two
  alignments that share no aligned pair get `-qscore2` TC 0.667, `-qscore` 0.
  Affects `-qscore2`, `-qscoredir`, `-qscore_efa`, `-efastats` and `-disperse`
  mainly for two sequences. muscle-rs leaves such columns out, as `-qscore`.

### U221 — `-align -stratified -replicates 1` writes one plain alignment
- The help says "total is 4 x N", and 2 gives 8. `align.cpp:114` tests
  `RepCount == 1` before the multiplication. muscle-rs writes 4 replicates.

### U222 — `-msastats` counts columns just above the gap limit
- The gap percentage is truncated to an integer before the comparison: 50.5%
  counts as "Cols with <50.0% gaps", but `-strip_gappy_cols` removes it.
- muscle-rs compares the fraction.

### U223 — `.` gaps are aligned as residues by the profile commands
- `Sequence::GetPosToCol`, `GetColToPos`, `CopyDeleteGaps` (`sequence.cpp:151`,
  `173`, `191`) and `MultiSequence::Project` (`project.cpp:53`) test only `-`.
- `-profalign`, `-pprog`, `-pprog2` and `-eadistmx_msas` give another alignment
  or distance when the same input is written with `.`, as A2M files and
  MUSCLE's own reference alignments are. muscle-rs treats both as gaps.

### U224 — `-letterconf -jalview` writes shifted positions and undefined types
- `jalview.cpp` expects digits, but gets the symbols `___.,/:=@*^`. `.` (0.3)
  is taken for a gap, which shifts all later features of the sequence and gives
  ranges such as 1 to 0; the types are `LC^`, `LC=` etc., while the file
  defines colours for `LC0` to `LC9`.
- muscle-rs takes gaps from the reference and writes `LC0` to `LC9`.

### U225 — `-strip_gappy -max_gap_fract_row` does not count `.` as a gap
- `stripgappy.cpp:59`. The column filter and `-strip_gappy_rows` do count it.

### U226 — `-tree_subset_nodes -right` has no effect
- The input tree is ladderized after the subset tree has been made from it.
  muscle-rs ladderizes the subset tree when `-right` is given.

### U227 — `-squeeze_inserts` leaves the case of the last aligned columns
- Aligned columns become upper case, except those after the last insert. With
  `-max_gap_fract` they can stay lower case and count as inserts when read.

### U228 — `-muscle3` and `-protdists` align the gaps of gapped input
- Both load the file without removing gaps, unlike `-align`, `-m3ensemble`,
  `-m3select` and `-batch`. muscle-rs removes them.

### U229 — `-eacluster` is not deterministic with more than one thread
- One input gave 105 centroids at `-threads 1` and 131 to 135 at `-threads 8`.
  `-super4` and `-super5`, which use the same search, also vary. Probably the
  early exit in `EACluster::GetBestCentroid`, which depends on the order in
  which threads finish. muscle-rs gives the `-threads 1` result.

### U230 — Columns without letters count as confident columns of an ensemble
- `Ensemble::SetUniqueColMap` gives all columns that contain only gaps the same
  key, also those of one alignment, so their confidence is their number divided
  by the number of alignments and can exceed 1.
- An alignment with trailing all-gap columns can win `-maxcc` and
  `-efa_bestconf` although it is the worst; `-efastats` reports the same
  numbers, and `-addconfseq` dies with `Conf >= 0 && Conf <= 1`.
- muscle-rs gives such columns confidence 0.

### U231 — `-make_substmx` shifts rows that contain `.` gaps
- `DeleteNotUpper` (`make_substmx.cpp:5`) removes `.` from each row on its own.
  Letters are then paired with letters of other columns, or the program dies
  with `SIZE(Rowi) == SIZE(Rowj)`.
- muscle-rs drops insert columns (lower-case letters) as a whole and treats `.`
  elsewhere as a gap.

### U232 — `-mega2` applies the feature weights twice
- The `logoddsmx` values of a Mega file are weight x ln(P/(f f)); the comment
  in `MASMCol::SetScoreVec` says so too. `Mega::GetMatchScore_LogOdds`
  (`mega.cpp:334`) multiplies them by the weight again.
- On 70 pairs from the bundled files the mean core Q is 0.764 with double and
  0.771 with single weighting; 52 alignments differ.

### U233 — `-swmasm` rejects files written by `-masm_train`
- Frequencies are written with 3 digits. Six different letters in a column give
  6 x 0.167 = 1.002, and the reader asserts `SumFreqs < 1.001`
  (`masmcol.cpp:166`). muscle-rs allows 1.006, the most rounding can add.

### U234 — `-masm_train` does not find sequences with lower-case letters
- `Mega::GetProfileBySeq` compares case. All bundled `ref_alns`, which mark
  unaligned regions in lower case, fail with their own Mega files.

### U235 — `-make_substmx` replaces a long alignment by a shorter one
- When a pair of labels occurs in several files, the stored aligned length is
  compared with the full column count of the new file, inserts included
  (`make_substmx.cpp`). muscle-rs compares the aligned lengths.

### U236 — `-permute_tree` dies on some trees of 7 to 9 leaves
- `Need at least two nodes`: `DivideTree` with a fraction takes the first of
  several equally good nodes, also if one side is left with a single leaf.
  muscle-rs prefers a node with two leaves on each side.

### U237 — `-m3select` dies on one sequence and when no score is positive
- `SumWeights` assert (`profile3.cpp:75`) and `BestMSA != 0`
  (`m3select.cpp:83`); the best score starts at 0. Upstream hides this behind
  U24.

### U238 — UPGMA5 joins clusters that are not the closest
- `UPGMA5::Run` (`upgma5.cpp`): if the nearest neighbor of a row was one of
  the two clusters just joined, the row then points to the new cluster but
  keeps the old distance, which is too small for all linkages but `min`. That
  pair is then joined too early. With distances AB 1, BC 1.5, CD 2 and all
  others 10, `-linkage max` gives `(D,(C,(A,B)))` with a branch of length 0
  instead of `((A,B),(C,D))`. In 60 random matrices the tree was wrong for 24
  (`biased`, the default) to 42 (`max`), often with negative branch lengths.
- muscle-rs joins the closest pair in `-upgma5`, `-upgma5_msa` and
  `-swdistmx`. The aligners keep upstream's guide trees: there the tree is a
  heuristic, and no loss of accuracy has been shown (D230, D236).

### U239 — `USorter` finds nothing if the best target shares one word
- `TopWordCount/2 - 1` (`usorter.cpp:111`) wraps to 2^32 - 1 for a count of 1,
  so `-usorter`, `-uclust`, `-eacluster` and the clustering of `-super4` and
  `-super5` get no candidates and start a new cluster for a sequence that
  belongs to an existing one. BB11001 is one of the inputs where this changes
  the `-super5` alignment.

### U240 — `-muscle3_randomorder` gives added sequences too little weight
- `Muscle3::RunRO` (`muscle3.cpp`) uses the relative weights 1/k and k, so the
  new sequence counts 1/(1 + k²) instead of 1/(k + 1).

### U241 — Profile alignment is not optimal if the first profile has one column
- `NWSmall3` (`nwsmall3.cpp:326`) charges a gap before the first match, and
  traces back into it, although nothing comes before. W against WFA/VWV gives
  `-W-` (score -4.3) instead of `W--` (-1.7).

### U242 — `GetProtDistPairFromMFA` passes the length of the first sequence twice
- `protdistpair.cpp:47`; no command calls it.

### U243 — `-kmerdist 33` counts words with a wildcard as other words
- `KmerDist33::SeqToKmer` (`kmerdist33.cpp`) uses the letter code 255 of X, B
  or Z as a digit; if the sum is below 8000 the word is counted as another one
  (`XAA` as `SPA`). Only the guide tree is affected.

### U244 — `-masm_train` takes the features of another chain
- `Mega::GetProfileBySeq` finds the last chain with the same residues, so rows
  with equal sequences but different structure letters all get its features;
  the only sign is the warning "Duplicate sequences found". muscle-rs looks for
  the label first.

### U245 — Labels are not escaped in HTML output
- `-cmp_msa` and `-letterconf -html` write `<`, `>` and `&` in labels as they
  are, so a label can add markup or script to the page.
