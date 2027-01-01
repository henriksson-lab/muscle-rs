# Bugs found in upstream MUSCLE

- Format: 1
- Upstream: MUSCLE v5.3-11-ga9a2b74, commit a9a2b744ab7c
- Audited: 2026-12-29, 23 rounds
- Not covered: unknown

These are bugs in the **original C++ MUSCLE**, found while auditing this Rust translation. Intended differences that are
not due to upstream bugs are in [DEVIATIONS.md](DEVIATIONS.md), and choices with alternatives (D1, D2, ...) in
[DECISIONS.md](DECISIONS.md). The fields are explained in `INSTR_BUGS.md`, which is shared by our translations and not
part of this repo.

The Rust translation does **not** replicate these bugs unless `Port` says so. Where upstream crashes or corrupts memory,
muscle-rs exits with a fatal-error message instead. Where upstream always fails, muscle-rs makes the command work if the
intent is clear.

How the fields are used here:

- `Old ID` is the number (U01, U02, ...) this list had until 2027-01-01; code comments, tests, DECISIONS.md and the
  cases of `repro.sh` use it. `section D` was a list of suspected bugs without numbers. Entries with a D number were
  only mentioned in DECISIONS.md, and were not checked again except for the location in the source.
- `Evidence: reproduced` includes bugs that needed an upstream build with another bug fixed; the text says so.
- `Trigger: default` means that a command fails or errs on ordinary data without further options. Each command counts as
  a program of its own.
- `Trigger: api` is used for code that the command line of this upstream version does not reach, mostly because another
  bug stops the command first ("hidden by").

## Reproducing

[upstream-bugs/repro.sh](upstream-bugs/repro.sh) rebuilds the inputs and runs the cases; what it cannot run is noted in
the script. Paths starting with `inputs/` below are in [upstream-bugs/inputs](upstream-bugs/inputs).

```sh
MUSCLE=/path/to/muscle MUSCLE_ASAN=/path/to/muscle_asan \
MUSCLE_DATA=/path/to/muscle/test_data ./upstream-bugs/repro.sh        # all cases
MUSCLE=... MUSCLE_DATA=... ./upstream-bugs/repro.sh U04 U16           # selected cases, by Old ID
```

**Test environment.** macOS arm64, Apple clang 21. Built from the `muscle.vcxproj` source list with
`-std=c++17 -O2 -ffp-contract=off`. OpenMP was stubbed, so all runs are single-threaded unless the entry says otherwise.

**Sanitizer build.** The `MUSCLE_ASAN` binary is the same build with `-O1 -g -fsanitize=address,undefined`.

**Asserts.** Neither build defines `NDEBUG`, so `assert()` is active. Official release builds probably define `NDEBUG`,
which turns every plain `assert()` into a no-op while keeping `asserta()`. Bugs below whose only symptom here is an
`assert()` abort (old IDs U02, U15, U30) will instead read out of bounds without any message in such builds.

## Bugs

### MUSCLE-B001: Empty input file: division by zero and segfault in `MultiSequence::GuessIsNucleo`
- Type: memory
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: multisequence.cpp:191, MultiSequence::GuessIsNucleo
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U01

- `muscle -align empty.fa -output o.afa` with a 0-byte `empty.fa`. Also affects
  `-super5/6/7` and `-uclustpd empty.fa -maxpd 0.5 -tsvout o.tsv`,
  `-searchpd empty.fa -db X` and `-eesort X -db empty.fa`.
- Plain build: segfault (exit 139).
- UBSan: `multisequence.cpp:191:28: runtime error: division by zero`, then a
  null-pointer vector offset.
- Cause: `randu32() % SeqCount` with `SeqCount == 0`, then `GetSequence()` on
  an empty vector.
- Fix: `Die("No sequences in input")` when the input is empty.
- The same function is called on empty input by `-protdists`, `-msaselfscore3`, `-build_prof3`, `-profprof3`
  and `-profseq`, which also segfault, and by `-swdistmx`, which asserts (D103). muscle-rs dies in all of them.

### MUSCLE-B002: Empty or all-gap sequence: division by zero and out-of-range `GetChar`
- Type: memory
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: multisequence.cpp:195, MultiSequence::GuessIsNucleo; sequence.h:65, Sequence::GetChar
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: https://github.com/rcedgar/muscle/issues/40, https://github.com/rcedgar/muscle/issues/70
- Port: fixed
- Old ID: U02, U15

- `muscle -align emptyseq.fa -output o.afa`, with
  `>a\nMKVLAAGIVALLA\n>b\n\n>c\nMKVIAAGIVLLA\n`. The same happens when record
  `b` is all gaps (`-------------`).
- Result: `Assertion failed: (i >= 0 && i < m_CharVec.size()), function GetChar, sequence.h, line 65` (exit 134).
- UBSan: `multisequence.cpp:195:21: division by zero` (`r % L` with `L == 0`).
- With `NDEBUG` this becomes a silent out-of-bounds read.
- Fix: die with an "empty sequence" message at load time.
- The same cause is reached by a zero-length chain in a Mega file (was U15, a separate entry):
  `muscle -align inputs/m_zero.mega -output o.afa` gives the same `sequence.h:65` GetChar assertion (exit 134)
  and the same UBSan division by zero at `multisequence.cpp:195`.
- Users have reported crashes on files with records without a sequence: a floating point exception with `-align`
  (comment in issue 40) and a segmentation fault with `-align` (issue 70).

### MUSCLE-B003: Unaligned FASTA silently accepted; uninitialised bytes written to output
- Type: memory
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: msa.cpp:789, MSA::AppendSeq; fasta.cpp:5, MSA::FromFASTAFile
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U03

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

### MUSCLE-B004: Residue byte ≥ 0x80 indexes score tables with a negative index
- Type: memory
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: fwdflat3.cpp:20-24,72,86,103,108-109, CalcFwdFlat; bwdflat3.cpp:49,70-71; usorter.cpp:41,54
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U04

- `muscle -align highbyte.fa -output o.afa`, where one sequence contains byte
  `0xE9`.
- Plain build: exit 0, but the alignment is computed from garbage scores.
- UBSan: `fwdflat3.cpp:72:18: index -23 out of bounds for type 'const float[256]'`.
- ASan: global-buffer-overflow in `CalcFwdFlat`.
- Cause: `char x = X[i]; InsScore[x]` with signed `char`. The same pattern is
  at `fwdflat3.cpp:20-24, 86, 103, 108-109` and `bwdflat3.cpp:49, 70-71`.
- Fix: index with `unsigned char`, and reject non-ASCII residues on input.
- By reading, `USorter::CharsToWord_Amino` and `CharsToWord_Nucleo` (`usorter.cpp:41,54`) also use a negative
  index for such bytes, in `g_CharToLetter[(char)c]`.

### MUSCLE-B005: `-anchor_letter` with a non-ASCII byte: out-of-bounds global write
- Type: memory
- Effect: memory-write
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: sanitizer
- Location: hmmparams.cpp:404
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U05

- `muscle -align three.fa -output o.afa -anchor_letter $'\xe9'`
- UBSan: `hmmparams.cpp:404:3: index -23 out of bounds for type 'float[256][256]'`.
- Cause: `m_MatchScore[c][c]` with signed `char c`.

### MUSCLE-B006: Deeply nested Newick overflows the stack
- Type: resource
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: treefromfile.cpp:180, Tree::GetGroupFromFile
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U06

- `muscle -divide_tree deep.nwk -label1 L0 -label2 L1 -subtreeout s.nwk -supertreeout p.nwk`,
  where `deep.nwk` is a caterpillar tree 20,000 levels deep (`repro.sh`
  generates it).
- Result: segfault (exit 139). ASan reports stack-overflow in
  `Tree::GetGroupFromFile`.
- Cause: `Tree::GetGroupFromFile` (`treefromfile.cpp:180`) recurses once per
  level, and each frame holds `char szToken[1024]`.

### MUSCLE-B007: `-core_blocks` without `-output` dereferences a NULL `FILE*`
- Type: validation
- Effect: crash
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: core_blocks.cpp:17, cmd_core_blocks; myutils.cpp:339-341, CreateStdioFile
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U07

- `muscle -core_blocks ref_alns/BB11005`
- Result: segfault (exit 139) inside `fprintf`.
- Cause: `CreateStdioFile("")` returns NULL (`myutils.cpp:339-341`), and
  `core_blocks.cpp:17` uses the result without checking.

### MUSCLE-B008: `Shuffle` on an empty vector (`-labels2randomchaintree` with an empty file)
- Type: memory
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: myutils.cpp:2607, Shuffle; randomchaintree.cpp:16, MakeRandomChainTree
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U08

- `muscle -labels2randomchaintree empty.txt -output t.nwk`
- Plain build: bus error (exit 138).
- UBSan: `myutils.cpp:2611:25: division by zero`, then an out-of-bounds vector
  access.
- Cause: `Shuffle` starts at `i = N-1`, which wraps to `UINT_MAX` when
  `N == 0` (`myutils.cpp:2607`). `MakeRandomChainTree` also calls
  `resize(2*0-1)` (`randomchaintree.cpp:16`).

### MUSCLE-B009: Mega symbol not checked against the feature's alphabet size
- Type: memory
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: mega.cpp:247, Mega::FromFile; mega.cpp:282, Mega::GetInsScore
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U14

- `muscle -align inputs/m_badsym.mega -output o.afa`. In this file, feature 1
  has alphabet size 4 but a sequence uses symbol `H`.
- Plain build: exit 0, with output computed from out-of-bounds data.
- ASan: heap-buffer-overflow READ in `Mega::GetInsScore` (`mega.cpp:282`),
  reached from `CalcFwdFlat_mega`.
- Cause: `mega.cpp:247` only asserts `Letter < 16`.

### MUSCLE-B010: `-super7` with one sequence reads past the distance matrix
- Type: memory
- Effect: memory-read
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: upgma5.cpp:524, UPGMA5::ScaleDistMx
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U17

- `muscle -super7 one.fa -output o.afa`, with `>a\nMKVLAAGIVALLLAAGCS\n`.
- Plain build: exit 0.
- ASan: heap-buffer-overflow in `UPGMA5::ScaleDistMx` (`upgma5.cpp:524`,
  `m_DistMx[0][1]`).

### MUSCLE-B011: `-shrub` on a tree with ≤ n leaves crashes in `Tree::PruneTree`
- Type: memory
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: tree4.cpp:168, Tree::PruneTree; shrub.cpp:92, cmd_shrub
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U21

- `muscle -shrub two_leaves.nwk -output s.nwk`, with `(A:1,B:2);`
- Result: bus error (exit 138). ASan reports BUS in `Tree::PruneTree`.

### MUSCLE-B012: `-sw` with no local hit: stack-buffer-overflow in `WriteARow`
- Type: memory
- Effect: memory-read
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: logaln.cpp:294, WriteAlnPretty and WriteARow; logaln_masm.cpp:36, WriteLocalAln_MASM
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U22

- `muscle -sw sw_nohit.fa -log x.log`, with `>a\nWWW\n>b\nGGG\n`.
- Plain build without `-log`: segfault (exit 139).
- ASan with `-log`: stack-buffer-overflow in `WriteARow`.
- Cause: when the path is empty, `logaln.cpp:294` computes
  `ColHi = strlen("") - 1`, which underflows.
- By reading, `WriteLocalAln_MASM` (`logaln_masm.cpp:36`) has the same empty-path underflow.

### MUSCLE-B013: Empty `-ref` for `-letterconf`, `-addletterconfseq`, `-colscore_efa`: null dereference
- Type: memory
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: letterconf.cpp:11, Ensemble::GetLetterConfsVec; colscoreefa.cpp:18, cmd_colscore_efa
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U32

- `muscle -letterconf e.efa -ref empty.fa -output o.afa` (also
  `-addletterconfseq`), where `e.efa` is any ensemble.
- Result: segfault (exit 139). ASan: SEGV in `Ensemble::GetLetterConfsVec`
  (null `std::vector<unsigned>`).
- `muscle -colscore_efa e.efa -ref empty.fa`: UBSan reports a reference to a
  null `std::string` (the reference's first label).
- Cause: an empty FASTA gives an MSA with 0 sequences, and the code takes
  sequence 0 unchecked. muscle-rs dies with "Empty FASTA".

### MUSCLE-B014: `-make_a2m_refseq` with an all-gap reference row reads an empty vector
- Type: memory
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: make_a2m_refseq.cpp:38, cmd_make_a2m_refseq
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U33

- `muscle -make_a2m_refseq a.afa -output o.a2m`, with
  `>a\n-----\n>b\nAC-GT\n`.
- Result: bus error (exit 138). ASan: container-overflow in
  `cmd_make_a2m_refseq` (`make_a2m_refseq.cpp:38`, `RefPosToCol[0]` of an
  empty vector).
- muscle-rs dies with "Reference sequence >a has no letters".

### MUSCLE-B015: `-transaln` with an empty `-ref` divides by zero and dereferences null
- Type: memory
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: transaln.cpp:778, cmd_transaln
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U34

- `muscle -transaln three.fa -ref empty.fa -output o.afa`
- Result: segfault (exit 139). `InputSeqIndex % RefSeqCount` with
  `RefSeqCount = 0` (`transaln.cpp:778`), then ASan: SEGV in
  `MultiSequence::GetSequence`. muscle-rs dies with "No sequences in …".

### MUSCLE-B016: `-cmp_msa` without `-output` writes to a null `FILE*`
- Type: validation
- Effect: crash
- Trigger: default
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: cmd_cmp_msa.cpp:134,153, cmd_cmp_msa
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U35

- `muscle -cmp_msa ref_alns/BB11001 -ref ref_alns/BB11001`
- Result: segfault (exit 139). `CreateStdioFile("")` returns null and the
  HTML is `fprintf`ed to it (as MUSCLE-B007 for `-core_blocks`). muscle-rs computes
  the scores and writes nothing.

### MUSCLE-B017: `-transalnref` without `-log` writes to a null `FILE*`
- Type: validation
- Effect: crash
- Trigger: default
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: transalnref.cpp:109
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U36

- `muscle -transalnref ref_alns/BB11005 -input2 one.fa -label 1ajs_A -output o.afa`,
  where `one.fa` holds the `1ajs_A` sequence from `fa/BB11005`.
- Result: segfault (exit 139). `WriteAlnPretty(g_fLog, …)`
  (`transalnref.cpp:109`) runs with `g_fLog` null when there is no `-log`.
  With `-log` it works. muscle-rs writes the pretty alignment to the log only
  when there is one.

### MUSCLE-B018: `-disperse` on a one-MSA ensemble indexes an empty vector
- Type: memory
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: ensemble.cpp:789, Ensemble::GetDispersion
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U40

- `muscle -disperse inputs/disperse_one.efa` (an EFA holding a single MSA).
- Result: segfault (exit 139). ASan: SEGV in `Ensemble::GetDispersion`
  (`ensemble.cpp:789`), reading `Qs[N/2]` with `N = 0`.
- Cause: with fewer than 2 MSAs there are no pairs, so the median is taken
  of an empty vector. muscle-rs dies with "Ensemble needs at least 2 MSAs".

### MUSCLE-B019: Empty `-gridspec` for `-sweep` / `-spatter`: segfault in `Sweeper::ExploreGrid`
- Type: memory
- Effect: crash
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: sanitizer
- Location: sweeper.cpp:59, Sweeper::ExploreGrid
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U70

- `muscle -sweep inputs/accs2.txt -refdir ref_alns -gridspec ""`. The same
  happens with `-spatter ... -gridspec "" -spatterspec ""`.
- Result: segfault (exit 139). ASan: SEGV in `Sweeper::ExploreGrid`
  (`sweeper.cpp:59`), reading `Sizes[0]` of an empty vector.
- Cause: `ParseGridSpec` accepts a spec with no fields, so there are no
  parameters. muscle-rs dies with "Empty grid spec".

### MUSCLE-B020: `-swmasm` with a MASM that doesn't match the `-query` Mega file reads freed / out-of-bounds memory
- Type: memory
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: masm.cpp:5, ScorePP; masm.cpp:21, MASM::MakeSMx
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U71

- `muscle -swmasm inputs/swmasm_alpha5.masm -query mega/BB11001.mega -output o.tsv`
  (MASM feature 0 has alphabet size 5, the Mega file has 20), or
  `inputs/swmasm_feat1.masm` (1 feature, the Mega file has 8).
- Result: exit 0 with garbage scores, or segfault (exit 139). ASan:
  heap-use-after-free / heap-buffer-overflow in `MASM::MakeSMx` (`ScorePP`).
- Cause: `ScorePP` indexes the MASM column's score vectors with the Mega
  feature count and Mega letters. Nothing checks that the two files have the
  same features and alphabet sizes. muscle-rs dies with "MASM ... does not
  match the features of ...".

### MUSCLE-B021: `-muscle3` with one sequence and `-treeiters 0` deletes the sequence twice
- Type: memory
- Effect: memory-write
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: sanitizer
- Location: pprog3.cpp:124, PProg3::GetAlignedSeq
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U72

- `muscle -muscle3 one.fa -output o.afa -treeiters 0`, with
  `>a\nMKVLAAGIVALLLAAGCS\n`.
- Result: the output is written, then abort (exit 134) at exit. ASan:
  heap-use-after-free in `MultiSequence::~MultiSequence` (from
  `cmd_muscle3`).
- Cause: with one sequence the leaf is the root, so `PProg3::GetAlignedSeq`
  returns the input `Sequence` itself. `BuildMSA` adds it to `m_MSA` as owned,
  so both `m_MSA` and the input `MultiSequence` delete it. Without
  `-treeiters 0` the run dies earlier in `GetGSIByLabel` (MUSCLE-B032). muscle-rs
  writes the one-sequence alignment and exits 0.

### MUSCLE-B022: `-gridspec` and `-spatterspec` accept non-finite values
- Type: validation
- Effect: crash
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: sweep.cpp:69, ParseGridSpec; sweeper.cpp:30; nwsmall3.cpp:307, NWSmall3
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U70-notes

- Non-finite `-gridspec` / `-spatterspec` values (`nan`, `-inf`, or a number
  that overflows `float`) reach the same `nwsmall3.cpp:307` assert as a
  non-finite `-substmx` cell, e.g.
  `-sweep inputs/accs2.txt -refdir ref_alns -gridspec gapopen,-,-inf,-1,2`.
  A NaN bound gives `sweeper.cpp(30) assert failed: Lo < Hi` instead.
  muscle-rs dies with "Invalid value '...' in spec1='...'".

### MUSCLE-B023: Smith-Waterman traceback assert is off by one (`-super7`, `-sw`, `-swdistmx`, `-swmasm`, `-swtest`, `-swsimple2`)
- Type: logic
- Effect: rejects-valid
- Trigger: default
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: sw.cpp:73-74, TraceBackBitSW; sw.cpp:265/274, SWFast_SMx
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U16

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

### MUSCLE-B024: `-swsimple2` starts the traceback one cell early
- Type: logic
- Effect: rejects-valid
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: swsimple2.cpp:363, SWSimple2
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U16

Hidden by MUSCLE-B023. Every other caller of `TraceBackBitSW` passes `Besti+1, Bestj+1`, but `SWSimple2`
(`swsimple2.cpp:363`) passes the 0-based `Besti, Bestj`, so the traceback starts one cell early.
- On a build with MUSCLE-B023 fixed (set `MUSCLE_U16FIX`; repro case `U16`, output `U16c`), `muscle -swsimple2 sw_ident.fa`
  (any FASTA; the command uses built-in sequences) dies with `swsimple2.cpp(367) assert failed: Path == Simple_Path`.
  Stock upstream dies with MUSCLE-B023 first.
- Fix: pass `Besti+1, Bestj+1`. muscle-rs does this and reports the built-in alignment (score 9.81, path `MMMM`).

### MUSCLE-B025: `QScorer::CmpRefMSAs` reports Q > 1
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: reproduced
- Location: qscorer.cpp:495, QScorer::CmpRefMSAs
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U09

- `muscle -cmp_ref_msas bb5.afa -ref ref_alns/BB11005`, where `bb5.afa` is
  muscle's own `-align` output for `fa/BB11005`.
- Result: prints `Q=1.0761`, then `cmp_ref_msas.cpp(10) assert failed: Q >= 0 && Q <= 1`.
- Cause: `RefColToCount` (`qscorer.cpp:495`) is never cleared for each test
  column, so counts accumulate across columns.

### MUSCLE-B026: `-letterconf ... -html` always dies
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: addconfseq.cpp:25-33, ConfToChar_1; letterconfhtml.cpp:162-167, WriteLetterConfHTML
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U10

- `muscle -letterconf e.efa -ref ref_alns/BB11001 -html o.html`
- Result: `Bad conf=.` (or `^`, depending on input).
- Cause: `ConfToChar_1` emits characters from `"___.,/:=@*^"`
  (`addconfseq.cpp:25-33`), but `WriteLetterConfHTML` accepts only `0-9` and
  `-` (`letterconfhtml.cpp:162-167`).

### MUSCLE-B027: `-transaln` always dies
- Type: logic
- Effect: rejects-valid
- Trigger: default
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: transaln.cpp:787, cmd_transaln
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U11

- `muscle -transaln fa/BB11001 -ref ref_alns/BB11001 -output o.afa`
- Result: `GetGlobalInputSeqByLabel()`.
- Cause: `cmd_transaln` (`transaln.cpp:787`) calls `AlignPairFlat`, which needs
  the global input, but never sets it. The `Die` message also leaves out the
  label.

### MUSCLE-B028: `-qscore_oldcode` reads the wrong option
- Type: logic
- Effect: rejects-valid
- Trigger: default
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: qscore_oldcode.cpp
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U12

- `muscle -qscore_oldcode test.afa -ref ref.afa`
- Result: `Cannot open ''`.
- Cause: `qscore_oldcode.cpp` reads `opt(qscore)`. Passing `-qscore` as well
  fails with "More than one command", so the command can't be used at all.

### MUSCLE-B029: `-consseq` always asserts
- Type: logic
- Effect: rejects-valid
- Trigger: default
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: getconsseq.cpp:5, GetConsChar
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U13

- `muscle -consseq ref_alns/BB11005 -output o.fa`
- Result: `getconsseq.cpp(5) assert failed: g_AlphaSize == 4 || g_AlphaSize == 20`.
- Cause: the alphabet is never set on this path.

### MUSCLE-B030: `-eadistmx` always asserts
- Type: logic
- Effect: rejects-valid
- Trigger: default
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: eadistmx.cpp, cmd_eadistmx; setprobconsparams.cpp:11
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U19

- `muscle -eadistmx fa/BB11001 -output d.tsv`
- Result: `setprobconsparams.cpp(11) assert failed: g_Alpha == ALPHA_Amino || g_Alpha == ALPHA_Nucleo`.
- Cause: `cmd_eadistmx` never calls `SetAlpha`.

### MUSCLE-B031: `-shrub` dies whenever the pruned tree has an internal node
- Type: logic
- Effect: rejects-valid
- Trigger: default
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: shrub.cpp:~100, cmd_shrub
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U20

- `muscle -shrub rdrp/rdrp.newick -output s.nwk`
- Result: `Invalid integer 'Shrub_25'`.
- Cause: nodes are labelled `"Shrub_N"`, and then `StrToUint` is called on the
  full label (`shrub.cpp` ~line 100).

### MUSCLE-B032: `-sweep` (and `-muscle3`) always die
- Type: logic
- Effect: rejects-valid
- Trigger: default
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: muscle3.cpp:52, Muscle3::Run
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U24

- `muscle -sweep inputs/accs2.txt -refdir ref_alns -gridspec "gapopen,-,-2,-1,2/center,-,0,0.5,2" -output f.tsv`
- Result: `GetGSIByLabel(1aab_)`.
- Cause: `Muscle3::Run` calls `GetGSIByLabel` (`muscle3.cpp:52`), but nothing
  sets the global input. This very likely also breaks `-spatter`, `-bench` and
  `-bench_blosums` (not run).
- `-m3select` fails the same way (`GetGSIByLabel(1aab_)`); it also calls
  `Muscle3::Run` without setting the global input.

### MUSCLE-B033: `-eesort` always dies
- Type: logic
- Effect: rejects-valid
- Trigger: default
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: eesort.cpp, cmd_eesort
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U25

- `muscle -eesort fa/BB11001 -db fa/BB11007 -output o.fa -tsvout o.tsv`
- Result: `GetGlobalInputSeqByLabel()`. The global input is never set.

### MUSCLE-B034: `-test_sw_aa` always dies
- Type: logic
- Effect: rejects-valid
- Trigger: default
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: pathscorer.cpp:10
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U29

- `muscle -test_sw_aa 1`
- Result: `pathscorer.cpp(10) assert failed: m_LA != UINT_MAX && m_LB != UINT_MAX`.
- Cause: `m_LA` and `m_LB` are never set.

### MUSCLE-B035: `-perm abc|acb|bca` dies on ordinary input: `Tree::Ladderize` doesn't swap edge lengths
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: tree.cpp:879, Tree::Ladderize
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U31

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

### MUSCLE-B036: `-hmmdump DIR -nt` always asserts
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: hmmdump.cpp:130-168, cmd_hmmdump
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U50

- `muscle -hmmdump hd/ -nt`
- Result: `hmmdump.cpp(145) assert failed: feq(Sum, 1.0)`, after writing
  `hmm.tsv`, `params_report.txt` and part of `params_report2.txt`.
- Cause: the second parameter report sums insert and match probabilities
  over the 20 amino letters (`hmmdump.cpp:130-168`), but with `-nt` the pair
  HMM holds nucleotide parameters.
- muscle-rs writes the second report for A, C, G and T (4 and 4x4 values), and
  then the other files. The first one, `params_report.txt`, still has the
  default amino acid parameters, as upstream.

### MUSCLE-B037: `-align -minsuper N` dies whenever it switches to Super5
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: align.cpp, cmd_align; globalinputms.cpp:70; mega.cpp:129
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U52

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

### MUSCLE-B038: `-pprog` and `-eadistmx_msas` always die
- Type: logic
- Effect: rejects-valid
- Trigger: default
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: pprog.cpp, cmd_pprog; eadistmxmsas.cpp, cmd_eadistmx_msas
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U53

- `muscle -pprog list.txt -output o.afa` and
  `muscle -eadistmx_msas list.txt -output d.tsv`, where `list.txt` names
  `ref_alns/BB11001` and `ref_alns/BB11002`.
- Result: `GetGlobalInputSeqByLabel()`.
- Cause: the posterior calculation looks sequences up in the global input,
  which these commands never set.

### MUSCLE-B039: `-pprogt` always asserts
- Type: logic
- Effect: rejects-valid
- Trigger: default
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: pprogt.cpp, cmd_pprogt; globalinputms.cpp:97
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U54

- `muscle -pprogt list4.txt -guidetreein pt4.nwk -output o.afa`, where
  `list4.txt` names `ref_alns/BB11001`, `BB11002`, `BB11005`, `BB11007` and
  `pt4.nwk` is `((BB11001,BB11002),(BB11005,BB11007));`.
- Result: `globalinputms.cpp(97) assert failed: g_GlobalMS != 0`.
- Cause: as MUSCLE-B038, the global input is never set.

### MUSCLE-B040: `-profseq` always dies
- Type: logic
- Effect: rejects-valid
- Trigger: default
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: profseq.cpp, cmd_profseq
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U55

- `muscle -profseq ref_alns/BB11001 -input2 fa/BB11002`
- Result: `GetGSIByLabel(1aab_)`. The global input is never set.

### MUSCLE-B041: `-m3ensemble` always dies
- Type: logic
- Effect: rejects-valid
- Trigger: default
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: m3ensemble.cpp, cmd_m3ensemble; SetSubstMx_Letter_Blosum
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U56

- `muscle -m3ensemble fa/BB11001 -output o.efa`
- Result: `SetSubstMx_Letter_Blosum(90)`.
- Cause: the ensemble asks for BLOSUM90, but upstream only has BLOSUM62
  since commit `9e5eb2b` removed the others (see D31 in `DECISIONS.md`;
  muscle-rs has all four matrices).
- `-blosumpct 70`, `80` and `90` die in the same way, e.g. `SetSubstMx_Letter_Blosum(70)`, although the
  gap-parameter table covers them.

### MUSCLE-B042: `UPGMA5::ScaleDistMx` divides by zero when all distances are equal
- Type: numeric
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: upgma5.cpp:521, UPGMA5::ScaleDistMx; upgma5.cpp:197
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U18

- `muscle -super7 len1.fa -output o.afa`, with `>a\nM\n>b\nK\n>c\nW\n`
- Result: `Scaled min dist nan, max nan`, then
  `upgma5.cpp:197 Assertion (Lmin != UINT_MAX)` (exit 134).
- Cause: `ScaleDistMx` divides by `MaxDist - MinDist`, which is 0 here.
- `-swdistmx` with 2 sequences (repro case `U27`) hits the same code. Since MUSCLE-B023 kills it
  first, it can only be seen once MUSCLE-B023 is fixed.

### MUSCLE-B043: k-mer distance is NaN for sequences shorter than the k-mer length
- Type: numeric
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: kmerdist33.cpp:63; kmerdist66.cpp:80; upgma5.cpp:197
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U26

- `muscle -muscle3 with_short.fa -output o.afa`, where `with_short.fa` is
  BB11001 plus `>short\nMKVL`.
- Result: `upgma5.cpp:197 Assertion (Lmin != UINT_MAX)` (exit 134).
- Cause: the self k-mer count is 0, so `d1 = 0/0` (`kmerdist33.cpp:63`,
  `kmerdist66.cpp:80`), and `std::min` passes the NaN through.
- muscle-rs aligns such sequences. Their distance to every other sequence is 3,
  the largest k-mer distance, as there is no word in common (D18, D238).

### MUSCLE-B044: `-usorter` logs a garbage hit count
- Type: uninitialized
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: reproduced
- Location: usorter.cpp:137
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U23

- `muscle -usorter fa/BB11005 -db fa/BB11007 -log u.log`
- Result: the log shows lines like `Q>1lc5_A, 56362864 hits`.
- Cause: the format string at `usorter.cpp:137` is missing an argument.

### MUSCLE-B045: `-squeeze_inserts` on empty input aborts
- Type: validation
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: fasta.cpp:127, MSA::ToFASTAFile
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U30

- `muscle -squeeze_inserts empty.fa -output o.afa`
- Result: `Assertion failed: (uColCount > 0), function ToFASTAFile, fasta.cpp, line 127.`
- This is a plain `assert`, so with `NDEBUG` the code runs on with 0 columns.

### MUSCLE-B046: Blank line in a `-sweep` / `-spatter` / `-bench` / `-batch` name list
- Type: validation
- Effect: crash
- Trigger: api
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: bench.cpp:61, Bench::Load; cmd_batch.cpp, cmd_batch
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U41

- `muscle -sweep inputs/accs_blank.txt -refdir ref_alns -gridspec "gapopen,-,-2,-1,2/center,-,0,0.5,2"`,
  where the list is `BB11001`, an empty line, `BB11009`.
- `muscle -batch inputs/accs_blank.txt -indir bd -outdir out -threads 1`,
  where `bd` holds copies of `fa/BB11001` and `fa/BB11009`: same assert
  (`cmd_batch.cpp` loads `InputDir + ""`).
- Only reachable once MUSCLE-B032 is fixed (unpatched upstream dies with MUSCLE-B032 first).
  With MUSCLE-B032 fixed: `upgma5.cpp:197 Assertion (Lmin != UINT_MAX)` (exit 134).
- Cause: `Bench::Load` builds the path `RefDir + ""` and `LoadMFA` opens the
  directory itself, which reads as an empty MSA; `Muscle3::Run` then runs on
  zero sequences. muscle-rs dies with "Cannot open <refdir>/, errno=21 Is a
  directory".

### MUSCLE-B047: Negative HMM probabilities are accepted and abort in `LOGEXP1`
- Type: validation
- Effect: crash
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: hmmparams.cpp:221, HMMParams::FromStrings; hmmparams.cpp:283, HMMParams::CmdLineUpdate; scoretype.h:102, LOGEXP1
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U51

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

### MUSCLE-B048: Two zero HMM transitions abort in `LOGEXP1`
- Type: numeric
- Effect: crash
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: scoretype.h:102, LOGEXP1
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U51

- Zero is accepted, and one zero transition works. Two zeros that meet in
  one `LOG_ADD` abort with `Assertion failed: (x >= 0.00f), function LOGEXP1`
  (repro case `U51`, outputs `U51c` and `U51d`) (`-s_is 0 -s_il 0`, `-m_is 0 -m_il 0`,
  `-is_is 0 -il_il 0`, or a `-hmmin` file with `T.START_IS` and
  `T.START_IL` both 0). Both log scores are `-inf`, `-inf - -inf` is NaN, and
  NaN fails `assert(x >= 0)` in `LOGEXP1`. muscle-rs treats
  `LOG_ADD(-inf, -inf)` as `-inf` and writes an alignment. Finite inputs give
  the same result as before.

### MUSCLE-B049: `-upgma5` asserts on incomplete or out-of-range distance matrices
- Type: validation
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: upgma5.cpp:197, UPGMA5::Run; upgma5.cpp:386, UPGMA5::ReadDistMx
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U57

- `muscle -upgma5 inputs/upgma5_missing.tsv -output o.nwk` (some pairs
  missing). Result: `Assertion failed: (Lmin != UINT_MAX), upgma5.cpp:197`
  (exit 134). Missing pairs stay at `FLT_MAX`, and the join loop finds no
  minimum. With `NDEBUG` this indexes with `UINT_MAX`.
- `muscle -upgma5 big.tsv -eadist -output o.nwk` with a distance > 1. Result:
  `upgma5.cpp(512) assert failed: d >= 0 && d <= 1` (a clean `asserta`, listed
  for completeness).
- muscle-rs dies with the same assert text in both cases.

### MUSCLE-B050: `-letterconf_html` says "Must set -ref" when `-output` is missing
- Type: logic
- Effect: cosmetic
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: letterconfhtml.cpp:195-197
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U37

- `muscle -letterconf_html ref_alns/BB11001 -ref ref_alns/BB11001`
- Result: `Must set -ref`, although `-ref` is set.
- Cause: `letterconfhtml.cpp:195-197` tests `opt(output)` under the "-ref"
  message (copy-paste slip). muscle-rs tests `-ref` and then dies with
  "Must set -output".

### MUSCLE-B051: `-trimtoref` / `-trimtoref_efa` assert unless test and ref have the same number of sequences
- Type: validation
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: trimtoref.cpp:46, TrimToRef
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U38

- `muscle -trimtoref ref_alns/BB11005 -ref sub3.afa -output o.afa`, where
  `sub3.afa` holds the first three rows of `ref_alns/BB11005`.
- Result: `trimtoref.cpp(56) assert failed: SIZE(RefLabels) == RefSeqCount`.
- Cause: `TrimToRef` sets `RefSeqCount = Test.GetSeqCount()`
  (`trimtoref.cpp:46`). muscle-rs uses the reference's count.

### MUSCLE-B052: Integer options wrap around silently
- Type: integer
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: myutils.cpp:1278, StrToUint
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U39

- `muscle -align fa/BB11001 -consiters 4294967297 -threads 1 -output o.afa`
- Result: runs one consistency iteration (`Consistency (1/1)`); likewise
  `-threads 4294967297` means 1 thread.
- Cause: `StrToUint` (`myutils.cpp:1278`) computes `n*10 + d` in `unsigned`
  without an overflow check. muscle-rs dies with "Integer too large".
- Likewise, `-consiters 4294967298` is accepted as 2.

### MUSCLE-B053: `Replace()` drops the rest of the string
- Type: logic
- Effect: wrong-result
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: myutils.cpp:1239-1254, Replace
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: section D

`Replace()` truncates at the match and never appends the replacement or the rest of the string: the loop
`for (i = n+m; i < n; …)` never runs. It is currently unused. Found by reading. The translation (`replace` in
`src/myutils.rs`) replaces the first match and keeps the rest.

### MUSCLE-B054: `isspace`, `isalpha` and `isalnum` are called with a negative `char`
- Type: portability
- Effect: none
- Trigger: malformed-file
- Input: user
- Severity: low
- Security: no
- Evidence: read
- Location: myutils.cpp:2003,2031,2519, StripWhiteSpace, Split and GetAccFromLabel; sequence.cpp:82
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: not-applicable
- Old ID: section D

`isspace` / `isalpha` / `isalnum` are called with a negative `char` (`Split`, `StripWhiteSpace`,
`GetAccFromLabel`, `sequence.cpp:82`). This is UB for bytes ≥ 0x80, though harmless on common libcs. Found by
reading.

### MUSCLE-B055: `-muscle3` aborts on NaN or infinite scores and gap parameters
- Type: numeric
- Effect: crash
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: substmxfromfile.cpp:4, ReadSubstMx_Letter_FromFile; m3alnparams.cpp:139, M3AlnParams::SetFromCmdLine; nwsmall3.cpp:307, NWSmall3
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U60

Needs a build with MUSCLE-B032 fixed (set `MUSCLE_U24FIX`); plain upstream hits MUSCLE-B032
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

### MUSCLE-B056: `-make_substmx` aborts on an unaligned MSA
- Type: validation
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: multisequence.cpp:144, MultiSequence::GetColCount
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U61

- `muscle -make_substmx list.txt -output o.mx`, where `list.txt` names a FASTA
  file whose sequences differ in length (`>a MKV`, `>b MK`).
- Result: `Assertion failed: (IsAligned()), function GetColCount,
  multisequence.cpp, line 144` (exit 134).
- Cause: `MultiSequence::GetColCount` checks alignment with a plain
  `assert`. muscle-rs dies with `multisequence.cpp(144) assert failed:
  IsAligned()`.

### MUSCLE-B057: `-super4` / `-super5` with `-paircount 0` allocates without bound
- Type: resource
- Effect: resource-exhaustion
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: super4.cpp:249, Super4::SetOpts; super4.cpp:43-64, Super4::SplitBigMFA_Random
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U80

- `muscle -super4 fa/BB11001 -paircount 0 -output o.afa` (also `-super5`).
- Result: memory use grows by gigabytes per second until the process is
  killed (25–40 GB within seconds here). Not run by `repro.sh` unless asked
  for explicitly with `RUN_UNBOUNDED=1` (see the script).
- Cause: `Super4::SetOpts` (`super4.cpp:249`) sets `m_MaxClusterSize` from
  `-paircount` (probably meant to be `-maxcoarse`). With 0,
  `SplitBigMFA_Random` (`super4.cpp:43-64`) takes `N = 0` sequences per
  split and never advances, pushing empty MSAs forever.
- muscle-rs dies with "-paircount must be > 0" before the split.

### MUSCLE-B058: `GetPairs` skips cross-profile pairs whose indexes happen to be equal
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: getpairs.cpp:52, GetPairs
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: partial
- Old ID: U81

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
- Not intended: `GetAllPairs(Count1, Count2)`, which the same function calls for
  small profiles, includes the pairs with equal indexes, and all callers pass
  two different profiles.
- muscle-rs uses all pairs where upstream stops with the failed assert. It
  otherwise keeps upstream's sample of pairs, so that alignments stay the same:
  the sample is a heuristic, and of N1 x N2 pairs only min(N1, N2) are never
  drawn (D80, D236).

### MUSCLE-B059: `-m3refine` cannot handle two sequences
- Type: validation
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: m3refine.cpp:15, SplitIndexes3
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U82

- `muscle -m3refine two.afa` (two aligned sequences) gives `m3refine.cpp(7) assert failed: N > 0`.
- Cause: `SplitIndexes3` splits the sequences into three groups with `randu32()%(N-1)`. With N = 2 one group is
  always empty, so `NormalizeWeights` asserts. With N = 1 this would be `% 0`, but that fails earlier (next entry).
- muscle-rs treats an empty group as a profile without columns: the other group is aligned to gaps only
  (`DDDD...` or `IIII...` in the log). The path between the two sequences is computed as usual (D238).

### MUSCLE-B060: Weights of a single sequence do not sum to 1 (`-m3refine`, `-m3select`)
- Type: validation
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: profile3.cpp:75, Profile3::FromMSA; clustalweights.cpp, ClustalWeights::Run
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U82, U237

- `muscle -m3refine one.afa` (one sequence) gives
  `profile3.cpp(75) assert failed: SumWeights > 0.9 && SumWeights < 1.1`.
- `-m3select` dies with the same assert on one sequence; there it is hidden by MUSCLE-B032.
- Cause: the Clustal weights of a single sequence do not sum to 1, so `Profile3::FromMSA` asserts.
- In muscle-rs a single sequence has the weight 1, so `-m3refine` works; `-m3select` writes the sequence.

### MUSCLE-B061: `Ensemble::ToUpper` overruns a replicate with fewer sequences
- Type: memory
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: ensemble.cpp:199-213, Ensemble::ToUpper
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U90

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

### MUSCLE-B062: `-transalnref` asserts on `.` gaps in the reference or gaps in `-input2`
- Type: validation
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: transalnref.cpp:11, StripGaps; transaln.cpp:286, TransAln::MakeMSAPath
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U100

- `muscle -transalnref ref_alns/BB11001 -input2 add.fa -label 1aab_ -output o.afa -log l.txt`,
  where `add.fa` is the `1j46_A` sequence from `fa/BB11001` renamed `new`.
  `ref_alns/BB11001` uses `.` as well as `-` for gaps. (Without `-log` the
  run segfaults first, MUSCLE-B017.)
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

### MUSCLE-B063: `-sw` without `-log` writes to a null `FILE*`
- Type: validation
- Effect: crash
- Trigger: default
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: sw.cpp:365, cmd_sw
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U101

- `muscle -sw sw_ident.fa` (two identical sequences), on a build with MUSCLE-B023
  fixed (set `MUSCLE_U16FIX`). Stock upstream dies with MUSCLE-B023 first.
- Result: segfault (exit 139). With `-log` the run works.
- Cause: `cmd_sw` calls `WriteLocalAln(g_fLog, …)` (`sw.cpp:365`) for every
  hit, with `g_fLog` null when there is no `-log`. This is the same class
  of bug as MUSCLE-B016 and MUSCLE-B017.
- muscle-rs writes the local alignment to the log only when there is one.
- The repro case uses identical sequences. In stock upstream it is enough that the best hit does not end at the
  last residue of either sequence (D163 mentions such a run).

### MUSCLE-B064: `-m3select` writes the last replicate's MSA, not the best one
- Type: logic
- Effect: wrong-result
- Trigger: api
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: m3select.cpp:76, cmd_m3select; muscle3.cpp:72, Muscle3::Run
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U102

- `muscle -m3select r60.fa -output o.afa -replicates 63` and the same with
  `-replicates 64`, on a build with MUSCLE-B032 fixed (set `MUSCLE_U24FIX`;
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

### MUSCLE-B065: `TextFile::PutChar` aborts on a byte ≥ 0x80
- Type: validation
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: textfile.cpp:124-125, TextFile::PutChar
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U130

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
  are. This is part of the MUSCLE-B004 family (signed `char` residues).
- muscle-rs rejects residue bytes ≥ 0x80 in EFA input with "Invalid
  non-ASCII byte 0x.. in sequence >label" (D8, D130).

### MUSCLE-B066: `-mega_msas` reads past a profile shorter than its row
- Type: memory
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: mega_msas.cpp:55-56, cmd_mega_msas
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U131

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

### MUSCLE-B067: `-mega_msas` writes the AA feature as 0xFF bytes
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: reproduced
- Location: mega_msas.cpp:6, GetFeatureChar
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U132

- `muscle -mega_msas $DATA/mega/BB11001.mega -input inputs/mega_msas_ok.afa -output x`
  (the `BB11001.mega` sequences, aligned).
- Result: exit 0, but every residue in `xAA` is the byte 0xFF; gaps are
  kept. The other feature files are fine.
- Cause: `GetFeatureChar` (`mega_msas.cpp:6`) returns
  `g_CharToLetterAmino[Letter]`, a char-to-letter table, for a letter;
  small letter values are control characters there, which map to 0xFF.
  It should be `g_LetterToCharAmino[Letter]`.
- muscle-rs writes the amino letters, so `xAA` has the input rows'
  residues (D132).

### MUSCLE-B068: `-mega_msas` writes feature letters 26-51 as characters beyond `z`
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: mega_msas.cpp:9, GetFeatureChar
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U132

- Cause: `GetFeatureChar` maps letters 26-51 to `'a' + Letter` instead of `'a' + Letter - 26`, which gives `{`
  and beyond. It needs a feature with more than 26 letters.
- muscle-rs writes `a`-`z` (D132).

### MUSCLE-B069: NaN, infinite or overflowing Mega values abort in `LOGEXP1`
- Type: validation
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: mega.cpp:123, Mega::FromFile; scoretype.h:102, LOGEXP1
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U170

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
  harmless, and upstream exits 0. MUSCLE-B047 family.
- muscle-rs dies with "Invalid mega file FILE, frequency 'nan'" (or
  "feature weight '...'", or "scores overflow (frequency or feature weight
  too large)") exactly where upstream aborts: when a NaN reaches a
  `LOG_ADD` of the Mega forward/backward pass or the total probability
  (D172). Files whose bad values are never used, and commands that do not
  run the pair-HMM (`-masm_train`, `-swmasm`, ...), work as upstream.

### MUSCLE-B070: `-permute_tree` on a two-leaf tree without parentheses
- Type: memory
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: treetofile.cpp:22, Tree::ToFile
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U171

- `muscle -permute_tree inputs/tree_2leaf.nwk -prefix x_`, where the tree
  is `a:1,b:2;`.
- Result: bus error (exit 138); ASan: `BUS` in `Tree::ToFile(TextFile&)`
  from `cmd_permute_tree`. An empty `x_ABC.newick` is left behind.
- Cause: the tree is unrooted and has no internal node, so
  `GetAnyNonLeafNode` returns `UINT_MAX`, which `Tree::ToFile` uses as a
  node index.
- muscle-rs dies with "Cannot write unrooted tree with 2 nodes and no
  internal node" and writes no file (D173).

### MUSCLE-B071: `-m3refine` segfaults on an MSA with an all-gap row
- Type: memory
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: m3refine.cpp, M3Refine; nwsmall3.cpp:201, NWSmall3
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U172

- `muscle -m3refine inputs/m3refine_gaprow.afa` (`ref_alns/BB11001`-like
  MSA whose second row, `2lef_A`, is all gaps).
- Result: segmentation fault (exit 139); ASan: `SEGV` in `NWSmall3` (UBSan:
  reference binding to null pointer in `vector::operator[]`).
- Cause: `M3Refine` splits the rows into three random contiguous blocks and
  projects each, deleting all-gap columns. A block made only of all-gap
  rows has no columns, and `NWSmall3` indexes its empty profile. Distinct
  from MUSCLE-B059 (one or two sequences).
- muscle-rs aligns the other block to gaps only, as for MUSCLE-B059 (D238).

### MUSCLE-B072: `-super6` threads race for the next pair of clusters
- Type: concurrency
- Effect: wrong-result
- Trigger: default
- Input: local
- Severity: high
- Security: no
- Evidence: reproduced
- Location: super6.cpp:142, Super6::CalcClusterDistMx
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U173

- `muscle -super6 fa/BB11005 -output o.afa -threads 5`, run several times
  with a real OpenMP build (the stubbed build used for the other cases is
  always single-threaded, so it cannot show this).
- Result: `guide.newick` (written to the working directory) differs from
  run to run, e.g. `Cluster2:0.741423`, `0.724261`, `0.718737` in three
  runs. With `-threads 1` it is always the same.
- Cause: `Super6::CalcClusterDistMx` (`super6.cpp`) runs its pair loop
  with `#pragma omp parallel for` but takes the pair from the shared
  counters `ClusterIndex1`/`ClusterIndex2`, which it reads without the
  lock and advances only after the distance is computed. Threads that start
  together compute the same pair. With 4 clusters and 5 threads, an
  instrumented build computed pair (1,0) five times and (3,1) once; the
  other four pairs keep the initial `FLT_MAX`.
- muscle-rs computes every pair, in the `-threads 1` order, so its
  `-super6` cluster distances and guide tree do not depend on `-threads`
  (the seed batching in `UClustPD` still does, as upstream, D47). It
  matches upstream `-threads 1` byte for byte; above one thread it matches
  an upstream build with both races fixed whenever no random sampling
  happens (D190).
- A second race, on the random generator, is the next entry.

### MUSCLE-B073: `-super6` threads share the random generator when they sample pairs
- Type: concurrency
- Effect: wrong-result
- Trigger: default
- Input: local
- Severity: high
- Security: no
- Evidence: reproduced
- Location: getpairs.cpp:45, GetPairs; super6.cpp:142, Super6::CalcClusterDistMx
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U173

The symptom and reproduction are those of the previous entry.
- Cause: even with the pair taken from `PairIndex`, `GetPairs`
  (`getpairs.cpp`) samples sequence pairs with the global `randu32()`, so
  the random draws go to whichever thread asks first (and the generator
  itself is shared without a lock). The distances then depend on thread
  timing.
- muscle-rs computes the pairs one after another, in the `-threads 1` order (D190).

### MUSCLE-B074: `-super5` and `-transaln` misalign added sequences when their insert lengths differ
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: reproduced
- Location: transaln.cpp:417, TransAln::MakeTPath2
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U180

- `muscle -super5 inputs/super5_inserts.fa -super5_minea1 .8 -output o.afa`:
  insert letters of cluster members end up in the wrong columns. In 60 random
  families the output was wrong every time, and fixing it always gave more
  identical pairs (7% more in total). With the default `-super5_minea1` it
  needs near-identical sequences with different inserts.
- `-transaln` with input `inputs/transaln_add.fa` and reference
  `inputs/transaln_ref.afa` has the same problem, hidden by MUSCLE-B027.
- Result with MUSCLE-B027 out of the way: `f2`, identical to reference row `r2`,
  gets its `C` in an insert column: `MKVLSAGIVWLLC-----ASTHDEFKNPQY`
  against `MKVLSAGIVWLL-----CASTHDEFKNPQY`.
- Cause: `TransAln::MakeTPath2` (`transaln.cpp`) appends the padding for
  other sequences' longer inserts after the column character, while
  `MakeMPath` puts the insert columns before it.
- muscle-rs pads before the column.

### MUSCLE-B075: Protein distance −1 ("no distance") counts as the closest distance
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: protdist.cpp:42, GetProtDist; uclustpd.cpp:93, UClustPD::Search
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U181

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

### MUSCLE-B076: `-super7 -guidetreein` silently drops sequences missing from the tree
- Type: logic
- Effect: false-success
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: super7.cpp:53, Super7::MapLabels
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U182

- `muscle -super7 fa/BB11005 -guidetreein inputs/super7_13of14.nwk
  -shrub_size 4 -output o.afa` writes 13 of the 14 sequences, exit 0.
- Cause: `Super7::MapLabels` checks that each leaf has a sequence, not that
  each sequence has a leaf.
- muscle-rs dies with "Sequence not found in guide tree >label".

### MUSCLE-B077: `-ref` with a different number of sequences than the ensemble
- Type: memory
- Effect: memory-read
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: sanitizer
- Location: ensemble.cpp:35, Ensemble::SortMSA; ensemble.cpp:799, Ensemble::CheckRefMSA
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U183

- `muscle -addconfseq e.efa -ref inputs/ref_3of4.afa -output o` (also
  `-colscore_efa`), where `e.efa` holds four sequences: ASan reports a
  container-overflow; the plain build dies with an unrelated label message.
- With `inputs/ref_5of4.afa`: bus error or segfault; ASan:
  heap-buffer-overflow in `MSA::GetSeqName`.
- Cause: `Ensemble::SortMSA` loops over the ensemble's sequence count, and
  `CheckRefMSA` compares the reference's count with itself.
- muscle-rs dies with "SortMSA, different nr seqs".

### MUSCLE-B078: `-make_substmx -minpctid/-maxpctid` does not exclude anything
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: make_substmx.cpp:43, AddRows
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U184

- `muscle -make_substmx list.txt -minpctid 100 -maxpctid 100 -output o` on
  `ref_alns/BB11005`, which has no such pair, writes the same matrix as
  without the filter.
- Cause: `AddRows` (`make_substmx.cpp`) calls `AddPair` for every column
  before the identity check, and again for the pairs that pass it.
- muscle-rs counts only the pairs in range, once, and dies if there are none.
  Unfiltered matrices are unchanged; the logged counts are half as large.

### MUSCLE-B079: `-spatter` explores only its first seed
- Type: logic
- Effect: wrong-result
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: sweeper.cpp:495, Sweeper::SpatterIter
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U185

Found by reading `sweeper.cpp`; upstream dies earlier (MUSCLE-B032).
- `SpatterIter` advances with `k %= K`, which never moves off 0.
- muscle-rs cycles through the seeds.

### MUSCLE-B080: `-spatter` keeps one candidate beyond the score-drop limit
- Type: logic
- Effect: wrong-result
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: sweeper.cpp:334, Sweeper::GetDistinctTopIndexes
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U185

Found by reading `sweeper.cpp`; upstream dies earlier (MUSCLE-B032).
- `GetDistinctTopIndexes` keeps one candidate beyond the score-drop limit.
- muscle-rs applies the limit.

### MUSCLE-B081: `-spatter` lets the minimum distance fall below its end value
- Type: numeric
- Effect: wrong-result
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: sweeper.cpp:460-461
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U185

Found by reading `sweeper.cpp`; upstream dies earlier (MUSCLE-B032).
- The minimum distance is tested with factor 0.9 but multiplied by 0.8, so it can fall below its end value.
- muscle-rs applies the limit.

### MUSCLE-B082: `-letterconf` / `-addletterconfseq` ignore `-max_gap_fract`
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: letterconf.cpp:11, Ensemble::GetLetterConfsVec
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U186

- `muscle -letterconf e.efa -ref ref_alns/BB11001 -max_gap_fract 0 -output o`
  gives the same output as `-max_gap_fract 1`.
- Cause: `GetLetterConfsVec` takes the value but never sets
  `QScorer::m_MaxGapFract`.
- muscle-rs applies it. The default (1) gives upstream's output.

### MUSCLE-B083: `-consseq` would write `A` for an all-wildcard column
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: getconsseq.cpp:3, GetConsChar
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U187

- Hidden by MUSCLE-B029 there; the consensus sequences of `-super4` and `-super5` use
  the same code. `GetConsChar` starts with letter 0 as the best and never
  replaces it when no letter was counted.
- muscle-rs writes `X`, or `N` for nucleotides.

### MUSCLE-B084: `-super7` aligns nucleotides with the amino acid alphabet
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: super7.cpp:139, cmd_super7
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U188

- `muscle -super7 inputs/super7_nt.fa -guidetreein t.nwk -output o.afa`,
  with `t.nwk` from `-align -guidetreeout`, differs from `-align` even though
  all sequences fit in one shrub. Without `-guidetreein` it dies (MUSCLE-B023).
- Cause: `cmd_super7` computes `Nucleo`, ignores it and calls
  `SetAlpha(ALPHA_Amino)`.
- muscle-rs uses the detected alphabet, as `-super4/5/6` do.

### MUSCLE-B085: `-uclustpd` computes the average cluster size with integer division
- Type: numeric
- Effect: cosmetic
- Trigger: default
- Input: user
- Severity: low
- Security: no
- Evidence: read
- Location: uclustpd.cpp:349, UClustPD::LogStats
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U189

The "avg size" it prints is a quotient of two integers (`UClustPD::LogStats`). Corrected in muscle-rs.

### MUSCLE-B086: `-addconfseq` truncates the hundredths digit
- Type: numeric
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: addconfseq.cpp:15, ConfToChar2
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U189

29 of 100 replicates is written as `2`, `8` (`inputs/conf_29of100.efa`; `ConfToChar2`). Corrected in muscle-rs.

### MUSCLE-B087: `-m3refine` logs one path three times
- Type: logic
- Effect: cosmetic
- Trigger: default
- Input: user
- Severity: low
- Security: no
- Evidence: read
- Location: m3refine.cpp:117-119
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U189

It logs `Path01` in place of `Path02` and `Path12`. Corrected in muscle-rs.

### MUSCLE-B088: `PProg::AlignNewToPending` shows the wrong MSA name
- Type: logic
- Effect: cosmetic
- Trigger: default
- Input: user
- Severity: low
- Security: no
- Evidence: read
- Location: pprog.cpp:392, PProg::AlignNewToPending
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U189

The name in its progress line is wrong: it uses the position in the pending list as the MSA index. Corrected in
muscle-rs.

### MUSCLE-B089: Input labels `Cluster0`, `Cluster1`, … break `-super4` and `-super5`
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: super4.cpp:201, Super4::GetConsensusSeqs; AddGlobalTmpSeq
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U190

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

### MUSCLE-B090: `-uclustpd` picks a centroid by thread timing when distances tie
- Type: nondeterminism
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: local
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: uclustpd.cpp:93, UClustPD::Search
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U191

- `muscle -uclustpd inputs/uclustpd_race.fa -maxpd 0.3 -tsvout o.tsv
  -threads 4`, repeated with a real OpenMP build: two different outputs.
- Cause: the parallel loop in `UClustPD::Search` keeps the best centroid with
  `d < BestDist`, so the first thread to finish wins a tie.
- muscle-rs always takes the first centroid, as upstream with `-threads 1`.

### MUSCLE-B091: `-qscore` and `-qscore2` are wrong for 65536 or more sequences
- Type: integer
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: qscore.cpp; qscore_oldcode.cpp; qscorer.cpp:249, QScorer::DoRefCol
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U192

- With 70000 sequences of which half are shifted by one column, `-qscore`
  prints a Q above 1 instead of 0.5.
- Cause: `n*(n - 1)/2` in 32 bits, in `qscore.cpp`, `qscore_oldcode.cpp` and
  `qscorer.cpp` (the last by reading; `-qscore2` does give a wrong value).
- muscle-rs counts pairs in 64 bits.

### MUSCLE-B092: A few bytes of Mega file can request tens of GB
- Type: resource
- Effect: resource-exhaustion
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: mega.cpp:123, Mega::FromFile
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U193

- `muscle -align inputs/mega_hugecount.mega -output o.afa` (71 bytes, chain
  length 4000000000). The same for the feature and profile counts and the
  alphabet size.
- Cause: `Mega::FromFile` resizes its vectors to counts read from the file
  before reading any entries.
- muscle-rs first compares each count with the number of lines left and dies
  with "Unexpected end of mega file".

### MUSCLE-B093: Large `-paircount` values wrap in `GetPairs`
- Type: integer
- Effect: rejects-valid
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: getpairs.cpp:40,47, GetPairs
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U194

- `muscle -super4 FILE -super4_minea1 0.99 -paircount 1431655766 -output o`
  spins for a long time, then dies with
  `getpairs.cpp(60) assert failed: PairCount > TargetPairCount/2`.
- Cause: `TargetPairCount*3/2` and `TargetPairCount*10` in 32 bits. Larger
  than all pairs should mean all pairs, as it does for 2000000000.
- Do not run with `-paircount 0` (MUSCLE-B057). Not in `repro.sh`.
- muscle-rs computes these products in 64 bits.

### MUSCLE-B094: `-stratified -replicates N` wraps at `N*4`
- Type: integer
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: align.cpp, cmd_align
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U195

- `muscle -align FILE -stratified -replicates 1073741825 -output o.efa`
  writes 4 replicates, exit 0.
- muscle-rs dies: "-replicates N is too large with -stratified".

### MUSCLE-B095: More null `FILE*` writes when `-output` is missing
- Type: validation
- Effect: crash
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: make_substmx.cpp:251; viterbimega.cpp:251
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U196

- `muscle -make_substmx list.txt` (`make_substmx.cpp:251`) and
  `muscle -mega2 FILE.mega -output ''` (`viterbimega.cpp:251`) segfault. The
  same kind of bug as MUSCLE-B016, MUSCLE-B017 and MUSCLE-B063.
- By reading, `-eadistmx_msas` with an empty `-output` name also writes to a null `FILE*` (D106), once MUSCLE-B038 is fixed.

### MUSCLE-B096: Newick files with very many comments overflow the stack
- Type: resource
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: treefromfile.cpp:39, Tree::GetToken
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U197

- `muscle -guide_tree_join_order FILE` on 300000 consecutive `[x]` comments:
  segfault. `GetToken` (`treefromfile.cpp`) calls itself once per comment.
  Related to MUSCLE-B006. muscle-rs reads the file.

### MUSCLE-B097: Protein distances ignore `U`, so RNA and DNA give different results
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: protdist.cpp:42, GetProtDist
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U198

- `muscle -uclustpd rna.fa -maxpd 1 -tsvout o.tsv` puts identical poly-U
  sequences at distance −1; the same file with `T` gives 0. `-searchpd`,
  `-protdists`, `-super6`, `-swdistmx` and `-upgma5_msa` are affected too,
  and so would the guide tree of `-super7` (hidden by MUSCLE-B023) and the
  alignment of `-transalnref` (MUSCLE-B017) be.
- Cause: `GetProtDist` and the BLOSUM62 alignment before it read nucleotides
  as the amino acids A, C, G and T, and have no letter `U`.
- muscle-rs computes these distances from a copy with `T` for `U` when the
  input is nucleotide. DNA results are unchanged.

### MUSCLE-B098: `-super4` on Mega input looks up profiles for consensus sequences
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: super4.cpp:201, Super4::GetConsensusSeqs; mega.cpp:51, Mega::GetProfileByLabel
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U199

- `muscle -super4 FILE.mega -super4_minea1 0.95 -output o.afa` dies with
  `Mega::GetProfileByLabel(Cluster0)`. If the input chains are themselves
  called `Cluster0`, ..., it silently uses their profiles.
- muscle-rs dies with "-super4 does not support -mega, use -super7" when
  there is more than one cluster, the message upstream has for `-mega`.

### MUSCLE-B099: `-make_substmx` counts pairs and letters in 32 bits
- Type: integer
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: make_substmx.cpp:20-24,170
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U200

- Pair and letter totals are 32-bit: 900 sequences of 6000 columns die with
  `make_substmx.cpp(170) assert failed: feq(Sum, 1.0)`.
- muscle-rs uses 64-bit counts.

### MUSCLE-B100: `-make_substmx` counts a pair again when its order differs
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: make_substmx.cpp:125, cmd_make_substmx
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U200

- The same two sequences in the other order in another file count as a new pair, so the matrix depends on sequence
  order.
- muscle-rs ignores the order.

### MUSCLE-B101: `-colscore_efa` prints `meantc nan`
- Type: numeric
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: colscoreefa.cpp:78-83, cmd_colscore_efa
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U201

- With a reference without upper-case columns; exit 0 (division by zero).
- muscle-rs dies with "No upper case columns in ref".

### MUSCLE-B102: `-addconfseq` writes a duplicate label
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: addconfseq.cpp:73
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U202

- When the input already has a `_conf_` row, e.g. its own output for an
  ensemble of one alignment. `-efastats` then rejects the file.
- muscle-rs renames the new row to the first unused of `_conf_ dupelabel1`, `_conf_ dupelabel2` ..., as upstream does
  with duplicate labels in FASTA input, and warns. Likewise for `_conf_2` and `-label`. The rows of the input are kept,
  and still count as sequences in the confidences.

### MUSCLE-B103: Nucleotide alignments with many gaps are taken for protein
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: reproduced
- Location: multisequence.cpp:179, MultiSequence::GuessIsNucleo
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U203

- `muscle -profalign a.afa -input2 b.afa -output o.afa` on ACGT-only
  alignments with about 25% gaps or more: exit 0, aligned with the protein
  model. `-pprog` can die with `pprog.cpp(220) IsNucleo == IsNuc`, depending
  on `-randseed`. All commands that guess from aligned input are affected.
- Cause: `MultiSequence::GuessIsNucleo` samples 100 characters and wants more
  than 75 nucleotides, but counts a gap as a non-nucleotide. Its comment says
  "non-gap letters".
- muscle-rs samples letters only.

### MUSCLE-B104: `-transaln` aligns new sequence *i* to reference row *i* mod *N*
- Type: logic
- Effect: wrong-result
- Trigger: api
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: transaln.cpp:778, cmd_transaln
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U204

- Hidden by MUSCLE-B027. `cmd_transaln` (`transaln.cpp:778`) never looks for a similar
  row, so the result depends on the order of the sequences: one identical to a
  later row is aligned to the first and gets needless insert columns.
- muscle-rs uses the most similar row.

### MUSCLE-B105: `-spatter -warmup_pct N` always uses the first sets
- Type: logic
- Effect: wrong-result
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: bench.cpp:119, Bench::FromSample
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U205

- Hidden by MUSCLE-B032. `Bench::FromSample` (`bench.cpp:119`) shuffles the first *N*
  indexes instead of all of them. muscle-rs samples from all sets.

### MUSCLE-B106: `-eesort` ignores every query but the first
- Type: logic
- Effect: wrong-result
- Trigger: api
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: eesort.cpp:52, cmd_eesort
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U206

- Hidden by MUSCLE-B033. `eesort.cpp:52` aligns all queries but stores the score only
  for `QuerySeqIndex == 0`. muscle-rs uses the best score over the queries.

### MUSCLE-B107: `-m3ensemble` and `-m3select` score nucleotides as amino acids
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: m3ensemble.cpp; m3select.cpp; m3refine.cpp:156; profprof3.cpp; bench.cpp; cmd_batch.cpp; sweep.cpp; spatter.cpp
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U207

- Hidden by MUSCLE-B032 and MUSCLE-B041. Neither command checks the alphabet: with those two
  fixed, nucleotide input succeeds, whereas `-muscle3 nt.fa` dies with
  `!IsNucleo`. muscle-rs dies with the same message in all three.
- `-m3refine`, `-profprof3`, `-bench`, `-batch`, `-sweep` and `-spatter` pass
  a constant `false` as `IsNucleo` (e.g. `m3refine.cpp:156`) with the same
  result; `muscle -m3refine nt.afa -output o.afa` shows it in stock upstream.

### MUSCLE-B108: `-profseq` reads an empty weight vector
- Type: memory
- Effect: crash
- Trigger: api
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: profseq.cpp:4, ProfSeq; buildpostflat.cpp:40, BuildPost
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U208

- Hidden by MUSCLE-B040. `ProfSeq` never fills `MPCFlat::m_Weights`, which `BuildPost`
  reads (`buildpostflat.cpp:40`): segfault. muscle-rs sets the weights to 1.

### MUSCLE-B109: `-uclust` does not cluster
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: reproduced
- Location: uclust.cpp, cmd_uclust
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U209

- `muscle -uclust inputs/uclust_similar.fa -minea 0.9 -output o.fa` on six
  sequences with at most 3 substitutions in 120: six centroids. `-eacluster`
  finds one cluster.
- Cause: `cmd_uclust` never calls `InitProbcons`, so all HMM scores are 0.
- muscle-rs finds one centroid.

### MUSCLE-B110: `-hmmin` accepts parameters for the wrong alphabet
- Type: validation
- Effect: wrong-result
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: reproduced
- Location: hmmparams.cpp:214, HMMParams::FromFile
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U210

- `muscle -align protein.fa -hmmin nt.hmm -output o.afa` (`nt.hmm` from
  `-hmmdump`/`-hmmout` on nucleotides): exit 0, different alignment, no
  warning. `HMMParams::FromFile` never compares with the input's alphabet.
- muscle-rs dies.

### MUSCLE-B111: Labels are not quoted in guide trees
- Type: injection
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: reproduced
- Location: treetofile.cpp, Tree::ToFile
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U211

- `-guidetreeout` writes labels without quotes, so one with a space, comma, colon, semicolon or parenthesis gives a
  file that `-guidetreein` rejects.
- muscle-rs quotes such labels.

### MUSCLE-B112: Labels over 1022 bytes are written to trees but not read
- Type: logic
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: treefromfile.cpp, Tree::GetToken
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U211

`-guidetreeout` writes them, but `-guidetreein` does not read them: the token buffer is too small. muscle-rs reads
them.

### MUSCLE-B113: Average Q is NaN if one reference has no aligned pair
- Type: numeric
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: qscorer.cpp:381, QScorer::Run
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U212

- `QScorer::Run` divides by `m_TotalPairs` = 0 (`-qscoredir`, `-qscore2`,
  `-bench`, `-sweep`), and one such reference spoils the average. `-qscore`
  gives 0 for the same file. muscle-rs uses 0.

### MUSCLE-B114: Input that is opened twice can't be a pipe
- Type: logic
- Effect: hang
- Trigger: environment
- Input: local
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: ensemble.cpp, Ensemble::FromFile; letterconf.cpp, cmd_letterconf
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U213

- `cat x.efa | muscle -efastats /dev/stdin` dies with "Invalid EFA, must start
  with '<'". `-letterconf` with a FIFO as `-ref` hangs.
- muscle-rs says that a regular file is needed.

### MUSCLE-B115: `-super4 -perm all` writes an empty file
- Type: logic
- Effect: false-success
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: super4.cpp:315
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U214

- `muscle -super4 seqs.fa -perm all -output o.afa`: exit 0, 0 bytes. All four
  alignments are computed (`super4.cpp:315`), but `m_FinalMSA` is written.
- muscle-rs writes one file per tree and needs `@` in the name, as `-super5`.

### MUSCLE-B116: `-sweep`/`-spatter` use FLT_MAX for a parameter missing from the grid
- Type: logic
- Effect: wrong-result
- Trigger: api
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: sweep.cpp:12; spatter.cpp:19
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U215

- `-gridspec gapopen,-5,-4,-8,3` leaves `center` at `FLT_MAX`
  (`sweep.cpp:12`, `spatter.cpp:19`), so every grid point gets the same poor
  score. Hidden by MUSCLE-B032. `-center` on the command line is ignored.
- muscle-rs uses the command-line or default value.

### MUSCLE-B117: `-hmmout` leaves out `-s_is`, `-s_il`, `-m_is`, `-m_il`, `-is_is`, `-il_il`
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: setprobconsparams.cpp:37, InitProbcons
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U216

- `setprobconsparams.cpp:37` writes the file before `CmdLineUpdate`. Aligning
  with `-hmmin` on that file does not give the same alignment again.
- muscle-rs writes the parameters that are used.

### MUSCLE-B118: `-input_order` is ignored for most of the output of `-super4`, `-super6`, `-super7`
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: super4.cpp; super6.cpp; super7.cpp; mpcflat.cpp:341, MPCFlat::SortMSA
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U217

- Only the rows within each cluster or shrub are ordered, without a warning.
- muscle-rs orders the whole alignment.

### MUSCLE-B119: `-align -input_order` puts identical sequences next to the first of them
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: mpcflat.cpp, MPCFlat::InsertDupes
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U217

- They do not stay at their place in the input. muscle-rs orders the whole alignment.

### MUSCLE-B120: k-mer counts in `-muscle3` wrap at 256
- Type: integer
- Effect: wrong-result
- Trigger: api
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: kmerdist33.cpp:22; kmerdist66.cpp
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U218

Hidden by MUSCLE-B032. Counts are bytes and wrap at 256 (`kmerdist33.cpp`, `kmerdist66.cpp`): a 261-residue homopolymer has
no k-mers. muscle-rs uses 32-bit counts.

### MUSCLE-B121: `-kmerdist 33` skips the last three 3-mers
- Type: logic
- Effect: wrong-result
- Trigger: api
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: kmerdist33.cpp:17, KmerDist33::CountKmers
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U218

Hidden by MUSCLE-B032. `KmerDist33` uses the loop limit for 6-mers and skips the last three 3-mers. muscle-rs counts all of
them.

### MUSCLE-B122: `-efastats -ref` scores lower-case reference columns
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: efastats.cpp:40, cmd_efastats
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U219

- `cmd_efastats` (`efastats.cpp:40`) loads the reference with `FromFASTAFile`,
  which makes it upper case, so unaligned regions count as core columns. For
  the bundled `ref_alns/BB11007` it reports Q 0.683, TC 0.467 where
  `-qscore_efa` reports Q 0.841, TC 0.697 for the same ensemble.
- muscle-rs keeps the case, as the other scoring commands do.

### MUSCLE-B123: TC counts reference columns with a single letter as correct
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: qscorer.cpp:249, QScorer::DoRefCol
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U220

- `QScorer::DoRefCol` compares 0 correct pairs with 0 possible pairs. Two
  alignments that share no aligned pair get `-qscore2` TC 0.667, `-qscore` 0.
  Affects `-qscore2`, `-qscoredir`, `-qscore_efa`, `-efastats` and `-disperse`
  mainly for two sequences. muscle-rs leaves such columns out, as `-qscore`.

### MUSCLE-B124: `-align -stratified -replicates 1` writes one plain alignment
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: align.cpp:114, cmd_align
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U221

- The help says "total is 4 x N", and 2 gives 8. `align.cpp:114` tests
  `RepCount == 1` before the multiplication. muscle-rs writes 4 replicates.

### MUSCLE-B125: `-msastats` counts columns just above the gap limit
- Type: numeric
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: msastats.cpp:58,61, cmd_msastats
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U222

- The gap percentage is truncated to an integer before the comparison: 50.5%
  counts as "Cols with <50.0% gaps", but `-strip_gappy_cols` removes it.
- muscle-rs compares the fraction.

### MUSCLE-B126: `.` gaps are aligned as residues by the profile commands
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: sequence.cpp:151,173,191; project.cpp:53, MultiSequence::Project
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U223

- `Sequence::GetPosToCol`, `GetColToPos`, `CopyDeleteGaps` (`sequence.cpp:151`,
  `173`, `191`) and `MultiSequence::Project` (`project.cpp:53`) test only `-`.
- `-profalign`, `-pprog`, `-pprog2` and `-eadistmx_msas` give another alignment
  or distance when the same input is written with `.`, as A2M files and
  MUSCLE's own reference alignments are. muscle-rs treats both as gaps.

### MUSCLE-B127: `-letterconf -jalview` writes shifted positions and undefined types
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: jalview.cpp:4, WriteLetterConfJalView and GetConfRanges_Ungapped
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U224

- `jalview.cpp` expects digits, but gets the symbols `___.,/:=@*^`. `.` (0.3)
  is taken for a gap, which shifts all later features of the sequence and gives
  ranges such as 1 to 0; the types are `LC^`, `LC=` etc., while the file
  defines colours for `LC0` to `LC9`.
- muscle-rs takes gaps from the reference and writes `LC0` to `LC9`.

### MUSCLE-B128: `-strip_gappy -max_gap_fract_row` does not count `.` as a gap
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: stripgappy.cpp:59
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U225

- `stripgappy.cpp:59`. The column filter and `-strip_gappy_rows` do count it.
- muscle-rs counts it (D223).

### MUSCLE-B129: `-tree_subset_nodes -right` has no effect
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: treesubsetnodes.cpp, cmd_tree_subset_nodes
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U226

- The input tree is ladderized after the subset tree has been made from it.
  muscle-rs ladderizes the subset tree when `-right` is given.
- Upstream means to ladderize always, but that would change its default output, which is a correct tree (D224).

### MUSCLE-B130: `-squeeze_inserts` leaves the case of the last aligned columns
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: cmd_squeeze_inserts.cpp, SqueezeInserts
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U227

- Aligned columns become upper case, except those after the last insert. With
  `-max_gap_fract` they can stay lower case and count as inserts when read.
- muscle-rs makes them upper case too.

### MUSCLE-B131: `-muscle3` and `-protdists` align the gaps of gapped input
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: cmd_muscle3.cpp, cmd_muscle3; protdists.cpp:24, cmd_protdists
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U228

- Both load the file without removing gaps, unlike `-align`, `-m3ensemble`,
  `-m3select` and `-batch`. muscle-rs removes them.

### MUSCLE-B132: `-eacluster`, `-super4` and `-super5` are not deterministic with more than one thread
- Type: nondeterminism
- Effect: wrong-result
- Trigger: default
- Input: local
- Severity: high
- Security: no
- Evidence: reproduced
- Location: eacluster.cpp:93, EACluster::GetBestCentroid
- Upstream: found in a9a2b744ab7c; latest checked: 5.3 (2027-01-01); reported: https://github.com/rcedgar/muscle/issues/95
- Port: fixed
- Old ID: U229

- One input gave 105 centroids at `-threads 1` and 131 to 135 at `-threads 8`.
  `-super4` and `-super5`, which use the same search, also vary. Probably the
  early exit in `EACluster::GetBestCentroid`, which depends on the order in
  which threads finish. muscle-rs gives the `-threads 1` result.
- Measured on 1 January 2027 with upstream 5.3: `-super5` with 8 threads on 300 RdRp sequences gave 20 different
  alignments in 20 runs; with 1 thread, all runs gave the same alignment.
- The author answered a report about `-super5` (issue 95, June 2025) that MUSCLE "was not designed to generate
  results which are guaranteed to be exactly reproducible", most likely because of multi-threading, and that
  `-threads 1` might be more consistent. By default MUSCLE runs many threads.

### MUSCLE-B133: Columns without letters count as confident columns of an ensemble
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: ensemble.cpp:428, Ensemble::SetUniqueColMap
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U230

- `Ensemble::SetUniqueColMap` gives all columns that contain only gaps the same
  key, also those of one alignment, so their confidence is their number divided
  by the number of alignments and can exceed 1.
- An alignment with trailing all-gap columns can win `-maxcc` and
  `-efa_bestconf` although it is the worst; `-efastats` reports the same
  numbers, and `-addconfseq` dies with `Conf >= 0 && Conf <= 1`.
- muscle-rs gives such columns confidence 0.

### MUSCLE-B134: `-make_substmx` shifts rows that contain `.` gaps
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: make_substmx.cpp:5, DeleteNotUpper
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U231

- `DeleteNotUpper` (`make_substmx.cpp:5`) removes `.` from each row on its own.
  Letters are then paired with letters of other columns, or the program dies
  with `SIZE(Rowi) == SIZE(Rowj)`.
- muscle-rs drops insert columns (lower-case letters) as a whole and treats `.`
  elsewhere as a gap.

### MUSCLE-B135: `-mega2` applies the feature weights twice
- Type: logic
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: reproduced
- Location: mega.cpp:334, Mega::GetMatchScore_LogOdds
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U232

- The `logoddsmx` values of a Mega file are weight x ln(P/(f f)); the comment
  in `MASMCol::SetScoreVec` says so too. `Mega::GetMatchScore_LogOdds`
  (`mega.cpp:334`) multiplies them by the weight again.
- On 70 pairs from the bundled files the mean core Q is 0.764 with double and
  0.771 with single weighting; 52 alignments differ.
- muscle-rs applies them once (D227).

### MUSCLE-B136: `-swmasm` rejects files written by `-masm_train`
- Type: numeric
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: masmcol.cpp:166
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U233

- Frequencies are written with 3 digits. Six different letters in a column give
  6 x 0.167 = 1.002, and the reader asserts `SumFreqs < 1.001`
  (`masmcol.cpp:166`). muscle-rs allows 1.006, the most rounding can add.

### MUSCLE-B137: `-masm_train` does not find sequences with lower-case letters
- Type: logic
- Effect: rejects-valid
- Trigger: default
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: mega.cpp:61, Mega::GetProfileBySeq
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U234

- `Mega::GetProfileBySeq` compares case. All bundled `ref_alns`, which mark
  unaligned regions in lower case, fail with their own Mega files.
- muscle-rs ignores case, an exact match first (D232).

### MUSCLE-B138: `-make_substmx` replaces a long alignment by a shorter one
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: make_substmx.cpp:133, cmd_make_substmx
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U235

- When a pair of labels occurs in several files, the stored aligned length is
  compared with the full column count of the new file, inserts included
  (`make_substmx.cpp`). muscle-rs compares the aligned lengths.

### MUSCLE-B139: `-permute_tree` dies on some trees of 7 to 9 leaves
- Type: logic
- Effect: rejects-valid
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: permutetree.cpp:25, DivideTreeFraction
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U236

- `Need at least two nodes`: `DivideTree` with a fraction takes the first of
  several equally good nodes, also if one side is left with a single leaf.
  muscle-rs prefers a node with two leaves on each side.

### MUSCLE-B140: `-m3select` dies when no score is positive
- Type: logic
- Effect: rejects-valid
- Trigger: api
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: m3select.cpp:83, cmd_m3select
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U237

Hidden by MUSCLE-B032. The best score starts at 0, so `BestMSA != 0` (`m3select.cpp:83`) fails when no replicate scores
above 0. muscle-rs takes the best score whatever its sign. (The other half of the old entry, one sequence, is in the
entry on the weights of a single sequence.)

### MUSCLE-B141: UPGMA5 joins clusters that are not the closest
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: upgma5.cpp:87, UPGMA5::Run
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U238

- `UPGMA5::Run` (`upgma5.cpp`): if the nearest neighbor of a row was one of
  the two clusters just joined, the row then points to the new cluster but
  keeps the old distance, which is too small for all linkages but `min`. That
  pair is then joined too early. With distances AB 1, BC 1.5, CD 2 and all
  others 10, `-linkage max` gives `(D,(C,(A,B)))` with a branch of length 0
  instead of `((A,B),(C,D))`. In 60 random matrices the tree was wrong for 24
  (`biased`, the default) to 42 (`max`), often with negative branch lengths.
- muscle-rs joins the closest pair in `-upgma5`, `-upgma5_msa` and
  `-swdistmx`, where the tree is the result. In the aligners the same code makes
  the guide tree. That is a heuristic, which need not be an exact UPGMA tree, and
  correcting it gave no clear gain (Q for BB11005 0.568 to 0.547, for BB11006
  0.562 to 0.576, others equal), so this is not counted as a bug there, and
  upstream's guide trees are kept (D230, D236).

### MUSCLE-B142: `USorter` finds nothing if the best target shares one word
- Type: integer
- Effect: wrong-result
- Trigger: default
- Input: user
- Severity: high
- Security: no
- Evidence: reproduced
- Location: usorter.cpp:111, USorter::SearchSeq
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U239

- `TopWordCount/2 - 1` (`usorter.cpp:111`) wraps to 2^32 - 1 for a count of 1,
  so `-usorter`, `-uclust`, `-eacluster` and the clustering of `-super4` and
  `-super5` get no candidates and start a new cluster for a sequence that
  belongs to an existing one. BB11001 is one of the inputs where this changes
  the `-super5` alignment.
- muscle-rs does not wrap (D231).

### MUSCLE-B143: `-muscle3_randomorder` gives added sequences too little weight
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: muscle3.cpp:83, Muscle3::RunRO
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U240

- `Muscle3::RunRO` (`muscle3.cpp`) uses the relative weights 1/k and k, so the
  new sequence counts 1/(1 + k²) instead of 1/(k + 1).
- muscle-rs uses 1/(k + 1).

### MUSCLE-B144: Profile alignment is not optimal if the first profile has one column
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: reproduced
- Location: nwsmall3.cpp:326, NWSmall3
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U241

- `NWSmall3` (`nwsmall3.cpp:326`) charges a gap before the first match, and
  traces back into it, although nothing comes before. W against WFA/VWV gives
  `-W-` (score -4.3) instead of `W--` (-1.7).
- muscle-rs gives `W--`.

### MUSCLE-B145: `GetProtDistPairFromMFA` passes the length of the first sequence twice
- Type: logic
- Effect: wrong-result
- Trigger: api
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: protdistpair.cpp:47, GetProtDistPairFromMFA
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U242

- `protdistpair.cpp:47`; no command calls it.
- muscle-rs passes the right length.

### MUSCLE-B146: `-kmerdist 33` counts words with a wildcard as other words
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: kmerdist33.cpp:5, KmerDist33::SeqToKmer
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U243

- `KmerDist33::SeqToKmer` (`kmerdist33.cpp`) uses the letter code 255 of X, B
  or Z as a digit; if the sum is below 8000 the word is counted as another one
  (`XAA` as `SPA`). Only the guide tree is affected.
- muscle-rs leaves such words out.

### MUSCLE-B147: `-masm_train` takes the features of another chain
- Type: logic
- Effect: wrong-result
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: mega.cpp:61, Mega::GetProfileBySeq
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U244

- `Mega::GetProfileBySeq` finds the last chain with the same residues, so rows
  with equal sequences but different structure letters all get its features;
  the only sign is the warning "Duplicate sequences found". muscle-rs looks for
  the label first.

### MUSCLE-B148: Labels are not escaped in HTML output
- Type: injection
- Effect: wrong-result
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: cmd_cmp_msa.cpp:238, cmd_cmp_msa; letterconfhtml.cpp, WriteLetterConfHTML
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: U245

- `-cmp_msa` and `-letterconf -html` write `<`, `>` and `&` in labels as they
  are, so a label can add markup or script to the page.
- muscle-rs escapes them.

### MUSCLE-B149: `-calnout` always dies
- Type: logic
- Effect: rejects-valid
- Trigger: option
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: super4.cpp:225-228, Super4::GetConsensusSeqs
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: D16

With `-calnout`, upstream always dies with `GetGSIByLabel(Cluster0)`. The call chain from there was not traced.
muscle-rs writes the alignment of the consensus sequences.

### MUSCLE-B150: `-batch -perturb` shares one random state among sets and threads
- Type: concurrency
- Effect: wrong-result
- Trigger: api
- Input: local
- Severity: medium
- Security: no
- Evidence: read
- Location: cmd_batch.cpp:8-56, cmd_batch; m3alnparams.h:33, M3AlnParams::m_MinStdRand
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: D30

Hidden by MUSCLE-B032. All sets and threads draw from the same `mutable` generator without a lock (a data race), so the
output depends on the order of the sets and on `-threads`. muscle-rs starts every set with the given seed, so each
output equals that of `-muscle3 -perturb`.

### MUSCLE-B151: `-sweep` wraps the number of grid points at 32 bits
- Type: integer
- Effect: false-success
- Trigger: invalid-option
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: sweeper.cpp:59-61, Sweeper::ExploreGrid
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: D70

The product of the grid sizes is a 32-bit number. If it wraps, upstream trips `asserta(!Ok)`, or, if the count wraps
to 0, evaluates nothing and exits 0. muscle-rs dies with "Grid too large".

### MUSCLE-B152: `-swmasm_seq` logs uninitialised positions for a query without a hit
- Type: uninitialized
- Effect: cosmetic
- Trigger: rare-valid-input
- Input: user
- Severity: low
- Security: no
- Evidence: read
- Location: swmasm_seq.cpp:51-56, cmd_swmasm_seq
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: D107

The start positions of a query with no hit are logged without having been set; they come out as 0. muscle-rs logs 0.

### MUSCLE-B153: `-efa_bestconf` takes the median of an empty vector
- Type: memory
- Effect: crash
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: ensemble.cpp:665, Ensemble::GetMedianConf
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: D143

With an alignment without columns, `Confs[ColCount/2]` reads an empty vector, and upstream crashes. muscle-rs dies with
`fasta.cpp(127) assert failed: uColCount > 0`, as `-efa_bestcols` and `-maxcc` do.

### MUSCLE-B154: `-upgma5` accepts a NaN distance
- Type: validation
- Effect: crash
- Trigger: malformed-file
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: upgma5.cpp:424, UPGMA5::ReadDistMx; UPGMA5::ReadDistMx2
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: D143

`std::min`/`std::max` let it through to a `Tree::AssertAreNeighbors` failure. muscle-rs dies when it reads the matrix.

### MUSCLE-B155: "seqs too long" check wraps at 32 bits
- Type: integer
- Effect: resource-exhaustion
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: viterbifastmem.cpp:20, ViterbiFastMem; viterbimega.cpp:57
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: D150

`LA*LB > 100*1000*1000` is computed in 32 bits. For very long sequences the product wraps and the check is skipped, so
the full matrix is allocated. muscle-rs uses a 64-bit product and dies with the message.

### MUSCLE-B156: Number of sequence pairs wraps for more than 65536 sequences
- Type: integer
- Effect: memory-error
- Trigger: rare-valid-input
- Input: user
- Severity: medium
- Security: possible
- Evidence: read
- Location: mpcflat.cpp:156,274,307; eadistmx.cpp:26; gtbnode.cpp:88; kimuradist.cpp:146,172; kmerdist33.cpp:56; kmerdist66.cpp:57; protdists.cpp:29; sw.cpp:347; swdistmx.cpp:31; upgma5_msa.cpp:29
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: D151

`SeqCount*(SeqCount - 1)/2` is computed in 32 bits. The product wraps from 65537 sequences on, and upstream then indexes
garbage. Inputs this large need far more memory than these all-pairs commands could use anyway. muscle-rs gets the exact
count up to 92682 sequences and dies above that.

### MUSCLE-B157: `-cmp_ref_msas` ignores `-max_gap_fract`
- Type: logic
- Effect: wrong-result
- Trigger: option
- Input: option
- Severity: medium
- Security: no
- Evidence: read
- Location: cmp_ref_msas.cpp:27,38, cmd_cmp_ref_msas; qscorer.cpp:452, QScorer::SetRefColIsAligned
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: D219

The value is stored in `QScorer::m_MaxGapFract`, which `CmpRefMSAs` does not use. In muscle-rs a
reference column with a larger fraction of gaps does not count as aligned, as in the other scoring commands. Without the
option (default 1) nothing changes.

### MUSCLE-B158: `-build_guide_tree` does nothing
- Type: logic
- Effect: false-success
- Trigger: default
- Input: user
- Severity: medium
- Security: no
- Evidence: read
- Location: build_guide_tree.cpp:5, cmd_build_guide_tree
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: D219

The body of the command is disabled with `#if 0`, so it returns without output or an error. muscle-rs dies with
"-build_guide_tree is not implemented".

### MUSCLE-B159: Help promises digits from `-letterconf`
- Type: docs
- Effect: cosmetic
- Trigger: default
- Input: option
- Severity: low
- Security: no
- Evidence: read
- Location: help.txt:60-61; addconfseq.cpp:25-33, ConfToChar_1
- Upstream: found in a9a2b744ab7c; latest checked: a9a2b744ab7c (2026-12-29); reported: unknown
- Port: fixed
- Old ID: D225

The help says "LC values 0, 1 ... 9 instead of letters", but the output has the symbols `___.,/:=@*^`. muscle-rs keeps
the symbols and lists them in its help.

## Not counted as bugs

- `TraceBackFlat` (`tracebackflat.cpp`) loops forever on an unexpected traceback byte. This can only be reached through
  an internal bug.
- On arm64, clang contracts multiply-adds into FMA by default (`-ffp-contract=on`). This changes the last bit of
  `LOG_ADD` / `LOGEXP1` (`scoretype.h:100-124`), and with it the final alignment on some inputs, e.g.
  `-super5 BB11005 -perturb 3` and `-align` on a synthetic family. Alignments therefore depend on the compiler and
  target. Building with `-ffp-contract=off` gives reproducible results.
