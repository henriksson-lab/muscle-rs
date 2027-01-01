#!/usr/bin/env bash
# Reproducers for upstream MUSCLE bugs found while auditing muscle-rs.
# See ../UPSTREAM_BUGS.md for the write-up; the case IDs are its Old IDs.
#
# Usage:
#   MUSCLE=/path/to/muscle [MUSCLE_ASAN=/path/to/muscle_asan] \
#   MUSCLE_DATA=/path/to/muscle/test_data ./repro.sh [case-id ...]
#
# MUSCLE_ASAN is optional; it should be upstream built with
#   -O1 -g -fsanitize=address,undefined
# MUSCLE_U24FIX is optional: upstream with U24 fixed, needed to reach U41,
# U60 and U102.
# MUSCLE_U16FIX is optional: upstream with U24 and U16 fixed, needed to
# reach U101 and the U16 -swsimple2 sibling (U16c).
# MUSCLE_OMP is optional: upstream built with real OpenMP, needed for U173.
# Cases marked (asan) only show a clear symptom under sanitizers.
set -u
HERE=$(cd "$(dirname "$0")" && pwd)
MUSCLE=${MUSCLE:?set MUSCLE to the upstream muscle binary}
MUSCLE_ASAN=${MUSCLE_ASAN:-}
DATA=${MUSCLE_DATA:?set MUSCLE_DATA to muscle/test_data}
T=$(mktemp -d "${TMPDIR:-/tmp}/muscle-upstream-bugs.XXXXXX")
cd "$T"
export ASAN_OPTIONS=detect_leaks=0:abort_on_error=0
export UBSAN_OPTIONS=print_stacktrace=0

ONLY=" $* "
want() { [ "$ONLY" = "  " ] || [[ "$ONLY" == *" $1 "* ]]; }

# run ID BIN args...   (prints rc and the most telling stderr lines)
run() {
  local id=$1 bin=$2; shift 2
  local tag=plain; [ "$bin" = "$MUSCLE_ASAN" ] && tag=asan
  timeout 120 "$bin" "$@" >"$id.$tag.out" 2>"$id.$tag.err"
  local rc=$?
  echo "[$id/$tag] rc=$rc  :: $*"
  grep -a -E "Fatal|assert|Assert|ERROR: AddressSanitizer|runtime error|SUMMARY|Invalid|GetG|SetSubst|Bad conf|Q=|hits|nan|More than one|Cannot" \
    "$id.$tag.err" | head -4 | sed 's/^/    /'
}
asan() { [ -n "$MUSCLE_ASAN" ] && run "$@" || echo "[$1/asan] skipped (MUSCLE_ASAN not set)"; }

# --- inputs -----------------------------------------------------------------
: > empty.fa
printf '>a\nMKVLAAGIVALLA\n>b\n\n>c\nMKVIAAGIVLLA\n' > emptyseq.fa
printf '>a\nMKVLAAGIVALLA\n>b\n-------------\n>c\nMKVIAAGIVLLA\n' > allgap.fa
printf '>a\nMKVLAAGIVALLAMKVLAAGIVALLA\n>b\nMK\n>c\nMKVIAAGIVLLAMKVLAAGIVALLA\n' > unaligned.afa
printf '>a\nMKVL\xe9AAGIVALLA\n>b\nMKVLAAGIVALLA\n>c\nMKVIAAGIVLLA\n' > highbyte.fa
printf '>a\nMKVLAAGIVALLA\n>b\nMKVLAAGIVALLA\n>c\nMKVIAAGIVLLA\n' > three.fa
printf '>a\nMKVLAAGIVALLLAAGCS\n>b\nMKVLAGIVALLAAGCSW\n' > sw_two.fa
printf '>a\nMKVLAAGIVALLLAAGCS\n' > one.fa
printf '>a\nM\n>b\nK\n>c\nW\n' > len1.fa
printf '>a\nMKVLAW\n>b\nMKVLAW\n' > sw_ident.fa
printf '>a\nWWW\n>b\nGGG\n' > sw_nohit.fa
printf '(A:1,B:2);\n' > two_leaves.nwk
{ cat "$DATA/fa/BB11001"; printf '>short\nMKVL\n'; } > with_short.fa
python3 - <<'EOF'
n = 20000
s = "L0"
for i in range(1, n):
    s = "(" + s + ",L%d)" % i
open("deep.nwk", "w").write("(" + s + ",X);\n")
EOF
printf '%s\n%s\n' "$DATA/ref_alns/BB11001" "$DATA/ref_alns/BB11001" > efa_paths.txt

echo "MUSCLE=$MUSCLE"
echo "MUSCLE_ASAN=${MUSCLE_ASAN:-<unset>}"
echo "workdir=$T"
echo

# --- cases ------------------------------------------------------------------
want U01 && { run U01 "$MUSCLE" -align empty.fa -output o.afa;      asan U01 "$MUSCLE_ASAN" -align empty.fa -output o.afa; }
want U02 && { run U02 "$MUSCLE" -align emptyseq.fa -output o.afa;   asan U02 "$MUSCLE_ASAN" -align allgap.fa -output o.afa; }
want U03 && { run U03 "$MUSCLE" -strip_gappy unaligned.afa -output u.afa; od -c u.afa | sed -n '1,6p' | sed 's/^/    /'; }
want U04 && { run U04 "$MUSCLE" -align highbyte.fa -output o.afa;   asan U04 "$MUSCLE_ASAN" -align highbyte.fa -output o.afa; }
want U05 && { asan U05 "$MUSCLE_ASAN" -align three.fa -output o.afa -anchor_letter "$(printf '\xe9')"; }
want U06 && { run U06 "$MUSCLE" -divide_tree deep.nwk -label1 L0 -label2 L1 -subtreeout s.nwk -supertreeout p.nwk; }
want U07 && { run U07 "$MUSCLE" -core_blocks "$DATA/ref_alns/BB11005"; }
want U08 && { : > empty.txt; run U08 "$MUSCLE" -labels2randomchaintree empty.txt -output t.nwk; asan U08 "$MUSCLE_ASAN" -labels2randomchaintree empty.txt -output t.nwk; }
want U09 && { "$MUSCLE" -align "$DATA/fa/BB11005" -output bb5.afa -threads 1 >/dev/null 2>&1
              run U09 "$MUSCLE" -cmp_ref_msas bb5.afa -ref "$DATA/ref_alns/BB11005"; }
want U10 && { "$MUSCLE" -fa2efa efa_paths.txt -output e.efa >/dev/null 2>&1
              run U10 "$MUSCLE" -letterconf e.efa -ref "$DATA/ref_alns/BB11001" -html o.html; }
want U11 && { run U11 "$MUSCLE" -transaln "$DATA/fa/BB11001" -ref "$DATA/ref_alns/BB11001" -output o.afa; }
want U12 && { run U12 "$MUSCLE" -qscore_oldcode "$DATA/ref_alns/BB11001" -ref "$DATA/ref_alns/BB11001"; }
want U13 && { run U13 "$MUSCLE" -consseq "$DATA/ref_alns/BB11005" -output o.fa; }
want U14 && { run U14 "$MUSCLE" -align "$HERE/inputs/m_badsym.mega" -output o.afa; asan U14 "$MUSCLE_ASAN" -align "$HERE/inputs/m_badsym.mega" -output o.afa; }
want U15 && { run U15 "$MUSCLE" -align "$HERE/inputs/m_zero.mega" -output o.afa;   asan U15 "$MUSCLE_ASAN" -align "$HERE/inputs/m_zero.mega" -output o.afa; }
want U16 && { run U16 "$MUSCLE" -super7 sw_two.fa -output o.afa; run U16b "$MUSCLE" -sw sw_ident.fa
              # swsimple2 sibling: needs a build with U16 fixed (MUSCLE_U16FIX).
              run U16c "${MUSCLE_U16FIX:-$MUSCLE}" -swsimple2 sw_ident.fa; }
want U17 && { run U17 "$MUSCLE" -super7 one.fa -output o.afa;    asan U17 "$MUSCLE_ASAN" -super7 one.fa -output o.afa; }
want U18 && { run U18 "$MUSCLE" -super7 len1.fa -output o.afa; }
want U19 && { run U19 "$MUSCLE" -eadistmx "$DATA/fa/BB11001" -output d.tsv; }
want U20 && { run U20 "$MUSCLE" -shrub "$DATA/rdrp/rdrp.newick" -output s.nwk; }
want U21 && { run U21 "$MUSCLE" -shrub two_leaves.nwk -output s.nwk; asan U21 "$MUSCLE_ASAN" -shrub two_leaves.nwk -output s.nwk; }
want U22 && { run U22 "$MUSCLE" -sw sw_nohit.fa; asan U22 "$MUSCLE_ASAN" -sw sw_nohit.fa -log u22.log; }
want U23 && { run U23 "$MUSCLE" -usorter "$DATA/fa/BB11005" -db "$DATA/fa/BB11007" -log u23.log; grep -a -m2 hits u23.log | sed 's/^/    log: /'; }
want U24 && { run U24 "$MUSCLE" -sweep "$HERE/inputs/accs2.txt" -refdir "$DATA/ref_alns" -gridspec "gapopen,-,-2,-1,2/center,-,0,0.5,2" -output f.tsv; }
want U25 && { run U25 "$MUSCLE" -eesort "$DATA/fa/BB11001" -db "$DATA/fa/BB11007" -output o.fa -tsvout o.tsv; }
want U26 && { run U26 "$MUSCLE" -muscle3 with_short.fa -output o.afa; }
want U27 && { run U27 "$MUSCLE" -swdistmx sw_two.fa -output g.nwk; }
want U28 && { run U28 "$MUSCLE" -uclustpd empty.fa -maxpd 0.5 -tsvout o.tsv; asan U28 "$MUSCLE_ASAN" -uclustpd empty.fa -maxpd 0.5 -tsvout o.tsv; }
want U29 && { run U29 "$MUSCLE" -test_sw_aa 1; }
want U31 && { run U31 "$MUSCLE" -align "$DATA/fa/BB11005" -perm abc -threads 1 -output o.afa; }
want U30 && { run U30 "$MUSCLE" -squeeze_inserts empty.fa -output o.afa; }
want U40 && { run U40 "$MUSCLE" -disperse "$HERE/inputs/disperse_one.efa"; asan U40 "$MUSCLE_ASAN" -disperse "$HERE/inputs/disperse_one.efa"; }
# U41 needs a build with U24 fixed (set MUSCLE_U24FIX); plain upstream hits U24 first.
want U41 && { run U41 "${MUSCLE_U24FIX:-$MUSCLE}" -sweep "$HERE/inputs/accs_blank.txt" -refdir "$DATA/ref_alns" -gridspec "gapopen,-,-2,-1,2/center,-,0,0.5,2";
  mkdir -p bd bout; cp "$DATA/fa/BB11001" "$DATA/fa/BB11009" bd/;
  run U41b "${MUSCLE_U24FIX:-$MUSCLE}" -batch "$HERE/inputs/accs_blank.txt" -indir bd -outdir bout -threads 1; }
printf '%s\n' "$DATA/ref_alns/BB11001" "$DATA/ref_alns/BB11002" > list2.txt
printf '%s\n' "$DATA/ref_alns/BB11001" "$DATA/ref_alns/BB11002" "$DATA/ref_alns/BB11005" "$DATA/ref_alns/BB11007" > list4.txt
printf '((BB11001,BB11002),(BB11005,BB11007));\n' > pt4.nwk
printf 'a\tb\t1.5\na\tc\t0.5\nb\tc\t0.5\n' > upgma5_big.tsv
want U50 && { mkdir -p hd; run U50 "$MUSCLE" -hmmdump hd/ -nt; }
want U51 && { run U51 "$MUSCLE" -align "$DATA/fa/BB11001" -output o.afa -hmmin "$HERE/inputs/hmm_neg.hmm" -threads 1; }
want U52 && { run U52 "$MUSCLE" -align "$DATA/fa/BB11001" -minsuper 2 -output o.afa; run U52b "$MUSCLE" -align "$DATA/mega/BB11001.mega" -minsuper 2 -output o.afa; }
want U53 && { run U53 "$MUSCLE" -pprog list2.txt -output o.afa; run U53b "$MUSCLE" -eadistmx_msas list2.txt -output d.tsv; }
want U54 && { run U54 "$MUSCLE" -pprogt list4.txt -guidetreein pt4.nwk -output o.afa; }
want U55 && { run U55 "$MUSCLE" -profseq "$DATA/ref_alns/BB11001" -input2 "$DATA/fa/BB11002"; }
want U56 && { run U56 "$MUSCLE" -m3ensemble "$DATA/fa/BB11001" -output o.efa; }
# U51 extended: negative cmd-line value, and two zero transitions.
awk 'NR==3{print "T.START_IS\t0";next} NR==4{print "T.START_IL\t0";next} 1' "$HERE/inputs/hmm_neg.hmm" > hmm_zs.hmm
want U51 && { run U51b "$MUSCLE" -align "$DATA/fa/BB11001" -output o.afa -m_is -0.01 -threads 1
              run U51c "$MUSCLE" -align "$DATA/fa/BB11001" -output o.afa -s_is 0 -s_il 0 -threads 1
              run U51d "$MUSCLE" -align "$DATA/fa/BB11001" -output o.afa -hmmin hmm_zs.hmm -threads 1; }
# U60 needs a build with U24 fixed (set MUSCLE_U24FIX); plain upstream hits U24 first.
want U60 && { run U60 "${MUSCLE_U24FIX:-$MUSCLE}" -muscle3 "$DATA/fa/BB11001" -output o.afa -gapopen -1 -center 0 -substmx "$HERE/inputs/substmx_nan.smx"
              run U60b "${MUSCLE_U24FIX:-$MUSCLE}" -muscle3 "$DATA/fa/BB11001" -output o.afa -gapopen nan -center 0
              run U60c "${MUSCLE_U24FIX:-$MUSCLE}" -muscle3 "$DATA/fa/BB11001" -output o.afa -gapopen -1 -center inf; }
printf '>a\nMKV\n>b\nMK\n' > unal.afa; echo "$T/unal.afa" > unal_list.txt
want U61 && { run U61 "$MUSCLE" -make_substmx unal_list.txt -output o.mx; }
want U57 && { run U57 "$MUSCLE" -upgma5 "$HERE/inputs/upgma5_missing.tsv" -output o.nwk; run U57b "$MUSCLE" -upgma5 upgma5_big.tsv -eadist -output o.nwk; }
printf '>a\n-----\n>b\nAC-GT\n' > a2m_allgap.afa
awk '/^>/{p=($1==">1ajs_A")} p' "$DATA/fa/BB11005" > one_1ajs.fa
awk '/^>/{n++} n<=3' "$DATA/ref_alns/BB11005" > sub3.afa
want U32 && { "$MUSCLE" -fa2efa efa_paths.txt -output e.efa >/dev/null 2>&1
              run U32 "$MUSCLE" -letterconf e.efa -ref empty.fa -output o.afa; run U32b "$MUSCLE" -addletterconfseq e.efa -ref empty.fa -output o.afa
              asan U32 "$MUSCLE_ASAN" -letterconf e.efa -ref empty.fa -output o.afa; asan U32c "$MUSCLE_ASAN" -colscore_efa e.efa -ref empty.fa; }
want U33 && { run U33 "$MUSCLE" -make_a2m_refseq a2m_allgap.afa -output o.a2m; asan U33 "$MUSCLE_ASAN" -make_a2m_refseq a2m_allgap.afa -output o.a2m; }
want U34 && { run U34 "$MUSCLE" -transaln three.fa -ref empty.fa -output o.afa; asan U34 "$MUSCLE_ASAN" -transaln three.fa -ref empty.fa -output o.afa; }
want U35 && { run U35 "$MUSCLE" -cmp_msa "$DATA/ref_alns/BB11001" -ref "$DATA/ref_alns/BB11001"; }
want U36 && { run U36 "$MUSCLE" -transalnref "$DATA/ref_alns/BB11005" -input2 one_1ajs.fa -label 1ajs_A -output o.afa; }
want U37 && { run U37 "$MUSCLE" -letterconf_html "$DATA/ref_alns/BB11001" -ref "$DATA/ref_alns/BB11001"; grep -a -A1 Fatal U37.plain.err | tail -1 | sed 's/^/    /'; }
want U38 && { run U38 "$MUSCLE" -trimtoref "$DATA/ref_alns/BB11005" -ref sub3.afa -output o.afa; }
want U39 && { run U39 "$MUSCLE" -align "$DATA/fa/BB11001" -consiters 4294967297 -threads 1 -output o.afa; tr '\r' '\n' < U39.plain.err | grep -a -m1 "100.0% Consistency" | sed 's/^/    /'; }
want U70 && { run U70 "$MUSCLE" -sweep "$HERE/inputs/accs2.txt" -refdir "$DATA/ref_alns" -gridspec ""; asan U70 "$MUSCLE_ASAN" -sweep "$HERE/inputs/accs2.txt" -refdir "$DATA/ref_alns" -gridspec ""; }
want U71 && { run U71 "$MUSCLE" -swmasm "$HERE/inputs/swmasm_feat1.masm" -query "$DATA/mega/BB11001.mega" -output o.tsv
              asan U71 "$MUSCLE_ASAN" -swmasm "$HERE/inputs/swmasm_alpha5.masm" -query "$DATA/mega/BB11001.mega" -output o.tsv; }
want U72 && { run U72 "$MUSCLE" -muscle3 one.fa -output o.afa -treeiters 0; asan U72 "$MUSCLE_ASAN" -muscle3 one.fa -output o.afa -treeiters 0; }
# U80 allocates tens of GB within seconds: manual-only. It runs only when
# named and RUN_UNBOUNDED=1, under a 4 GB address-space limit where the
# shell supports one, and a 10 second timeout.
if [[ "$ONLY" == *" U80 "* ]] && [ "${RUN_UNBOUNDED:-0}" = 1 ]; then
  ( ulimit -v 4000000 2>/dev/null || echo "    (ulimit -v not supported; relying on the timeout)"
    timeout 10 "$MUSCLE" -super4 "$DATA/fa/BB11001" -paircount 0 -output o.afa >U80.plain.out 2>U80.plain.err
    echo "[U80/plain] rc=$?  :: -super4 BB11001 -paircount 0" )
else
  echo "[U80] skipped (manual-only: unbounded allocation; run with RUN_UNBOUNDED=1 ./repro.sh U80)"
fi
printf '((1aab_:0.1,1j46_A:0.2):0.3,(1k99_A:0.4,2lef_A:0.5):0.6);\n' > t4.nwk
want U81 && { run U81 "$MUSCLE" -pprog_tree "$DATA/fa/BB11001" -guidetreein t4.nwk -paircount 1 -output o.afa
              run U81b "$MUSCLE" -super5 "$DATA/fa/BB11005" -paircount 1 -output o.afa; }
awk '/^>/{n++} n<=2' "$DATA/ref_alns/BB11001" > two.afa
awk '/^>/{n++} n<=1' "$DATA/ref_alns/BB11001" > one.afa
want U82 && { run U82 "$MUSCLE" -m3refine two.afa; run U82b "$MUSCLE" -m3refine one.afa; }
want U90 && { run U90 "$MUSCLE" -efastats "$HERE/inputs/efa_fewer_seqs.efa"; asan U90 "$MUSCLE_ASAN" -efastats "$HERE/inputs/efa_fewer_seqs.efa"; }
# U100: ref_alns/BB11001 has '.' gaps; -log avoids U36.
awk '/^>/{p=($1==">1j46_A")} p' "$DATA/fa/BB11001" | sed 's/^>.*/>new/' > add_1j46.fa
awk '/^>/{print;next} {print substr($0,1,10) "--" substr($0,11)}' add_1j46.fa > add_1j46_gap.fa
tr '.' '-' < "$DATA/ref_alns/BB11001" > ref_dash.afa
want U100 && { run U100 "$MUSCLE" -transalnref "$DATA/ref_alns/BB11001" -input2 add_1j46.fa -label 1aab_ -output o.afa -log u100.log
               run U100b "$MUSCLE" -transalnref ref_dash.afa -input2 add_1j46_gap.fa -label 1aab_ -output o.afa -log u100b.log
               run U100c "$MUSCLE" -transalnref ref_dash.afa -input2 add_1j46.fa -label 1aab_ -output o.afa -log u100c.log; }
# U101 needs a build with U24 and U16 fixed (set MUSCLE_U16FIX); plain upstream hits U16 first.
want U101 && { run U101 "${MUSCLE_U16FIX:-$MUSCLE}" -sw sw_ident.fa
               run U101b "${MUSCLE_U16FIX:-$MUSCLE}" -sw sw_ident.fa -log u101.log; }
# U102 needs a build with U24 fixed (set MUSCLE_U24FIX); plain upstream dies in GetGSIByLabel.
awk '/^>/{n++} n<=60' "$DATA/rdrp/rdrp.fa" > r60.fa
want U102 && { for n in 63 64; do
                 run U102_$n "${MUSCLE_U24FIX:-$MUSCLE}" -m3select r60.fa -output m3sel_$n.afa -replicates $n -threads 1
                 [ -s m3sel_$n.afa ] && "$MUSCLE" -msaselfscore3 m3sel_$n.afa 2>&1 | grep -a -m1 MSASelfScore3 | sed 's/^/    /'
               done; }
want U130 && { run U130 "$MUSCLE" -efa_bestconf "$HERE/inputs/efa_highbyte.efa" -output u130.afa; }
want U131 && { run U131 "$MUSCLE" -mega_msas "$DATA/mega/BB11001.mega" -input "$HERE/inputs/mega_msas_long.afa" -output u131_
               asan U131 "$MUSCLE_ASAN" -mega_msas "$DATA/mega/BB11001.mega" -input "$HERE/inputs/mega_msas_long.afa" -output u131a_; }
want U132 && { run U132 "$MUSCLE" -mega_msas "$DATA/mega/BB11001.mega" -input "$HERE/inputs/mega_msas_ok.afa" -output u132_
               head -c 24 u132_AA | od -c | sed -n '1,2p' | sed 's/^/    /'; }
want U170 && { run U170 "$MUSCLE" -align "$HERE/inputs/mega_freq_nan.mega" -output o.afa -threads 1
               run U170b "$MUSCLE" -uclust "$HERE/inputs/mega_freq_nan.mega" -output o.fa -threads 1; }
want U171 && { run U171 "$MUSCLE" -permute_tree "$HERE/inputs/tree_2leaf.nwk" -prefix u171_
               asan U171 "$MUSCLE_ASAN" -permute_tree "$HERE/inputs/tree_2leaf.nwk" -prefix u171a_; }
want U172 && { run U172 "$MUSCLE" -m3refine "$HERE/inputs/m3refine_gaprow.afa"
               asan U172 "$MUSCLE_ASAN" -m3refine "$HERE/inputs/m3refine_gaprow.afa"; }
# U173 needs upstream built with real OpenMP (MUSCLE_OMP); the stubbed build
# is single-threaded. Prints the guide tree of five runs: they differ.
if want U173; then
  if [ -n "${MUSCLE_OMP:-}" ]; then
    for i in 1 2 3 4 5; do
      timeout 120 "$MUSCLE_OMP" -super6 "$DATA/fa/BB11005" -output u173_$i.afa -threads 5 >/dev/null 2>&1
      echo "[U173] run $i guide: $(tr -d '\n' < guide.newick)"
    done
  else
    echo "[U173] skipped (MUSCLE_OMP not set)"
  fi
fi
# U185 and U187 are hidden behind U24 and U13; see ../UPSTREAM_BUGS.md.
want U180 && { run U180 "$MUSCLE" -super5 "$HERE/inputs/super5_inserts.fa" -super5_minea1 .8 -output u180.afa -threads 1
               awk '/^>/{if(s)print s,l;l=$0;s="";next}{s=s $0}END{print s,l}' u180.afa | sort -k2 | cut -c1-20 | sed 's/^/    /'; }
want U181 && { run U181 "$MUSCLE" -uclustpd "$HERE/inputs/protdist_allx.fa" -maxpd 0.5 -tsvout u181.tsv
               tr '\t\n' '= ' < u181.tsv | sed 's/^/    /'; echo
               run U181b "$MUSCLE" -upgma5_msa "$HERE/inputs/protdist_nooverlap.afa" -output u181.nwk
               tr -d '\n' < u181.nwk | sed 's/^/    /'; echo; }
want U182 && { run U182 "$MUSCLE" -super7 "$DATA/fa/BB11005" -guidetreein "$HERE/inputs/super7_13of14.nwk" -shrub_size 4 -output u182.afa
               echo "    sequences in: $(grep -c '>' "$DATA/fa/BB11005"), out: $(grep -c '>' u182.afa)"; }
want U183 && { "$MUSCLE" -align "$DATA/fa/BB11001" -stratified -output u183.efa >/dev/null 2>&1
               for r in 3of4 5of4; do
                 run U183_$r "$MUSCLE" -addconfseq u183.efa -ref "$HERE/inputs/ref_$r.afa" -output o.efa
                 asan U183_$r "$MUSCLE_ASAN" -addconfseq u183.efa -ref "$HERE/inputs/ref_$r.afa" -output o.efa
               done; }
want U184 && { echo "$DATA/ref_alns/BB11005" > u184.txt
               run U184 "$MUSCLE" -make_substmx u184.txt -output u184_all.mx
               run U184b "$MUSCLE" -make_substmx u184.txt -minpctid 100 -maxpctid 100 -output u184_100.mx
               cmp u184_all.mx u184_100.mx && echo "    same matrix with and without the filter"; }
want U186 && { "$MUSCLE" -align "$DATA/fa/BB11001" -stratified -output u186.efa >/dev/null 2>&1
               for g in 0 1; do run U186_$g "$MUSCLE" -letterconf u186.efa -ref "$DATA/ref_alns/BB11001" -max_gap_fract $g -output u186_$g; done
               cmp u186_0 u186_1 && echo "    same output for -max_gap_fract 0 and 1"; }
want U188 && { "$MUSCLE" -align "$HERE/inputs/super7_nt.fa" -output u188_t.afa -guidetreeout u188.nwk >/dev/null 2>&1
               "$MUSCLE" -align "$HERE/inputs/super7_nt.fa" -output u188_align.afa >/dev/null 2>&1
               run U188 "$MUSCLE" -super7 "$HERE/inputs/super7_nt.fa" -guidetreein u188.nwk -output u188.afa
               for f in u188.afa u188_align.afa; do
                 awk '/^>/{if(s)print l,s;l=$0;s="";next}{s=s $0}END{print l,s}' $f | sort > $f.rows; done
               cmp -s u188.afa.rows u188_align.afa.rows || echo "    aligned rows differ from -align"; }
want U189 && { run U189 "$MUSCLE" -addconfseq "$HERE/inputs/conf_29of100.efa" -output u189.efa
               sed -n '2,5p' u189.efa | tr '\n' ' ' | sed 's/^/    /'; echo; }
want U190 && { for l in cluster other; do run U190_$l "$MUSCLE" -super4 "$HERE/inputs/super4_${l}_labels.fa" -output u190_$l.afa -threads 1
                 grep -v '>' u190_$l.afa | tr '\n' ' ' | sed 's/^/    /'; echo; done
               run U190b "$MUSCLE" -super4 "$HERE/inputs/super4_cluster_labels_die.fa" -output u190b.afa -threads 1; }
# U191 needs real OpenMP (MUSCLE_OMP). Prints how often each output occurred.
if want U191; then
  if [ -n "${MUSCLE_OMP:-}" ]; then
    for i in $(seq 1 15); do
      timeout 120 "$MUSCLE_OMP" -uclustpd "$HERE/inputs/uclustpd_race.fa" -maxpd 0.3 -tsvout u191_$i.tsv -threads 4 >/dev/null 2>&1
      cksum < u191_$i.tsv
    done | sort | uniq -c | sed 's/^/[U191] /'
  else
    echo "[U191] skipped (MUSCLE_OMP not set)"
  fi
fi
want U192 && { awk 'BEGIN{for(i=0;i<70000;i++) print ">s" i "\nMK"}' > u192r.fa
               awk 'BEGIN{for(i=0;i<70000;i++) print ">s" i "\n" (i%2 ? "MK-" : "-MK")}' > u192t.fa
               run U192 "$MUSCLE" -qscore u192t.fa -ref u192r.fa
               grep -a -h "Q=" U192.plain.out U192.plain.err | head -1 | sed 's/^/    /'; }
# U193 allocates tens of GB; macOS ignores ulimit -v.
if want U193; then
  if [ "${RUN_UNBOUNDED:-0}" = 1 ]; then run U193 "$MUSCLE" -align "$HERE/inputs/mega_hugecount.mega" -output o.afa
  else echo "[U193] skipped (unbounded allocation; run with RUN_UNBOUNDED=1)"; fi
fi
want U195 && { run U195 "$MUSCLE" -align "$HERE/inputs/transaln_ref.afa" -stratified -replicates 1073741825 -output u195.efa
               echo "    replicates written: $(grep -c '^<' u195.efa)"; }
want U196 && { echo "$DATA/ref_alns/BB11005" > u196.txt; run U196 "$MUSCLE" -make_substmx u196.txt; }
want U197 && { awk 'BEGIN{for(i=0;i<300000;i++) printf "[x]"; print "(a:1,b:1);"}' > u197.nwk
               run U197 "$MUSCLE" -guide_tree_join_order u197.nwk -output o.txt; }
want U198 && { tr U T < "$HERE/inputs/polyu.fa" > u198_dna.fa; cp "$HERE/inputs/polyu.fa" u198_rna.fa
               for x in rna dna; do run U198_$x "$MUSCLE" -protdists u198_$x.fa -output u198_$x.tsv
                 tr '\t' ' ' < u198_$x.tsv | sed 's/^/    distance: /'; done; }
# U199 needs a Mega file with several clusters; see ../UPSTREAM_BUGS.md.
want U200 && { printf '>a\nMKVLAAGCDEFHI\n>b\nMKVLSAGCDEYHI\n' > u200_1.afa; printf '>b\nMKVLSAGCDEYHI\n>a\nMKVLAAGCDEFHI\n' > u200_2.afa
               printf 'u200_1.afa\nu200_1.afa\n' > u200_same.txt; printf 'u200_1.afa\nu200_2.afa\n' > u200_swap.txt
               for x in same swap; do run U200_$x "$MUSCLE" -make_substmx u200_$x.txt -output u200_$x.mx -log u200_$x.log
                 grep -a -m1 '^A:' u200_$x.log | cut -c1-20 | sed 's/^/    count /'; done; }
want U201 && { "$MUSCLE" -align "$DATA/fa/BB11001" -stratified -output u201.efa >/dev/null 2>&1
               awk '/^>/{print;next}{print tolower($0)}' "$DATA/ref_alns/BB11001" > u201_ref.afa
               run U201 "$MUSCLE" -colscore_efa u201.efa -ref u201_ref.afa
               cat U201.plain.out U201.plain.err | grep -a -m1 nan | sed 's/^/    /'; }
want U202 && { { echo '<one'; cat "$DATA/ref_alns/BB11001"; } > u202.efa
               "$MUSCLE" -addconfseq u202.efa -output u202_1.efa >/dev/null 2>&1
               run U202 "$MUSCLE" -addconfseq u202_1.efa -output u202_2.efa
               echo "    rows named _conf_: $(grep -c '^>_conf_$' u202_2.efa)"
               run U202b "$MUSCLE" -efastats u202_2.efa -log u202.log; }
want U203 && { run U203 "$MUSCLE" -profalign "$HERE/inputs/nt_gapped_a.afa" -input2 "$HERE/inputs/nt_gapped_b.afa" -output u203.afa
               cmp -s u203.afa "$HERE/inputs/nt_gapped_expected.afa" || echo "    not the alignment of the nucleotide model"; }
# U204-U208 are hidden behind U11, U24, U25, U56 and U55; see ../UPSTREAM_BUGS.md.
want U209 && { run U209 "$MUSCLE" -uclust "$HERE/inputs/uclust_similar.fa" -minea 0.9 -output u209.fa
               echo "    centroids: $(grep -c '>' u209.fa)"; }
want U210 && { "$MUSCLE" -align "$HERE/inputs/super7_nt.fa" -hmmout u210_nt.hmm -output u210_nt.afa >/dev/null 2>&1
               [ -s u210_nt.hmm ] || "$MUSCLE" -super5 "$HERE/inputs/super7_nt.fa" -hmmout u210_nt.hmm -output u210_nt.afa >/dev/null 2>&1
               run U210 "$MUSCLE" -align "$DATA/fa/BB11001" -hmmin u210_nt.hmm -output u210.afa; }
want U211 && { printf '>a b\nMKVLAAGIV\n>c\nMKVIAAGIV\n>d\nMKVIAGIV\n' > u211.fa
               "$MUSCLE" -align u211.fa -guidetreeout u211.nwk -output u211.afa >/dev/null 2>&1
               run U211 "$MUSCLE" -super7 u211.fa -guidetreein u211.nwk -output u211b.afa; }
want U212 && { mkdir -p u212; printf '>a\nMK---\n>b\n---VL\n' > u212/x; awk '/^>/{print;next}{print toupper($0)}' "$DATA/ref_alns/BB11001" > u212/y
               printf 'x\ny\n' > u212.txt; run U212 "$MUSCLE" -qscoredir u212.txt -testdir u212/ -refdir u212/ -output u212.tsv
               grep -a -i nan u212.tsv U212.plain.out | head -2 | sed 's/^/    /'; }
want U213 && { cat "$HERE/inputs/conf_29of100.efa" | "$MUSCLE" -efastats /dev/stdin -log u213.log 2>&1 | grep -a 'Invalid EFA' | sed 's/^/[U213] /'; }
want U214 && { run U214 "$MUSCLE" -super4 "$DATA/fa/BB11001" -perm all -output u214.afa
               echo "    output bytes: $(wc -c < u214.afa)"; }
# U215 and U218 are hidden behind U24.
want U216 && { "$MUSCLE" -super5 "$DATA/fa/BB11001" -hmmout u216_a.hmm -output u216.afa >/dev/null 2>&1
               run U216 "$MUSCLE" -super5 "$DATA/fa/BB11001" -m_is .06 -hmmout u216_b.hmm -output u216.afa
               cmp -s u216_a.hmm u216_b.hmm && echo "    same -hmmout file with and without -m_is .06"; }
want U217 && { run U217 "$MUSCLE" -super4 "$DATA/fa/BB11005" -input_order -output u217.afa -threads 1
               [ "$(grep '>' u217.afa)" = "$(grep '>' "$DATA/fa/BB11005")" ] || echo "    rows are not in input order"; }
want U219 && { "$MUSCLE" -align "$DATA/fa/BB11007" -stratified -output u219.efa >/dev/null 2>&1
               run U219 "$MUSCLE" -efastats u219.efa -ref "$DATA/ref_alns/BB11007" -log u219.log
               grep -a 'none.0' u219.log | head -1 | sed 's/^/    /'
               run U219b "$MUSCLE" -qscore_efa u219.efa -ref "$DATA/ref_alns/BB11007" -output u219.tsv
               head -1 u219.tsv | sed 's/^/    /'; }
want U220 && { printf '>a\nMKVL--\n>b\n--VLAG\n' > u220r.fa; printf '>a\nMKVL----\n>b\n----VLAG\n' > u220t.fa
               for c in qscore2 qscore; do run U220_$c "$MUSCLE" -$c u220t.fa -ref u220r.fa
                 cat U220_$c.plain.out U220_$c.plain.err | grep -a -m1 'Q=' | sed 's/^/    /'; done; }
want U221 && { run U221 "$MUSCLE" -align "$DATA/fa/BB11001" -stratified -replicates 1 -output u221.efa
               echo "    replicates: $(grep -c '^<' u221.efa)"; }
want U222 && { python3 -c "
for i in range(200): print('>s%d\n%s' % (i, 'M' + ('-' if i < 101 else 'K')))" > u222.afa
               run U222 "$MUSCLE" -msastats u222.afa
               grep -a 'Cols with <' U222.plain.err | tail -1 | sed 's/^/    /'; }
want U223 && { awk '/^>/{n++} n<=2' "$DATA/ref_alns/BB11009" > u223a.dot; awk '/^>/{n++} n>2' "$DATA/ref_alns/BB11009" > u223b.dot
               for x in a b; do sed '/^>/!s/\./-/g' u223$x.dot > u223$x.afa; done
               run U223 "$MUSCLE" -profalign u223a.afa -input2 u223b.afa -output u223_1.afa
               run U223b "$MUSCLE" -profalign u223a.dot -input2 u223b.dot -output u223_2.afa
               sed '/^>/!s/\./-/g' u223_2.afa | cmp -s - u223_1.afa || echo "    . and - give different alignments"; }
want U224 && { printf '<x.0\n>a\nMKLVW\n>b\nMKLVW\n<x.1\n>a\nM-KLVW\n>b\n-MKLVW\n<x.2\n>a\nM-KLVW\n>b\n-MKLVW\n' > u224.efa
               printf '>a\nMKLVW\n>b\nMKLVW\n' > u224.ref
               run U224 "$MUSCLE" -letterconf u224.efa -ref u224.ref -output u224.afa -jalview u224.jv
               grep '^-' u224.jv | sed 's/^/    /'; }
want U225 && { printf '>a\nMK..\n>b\nMKVL\n>c\nMKVL\n' > u225.afa; run U225 "$MUSCLE" -strip_gappy u225.afa -max_gap_fract_row .3 -output u225.out
               echo "    rows kept: $(grep -c '>' u225.out) (2 with -)"; }
want U226 && { echo '((a:1,(b:1,c:1):1):1,d:1);' > u226.nwk; for i in 0 1 2 3 4 5 6; do printf '%d\tn%d\n' $i $i; done > u226.txt
               for r in "" -right; do run U226$r "$MUSCLE" -tree_subset_nodes u226.nwk -nodes u226.txt $r -output u226$r.out; done
               cmp -s u226.out u226-right.out && echo "    same tree with and without -right"; }
want U227 && { printf '>a\nmkWWacWWkl\n>b\nmkWW--WWkl\n>c\nmkWW--WWkl\n' > u227.afa
               run U227 "$MUSCLE" -squeeze_inserts u227.afa -max_gap_fract .5 -output u227.out; sed -n 2p u227.out | sed 's/^/    /'; }
want U228 && { printf '>a\nMK---VLAGHKRIVWLDEF\n>b\nMK-----AGIVWWLDSPEF\n>c\nMKVL--NAGWIVRLDEFKK\n' > u228g.fa
               sed '/^>/!s/-//g' u228g.fa > u228u.fa   # -muscle3 fails earlier, see U24
               for x in g u; do run U228$x "$MUSCLE" -protdists u228$x.fa -output u228$x.tsv; sort u228$x.tsv | sed 's/^/    /'; done; }
want U229 && { awk '/^>/{n++; if(n%4==1) print; k=0; next} n%4==1 && !k {print substr($0,1,50); k=1}' "$DATA/rdrp/rdrp.fa" | head -3000 > u229.fa
               for i in 1 2 3; do mkdir -p u229_$i; run U229_$i "$MUSCLE" -eacluster u229.fa -minea .9 -threads 8 -output u229_$i/c@
                 echo "    centroids: $(ls u229_$i | wc -l)"; done; }
want U230 && { G='>a\nMKVLAG\n>b\nMKVLAG\n'; printf "<good1\n$G<good2\n$G<good3\n$G<bad\n>a\nMKVLAG------.....\n>b\n------MKVLAG.....\n" > u230.efa
               run U230 "$MUSCLE" -maxcc u230.efa -output u230.afa
               cat U230.plain.out U230.plain.err | grep -a -m1 'best' | sed 's/^/    /'; }
want U231 && { for g in - .; do printf ">a\nMKVLA${g}WQE\n>b\nMKV${g}AHWQE\n" > u231$g.afa; echo u231$g.afa > u231$g.txt
               run U231$g "$MUSCLE" -make_substmx u231$g.txt -output u231$g.mx -log u231$g.log; done
               cmp -s u231-.mx u231..mx || echo "    . and - give different matrices"; }
want U232 && { M="$DATA/mega/BB11001.mega"; awk -F'\t' 'BEGIN{OFS=FS} NR==1{$3=2} /^chain\t/{if(++n>2) exit} {print}' "$M" > u232.mega
               awk -F'\t' 'BEGIN{OFS=FS} NF==4 && $3 ~ /^[0-9]+$/ && $4 ~ /^0\./ && $2 ~ /[A-Z]/ && NR>1 {$4=1} {print}' u232.mega > u232w.mega
               run U232 "$MUSCLE" -mega2 u232.mega -output u232.afa; run U232w "$MUSCLE" -mega2 u232w.mega -output u232w.afa
               cmp -s u232.afa u232w.afa || echo "    setting the weights in the file to 1 changes the alignment"; }
want U233 && { "$MUSCLE" -masm_train "$HERE/inputs/masm_six_letters.afa" -input "$HERE/inputs/masm_six_letters.mega" -output u233.masm >/dev/null 2>&1
               run U233 "$MUSCLE" -swmasm u233.masm -query "$HERE/inputs/masm_six_letters.mega" -output u233.tsv; }
want U234 && run U234 "$MUSCLE" -masm_train "$DATA/ref_alns/BB11001" -input "$DATA/mega/BB11001.mega" -output u234.masm
want U235 && { I=ACDEFGHIKLMNPQRSTVWY; i=$(echo $I | tr A-Z a-z); printf ">a\n$I$I\n>b\nMMDEFGHIKLMNPQRSTVWY$I\n" > u235l.afa; printf ">a\nACDEF$i$i$i\n>b\nACDEF$i$i$i\n" > u235s.afa
               printf 'u235l.afa\nu235s.afa\n' > u235.txt; echo u235s.afa > u235s.txt
               run U235 "$MUSCLE" -make_substmx u235.txt -output u235.mx; "$MUSCLE" -make_substmx u235s.txt -output u235s.mx >/dev/null 2>&1
               cmp -s u235.mx u235s.mx && echo "    only the short alignment was counted"; }
want U236 && { echo '(((L4:0.1,L7:0.823):0.1,L6:0.399):0.179,(((L1:0.1,L3:0.657):0.551,(L5:2,L0:0.626):0.0907):0.1,L2:0.403):0.582);' > u236.nwk
               run U236 "$MUSCLE" -permute_tree u236.nwk -prefix u236_; }
# U237 is hidden behind U24.
want U238 && { printf 'A\tB\t1\nA\tC\t10\nB\tC\t1.5\nC\tD\t2\nA\tD\t10\nB\tD\t10\n' > u238.tsv
               run U238 "$MUSCLE" -upgma5 u238.tsv -linkage max -output u238.nwk; tr -d '\n' < u238.nwk | sed 's/^/    /'; echo; }
want U239 && { printf '>a\nMKWVACD\n>b\nMKWQACF\n>c\nACDW\n>d\nACDY\n' > u239.fa
               mkdir -p u239; run U239 "$MUSCLE" -eacluster u239.fa -minea .5 -threads 1 -output u239/c@
               echo "    clusters: $(ls u239 | wc -l) (1 expected)"; }
want U240 && { run U240 "$MUSCLE" -muscle3 "$DATA/fa/BB11005" -muscle3_randomorder -randseed 2 -output u240.afa
               "$MUSCLE" -qscore u240.afa -ref "$DATA/ref_alns/BB11005" 2>&1 | grep -a -m1 'Q=' | sed 's/^/    /'; }
want U241 && { printf '>a\nW\n' > u241a.afa; printf '>b\nWFA\n>c\nVWV\n' > u241b.afa
               run U241 "$MUSCLE" -profprof3 u241a.afa -input2 u241b.afa -output u241.afa; sed -n 2p u241.afa | sed 's/^/    /'; }
# U242 is not reachable from the command line.
echo
echo "outputs kept in $T"
