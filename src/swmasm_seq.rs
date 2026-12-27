// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Fast Smith-Waterman of a MASM against a single sequence with affine
/// gaps; returns score, endpoints and traceback string.
#[track_caller]
pub fn sw_fast_masm_seq(
    mem: &mut XDPMem,
    a: &MASM,
    b: &Sequence,
    open: f32,
    ext: f32,
) -> (f32, uint, uint, uint, uint, String) {
    let smx = masm_make_s_mx_sequence(a, b);
    sw_fast_s_mx(mem, &smx, -open, -ext)
}

/// CLI entry point: build a MASM from an MSA, save it, then align every
/// query sequence in `fasta_file_name` against the MASM.
#[track_caller]
pub fn cmd_swmasm_seq<FLoadMega>(
    aln_file_name: &str,
    mega_file_name: &str,
    fasta_file_name: &str,
    output_file_name: &str,
    mut load_mega: FLoadMega,
) -> String
where
    FLoadMega: FnMut(&str),
{
    load_mega(mega_file_name);

    let mut aln = MultiSequence::default();
    multi_sequence_load_mfa_l8(&mut aln, aln_file_name, false);

    let gap_open = 4.0_f32;
    let gap_ext = 0.5_f32;

    let mut m = MASM::default();
    masm_from_msa(&mut m, &aln, "FomMSA", gap_open, gap_ext);
    masm_to_file_l150(&m, output_file_name);

    let mut query = MultiSequence::default();
    // C++ `Query.FromFASTA(FaFN)`: stripGaps defaults to false.
    multi_sequence_load_mfa_l8(&mut query, fasta_file_name, false);

    let mut mem = XDPMem::default();
    let mut out = String::new();
    let format_g3 = |d: f32| -> String { c_fmt_g(f64::from(d), 3) };
    for q in &query.seqs {
        let (score, loi, loj, _leni, _lenj, path) =
            sw_fast_masm_seq(&mut mem, &m, q, gap_open, gap_ext);
        // With no hit upstream logs its uninitialised Loi/Loj, which come
        // out as 0; the Rust aligner reports UINT_MAX there.
        let loi = if loi == uint::MAX { 0 } else { loi };
        let loj = if loj == uint::MAX { 0 } else { loj };
        // %16.16s: bytes (lossy if a character is cut), padded by bytes.
        let label = c_fmt_s(&q.label, 16, 16);
        let query_log = format!(
            "{:>10}  {}  {:7}  {:7}  {}\n\n",
            format_g3(score),
            label,
            loi,
            loj,
            path
        );
        log(&query_log);
        out.push_str(&query_log);
    }
    out
}
