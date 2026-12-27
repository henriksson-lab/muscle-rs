// Generated translation scaffold. Regenerate from CCC output when needed.
#[allow(unused_imports)]
use crate::*;

/// Aligns the pair `(index1, index2)` and stores the joined MSA in a new slot.
#[track_caller]
pub fn p_prog_align_and_join<FAlignMSAsFlat>(
    pp: &mut PProg,
    index1: uint,
    index2: uint,
    mut align_msas_flat: FAlignMSAsFlat,
) where
    FAlignMSAsFlat: FnMut(&str, &MultiSequence, &MultiSequence, uint, &mut String) -> f32,
{
    p_prog_align_and_join_with_savedir(
        pp,
        index1,
        index2,
        None,
        |label, msa1, msa2, pair_count, path| align_msas_flat(label, msa1, msa2, pair_count, path),
    );
}

/// Aligns and joins, optionally dumping the joined MSA like C++ `-savedir`.
#[track_caller]
pub fn p_prog_align_and_join_with_savedir<FAlignMSAsFlat>(
    pp: &mut PProg,
    index1: uint,
    index2: uint,
    savedir: Option<&str>,
    mut align_msas_flat: FAlignMSAsFlat,
) where
    FAlignMSAsFlat: FnMut(&str, &MultiSequence, &MultiSequence, uint, &mut String) -> f32,
{
    p_prog_align_and_join_impl(
        pp,
        index1,
        index2,
        savedir,
        false,
        |label, msa1, msa2, pair_count, path| align_msas_flat(label, msa1, msa2, pair_count, path),
    );
}

/// C++ `PProg::AlignAndJoin` diagnostic mode for command paths with global input installed.
#[track_caller]
pub fn p_prog_align_and_join_strict_with_savedir<FAlignMSAsFlat>(
    pp: &mut PProg,
    index1: uint,
    index2: uint,
    savedir: Option<&str>,
    mut align_msas_flat: FAlignMSAsFlat,
) where
    FAlignMSAsFlat: FnMut(&str, &MultiSequence, &MultiSequence, uint, &mut String) -> f32,
{
    p_prog_align_and_join_impl(
        pp,
        index1,
        index2,
        savedir,
        true,
        |label, msa1, msa2, pair_count, path| align_msas_flat(label, msa1, msa2, pair_count, path),
    );
}

#[track_caller]
fn p_prog_align_and_join_impl<FAlignMSAsFlat>(
    pp: &mut PProg,
    index1: uint,
    index2: uint,
    savedir: Option<&str>,
    strict_diagnostics: bool,
    mut align_msas_flat: FAlignMSAsFlat,
) where
    FAlignMSAsFlat: FnMut(&str, &MultiSequence, &MultiSequence, uint, &mut String) -> f32,
{
    pp.join_msa_indexes1.push(index1);
    pp.join_msa_indexes2.push(index2);

    let msa1 = p_prog_get_msa(pp, index1).clone();
    let msa2 = p_prog_get_msa(pp, index2).clone();
    if strict_diagnostics {
        assert_same_labels("pprog2.cpp", 14, &msa1);
        assert_same_labels("pprog2.cpp", 15, &msa2);
    }
    let _msa_label1 = pp.msa_labels[index1 as usize].clone();
    let _msa_label2 = pp.msa_labels[index2 as usize].clone();
    let progress_str = format!("Join {} / {}", pp.join_index + 1, pp.join_count);

    let mut path = String::new();
    align_msas_flat(&progress_str, &msa1, &msa2, pp.target_pair_count, &mut path);

    let _msa_label12 = format!("Join_{}", pp.join_index + 1);
    let mut msa12 = MultiSequence::default();
    align_ms_as_by_path(&msa1, &msa2, &path, &mut msa12);
    if strict_diagnostics {
        assert_seqs_eq("pprog2.cpp", 30, &msa1, &msa12);
        assert_seqs_eq("pprog2.cpp", 31, &msa2, &msa12);
        assert_same_seqs_join("pprog2.cpp", 32, &msa1, &msa2, &msa12);
        assert_same_labels("pprog2.cpp", 33, &msa12);
    }

    if index1 >= pp.input_msa_count {
        pp.msas[index1 as usize] = None;
    }
    if index2 >= pp.input_msa_count {
        pp.msas[index2 as usize] = None;
    }

    let new_msa_index = pp.input_msa_count + pp.join_index;
    p_prog_set_msa(pp, new_msa_index, &msa12);
    if let Some(savedir) = pprog_join_savedir(savedir) {
        let mut prefix = savedir.to_string();
        dirize(&mut prefix);
        let join_file_name = format!("{prefix}join{}", pp.join_index);
        let _ = progress_log(&format!("Writing join MSA: {join_file_name}\n"));
        multi_sequence_write_mfa(&msa12, &join_file_name);
    }
}

static PPROG_SAVEDIR: std::sync::Mutex<Option<String>> = std::sync::Mutex::new(None);

/// Sets C++ `-savedir`: every PProg join (`PProg::AlignAndJoin`,
/// `PProg::JoinByPrecomputedPath`) then writes `SAVEDIR/joinN`, whichever
/// command runs it (`-pprog*`, `-super4/5/6/7`, ...).
pub fn set_pprog_savedir(savedir: Option<String>) {
    *PPROG_SAVEDIR
        .lock()
        .unwrap_or_else(std::sync::PoisonError::into_inner) = savedir;
}

/// The join-dump directory: `explicit` if given, else `-savedir`. Marks
/// the option used when there is one (C++ reads `opt(savedir)` per join).
pub(crate) fn pprog_join_savedir(explicit: Option<&str>) -> Option<String> {
    let savedir = explicit.map(str::to_string).or_else(|| {
        PPROG_SAVEDIR
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
            .clone()
    });
    if savedir.is_some() {
        set_cmd_opt_used("savedir");
    }
    savedir
}

/// Runs PProg with a pre-specified join order (lists of paired indices).
#[track_caller]
pub fn p_prog_run2<FAlignAndJoin>(
    pp: &mut PProg,
    indexes1: &[uint],
    indexes2: &[uint],
    mut align_and_join: FAlignAndJoin,
) where
    FAlignAndJoin: FnMut(&mut PProg, uint, uint),
{
    assert!(pp.input_msa_count > 0);
    pp.join_count = pp.input_msa_count - 1;
    pp.node_count = pp.input_msa_count + pp.join_count;

    if indexes1.len() as uint != pp.join_count {
        myassertfail("SIZE(Indexes1) == m_JoinCount", "pprog2.cpp", 65);
    }
    if indexes2.len() as uint != pp.join_count {
        myassertfail("SIZE(Indexes2) == m_JoinCount", "pprog2.cpp", 66);
    }
    validate_join_order(indexes1, indexes2);

    pp.join_index = 0;
    while pp.join_index < pp.join_count {
        let index1 = indexes1[pp.join_index as usize];
        let index2 = indexes2[pp.join_index as usize];
        align_and_join(pp, index1, index2);
        pp.join_index += 1;
    }
}

/// Implements the `pprog2` subcommand: reads MSAs and an explicit join order, runs PProg.
#[track_caller]
pub fn cmd_pprog2<FAlignMSAsFlat>(
    list_file_name: &str,
    joins_file_name: &str,
    output_file_name: &str,
    target_pair_count: Option<uint>,
    savedir: Option<&str>,
    mut align_msas_flat: FAlignMSAsFlat,
) -> PProg
where
    FAlignMSAsFlat: FnMut(&str, &MultiSequence, &MultiSequence, uint, &mut String) -> f32,
{
    let text = read_text_file_or_die(list_file_name);
    let msa_file_names = text
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty())
        .map(ToString::to_string)
        .collect::<Vec<_>>();
    if !(msa_file_names.len() > 1) {
        myassertfail("MSACount > 1", "pprog2.cpp", 85);
    }

    let mut pp = PProg {
        target_pair_count: 2000,
        ..PProg::default()
    };
    if let Some(pair_count) = target_pair_count {
        pp.target_pair_count = pair_count;
    }

    let _is_nucleo = p_prog_load_ms_as(&mut pp, &msa_file_names);
    set_alpha_l209(if _is_nucleo {
        ALPHA::ALPHA_Nucleo
    } else {
        ALPHA::ALPHA_Amino
    });
    init_probcons();

    let joins_text = read_text_file_or_die(joins_file_name);
    let mut indexes1 = Vec::new();
    let mut indexes2 = Vec::new();
    for line in joins_text
        .lines()
        .map(str::trim)
        .filter(|line| !line.is_empty())
    {
        let fields = split(line, '\t');
        if !(fields.len() == 2) {
            myassertfail("SIZE(Fields) == 2", "pprog2.cpp", 105);
        }
        indexes1.push(str_to_uint_l1278(&fields[0], false));
        indexes2.push(str_to_uint_l1278(&fields[1], false));
    }

    p_prog_run2(&mut pp, &indexes1, &indexes2, |pp, index1, index2| {
        p_prog_align_and_join_strict_with_savedir(
            pp,
            index1,
            index2,
            savedir,
            |label, msa1, msa2, pair_count, path| {
                align_msas_flat(label, msa1, msa2, pair_count, path)
            },
        );
    });

    let final_msa = p_prog_get_final_msa(&pp).clone();
    multi_sequence_write_mfa(&final_msa, output_file_name);
    pp
}
