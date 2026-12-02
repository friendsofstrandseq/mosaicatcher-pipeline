"""Run detection and Strand-seq plate classification (runs.py)."""

import pytest

from conftest import make_aviti_run, make_illumina_run
from runs import (
    AVITI,
    plate_reference,
    run_override_groups,
    ILLUMINA,
    EXCLUDED_PLATE_NAME_RE,
    PlateStats,
    RunInfo,
    classify_run,
    detect_platform,
    exclusion_reason,
    link_illumina_run,
    run_overrides,
    years_to_scan,
)


@pytest.mark.parametrize(
    "folder, platform, run_id",
    [
        ("2026-03-07_AV233002_Hasenfeld_2441597930", AVITI, "2026-03-07_AV233002"),
        ("2025-04-23_AV233002_Benito_2410470138", AVITI, "2025-04-23_AV233002"),
        ("2026-04-13-AAJ2CLFM5", ILLUMINA, "2026-04-13-AAJ2CLFM5"),
        ("2025-01-31-HMVHVAFX7", ILLUMINA, "2025-01-31-HMVHVAFX7"),
        ("2026-06-08-SC2136969-SC3", ILLUMINA, "2026-06-08-SC2136969-SC3"),
    ],
)
def test_detect_platform_and_run_id(tmp_path, folder, platform, run_id):
    assert detect_platform(folder) == platform
    info = RunInfo.from_path(tmp_path / folder)
    assert info.platform == platform
    assert info.run_id == run_id


@pytest.mark.parametrize(
    "folder", ["README.txt", "2026-03-07", "old_runs", "2026-03-07_AV233002", "2026_03_07-X"]
)
def test_non_run_folders_are_ignored(tmp_path, folder):
    assert detect_platform(folder) is None
    assert RunInfo.from_path(tmp_path / folder) is None


def test_years_to_scan_includes_current_year():
    assert years_to_scan(2025, 2026) == [2025, 2026]
    assert years_to_scan(2025, 2027) == [2025, 2026, 2027]
    assert years_to_scan(2026, 2026) == [2026]


# Plate names seen in 2025-2026 runs on seneca.
STRANDSEQ_PLATES = [
    "AliceHelaSupertBIBR10DMNI",
    "AliceMCF10AALT17Dctrlp1",
    "BostonRPE1WTp53mixedPlatep1",
    "RPE1WTMCF10AWTmixedPlateNuclearFractionp1p1",
    "BJ5TACTRLs2p1",
    "IMR90MNIp1",
    "MAGICBJ5aMNIp1",
    "ckaml4187resortp1",
    "HelagRNA13p1",
    "OrlenaHeLagRNA4p2",
    "HelaNogRNAp1",
    "NikMKNchromophagySistersp1",
    "MKN_chromophagy_030326",
    "PDAC652l",
    "ColucciEZH2KOHOx9A30dp1",
    "MarinaPellmanBostonRPE1p53koInducedMNIp1",
]
NON_STRANDSEQ_PLATES = [
    "EvaWholeCellsAndNucleiMCF10ARPE1SMARTStrandSeqp1",
    "mixMCF10ARPE1p1_SMARTStrandSeq_UDISet2_SC",
    "PTAUV",
    "PTAnonUV",
    "sciL3RPE1p1",
    "AmpliSeqPanelp1",
    "MCF10ARNAseqp1",
    "HeLaRNA-seqp1",
]


@pytest.mark.parametrize("plate", STRANDSEQ_PLATES)
def test_strandseq_plate_names_are_kept(plate):
    assert EXCLUDED_PLATE_NAME_RE.search(plate) is None
    assert exclusion_reason(plate, PlateStats(n_libs=96), 16) is None


@pytest.mark.parametrize("plate", NON_STRANDSEQ_PLATES)
def test_non_strandseq_plate_names_are_excluded(plate):
    assert "non-Strand-seq name" in exclusion_reason(plate, PlateStats(n_libs=96), 16)


@pytest.mark.parametrize(
    "app, excluded",
    [
        ("De Novo-Seq", False),
        ("Strand-Seq", False),
        ("AmpliSeq", True),
        ("gRNA-20 bases", True),
        ("RNA-Seq", True),
    ],
)
def test_application_filter(app, excluded):
    reason = exclusion_reason("SomePlatep1", PlateStats(n_libs=96, applications={app}), 16)
    assert (reason is not None) == excluded


def test_min_libs_threshold():
    assert exclusion_reason("Platep1", PlateStats(n_libs=24), 16) is None
    assert exclusion_reason("Platep1", PlateStats(n_libs=16), 16) is None
    assert "8 libraries" in exclusion_reason("Platep1", PlateStats(n_libs=8), 16)


def test_classify_aviti_run(seq_root):
    run = make_aviti_run(
        seq_root / "2025",
        "2025-08-01_AV233002_Benito_2450528397",
        {"MarinaFixedRPE1withMAGICp2": 96, "NikMKNchromophagySistersp1": 24, "Tinyp1": 8},
        extra_dirs=("Treated", "Untreated"),
    )
    plan = classify_run(RunInfo.from_path(run))
    assert plan.kept == ["MarinaFixedRPE1withMAGICp2", "NikMKNchromophagySistersp1"]
    assert set(plan.excluded) == {"Tinyp1"}
    assert plan.paired_end is True
    assert plan.plates["MarinaFixedRPE1withMAGICp2"].n_libs == 96
    assert len(plan.plates["NikMKNchromophagySistersp1"].cell_entries) == 24


def test_classify_aviti_run_without_indexed_libraries(seq_root):
    run = make_aviti_run(
        seq_root / "2026", "2026-05-29_AV233002_Benito_2539678515", {},
        extra_dirs=("Treated", "Untreated"),
    )
    plan = classify_run(RunInfo.from_path(run))
    assert plan.kept == [] and plan.plates == {}


def test_single_end_aviti_run(seq_root):
    run = make_aviti_run(
        seq_root / "2026", "2026-07-13_AV233002_Benito_2545418691",
        {"AliceHeLaSuperTMNIp1": 96}, paired=False,
    )
    plan = classify_run(RunInfo.from_path(run))
    assert plan.kept == ["AliceHeLaSuperTMNIp1"]
    assert plan.paired_end is False
    assert run_overrides(plan, RunInfo.from_path(run))["paired_end"] is False


def test_classify_illumina_run_and_links(seq_root, tmp_path):
    run = make_illumina_run(
        seq_root / "2026", "2026-04-13-AAJ2CLFM5",
        {"AliceHelaSupertBIBR10DMNI": 96, "AliceHelaSupertMNI": 96},
    )
    info = RunInfo.from_path(run)
    plan = classify_run(info)
    assert plan.kept == ["AliceHelaSupertBIBR10DMNI", "AliceHelaSupertMNI"]
    assert plan.plates["AliceHelaSupertMNI"].n_libs == 96
    assert plan.plates["AliceHelaSupertMNI"].n_files == 192  # .md5 not counted
    assert plan.plates["AliceHelaSupertMNI"].applications == {"De Novo-Seq"}
    assert run_overrides(plan, info) == {
        "samples_to_process": ["AliceHelaSupertBIBR10DMNI", "AliceHelaSupertMNI"],
        "paired_end": True,
    }

    dest = tmp_path / "dest" / info.run_id
    assert link_illumina_run(info, plan, dest) == 384
    fq = dest / "AliceHelaSupertMNI" / "fastq"
    # Same cell names as the pipeline's genecore mode: {plate}PE20{idx}{nn}.{read}
    r1 = fq / "AliceHelaSupertMNIPE20301.1.fastq.gz"
    assert r1.is_symlink()
    assert r1.resolve().name.endswith("lane1AliceHelaSupertMNIPE20301_1_sequence.txt.gz")
    assert (fq / "AliceHelaSupertMNIPE20396.2.fastq.gz").exists()
    assert len(list(fq.iterdir())) == 192
    assert link_illumina_run(info, plan, dest) == 384  # idempotent


def test_illumina_application_filter_per_plate(seq_root):
    run = make_illumina_run(
        seq_root / "2025", "2025-03-24-HK7V5AFX7",
        {"KarinGraz353R273HWTp3": 96, "PanelLibp1": 48},
        application={"KarinGraz353R273HWTp3": "Strand-Seq", "PanelLibp1": "AmpliSeq"},
    )
    plan = classify_run(RunInfo.from_path(run))
    assert plan.kept == ["KarinGraz353R273HWTp3"]
    assert "AmpliSeq" in plan.excluded["PanelLibp1"]


def test_illumina_bulk_run_has_no_plate(seq_root):
    run = make_illumina_run(
        seq_root / "2026", "2026-11-18-AAJGMV3M5", {},
        bulk_files=("parentA", "parentB", "setAamplif"),
    )
    plan = classify_run(RunInfo.from_path(run))
    assert plan.kept == [] and plan.plates == {}


def test_illumina_single_end_and_partial_plate(seq_root, tmp_path):
    run = make_illumina_run(seq_root / "2026", "2026-12-01-ABCDEFGH1", {"HalfPlatep1": 24}, paired=False)
    info = RunInfo.from_path(run)
    plan = classify_run(info)
    assert plan.kept == ["HalfPlatep1"] and plan.paired_end is False
    assert link_illumina_run(info, plan, tmp_path / "d") == 24


MOUSE_PLATES = [
    "PDAC652l",
    "PDAC652LStdp1",
    "652LNarrowGatep1",
    "AlvaroCatherinePDAC652lSISTERcellsp1",
    "CatherinePDAC286Clone2p2",
    "PDACCKPhet265Lplate4",
    "ChiaraCKPMouseOrganoids10hp1",
    "ChiaraCKPPDACmouseOrganoidsSmallAndBigNucleip1",
    "PDAC610clonesdualstainp2",
]
HUMAN_PLATES = STRANDSEQ_PLATES[:13] + [
    "MarcoTobiasSalkPC37PD22p2",  # "kPC": human IMR90 from Salk
    "MarcoTobiasSalkIMR90E6E7PD60BrdU1dp3",
    "ColucciHumanCordbloodCD34p1",
    "FrankckAML0148WGDp1",
    "MAGICBoRPEp53cip2akoclone2spontaneousMNIp1",
]


@pytest.mark.parametrize("plate", MOUSE_PLATES)
def test_mouse_plates_get_mm39(plate):
    assert plate_reference(plate) == "mm39"


@pytest.mark.parametrize("plate", HUMAN_PLATES)
def test_human_plates_get_hg38(plate):
    assert plate_reference(plate) == "hg38"


def test_plate_reference_options():
    assert plate_reference("PDAC652l", mouse_pattern=None) == "hg38"
    assert plate_reference("PDAC652l", mouse_reference="mm10") == "mm10"
    assert plate_reference("RPE1p1", default_reference="T2T") == "T2T"


def test_illumina_mixed_run_override_groups(seq_root):
    run = make_illumina_run(
        seq_root / "2024", "2024-12-18-HKFJFAFX7",
        {"MCF10AWTcontrolNucleiReversinp1": 96, "PDAC10265wholeCellsp1": 96},
    )
    info = RunInfo.from_path(run)
    groups = run_override_groups(classify_run(info), info)
    assert [(g["reference"], g["samples_to_process"]) for g in groups] == [
        ("hg38", ["MCF10AWTcontrolNucleiReversinp1"]),
        ("mm39", ["PDAC10265wholeCellsp1"]),
    ]
    assert all("genecore" not in g for g in groups)
    assert [g["email_run_part"] for g in groups] == ["1/2", "2/2"]


def test_single_reference_run_has_no_run_part(seq_root):
    run = make_illumina_run(seq_root / "2024", "2024-12-19-HKFJFAFX7", {"MCF10AWTcontrolNucleiReversinp1": 96})
    info = RunInfo.from_path(run)
    (group,) = run_override_groups(classify_run(info), info)
    assert "email_run_part" not in group


def test_default_overrides_send_success_mails_to_the_team():
    from config import PipelineConfig

    overrides = PipelineConfig().config_overrides
    assert overrides["email_team"] == "korbeltechs@embl.de" and overrides["email_owner_lookup"] is True
    assert overrides["email"] == "thomas.weber@embl.de"  # failures stay with this address only


def test_structured_config_goes_to_configfile(tmp_path):
    """Lists in --config break the sbatch --wrap quoting: they go to a YAML configfile."""
    import yaml
    from config import PipelineConfig

    cfg = {"reference": "mm39", "paired_end": True, "samples_to_process": ["A", "B"]}
    scalars, files = PipelineConfig.split_structured_config(cfg, str(tmp_path / "run"))
    assert scalars == {"reference": "mm39", "paired_end": True}
    assert files == [tmp_path / "run" / "config" / "watcher_overrides_mm39.yaml"]
    assert yaml.safe_load(files[0].read_text()) == {"samples_to_process": ["A", "B"]}

    scalars, files = PipelineConfig.split_structured_config({"reference": "hg38"}, str(tmp_path / "x"))
    assert scalars == {"reference": "hg38"} and files == []
    assert not (tmp_path / "x").exists()
