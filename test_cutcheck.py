from __future__ import annotations

import json
from pathlib import Path

import pytest

from cutcheck import (
    ReadRecord,
    analyze_reads,
    classify_read,
    find_cut_site,
    generate_demo,
    main,
    read_sequences,
    revcomp,
)

AMP = "ATGGTGCATCTGACTCCTGTGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAG"
GUIDE_MINUS = "GTAACGGCAGACTTCTCCAC"  # + span 18..38, PAM 15..18 (CCT->AGG), cut_pos=21
EXPECTED = "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTGGATGAAG"


def test_find_cut_site_both_strands() -> None:
    cut_p, st_p = find_cut_site(AMP, AMP[10:30])
    assert (cut_p, st_p) == (27, "+")

    cut_m, st_m = find_cut_site(AMP, GUIDE_MINUS)
    assert (cut_m, st_m) == (21, "-")

    with pytest.raises(ValueError):
        find_cut_site(AMP, "CCCCCCCCCCCCCCCCCCCC")


def test_classify_wt_hdr_and_distant_error() -> None:
    cut, _ = find_cut_site(AMP, GUIDE_MINUS)
    assert classify_read(AMP, AMP, cut, window=10, expected=EXPECTED)[0] == "WT"
    assert classify_read(AMP, EXPECTED, cut, window=10, expected=EXPECTED)[0] == "HDR / Hedef"

    # pencere dışındaki (pos 65) okuma hatası WT sayılmalı
    noisy_wt = AMP[:65] + "A" + AMP[66:]
    assert classify_read(AMP, noisy_wt, cut, window=10, expected=EXPECTED)[0] == "WT"


def test_classify_nhej_frameshift_inframe_and_sub() -> None:
    cut, _ = find_cut_site(AMP, GUIDE_MINUS)

    ins1 = AMP[:cut] + "A" + AMP[cut:]
    lbl, sz, _ = classify_read(AMP, ins1, cut, window=10)
    assert lbl == "NHEJ Frameshift" and sz == 1

    del3 = AMP[: cut - 1] + AMP[cut + 2 :]
    lbl3, sz3, _ = classify_read(AMP, del3, cut, window=10)
    assert lbl3 == "NHEJ In-frame" and sz3 == -3

    sub = AMP[: cut - 2] + "C" + AMP[cut - 1 :]
    assert classify_read(AMP, sub, cut, window=10)[0] == "Substitution"


def test_phred_quality_filtering() -> None:
    reads = [
        ReadRecord("ok_wt", AMP, mean_q=32.0),
        ReadRecord("ok_ins", AMP[:20] + "T" + AMP[20:], mean_q=30.0),
        ReadRecord("bad_q", AMP[:20] + "T" + AMP[20:], mean_q=12.0),
    ]
    res = analyze_reads(reads, AMP, GUIDE_MINUS, min_q=20.0)
    assert res.total_reads == 3
    assert res.passed_reads == 2
    assert res.low_q_reads == 1
    assert res.edited_pct == pytest.approx(50.0)


def test_fastq_and_fasta_readers(tmp_path: Path) -> None:
    fq = tmp_path / "r.fastq"
    fq.write_text("@r1\nACGT\n+\nIIII\n@r2\nACGA\n+\n!!!!\n", encoding="utf-8")
    recs = read_sequences(fq)
    assert len(recs) == 2
    assert recs[0].mean_q == pytest.approx(40.0)
    assert recs[1].mean_q == pytest.approx(0.0)

    fa = tmp_path / "r.fasta"
    fa.write_text(">s1\nAC\nGT\n", encoding="utf-8")
    frecs = read_sequences(fa)
    assert len(frecs) == 1 and frecs[0].seq == "ACGT" and frecs[0].mean_q is None


def test_revcomp_helper() -> None:
    assert revcomp("AAGTC") == "GACTT"


def test_demo_and_cli_pipeline(tmp_path: Path) -> None:
    data_dir = tmp_path / "data"
    out_dir = tmp_path / "out"
    fq, cfg = generate_demo(data_dir, seed=7, n_reads=100)
    meta = json.loads(cfg.read_text(encoding="utf-8"))
    assert "amplicon" in meta and "guide" in meta

    assert main(["analyze", "--reads", str(fq), "--config", str(cfg), "--output-dir", str(out_dir)]) == 0
    for name in [
        "summary.csv",
        "indel_histogram.csv",
        "cutcheck_report.md",
        "outcome_breakdown.png",
        "indel_spectrum.png",
    ]:
        p = out_dir / name
        assert p.exists() and p.stat().st_size > 0
