#!/usr/bin/env python3
"""CRISPR amplikon dizileme okumalarında düzenleme verimi ve indel analizi."""

from __future__ import annotations

import argparse
import csv
import json
import random
from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass, field
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt

_COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

# 105 bp HBB E6V (GTG) amplikonu ve - zincirde AGG PAM'li rehber (kesim: pos 20)
_DEMO_AMPLICON = (
    "ATGGTGCATCTGACTCCTGTGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTG"
    "GATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTC"
)
_DEMO_GUIDE = "GTAACGGCAGACTTCTCCAC"  # revcomp -> + pos 18..38, PAM 15..18 (CCT->AGG), kesim: 21
_DEMO_EXPECTED = (
    "ATGGTGCATCTGACTCCTGAGGAGAAGTCTGCCGTTACTGCCCTGTGGGGCAAGGTGAACGTG"
    "GATGAAGTTGGTGGTGAGGCCCTGGGCAGGCTGCTGGTGGTC"
)


@dataclass
class ReadRecord:
    read_id: str
    seq: str
    mean_q: float | None = None


@dataclass
class EditSummary:
    total_reads: int
    passed_reads: int
    low_q_reads: int
    cut_pos: int
    strand: str
    window: int
    outcomes: Counter[str] = field(default_factory=Counter)
    indel_sizes: Counter[int] = field(default_factory=Counter)
    top_alleles: Counter[str] = field(default_factory=Counter)

    @property
    def edited_pct(self) -> float:
        if not self.passed_reads:
            return 0.0
        return 100.0 * (self.passed_reads - self.outcomes.get("WT", 0)) / self.passed_reads

    @property
    def hdr_pct(self) -> float:
        if not self.passed_reads:
            return 0.0
        return 100.0 * self.outcomes.get("HDR / Hedef", 0) / self.passed_reads

    @property
    def frameshift_pct(self) -> float:
        if not self.passed_reads:
            return 0.0
        return 100.0 * self.outcomes.get("NHEJ Frameshift", 0) / self.passed_reads


def revcomp(seq: str) -> str:
    return seq.translate(_COMP)[::-1]


def _mean_phred(qual: str) -> float:
    return sum(ord(ch) - 33 for ch in qual) / len(qual) if qual else 0.0


def read_sequences(path: Path | str) -> list[ReadRecord]:
    fp = Path(path)
    if not fp.exists():
        raise FileNotFoundError(f"okuma dosyası bulunamadı: {fp}")

    lines = [ln.strip() for ln in fp.read_text(encoding="utf-8").splitlines() if ln.strip()]
    if not lines:
        raise ValueError(f"okuma dosyası boş: {fp}")

    records: list[ReadRecord] = []
    if lines[0].startswith("@"):
        i = 0
        while i + 3 < len(lines):
            if not lines[i].startswith("@"):
                i += 1
                continue
            rid = lines[i][1:].split()[0]
            seq = lines[i + 1].upper()
            qual = lines[i + 3]
            records.append(ReadRecord(rid, seq, _mean_phred(qual)))
            i += 4
        return records

    rid, chunks = "", []
    for ln in lines:
        if ln.startswith(">"):
            if rid:
                records.append(ReadRecord(rid, "".join(chunks)))
            rid = ln[1:].split()[0]
            chunks = []
        else:
            chunks.append(ln.upper())
    if rid:
        records.append(ReadRecord(rid, "".join(chunks)))
    return records


def load_amplicon(arg: str) -> str:
    p = Path(arg)
    if p.exists():
        recs = read_sequences(p)
        if not recs:
            raise ValueError(f"amplikon dosyasında dizi yok: {p}")
        return recs[0].seq
    seq = arg.strip().upper()
    if not seq or set(seq) - set("ACGT"):
        raise ValueError("amplikon geçerli bir DNA dizisi veya FASTA yolu olmalı")
    return seq


def find_cut_site(amplicon: str, guide: str) -> tuple[int, str]:
    g = guide.strip().upper()
    idx = amplicon.find(g)
    if idx != -1:
        return idx + len(g) - 3, "+"  # PAM'in 3 nt yukarısı

    rc = revcomp(g)
    idx = amplicon.find(rc)
    if idx != -1:
        return idx + 3, "-"

    raise ValueError("verilen guide dizisi amplikonda (+ veya -) bulunamadı")


def align_pair(ref: str, query: str) -> tuple[str, str]:
    n, m = len(ref), len(query)
    match_s, mismatch_s, gap_s = 2, -1, -2

    dp = [[0] * (m + 1) for _ in range(n + 1)]
    bt = [[0] * (m + 1) for _ in range(n + 1)]  # 1: diag, 2: del, 3: ins
    for i in range(1, n + 1):
        dp[i][0] = i * gap_s
        bt[i][0] = 2
    for j in range(1, m + 1):
        dp[0][j] = j * gap_s
        bt[0][j] = 3

    for i in range(1, n + 1):
        ri = ref[i - 1]
        row, prev, b_row = dp[i], dp[i - 1], bt[i]
        for j in range(1, m + 1):
            d = prev[j - 1] + (match_s if ri == query[j - 1] else mismatch_s)
            u = prev[j] + gap_s
            l = row[j - 1] + gap_s
            if d >= u and d >= l:
                row[j], b_row[j] = d, 1
            elif u >= l:
                row[j], b_row[j] = u, 2
            else:
                row[j], b_row[j] = l, 3

    ar: list[str] = []
    aq: list[str] = []
    i, j = n, m
    while i > 0 or j > 0:
        mv = bt[i][j]
        if mv == 1:
            ar.append(ref[i - 1])
            aq.append(query[j - 1])
            i -= 1
            j -= 1
        elif mv == 2:
            ar.append(ref[i - 1])
            aq.append("-")
            i -= 1
        else:
            ar.append("-")
            aq.append(query[j - 1])
            j -= 1
    ar.reverse()
    aq.reverse()
    return "".join(ar), "".join(aq)


def _window_stats(aln_r: str, aln_q: str, w_start: int, w_end: int) -> tuple[int, int, str]:
    ref_pos = 0
    ins_n = 0
    del_n = 0
    subs = 0
    allele_chars: list[str] = []

    for r_ch, q_ch in zip(aln_r, aln_q):
        if r_ch == "-":
            if w_start <= ref_pos <= w_end:
                ins_n += 1
                allele_chars.append(q_ch)
            continue

        in_win = w_start <= ref_pos < w_end
        if in_win:
            if q_ch == "-":
                del_n += 1
            elif q_ch != r_ch:
                subs += 1
            allele_chars.append(q_ch)
        ref_pos += 1

    return ins_n - del_n, subs, "".join(allele_chars)


def classify_read(
    amplicon: str,
    query: str,
    cut_pos: int,
    window: int = 10,
    expected: str | None = None,
    exp_win_allele: str | None = None,
) -> tuple[str, int, str]:
    w_start = max(0, cut_pos - window)
    w_end = min(len(amplicon), cut_pos + window)

    if query == amplicon:
        return "WT", 0, amplicon[w_start:w_end]
    if expected and query == expected:
        e_end = max(w_start, min(len(expected), w_end + (len(expected) - len(amplicon))))
        return "HDR / Hedef", len(expected) - len(amplicon), expected[w_start:e_end]

    aln_r, aln_q = align_pair(amplicon, query)
    net_indel, subs, allele = _window_stats(aln_r, aln_q, w_start, w_end)

    if exp_win_allele is not None and allele == exp_win_allele:
        return "HDR / Hedef", net_indel, allele
    if net_indel == 0 and subs == 0:
        return "WT", 0, allele
    if net_indel != 0:
        label = "NHEJ Frameshift" if net_indel % 3 != 0 else "NHEJ In-frame"
        return label, net_indel, allele
    return "Substitution", 0, allele


def analyze_reads(
    reads: list[ReadRecord],
    amplicon: str,
    guide: str,
    expected: str | None = None,
    window: int = 10,
    min_q: float = 20.0,
) -> EditSummary:
    cut_pos, strand = find_cut_site(amplicon, guide)
    w_start = max(0, cut_pos - window)
    w_end = min(len(amplicon), cut_pos + window)

    exp_win = None
    if expected:
        exp_r, exp_q = align_pair(amplicon, expected.upper())
        _, _, exp_win = _window_stats(exp_r, exp_q, w_start, w_end)

    summary = EditSummary(
        total_reads=len(reads),
        passed_reads=0,
        low_q_reads=0,
        cut_pos=cut_pos,
        strand=strand,
        window=window,
    )

    for rec in reads:
        if rec.mean_q is not None and rec.mean_q < min_q:
            summary.low_q_reads += 1
            continue
        summary.passed_reads += 1
        outcome, indel_sz, allele = classify_read(
            amplicon, rec.seq, cut_pos, window=window,
            expected=expected.upper() if expected else None,
            exp_win_allele=exp_win,
        )
        summary.outcomes[outcome] += 1
        if outcome.startswith("NHEJ"):
            summary.indel_sizes[indel_sz] += 1
        if outcome != "WT":
            summary.top_alleles[f"{outcome} | {allele}"] += 1

    return summary


def _fake_qual(rng: random.Random, length: int, low: bool = False) -> str:
    lo, hi = (8, 17) if low else (28, 39)
    return "".join(chr(33 + rng.randint(lo, hi)) for _ in range(length))


def _rand_seq_err(rng: random.Random, seq: str, cut_pos: int, window: int) -> str:
    # ölçüm penceresi dışına arada 1 rastgele okuma hatası ekle
    if rng.random() > 0.12:
        return seq
    pool = [i for i in range(len(seq)) if abs(i - cut_pos) > window + 4]
    if not pool:
        return seq
    p = rng.choice(pool)
    alts = [b for b in "ACGT" if b != seq[p]]
    return seq[:p] + rng.choice(alts) + seq[p + 1 :]


def generate_demo(output_dir: Path | str, seed: int = 42, n_reads: int = 250) -> tuple[Path, Path]:
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    rng = random.Random(seed)

    amp = _DEMO_AMPLICON
    exp = _DEMO_EXPECTED
    cut_pos, _ = find_cut_site(amp, _DEMO_GUIDE)

    fastq_lines: list[str] = []
    for i in range(n_reads):
        r = rng.random()
        low_q = r > 0.94
        if r < 0.28:
            seq = _rand_seq_err(rng, amp, cut_pos, 10)
        elif r < 0.49:
            seq = _rand_seq_err(rng, exp, cut_pos, 10)
        elif r < 0.65:
            seq = amp[:cut_pos] + rng.choice("AT") + amp[cut_pos:]  # +1 ins
        elif r < 0.77:
            d = rng.choice([1, 2, 4, 5, 7])
            seq = amp[: cut_pos - d] + amp[cut_pos:]  # frameshift del
        elif r < 0.86:
            d = rng.choice([3, 6])
            seq = amp[: cut_pos - d // 2] + amp[cut_pos - d // 2 + d :]  # in-frame del
        elif r < 0.94:
            alts = [b for b in "ACGT" if b != amp[cut_pos - 1]]
            seq = amp[: cut_pos - 1] + rng.choice(alts) + amp[cut_pos:]  # substitution
        else:
            seq = amp

        fastq_lines.extend([
            f"@read_{i + 1:04d}",
            seq,
            "+",
            _fake_qual(rng, len(seq), low=low_q),
        ])

    fq_path = out / "sample_reads.fastq"
    cfg_path = out / "sample_config.json"
    fq_path.write_text("\n".join(fastq_lines) + "\n", encoding="utf-8")
    cfg_path.write_text(
        json.dumps({"amplicon": amp, "guide": _DEMO_GUIDE, "expected": exp}, indent=2) + "\n",
        encoding="utf-8",
    )
    return fq_path, cfg_path


def write_outputs(summary: EditSummary, out_dir: Path) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)

    with (out_dir / "summary.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["outcome", "count", "percent"])
        for k, v in summary.outcomes.most_common():
            pct = 100.0 * v / summary.passed_reads if summary.passed_reads else 0.0
            w.writerow([k, v, f"{pct:.2f}"])

    with (out_dir / "indel_histogram.csv").open("w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(["indel_bp", "count"])
        for sz in sorted(summary.indel_sizes):
            w.writerow([sz, summary.indel_sizes[sz]])

    report = [
        "# cutcheck Raporu",
        "",
        f"- Toplam okuma: `{summary.total_reads}` (geçen: `{summary.passed_reads}`, düşük kalite elenen: `{summary.low_q_reads}`)",
        f"- Kesim noktası: `{summary.cut_pos}` (`{summary.strand}` zincir, pencere `±{summary.window} bp`)",
        f"- Toplam düzenlenme: **`{summary.edited_pct:.1f}%`**",
        f"- HDR / Hedef dönüşüm: **`{summary.hdr_pct:.1f}%`**",
        f"- Frameshift (knockout potansiyeli): **`{summary.frameshift_pct:.1f}%`**",
        "",
        "## Sınıf dağılımı",
        "",
        "| Sınıf | Okuma | Oran |",
        "| --- | --- | --- |",
    ]
    for k, v in summary.outcomes.most_common():
        pct = 100.0 * v / summary.passed_reads if summary.passed_reads else 0.0
        report.append(f"| {k} | {v} | {pct:.1f}% |")

    if summary.top_alleles:
        report.extend(["", "## En sık görülen düzenlenmiş aleller", "", "| Alel (pencere içi) | Adet |", "| --- | --- |"])
        for al, cnt in summary.top_alleles.most_common(6):
            report.append(f"| `{al}` | {cnt} |")

    report.extend([
        "",
        "![Düzenleme Dağılımı](outcome_breakdown.png)",
        "![İndel Spektrumu](indel_spectrum.png)",
        "",
    ])
    (out_dir / "cutcheck_report.md").write_text("\n".join(report), encoding="utf-8")


def plot_outcomes(summary: EditSummary, path: Path) -> Path:
    items = summary.outcomes.most_common()
    labels = [k for k, _ in items]
    pcts = [100.0 * v / summary.passed_reads if summary.passed_reads else 0.0 for _, v in items]
    palette = {
        "WT": "#8D99AE",
        "HDR / Hedef": "#2A9D8F",
        "NHEJ Frameshift": "#E76F51",
        "NHEJ In-frame": "#E9C46A",
        "Substitution": "#457B9D",
    }
    colors = [palette.get(lb, "#6C757D") for lb in labels]

    fig, ax = plt.subplots(figsize=(7.6, 4.3))
    bars = ax.barh(labels[::-1], pcts[::-1], color=colors[::-1], edgecolor="white", height=0.6)
    for b in bars:
        w = b.get_width()
        ax.text(w + 0.8, b.get_y() + b.get_height() / 2, f"{w:.1f}%", va="center", fontsize=9)
    ax.set_xlabel("Okuma oranı (%)")
    ax.set_xlim(0, max(pcts, default=10) + 10)
    ax.set_title(
        f"CRISPR Amplikon Sonuç Dağılımı (n={summary.passed_reads}, düzenlenme: {summary.edited_pct:.1f}%)",
        fontsize=11.5, fontweight="bold", pad=10,
    )
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)
    return path


def plot_indel_spectrum(summary: EditSummary, path: Path) -> Path:
    sizes = list(range(-10, 6))
    vals = [summary.indel_sizes.get(s, 0) for s in sizes]
    if summary.indel_sizes:
        lo = min(min(summary.indel_sizes), -8)
        hi = max(max(summary.indel_sizes), 4)
        sizes = list(range(max(lo, -20), min(hi, 15) + 1))
        vals = [summary.indel_sizes.get(s, 0) for s in sizes]

    colors = ["#457B9D" if s == 0 else ("#E76F51" if s % 3 != 0 else "#E9C46A") for s in sizes]
    fig, ax = plt.subplots(figsize=(8.0, 4.2))
    ax.bar(sizes, vals, color=colors, edgecolor="white", width=0.78)
    ax.axvline(0, color="#555555", ls="--", lw=0.9, alpha=0.6)
    ax.set_xticks(sizes)
    ax.set_xlabel("Net indel boyutu (bp) — negatif: delesyon, pozitif: insersiyon")
    ax.set_ylabel("Okuma sayısı")
    ax.set_title("İndel Boyut Spektrumu (turuncu: frameshift, sarı: in-frame)", fontsize=11.5, fontweight="bold", pad=10)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=170, bbox_inches="tight")
    plt.close(fig)
    return path


def _run_analysis(
    reads_path: Path,
    amplicon: str,
    guide: str,
    expected: str | None,
    window: int,
    min_q: float,
    out_dir: Path,
) -> int:
    reads = read_sequences(reads_path)
    summary = analyze_reads(reads, amplicon, guide, expected=expected, window=window, min_q=min_q)
    write_outputs(summary, out_dir)
    plot_outcomes(summary, out_dir / "outcome_breakdown.png")
    plot_indel_spectrum(summary, out_dir / "indel_spectrum.png")

    print(
        f"bitti -> {out_dir}/ ({summary.passed_reads}/{summary.total_reads} okuma | "
        f"düzenlenme: {summary.edited_pct:.1f}%, HDR: {summary.hdr_pct:.1f}%, "
        f"frameshift: {summary.frameshift_pct:.1f}%)"
    )
    return 0


def build_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(prog="cutcheck", description="CRISPR amplikon okuma analiz aracı")
    sub = p.add_subparsers(dest="command")

    d = sub.add_parser("demo", help="Örnek FASTQ ve config dosyası üret")
    d.add_argument("--output-dir", default=".")
    d.add_argument("--seed", type=int, default=42)

    a = sub.add_parser("analyze", help="FASTQ/FASTA okumalarını analiz et")
    a.add_argument("--reads", required=True)
    a.add_argument("--config", default=None, help="amplicon, guide, expected içeren JSON")
    a.add_argument("--amplicon", default=None)
    a.add_argument("--guide", default=None)
    a.add_argument("--expected", default=None)
    a.add_argument("--window", type=int, default=10)
    a.add_argument("--min-q", type=float, default=20.0)
    a.add_argument("--output-dir", default="results")
    return p


def main(argv: Sequence[str] | None = None) -> int:
    args = build_parser().parse_args(argv)
    if args.command is None:
        out = Path("results")
        fq, cfg = generate_demo(out / "demo_data")
        meta = json.loads(cfg.read_text(encoding="utf-8"))
        return _run_analysis(fq, meta["amplicon"], meta["guide"], meta.get("expected"), 10, 20.0, out)

    if args.command == "demo":
        fq, cfg = generate_demo(args.output_dir, seed=args.seed)
        print(f"demo veri yazıldı -> {fq}, {cfg}")
        return 0

    if args.command == "analyze":
        amp, guide, exp = args.amplicon, args.guide, args.expected
        if args.config:
            meta = json.loads(Path(args.config).read_text(encoding="utf-8"))
            amp = amp or meta.get("amplicon")
            guide = guide or meta.get("guide")
            exp = exp if exp is not None else meta.get("expected")
        if not amp or not guide:
            raise SystemExit("hata: --amplicon ve --guide (ya da --config) verilmeli")
        return _run_analysis(
            Path(args.reads), load_amplicon(amp), guide,
            load_amplicon(exp) if exp else None,
            args.window, args.min_q, Path(args.output_dir),
        )

    return 1


if __name__ == "__main__":
    raise SystemExit(main())
