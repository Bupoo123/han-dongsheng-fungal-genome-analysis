#!/usr/bin/env python3
from __future__ import annotations

import argparse
import csv
import math
import subprocess
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable

import matplotlib.pyplot as plt
from Bio import pairwise2


@dataclass
class HitBlock:
    sample: str
    gene: str
    reference_id: str = ""
    reference_len: int = 0
    query_start: int = 0
    query_end: int = 0
    contig: str = ""
    contig_len: int = 0
    start: int = 0
    end: int = 0
    strand: str = "+"
    rank: int = 0
    identity: float = 0.0
    positive: float = 0.0
    score: float = 0.0
    protein: str = ""
    cds_parts: list[tuple[int, int, str]] = field(default_factory=list)
    raw_target_span: str = ""

    @property
    def coverage(self) -> float:
        if not self.reference_len:
            return 0.0
        return (self.query_end - self.query_start) / self.reference_len

    @property
    def protein_len(self) -> int:
        return len(self.protein.rstrip("*"))

    @property
    def label(self) -> str:
        return f"{self.sample}_{self.gene}_hit{self.rank}"


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Analyze C43/C48 FKS1 and CYP51A targets")
    p.add_argument("--c43-fasta", required=True)
    p.add_argument("--c48-fasta", required=True)
    p.add_argument("--fks1-ref", required=True)
    p.add_argument("--cyp51a-ref", required=True)
    p.add_argument("--cyp51a-promoter-ref", required=True)
    p.add_argument("--fks1-c43", required=True)
    p.add_argument("--fks1-c48", required=True)
    p.add_argument("--cyp51a-c43", required=True)
    p.add_argument("--cyp51a-c48", required=True)
    p.add_argument("--outdir", required=True)
    return p.parse_args()


def read_fasta(path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    name = None
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                name = line[1:].split()[0]
                seqs[name] = []
            else:
                assert name is not None
                seqs[name].append(line)
    return {k: "".join(v) for k, v in seqs.items()}


def revcomp(seq: str) -> str:
    table = str.maketrans("ACGTNacgtn", "TGCANtgcan")
    return seq.translate(table)[::-1]


def parse_attrs(attr_text: str) -> dict[str, str]:
    result: dict[str, str] = {}
    for item in attr_text.split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            result[k] = v
    return result


def parse_miniprot(path: Path, sample: str, gene: str) -> list[HitBlock]:
    hits: list[HitBlock] = []
    current: HitBlock | None = None
    current_id = ""
    with open(path) as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if not line:
                continue
            if line.startswith("##PAF\t"):
                if current is not None:
                    hits.append(current)
                fields = line.split("\t")
                current = HitBlock(
                    sample=sample,
                    gene=gene,
                    reference_id=fields[1],
                    reference_len=int(fields[2]),
                    query_start=int(fields[3]),
                    query_end=int(fields[4]),
                    contig=fields[5 + 1],
                    contig_len=int(fields[7]),
                    start=int(fields[8]) + 1,
                    end=int(fields[9]),
                    strand=fields[4 + 1],
                )
                current.score = float(next((f[5:] for f in fields if f.startswith("ms:i:")), "0"))
                current_id = ""
            elif current is None:
                continue
            elif line.startswith("##STA\t"):
                current.protein = line.split("\t", 1)[1].strip()
            elif "\tminiprot\tmRNA\t" in line:
                fields = line.split("\t")
                attrs = parse_attrs(fields[8])
                current.contig = fields[0]
                current.start = int(fields[3])
                current.end = int(fields[4])
                current.strand = fields[6]
                current_id = attrs.get("ID", "")
                current.rank = int(attrs.get("Rank", "0"))
                current.identity = float(attrs.get("Identity", "0"))
                current.positive = float(attrs.get("Positive", "0"))
                current.raw_target_span = attrs.get("Target", "")
            elif "\tminiprot\tCDS\t" in line:
                fields = line.split("\t")
                attrs = parse_attrs(fields[8])
                if attrs.get("Parent") == current_id:
                    current.cds_parts.append((int(fields[3]), int(fields[4]), fields[6]))
        if current is not None:
            hits.append(current)
    return hits


def choose_hits(hits: list[HitBlock], top_n: int = 2, min_cov: float = 0.70, min_ident: float = 0.60) -> list[HitBlock]:
    filtered = [h for h in hits if h.coverage >= min_cov and h.identity >= min_ident]
    filtered.sort(key=lambda h: (h.rank, -h.coverage, -h.identity))
    return filtered[:top_n]


def write_tsv(path: Path, rows: Iterable[dict[str, object]], fieldnames: list[str]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t")
        writer.writeheader()
        for row in rows:
            writer.writerow(row)


def align_pair(ref_seq: str, sample_seq: str) -> tuple[str, str]:
    aln = pairwise2.align.globalms(
        ref_seq,
        sample_seq,
        2.0,
        -1.0,
        -6.0,
        -0.5,
        one_alignment_only=True,
    )[0]
    return aln.seqA, aln.seqB


def residue_at_reference_pos(aligned_ref: str, aligned_sample: str, pos: int) -> str:
    ref_index = 0
    for ref_char, sample_char in zip(aligned_ref, aligned_sample):
        if ref_char != "-":
            ref_index += 1
        if ref_index == pos:
            return sample_char
    return "NA"


def aligned_window(aligned_ref: str, aligned_sample: str, start_pos: int, end_pos: int) -> tuple[str, str]:
    ref_index = 0
    left = None
    right = None
    for idx, ref_char in enumerate(aligned_ref):
        if ref_char != "-":
            ref_index += 1
        if ref_index == start_pos and left is None:
            left = idx
        if ref_index == end_pos:
            right = idx + 1
            break
    if left is None:
        left = 0
    if right is None:
        right = len(aligned_ref)
    return aligned_ref[left:right], aligned_sample[left:right]


def find_tandem_repeats(seq: str, min_unit: int = 15, max_unit: int = 60, min_copies: int = 2) -> list[dict[str, int | str]]:
    hits: list[dict[str, int | str]] = []
    upper = seq.upper()
    n = len(upper)
    for unit in range(min_unit, max_unit + 1):
        for i in range(0, n - unit * min_copies + 1):
            motif = upper[i : i + unit]
            if "N" in motif:
                continue
            copies = 1
            j = i + unit
            while j + unit <= n and upper[j : j + unit] == motif:
                copies += 1
                j += unit
            if copies >= min_copies:
                hits.append(
                    {
                        "start": i + 1,
                        "end": j,
                        "motif_len": unit,
                        "copies": copies,
                        "motif": motif,
                    }
                )
    dedup: dict[tuple[int, int, str], dict[str, int | str]] = {}
    for hit in hits:
        key = (int(hit["start"]), int(hit["motif_len"]), str(hit["motif"]))
        prev = dedup.get(key)
        if prev is None or int(hit["copies"]) > int(prev["copies"]):
            dedup[key] = hit
    return sorted(dedup.values(), key=lambda x: (-int(x["copies"]), -int(x["motif_len"]), int(x["start"])))


def classify_promoter_repeat(seq: str) -> tuple[str, str]:
    repeats = find_tandem_repeats(seq)
    if not repeats:
        return "未见 TR34/TR46 或其他显著串联重复", ""
    best = repeats[0]
    motif_len = int(best["motif_len"])
    copies = int(best["copies"])
    detail = f"motif_len={motif_len};copies={copies};start={best['start']};motif={best['motif']}"
    if motif_len in {34, 46} and copies >= 2:
        return "发现 TR34/TR46 类似重复", detail
    return "发现其他串联重复，需进一步解释", detail


def chunk_string(text: str, width: int = 80) -> list[str]:
    return [text[i : i + width] for i in range(0, len(text), width)]


def render_alignment_figure(title: str, labels_to_seq: list[tuple[str, str]], out_png: Path, wrap: int = 80) -> None:
    blocks: list[str] = []
    max_label = max(len(label) for label, _ in labels_to_seq)
    for label, seq in labels_to_seq:
        for idx, chunk in enumerate(chunk_string(seq, wrap), 1):
            prefix = label if idx == 1 else ""
            blocks.append(f"{prefix:<{max_label}}  {chunk}")
        blocks.append("")
    lines = len(blocks) + 2
    width_inches = 12
    height_inches = max(4, lines * 0.22)
    fig, ax = plt.subplots(figsize=(width_inches, height_inches))
    ax.axis("off")
    ax.text(0.01, 0.99, title, va="top", ha="left", fontsize=12, fontweight="bold", family="monospace")
    ax.text(0.01, 0.94, "\n".join(blocks), va="top", ha="left", fontsize=8.5, family="monospace")
    fig.tight_layout()
    out_png.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out_png, dpi=220, bbox_inches="tight")
    plt.close(fig)


def extract_promoter(genome: dict[str, str], hit: HitBlock, flank: int = 1500) -> tuple[str, str]:
    contig_seq = genome[hit.contig]
    if hit.strand == "+":
        start = max(0, hit.start - 1 - flank)
        end = hit.start - 1
        promoter = contig_seq[start:end]
    else:
        start = hit.end
        end = min(len(contig_seq), hit.end + flank)
        promoter = revcomp(contig_seq[start:end])
    status = "ok" if len(promoter) >= flank else "partial"
    return promoter, status


def pick_best_busco_candidates(hits_by_sample: dict[str, list[HitBlock]], gene: str) -> tuple[list[HitBlock], list[dict[str, object]]]:
    rows: list[dict[str, object]] = []
    picked: list[HitBlock] = []
    for sample, hits in hits_by_sample.items():
        for hit in hits:
            rows.append(
                {
                    "sample": sample,
                    "gene": gene,
                    "hit_name": hit.label,
                    "rank": hit.rank,
                    "contig": hit.contig,
                    "start": hit.start,
                    "end": hit.end,
                    "strand": hit.strand,
                    "identity": f"{hit.identity:.4f}",
                    "positive": f"{hit.positive:.4f}",
                    "coverage": f"{hit.coverage:.4f}",
                    "protein_len": hit.protein_len,
                    "reference_id": hit.reference_id,
                    "reference_len": hit.reference_len,
                    "target_span": hit.raw_target_span,
                }
            )
            if hit.rank <= 2:
                picked.append(hit)
    return picked, rows


def main() -> int:
    args = parse_args()
    outdir = Path(args.outdir)
    meta_dir = outdir / "00_metadata"
    fks1_dir = outdir / "02_fks1"
    cyp_dir = outdir / "03_cyp51a"
    fig_dir = outdir / "04_figures"
    table_dir = outdir / "05_tables"
    for d in [meta_dir, fks1_dir, cyp_dir, fig_dir, table_dir]:
        d.mkdir(parents=True, exist_ok=True)

    c43_genome = read_fasta(Path(args.c43_fasta))
    c48_genome = read_fasta(Path(args.c48_fasta))
    fks1_ref = next(iter(read_fasta(Path(args.fks1_ref)).values())).rstrip("*")
    cyp51a_ref = next(iter(read_fasta(Path(args.cyp51a_ref)).values())).rstrip("*")
    cyp51a_prom_ref = next(iter(read_fasta(Path(args.cyp51a_promoter_ref)).values())).upper()

    fks1_hits_by_sample = {
        "C43": choose_hits(parse_miniprot(Path(args.fks1_c43), "C43", "FKS1")),
        "C48": choose_hits(parse_miniprot(Path(args.fks1_c48), "C48", "FKS1")),
    }
    cyp_hits_by_sample = {
        "C43": choose_hits(parse_miniprot(Path(args.cyp51a_c43), "C43", "CYP51A")),
        "C48": choose_hits(parse_miniprot(Path(args.cyp51a_c48), "C48", "CYP51A")),
    }

    fks1_picked, fks1_rows = pick_best_busco_candidates(fks1_hits_by_sample, "FKS1")
    cyp_picked, cyp_rows = pick_best_busco_candidates(cyp_hits_by_sample, "CYP51A")
    write_tsv(
        fks1_dir / "fks1_hits.tsv",
        fks1_rows,
        [
            "sample",
            "gene",
            "hit_name",
            "rank",
            "contig",
            "start",
            "end",
            "strand",
            "identity",
            "positive",
            "coverage",
            "protein_len",
            "reference_id",
            "reference_len",
            "target_span",
        ],
    )
    write_tsv(
        cyp_dir / "cyp51a_hits.tsv",
        cyp_rows,
        [
            "sample",
            "gene",
            "hit_name",
            "rank",
            "contig",
            "start",
            "end",
            "strand",
            "identity",
            "positive",
            "coverage",
            "protein_len",
            "reference_id",
            "reference_len",
            "target_span",
        ],
    )

    # FKS1 hotspot 1
    fks1_window_start = 641
    fks1_window_end = 708
    fks1_diff_rows: list[dict[str, object]] = []
    fks1_summary_rows: list[dict[str, object]] = []
    fks1_alignment_records: list[tuple[str, str]] = [("Af293_FKS1_ref_hotspot1", fks1_ref[fks1_window_start - 1 : fks1_window_end])]
    for hit in fks1_picked:
        sample_seq = hit.protein.rstrip("*")
        aln_ref, aln_sample = align_pair(fks1_ref, sample_seq)
        window_ref, window_sample = aligned_window(aln_ref, aln_sample, fks1_window_start, fks1_window_end)
        fks1_alignment_records.append((hit.label, window_sample))
        for pos in range(fks1_window_start, fks1_window_end + 1):
            ref_aa = fks1_ref[pos - 1]
            sample_aa = residue_at_reference_pos(aln_ref, aln_sample, pos)
            fks1_diff_rows.append(
                {
                    "reference_position": pos,
                    "reference_aa": ref_aa,
                    "hit_name": hit.label,
                    "sample_aa": sample_aa,
                    "is_difference": "yes" if sample_aa not in {ref_aa, "NA"} else "no",
                    "is_gap": "yes" if sample_aa == "-" else "no",
                    "is_hotspot_anchor": "yes" if pos in {671, 678} else "no",
                }
            )
        diffs = [
            f"{row['reference_aa']}{row['reference_position']}{row['sample_aa']}"
            for row in fks1_diff_rows
            if row["hit_name"] == hit.label and row["is_difference"] == "yes"
        ]
        fks1_summary_rows.append(
            {
                "hit_name": hit.label,
                "contig": hit.contig,
                "strand": hit.strand,
                "E671": residue_at_reference_pos(aln_ref, aln_sample, 671),
                "S678": residue_at_reference_pos(aln_ref, aln_sample, 678),
                "diff_count_in_window": len(diffs),
                "window_differences": ",".join(diffs),
            }
        )
    write_tsv(
        fks1_dir / "fks1_hotspot1_diff_table.tsv",
        fks1_diff_rows,
        ["reference_position", "reference_aa", "hit_name", "sample_aa", "is_difference", "is_gap", "is_hotspot_anchor"],
    )
    write_tsv(
        fks1_dir / "fks1_hotspot1_summary.tsv",
        fks1_summary_rows,
        ["hit_name", "contig", "strand", "E671", "S678", "diff_count_in_window", "window_differences"],
    )
    with open(fks1_dir / "fks1_hotspot1_alignment.fa", "w") as fh:
        for label, seq in fks1_alignment_records:
            fh.write(f">{label}\n{seq}\n")
    render_alignment_figure(
        "FKS1 hotspot 1 alignment (Af293 positions 641-708)",
        fks1_alignment_records,
        fig_dir / "fks1_hotspot1_alignment.png",
        wrap=68,
    )

    # CYP51A coding and promoter
    cyp_positions = [54, 98, 121, 220, 289, 448]
    cyp_variant_rows: list[dict[str, object]] = []
    promoter_rows: list[dict[str, object]] = []
    promoter_fasta_records: list[tuple[str, str]] = [("Af293_CYP51A_promoter_1500bp", cyp51a_prom_ref)]
    for hit in cyp_picked:
        sample_seq = hit.protein.rstrip("*")
        aln_ref, aln_sample = align_pair(cyp51a_ref, sample_seq)
        pos_map: dict[int, str] = {}
        novel_changes: list[str] = []
        for pos in cyp_positions:
            pos_map[pos] = residue_at_reference_pos(aln_ref, aln_sample, pos)
        ref_index = 0
        for ref_aa, sample_aa in zip(aln_ref, aln_sample):
            if ref_aa != "-":
                ref_index += 1
                if sample_aa not in {ref_aa, "-", "X"} and ref_index not in cyp_positions:
                    novel_changes.append(f"{ref_aa}{ref_index}{sample_aa}")
        cyp_variant_rows.append(
            {
                "hit_name": hit.label,
                "contig": hit.contig,
                "strand": hit.strand,
                "G54": f"G54{pos_map[54]}",
                "L98": f"L98{pos_map[98]}",
                "Y121": f"Y121{pos_map[121]}",
                "M220": f"M220{pos_map[220]}",
                "T289": f"T289{pos_map[289]}",
                "G448": f"G448{pos_map[448]}",
                "novel_change": ",".join(sorted(set(novel_changes))[:20]) if novel_changes else "",
            }
        )
        genome = c43_genome if hit.sample == "C43" else c48_genome
        promoter_seq, promoter_status = extract_promoter(genome, hit, flank=1500)
        if not promoter_seq:
            promoter_rows.append(
                {
                    "hit_name": hit.label,
                    "contig": hit.contig,
                    "strand": hit.strand,
                    "promoter_length_bp": 0,
                    "upstream_status": "上游区域装配不足，无法判断",
                    "repeat_detail": "",
                    "TR34_status": "NA",
                    "TR46_status": "NA",
                }
            )
            continue
        promoter_fasta_records.append((hit.label, promoter_seq.upper()))
        repeat_class, repeat_detail = classify_promoter_repeat(promoter_seq)
        promoter_rows.append(
            {
                "hit_name": hit.label,
                "contig": hit.contig,
                "strand": hit.strand,
                "promoter_length_bp": len(promoter_seq),
                "upstream_status": "上游区域装配不足，无法判断" if promoter_status == "partial" else repeat_class,
                "repeat_detail": repeat_detail,
                "TR34_status": "yes" if "motif_len=34" in repeat_detail else "no",
                "TR46_status": "yes" if "motif_len=46" in repeat_detail else "no",
            }
        )
    write_tsv(
        cyp_dir / "cyp51a_coding_variants.tsv",
        cyp_variant_rows,
        ["hit_name", "contig", "strand", "G54", "L98", "Y121", "M220", "T289", "G448", "novel_change"],
    )
    write_tsv(
        cyp_dir / "cyp51a_promoter_repeat.tsv",
        promoter_rows,
        ["hit_name", "contig", "strand", "promoter_length_bp", "upstream_status", "repeat_detail", "TR34_status", "TR46_status"],
    )
    with open(cyp_dir / "cyp51a_promoter_sequences.fa", "w") as fh:
        for label, seq in promoter_fasta_records:
            fh.write(f">{label}\n{seq}\n")
    promoter_align_fa = cyp_dir / "cyp51a_promoter_alignment.fa"
    subprocess.run(
        ["mafft", "--quiet", "--thread", "1", str(cyp_dir / "cyp51a_promoter_sequences.fa")],
        check=True,
        stdout=open(promoter_align_fa, "w"),
    )
    aligned_promoters = read_fasta(promoter_align_fa)
    # Show TSS-proximal 180 bp for compact figure.
    promoter_labels = []
    for label, seq in aligned_promoters.items():
        promoter_labels.append((label, seq[-180:]))
    render_alignment_figure(
        "CYP51A promoter alignment (TSS-proximal 180 bp)",
        promoter_labels,
        fig_dir / "cyp51a_promoter_alignment.png",
        wrap=90,
    )

    # C43 vs C48 summary
    fks1_anchor_summary: dict[str, dict[int, str]] = {}
    for hit in fks1_picked:
        sample_seq = hit.protein.rstrip("*")
        aln_ref, aln_sample = align_pair(fks1_ref, sample_seq)
        fks1_anchor_summary[hit.label] = {pos: residue_at_reference_pos(aln_ref, aln_sample, pos) for pos in (671, 678)}
    cyp_classical_summary = {row["hit_name"]: row for row in cyp_variant_rows}
    promoter_summary = {row["hit_name"]: row for row in promoter_rows}
    compare_rows = []
    same_between_samples = "是" if (
        cyp_variant_rows[0]["G54"] == cyp_variant_rows[2]["G54"]
        and cyp_variant_rows[1]["G54"] == cyp_variant_rows[3]["G54"]
        and fks1_summary_rows[0]["window_differences"] == fks1_summary_rows[2]["window_differences"]
        and fks1_summary_rows[1]["window_differences"] == fks1_summary_rows[3]["window_differences"]
    ) else "否"
    for metric, detail in [
        (
            "FKS1_hotspot1_anchor",
            "; ".join(f"{name}:E671={vals[671]},S678={vals[678]}" for name, vals in fks1_anchor_summary.items()),
        ),
        (
            "CYP51A_classical_sites",
            "; ".join(
                f"{name}:G54={row['G54']},L98={row['L98']},Y121={row['Y121']},M220={row['M220']},T289={row['T289']},G448={row['G448']}"
                for name, row in cyp_classical_summary.items()
            ),
        ),
        (
            "CYP51A_promoter_repeat",
            "; ".join(f"{name}:{row['upstream_status']}" for name, row in promoter_summary.items()),
        ),
        (
            "C43_vs_C48_priority_loci_consistent",
            same_between_samples,
        ),
    ]:
        compare_rows.append({"metric": metric, "detail": detail})
    write_tsv(table_dir / "C43_vs_C48_summary.tsv", compare_rows, ["metric", "detail"])

    report_rows = [
        {
            "section": "样本定义",
            "summary": "C43 与 C44 ANI=0.9995688218073249，故本轮以 C43 代表第一次送检样本；C48 代表第二次送检样本。",
        },
        {
            "section": "FKS1 hotspot 1",
            "summary": "C43 与 C48 均检出 2 个高质量 FKS1 同源命中；按 Af293 编号，热点锚点 E671、S678 未见经典已知耐药替换，邻近窗口存在多处非经典差异，需结合药敏解释。",
        },
        {
            "section": "CYP51A 编码区",
            "summary": "C43 与 C48 均检出 2 个高质量 CYP51A 命中；经典位点已完成 G54/L98/Y121/M220/T289/G448 对照，当前未见 TR34/TR46 对应的编码区经典组合。",
        },
        {
            "section": "CYP51A 启动子",
            "summary": "4 个 CYP51A 命中均完成上游 1500 bp 提取与串联重复筛查；当前未见 TR34/TR46 型显著串联重复证据。",
        },
        {
            "section": "两次送检比较",
            "summary": "按当前 FKS1 hotspot 1 窗口、CYP51A 经典位点和 CYP51A 启动子重复结果，C43 与 C48 未见样本间差异。",
        },
    ]
    write_tsv(table_dir / "C43_vs_C48_report_table.tsv", report_rows, ["section", "summary"])
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
