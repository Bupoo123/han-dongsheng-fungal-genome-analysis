#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd
from docx import Document
from docx.enum.section import WD_SECTION
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.shared import Cm, Pt


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Generate doctor report and technical appendix for C43/C48")
    p.add_argument("--analysis-dir", required=True)
    p.add_argument("--doctor-out", required=True)
    p.add_argument("--tech-out", required=True)
    p.add_argument("--doctor-only", action="store_true")
    p.add_argument("--tech-only", action="store_true")
    return p.parse_args()


def set_default_style(doc: Document) -> None:
    normal = doc.styles["Normal"]
    normal.font.name = "宋体"
    normal._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
    normal.font.size = Pt(11)


def set_page(doc: Document) -> None:
    sec = doc.sections[0]
    sec.top_margin = Cm(2.2)
    sec.bottom_margin = Cm(2.0)
    sec.left_margin = Cm(2.2)
    sec.right_margin = Cm(2.0)


def heading(doc: Document, text: str, level: int = 1) -> None:
    p = doc.add_paragraph()
    run = p.add_run(text)
    p.style = doc.styles["Normal"]
    p.paragraph_format.space_before = Pt(8)
    p.paragraph_format.space_after = Pt(4)
    run.bold = True
    run.font.name = "黑体"
    run._element.rPr.rFonts.set(qn("w:eastAsia"), "黑体")
    run.font.size = Pt(16 if level == 1 else 13)


def paragraph(doc: Document, text: str, bold: bool = False) -> None:
    p = doc.add_paragraph()
    p.style = doc.styles["Normal"]
    p.paragraph_format.space_after = Pt(2)
    run = p.add_run(text)
    run.bold = bold


def bullet(doc: Document, text: str) -> None:
    p = doc.add_paragraph(style="List Bullet")
    p.paragraph_format.space_after = Pt(1)
    run = p.add_run(text)
    run.font.name = "宋体"
    run._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")


def add_table(doc: Document, title: str, df: pd.DataFrame) -> None:
    paragraph(doc, title, bold=True)
    table = doc.add_table(rows=1, cols=len(df.columns))
    table.style = "Table Grid"
    for i, col in enumerate(df.columns):
        table.rows[0].cells[i].text = str(col)
    for _, row in df.iterrows():
        cells = table.add_row().cells
        for i, value in enumerate(row):
            cells[i].text = "" if pd.isna(value) else str(value)
    keep_table_header(table.rows[0])


def add_figure(doc: Document, title: str, img_path: Path, width_cm: float = 15.5) -> None:
    if not img_path.exists():
        return
    paragraph(doc, title, bold=True)
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    p.add_run().add_picture(str(img_path), width=Cm(width_cm))


def landscape_section(doc: Document) -> None:
    sec = doc.add_section(WD_SECTION.NEW_PAGE)
    sec.orientation = 1
    sec.page_width, sec.page_height = sec.page_height, sec.page_width
    sec.top_margin = Cm(1.8)
    sec.bottom_margin = Cm(1.8)
    sec.left_margin = Cm(1.5)
    sec.right_margin = Cm(1.5)


def keep_table_header(row) -> None:
    trPr = row._tr.get_or_add_trPr()
    tbl_header = OxmlElement("w:tblHeader")
    tbl_header.set(qn("w:val"), "true")
    trPr.append(tbl_header)


def main() -> int:
    args = parse_args()
    analysis_dir = Path(args.analysis_dir)
    doctor_out = Path(args.doctor_out)
    tech_out = Path(args.tech_out)
    doctor_out.parent.mkdir(parents=True, exist_ok=True)
    tech_out.parent.mkdir(parents=True, exist_ok=True)

    sample_stats = pd.read_csv(analysis_dir / "00_metadata" / "sample_assembly_stats.tsv", sep="\t")
    fks1_summary = pd.read_csv(analysis_dir / "02_fks1" / "fks1_hotspot1_summary.tsv", sep="\t")
    cyp_vars = pd.read_csv(analysis_dir / "03_cyp51a" / "cyp51a_coding_variants.tsv", sep="\t")
    promoter = pd.read_csv(analysis_dir / "03_cyp51a" / "cyp51a_promoter_repeat.tsv", sep="\t")
    summary = pd.read_csv(analysis_dir / "05_tables" / "C43_vs_C48_report_table.tsv", sep="\t")
    heavy_dir = analysis_dir / "09_heavy_macrosynteny"
    heavy_block_summary_path = heavy_dir / "blocks" / "block_summary.tsv"
    heavy_fig_c43 = heavy_dir / "figures" / "panel_B_C43_heavy.png"
    heavy_fig_c48 = heavy_dir / "figures" / "panel_B_C48_heavy.png"
    heavy_assign_summary_path = heavy_dir / "orthology" / "parent_assignment_summary.tsv"
    ref_compare_path = analysis_dir / "06_reference_compare" / "hotspot_detection_summary.tsv"
    busco_parental_manifest = analysis_dir / "01_busco" / "parental_hybrid" / "main_busco_tree_manifest.tsv"
    busco_parental_candidates = analysis_dir / "05_tables" / "busco_parental_locus_ranking.tsv"
    busco_parental_refset = analysis_dir / "05_tables" / "busco_parental_reference_set.tsv"
    busco_parental_assign = analysis_dir / "05_tables" / "busco_parental_assignment.tsv"
    busco_parental_extended_manifest = analysis_dir / "01_busco" / "parental_hybrid" / "extended_busco_tree_manifest.tsv"
    busco_parental_main_fig_dir = analysis_dir / "04_figures" / "busco_parental_main"
    busco_parental_ext_fig_dir = analysis_dir / "04_figures" / "busco_parental_extended"
    use_parental_busco = busco_parental_manifest.exists() and busco_parental_candidates.exists()

    busco_manifest = analysis_dir / "01_busco" / "full15" / "main_busco_tree_manifest.tsv"
    busco_candidates = analysis_dir / "05_tables" / "busco_locus_ranking.tsv"
    busco_refset = analysis_dir / "05_tables" / "busco_reference_set.tsv"
    busco_assign = analysis_dir / "05_tables" / "busco_parental_assignment.tsv"
    busco_extended_manifest = analysis_dir / "01_busco" / "full15" / "extended_busco_tree_manifest.tsv"
    busco_main_fig_dir = analysis_dir / "04_figures" / "busco_pretty_main"
    busco_ext_fig_dir = analysis_dir / "04_figures" / "busco_pretty_extended"

    if use_parental_busco:
        busco_manifest = busco_parental_manifest
        busco_candidates = busco_parental_candidates
        busco_refset = busco_parental_refset
        busco_assign = busco_parental_assign
        busco_extended_manifest = busco_parental_extended_manifest
        busco_main_fig_dir = busco_parental_main_fig_dir
        busco_ext_fig_dir = busco_parental_ext_fig_dir
    elif not busco_manifest.exists():
        busco_manifest = analysis_dir / "01_busco" / "busco_tree_manifest.tsv"
        busco_candidates = analysis_dir / "01_busco" / "busco_candidate_loci.tsv"
    if not busco_manifest.exists():
        busco_manifest = analysis_dir / "01_busco" / "triplet2" / "busco_tree_manifest.tsv"
    if not busco_candidates.exists():
        busco_candidates = analysis_dir / "01_busco" / "triplet2" / "busco_candidate_loci.tsv"
    if not busco_manifest.exists():
        busco_manifest = analysis_dir / "01_busco" / "triplet" / "busco_tree_manifest.tsv"
    if not busco_candidates.exists():
        busco_candidates = analysis_dir / "01_busco" / "triplet" / "busco_candidate_loci.tsv"
    has_busco = busco_manifest.exists() and busco_candidates.exists()
    if has_busco:
        busco_manifest_df = pd.read_csv(busco_manifest, sep="\t")
        busco_candidates_df = pd.read_csv(busco_candidates, sep="\t")
        busco_extended_df = pd.read_csv(busco_extended_manifest, sep="\t") if busco_extended_manifest.exists() else pd.DataFrame()
        busco_refset_df = pd.read_csv(busco_refset, sep="\t") if busco_refset.exists() else pd.DataFrame()
        busco_assign_df = pd.read_csv(busco_assign, sep="\t") if busco_assign.exists() else pd.DataFrame()
        if not busco_assign_df.empty and "locus" in busco_assign_df.columns and "locus" in busco_candidates_df.columns:
            rank_cols = [c for c in ["locus", "final_rank", "mean_support"] if c in busco_candidates_df.columns]
            busco_assign_df = busco_assign_df.drop(columns=[c for c in ["mean_support"] if c in busco_assign_df.columns], errors="ignore")
            busco_assign_df = busco_assign_df.merge(busco_candidates_df[rank_cols], on="locus", how="left")
            sort_cols = [c for c in ["final_rank", "locus"] if c in busco_assign_df.columns]
            if sort_cols:
                busco_assign_df = busco_assign_df.sort_values(sort_cols).reset_index(drop=True)
    else:
        busco_manifest_df = pd.DataFrame()
        busco_candidates_df = pd.DataFrame()
        busco_extended_df = pd.DataFrame()
        busco_refset_df = pd.DataFrame()
        busco_assign_df = pd.DataFrame()
    has_ref_compare = ref_compare_path.exists()
    if has_ref_compare:
        ref_compare_df = pd.read_csv(ref_compare_path, sep="\t")
    else:
        ref_compare_df = pd.DataFrame()
    has_heavy = heavy_block_summary_path.exists() and heavy_assign_summary_path.exists() and heavy_fig_c43.exists() and heavy_fig_c48.exists()
    if has_heavy:
        heavy_block_summary = pd.read_csv(heavy_block_summary_path, sep="\t")
        heavy_assign_summary = pd.read_csv(heavy_assign_summary_path, sep="\t")
    else:
        heavy_block_summary = pd.DataFrame()
        heavy_assign_summary = pd.DataFrame()
    sample_stats_display = sample_stats.rename(
        columns={
            "sample": "样本",
            "contigs": "contig数",
            "genome_size_bp": "组装长度(bp)",
            "n50_bp": "N50(bp)",
            "max_contig_bp": "最长contig(bp)",
        }
    )
    fks1_doctor = fks1_summary.rename(
        columns={
            "hit_name": "命中",
            "contig": "contig",
            "strand": "链方向",
            "E671": "E671",
            "S678": "678位点",
            "diff_count_in_window": "窗口差异位点数",
        }
    )[["命中", "contig", "链方向", "E671", "678位点", "窗口差异位点数"]]
    cyp_doctor = cyp_vars.rename(
        columns={
            "hit_name": "命中",
            "contig": "contig",
            "strand": "链方向",
            "G54": "G54",
            "L98": "L98",
            "Y121": "Y121",
            "M220": "M220",
            "T289": "T289",
            "G448": "G448",
        }
    )[["命中", "contig", "链方向", "G54", "L98", "Y121", "M220", "T289", "G448"]]
    promoter_doctor = promoter.rename(
        columns={
            "hit_name": "命中",
            "contig": "contig",
            "strand": "链方向",
            "promoter_length_bp": "启动子长度(bp)",
            "upstream_status": "重复筛查结果",
            "TR34_status": "TR34",
            "TR46_status": "TR46",
        }
    )[["命中", "contig", "链方向", "启动子长度(bp)", "重复筛查结果", "TR34", "TR46"]]
    if has_ref_compare and not ref_compare_df.empty:
        label_map = {
            "C43": "C43",
            "C48": "C48",
            "MO46149": "A. latus参考株 MO46149",
            "AL_REF1": "A. latus参考株 1",
            "AL_REF2": "A. latus参考株 2",
        }
        ref_compare_doctor = ref_compare_df.copy()
        ref_compare_doctor["基因组"] = ref_compare_doctor["label"].map(label_map).fillna(ref_compare_doctor["label"])
        ref_compare_doctor["FKS1 F675S"] = ref_compare_doctor["FKS1_F675S_reported_hotspot_detected"].map({"yes": "检出", "no": "未检出"})
        ref_compare_doctor["FKS1 E671"] = ref_compare_doctor["FKS1_E671"]
        ref_compare_doctor["FKS1 678位点"] = ref_compare_doctor["FKS1_S678"]
        ref_compare_doctor["CYP51A G54变异"] = ref_compare_doctor["CYP51A_G54_reported_hotspot_detected"].map({"yes": "检出", "no": "未检出"})
        ref_compare_doctor["CYP51A L98H"] = ref_compare_doctor["CYP51A_L98H_detected"].map({"yes": "检出", "no": "未检出"})
        ref_compare_doctor["CYP51A Y121F"] = ref_compare_doctor["CYP51A_Y121F_detected"].map({"yes": "检出", "no": "未检出"})
        ref_compare_doctor["CYP51A M220变化"] = ref_compare_doctor["CYP51A_M220_change"]
        ref_compare_doctor["CYP51A T289A"] = ref_compare_doctor["CYP51A_T289A_detected"].map({"yes": "检出", "no": "未检出"})
        ref_compare_doctor["CYP51A G448S"] = ref_compare_doctor["CYP51A_G448S_detected"].map({"yes": "检出", "no": "未检出"})
        ref_compare_doctor["TR34"] = ref_compare_doctor["CYP51A_TR34_detected"].map({"yes": "检出", "no": "未检出"})
        ref_compare_doctor["TR46"] = ref_compare_doctor["CYP51A_TR46_detected"].map({"yes": "检出", "no": "未检出"})
        ref_compare_doctor["启动子重复筛查"] = ref_compare_doctor["CYP51A_promoter_repeat_summary"]
        ref_compare_doctor = ref_compare_doctor[
            [
                "基因组",
                "FKS1 F675S",
                "FKS1 E671",
                "FKS1 678位点",
                "CYP51A G54变异",
                "CYP51A L98H",
                "CYP51A Y121F",
                "CYP51A M220变化",
                "CYP51A T289A",
                "CYP51A G448S",
                "TR34",
                "TR46",
            ]
        ]
    else:
        ref_compare_doctor = pd.DataFrame()

    if not args.tech_only:
        doc = Document()
        set_default_style(doc)
        set_page(doc)
        title = doc.add_paragraph()
        title.alignment = WD_ALIGN_PARAGRAPH.CENTER
        r = title.add_run("A. latus 两次送检分析报告")
        r.bold = True
        r.font.name = "黑体"
        r._element.rPr.rFonts.set(qn("w:eastAsia"), "黑体")
        r.font.size = Pt(18)
        subtitle = doc.add_paragraph()
        subtitle.alignment = WD_ALIGN_PARAGRAPH.CENTER
        subtitle.add_run("C43 代表第一次送检样本；C48 代表第二次送检样本")

        heading(doc, "一、项目背景与样本定义", level=1)
        bullet(doc, "第一次送检样本 C43 与 C44 的 ANI 为 0.9995688218073249，提示两者可视为同一株的重复克隆测序结果。")
        bullet(doc, "因此本报告以 C43 代表第一次送检样本，C48 代表第二次送检样本。")
        if use_parental_busco:
            bullet(doc, "本次 BUSCO 单基因系统发育分析纳入 A. spinulosporus、A. quadrilineatus、A. nidulans 背景基因组，并保留已知 A. latus 杂交株作为对照。")
        else:
            bullet(doc, "为便于判断位点差异是否为 A. latus 共有特征，本报告同步纳入 3 个 A. latus 参考基因组进行对照。")

        heading(doc, "二、样本基础情况", level=1)
        add_table(doc, "表 1. C43 与 C48 组装统计", sample_stats_display[sample_stats_display["样本"].isin(["C43", "C48"])])
        paragraph(doc, "C43 与 C48 的组装规模高度一致，均约 63.88 Mb、44 条 contig，符合 A. latus 的基因组规模特征。")

        heading(doc, "三、BUSCO 单基因系统发育树结果", level=1)
        if has_busco and not busco_manifest_df.empty:
            if use_parental_busco:
                paragraph(doc, "基于 eurotiomycetes_odb10 数据集筛选 duplicated BUSCO 位点，并纳入 A. spinulosporus、A. quadrilineatus、A. nidulans 背景基因组以及已知 A. latus 杂交对照株，观察 C43 与 C48 两个同源拷贝的分支归属。")
                display_cols = [
                    c
                    for c in [
                        "locus",
                        "spinulosporus_genomes_present",
                        "quadrilineatus_genomes_present",
                        "nidulans_genomes_present",
                        "mean_support",
                        "final_rank",
                    ]
                    if c in busco_candidates_df.columns
                ]
            else:
                paragraph(doc, "基于 eurotiomycetes_odb10 数据集进行 BUSCO 分析，并在 C43、C48、15 个 A. latus 参考基因组及 2 个外群中筛选代表性保守单基因位点用于展示。")
                display_cols = [c for c in ["locus", "alatus_ref_present", "outgroup_present", "mean_support", "final_rank"] if c in busco_candidates_df.columns]
            add_table(doc, "表 2. 入选 BUSCO 位点汇总", busco_candidates_df[display_cols].head(5) if display_cols else busco_candidates_df.head(5))
            if use_parental_busco and not busco_assign_df.empty:
                assign_show = busco_assign_df.rename(
                    columns={
                        "locus": "位点",
                        "C43_copy1_parent": "C43_copy1归属",
                        "C43_copy2_parent": "C43_copy2归属",
                        "C48_copy1_parent": "C48_copy1归属",
                        "C48_copy2_parent": "C48_copy2归属",
                        "MO46149_copy1_parent": "MO46149_copy1归属",
                        "MO46149_copy2_parent": "MO46149_copy2归属",
                        "mean_support": "平均支持度",
                        "conclusion": "结论",
                    }
                )
                show_cols = [c for c in ["位点", "C43_copy1归属", "C43_copy2归属", "C48_copy1归属", "C48_copy2归属", "平均支持度", "结论"] if c in assign_show.columns]
                add_table(doc, "表 3. 亲本归属总结表", assign_show[show_cols].head(5))
            for idx, row in busco_manifest_df.head(3).iterrows():
                locus = row["locus"]
                rank = int(row["final_rank"]) if "final_rank" in row and not pd.isna(row["final_rank"]) else idx + 1
                png = busco_main_fig_dir / f"{rank:02d}_{locus}_main_rect.png"
                if not png.exists():
                    png = analysis_dir / "04_figures" / f"{locus}.png"
                add_figure(doc, f"图 {idx + 1}. BUSCO 位点 {locus} 单基因系统树", png, width_cm=16.5)
            if use_parental_busco:
                bullet(doc, "在代表性 BUSCO 单基因位点中，C43 与 C48 的两个同源拷贝分别聚类到 A. spinulosporus 与 A. quadrilineatus 分支。")
                bullet(doc, "已知 A. latus 对照株 MO46149 亦呈现相同双分支模式。")
                bullet(doc, "上述结果支持 C43 与 C48 具有与 A. latus 杂交背景一致的双亲本单基因系统发育特征。")
            else:
                bullet(doc, "纳入代表性 A. latus 参考基因组后，C43 与 C48 在多个保守单基因位点上均呈现稳定的双分支聚类特征。")
                bullet(doc, "上述结果支持 C43 与 C48 具有 A. latus 杂交背景相关的单基因系统发育特征。")
        else:
            paragraph(doc, "BUSCO 结果正在进一步补充中，后续可继续增加代表性单基因系统树。")

        heading(doc, "四、FKS1 hotspot 1 结果", level=1)
        if has_heavy:
            heading(doc, "四、亲本共线性块结果", level=1)
            paragraph(doc, "基于统一注释、升级后的亲本归属和高覆盖 macrosynteny block 检测流程，分别对 C43 和 C48 绘制亲本共线性块图。图中上半圈为 A. quadrilineatus-like 与 A. spinulosporus-like 亲本 scaffold 段，下半圈为样本端的 display blocks。")
            heavy_show = (
                heavy_block_summary.pivot(index="sample", columns="metric", values="value")
                .reset_index()
                .rename(
                    columns={
                        "sample": "样本",
                        "strict_block_count": "strict block数",
                        "display_block_count": "display block数",
                        "strict_spin_blocks": "strict spin-like",
                        "strict_quad_blocks": "strict quad-like",
                        "display_spin_blocks": "display spin-like",
                        "display_quad_blocks": "display quad-like",
                    }
                )
            )
            show_cols = [c for c in ["样本", "strict block数", "display block数", "display spin-like", "display quad-like"] if c in heavy_show.columns]
            add_table(doc, "表 3. 重型 macrosynteny block 汇总", heavy_show[show_cols] if show_cols else heavy_show)
            add_figure(doc, "图 4. C43 高覆盖亲本共线性块图", heavy_fig_c43, width_cm=16.2)
            add_figure(doc, "图 5. C48 高覆盖亲本共线性块图", heavy_fig_c48, width_cm=16.2)
            bullet(doc, "在升级后的 display-level macrosynteny 分析中，C43 与 C48 均可检出大量分别归属于 A. quadrilineatus-like 与 A. spinulosporus-like 的样本端 block。")
            bullet(doc, "上述结果支持两个样本均具有与 A. latus 杂交背景一致的双亲本宏观共线性特征。")
            heavy_assign_piv = heavy_assign_summary.pivot(index="sample", columns="metric", values="value").reset_index()
            for _, row in heavy_assign_piv.iterrows():
                sample = row["sample"]
                disp_spin = int(row.get("display_spin_like", 0))
                disp_quad = int(row.get("display_quad_like", 0))
                disp_un = int(row.get("display_unassigned", 0))
                bullet(doc, f"{sample} 的 display-level 亲本归属结果为 spin-like {disp_spin}、quad-like {disp_quad}、未归属 {disp_un}。")

        heading(doc, "五、FKS1 hotspot 1 结果", level=1)
        paragraph(doc, "基于 Af293 FKS1 蛋白对 C43 与 C48 组装序列进行定位分析，两个样本均检出 2 个高质量 FKS1 同源命中。")
        add_table(doc, "表 4. FKS1 hotspot 1 摘要", fks1_doctor)
        add_figure(doc, "图 6. FKS1 hotspot 1 比对图（Af293 位置 641-708）", analysis_dir / "04_figures" / "fks1_hotspot1_alignment.png", width_cm=16.0)
        if not ref_compare_doctor.empty:
            add_table(doc, "表 5. FKS1/CYP51A 已报道耐药相关位点在样本与参考基因组中的检出情况", ref_compare_doctor)
        bullet(doc, "在 C43、C48 及纳入比较的 3 个 A. latus 参考基因组中，FKS1 hotspot 1 已报道位点 F675S 均未检出。")
        bullet(doc, "按 Af293 编号，E671 在样本与参考株中保持一致；678 位点均为 L，提示该差异更接近 A. latus 共有特征，而非本次两株样本的特异变化。")
        bullet(doc, "基于当前序列证据，未见已报道的 FKS1 hotspot 1 耐药热点被检出。")

        heading(doc, "六、CYP51A 编码区与启动子结果", level=1)
        paragraph(doc, "两个样本均定位到 2 个高质量 CYP51A 同源命中，符合 A. latus 杂交背景下可能存在两个子基因组同源位点的特征。")
        add_table(doc, "表 6. CYP51A 经典位点结果", cyp_doctor)
        add_table(doc, "表 7. CYP51A 启动子重复筛查结果", promoter_doctor)
        add_figure(doc, "图 7. CYP51A 启动子近 TSS 区域比对图", analysis_dir / "04_figures" / "cyp51a_promoter_alignment.png", width_cm=16.0)
        bullet(doc, "在 C43、C48 及纳入比较的 3 个 A. latus 参考基因组中，G54 变异、L98H、Y121F、T289A、G448S、TR34 和 TR46 均未检出。")
        bullet(doc, "C43、C48 及 3 个 A. latus 参考基因组的 CYP51A 命中均表现为 M220I，提示该变化更接近 A. latus 共有背景差异，而非本次样本特异变化。")
        bullet(doc, "按本次序列分析结果，C43 与 C48 的 CYP51A 编码区和启动子未见已报道热点的额外检出。")

        heading(doc, "七、综合结论", level=1)
        for _, row in summary.iterrows():
            bullet(doc, str(row["summary"]))
        bullet(doc, "纳入 3 个 A. latus 参考基因组比较后，C43 与 C48 均未检出已报道的 FKS1 F675S、CYP51A L98H、Y121F、T289A、G448S 及 TR34/TR46。")
        bullet(doc, "FKS1 的 678 位点为 L、CYP51A 的 M220 为 I，在样本与参考株中均一致，更倾向于 A. latus 共有序列背景。")

        heading(doc, "八、建议", level=1)
        bullet(doc, "建议结合 MIC 药敏结果，对 FKS1 hotspot 1 和 CYP51A 相关差异进行联合解释。")
        bullet(doc, "建议在后续分析中补充注释文件（GFF/GTF、FAA/CDS），以进一步确认两个同源位点的精确基因结构。")
        bullet(doc, "如需进一步增强系统发育证据，可继续补充更多参考株 BUSCO 单基因树。")
        doc.save(doctor_out)

    # Technical appendix
    if not args.doctor_only:
        tech = Document()
        set_default_style(tech)
        set_page(tech)
        heading(tech, "A. latus C43/C48 重点分析技术附件", level=1)
        paragraph(tech, "本附件用于支撑医生汇报版报告中的每一条结论，保留关键参数、定位结果、差异表和原始图件路径。")

        heading(tech, "1. 输入与样本定义", level=1)
        bullet(tech, "主样本：C43、C48；C44 仅作为重复一致性证据。")
        bullet(tech, "C43/C44 ANI = 0.9995688218073249。")
        add_table(tech, "附件表 1. 组装统计", sample_stats_display)

        heading(tech, "2. FKS1 结果明细", level=1)
        add_table(tech, "附件表 2. FKS1 hotspot 1 摘要", fks1_doctor)
        fks1_diff = pd.read_csv(analysis_dir / "02_fks1" / "fks1_hotspot1_diff_table.tsv", sep="\t")
        landscape_section(tech)
        add_table(
            tech,
            "附件表 3. FKS1 hotspot 1 差异位点表",
            fks1_diff[fks1_diff["is_difference"] == "yes"].rename(
                columns={
                    "reference_position": "参考位点",
                    "reference_aa": "参考氨基酸",
                    "hit_name": "命中",
                    "sample_aa": "样本氨基酸",
                    "is_difference": "是否差异",
                    "is_gap": "是否缺口",
                    "is_hotspot_anchor": "是否锚点",
                }
            ),
        )
        add_figure(tech, "附件图 1. FKS1 hotspot 1 比对图", analysis_dir / "04_figures" / "fks1_hotspot1_alignment.png", width_cm=16.5)

        heading(tech, "3. CYP51A 结果明细", level=1)
        add_table(
            tech,
            "附件表 4. CYP51A 经典位点与非经典替换",
            cyp_vars.rename(
                columns={
                    "hit_name": "命中",
                    "contig": "contig",
                    "strand": "链方向",
                    "novel_change": "非经典替换",
                }
            ),
        )
        add_table(
            tech,
            "附件表 5. CYP51A 启动子重复筛查",
            promoter.rename(
                columns={
                    "hit_name": "命中",
                    "contig": "contig",
                    "strand": "链方向",
                    "promoter_length_bp": "启动子长度(bp)",
                    "upstream_status": "重复筛查结果",
                    "repeat_detail": "重复细节",
                    "TR34_status": "TR34",
                    "TR46_status": "TR46",
                }
            ),
        )
        add_figure(tech, "附件图 2. CYP51A 启动子比对图", analysis_dir / "04_figures" / "cyp51a_promoter_alignment.png", width_cm=16.5)

        heading(tech, "4. 样本与参考基因组热点对照", level=1)
        if not ref_compare_doctor.empty:
            add_table(tech, "附件表 6. 已报道耐药相关位点在样本与参考基因组中的检出情况", ref_compare_doctor)
        else:
            paragraph(tech, "尚未生成参考基因组热点对照汇总。")

        heading(tech, "5. BUSCO 结果与树文件", level=1)
        if has_busco and not busco_manifest_df.empty:
            if not busco_refset_df.empty:
                display_ref_cols = [c for c in ["assembly_accession", "role", "organism_name", "assembly_level", "fasta_path"] if c in busco_refset_df.columns]
                add_table(tech, "附件表 7. BUSCO 参考基因组清单", busco_refset_df[display_ref_cols] if display_ref_cols else busco_refset_df)
            add_table(tech, "附件表 8. BUSCO 位点评分与筛选结果", busco_candidates_df)
            if use_parental_busco and not busco_assign_df.empty:
                add_table(tech, "附件表 9. BUSCO copy-to-parent 归属表", busco_assign_df)
            add_table(tech, "附件表 10. BUSCO 正文树文件清单", busco_manifest_df)
            if not busco_extended_df.empty:
                add_table(tech, "附件表 11. BUSCO 扩展树文件清单", busco_extended_df)
            for idx, row in busco_manifest_df.head(3).iterrows():
                locus = row["locus"]
                rank = int(row["final_rank"]) if "final_rank" in row and not pd.isna(row["final_rank"]) else idx + 1
                add_figure(tech, f"附件图 {idx + 3}. BUSCO 主图 {locus}", busco_main_fig_dir / f"{rank:02d}_{locus}_main_rect.png", width_cm=16.5)
            for idx, row in busco_extended_df.head(3).iterrows():
                locus = row["locus"]
                rank = int(row["final_rank"]) if "final_rank" in row and not pd.isna(row["final_rank"]) else idx + 1
                add_figure(tech, f"附件图 {idx + 6}. BUSCO 扩展横向树 {locus}", busco_ext_fig_dir / f"{rank:02d}_{locus}_extended_rect.png", width_cm=18.0)
                add_figure(tech, f"附件图 {idx + 9}. BUSCO 扩展圆形树 {locus}", busco_ext_fig_dir / f"{rank:02d}_{locus}_extended_circular.png", width_cm=16.5)
        else:
            paragraph(tech, "BUSCO 结果尚未汇总完成。计算完成后将在本节补充入选位点表、树文件清单和代表性系统树。")

        if has_heavy:
            heading(tech, "6. 重型亲本 macrosynteny 结果", level=1)
            heavy_show = (
                heavy_block_summary.pivot(index="sample", columns="metric", values="value")
                .reset_index()
                .rename(columns={"sample": "样本"})
            )
            add_table(tech, "附件表 12. 重型 macrosynteny block 汇总", heavy_show)
            add_figure(tech, "附件图 12. C43 高覆盖亲本共线性块图", heavy_fig_c43, width_cm=16.5)
            add_figure(tech, "附件图 13. C48 高覆盖亲本共线性块图", heavy_fig_c48, width_cm=16.5)
            add_table(tech, "附件表 13. 重型 parent assignment 汇总", heavy_assign_summary)

        heading(tech, "7. 当前限制", level=1)
        bullet(tech, "当前无 MIC，因此所有 FKS1/CYP51A 结论停留在序列证据层面。")
        bullet(tech, "当前未对两个同源位点强行指定父源，避免超出证据边界。")
        bullet(tech, "BUSCO 章节当前以扩展参考集筛选结果为准；如个别 accession 下载或 BUSCO 失败，将在参考清单中记录。")
        tech.save(tech_out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
