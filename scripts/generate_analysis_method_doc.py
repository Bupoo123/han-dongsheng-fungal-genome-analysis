#!/usr/bin/env python3
from __future__ import annotations

import argparse
from pathlib import Path

from docx import Document
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.shared import Cm, Pt


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Generate client-facing analysis method DOCX")
    p.add_argument("--out", required=True, help="Output .docx path")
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


def add_title(doc: Document, title: str, subtitle: str) -> None:
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    run = p.add_run(title)
    run.bold = True
    run.font.name = "黑体"
    run._element.rPr.rFonts.set(qn("w:eastAsia"), "黑体")
    run.font.size = Pt(18)

    p2 = doc.add_paragraph()
    p2.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r2 = p2.add_run(subtitle)
    r2.font.name = "宋体"
    r2._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
    r2.font.size = Pt(11)


def heading(doc: Document, text: str) -> None:
    p = doc.add_paragraph()
    p.paragraph_format.space_before = Pt(8)
    p.paragraph_format.space_after = Pt(4)
    run = p.add_run(text)
    run.bold = True
    run.font.name = "黑体"
    run._element.rPr.rFonts.set(qn("w:eastAsia"), "黑体")
    run.font.size = Pt(14)


def paragraph(doc: Document, text: str) -> None:
    p = doc.add_paragraph()
    p.paragraph_format.space_after = Pt(3)
    run = p.add_run(text)
    run.font.name = "宋体"
    run._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
    run.font.size = Pt(11)


def bullet(doc: Document, text: str) -> None:
    p = doc.add_paragraph(style="List Bullet")
    p.paragraph_format.space_after = Pt(1)
    run = p.add_run(text)
    run.font.name = "宋体"
    run._element.rPr.rFonts.set(qn("w:eastAsia"), "宋体")
    run.font.size = Pt(11)


def add_framework_table(doc: Document) -> None:
    table = doc.add_table(rows=1, cols=3)
    table.style = "Table Grid"
    headers = ["分析模块", "使用数据", "输出内容"]
    for idx, h in enumerate(headers):
        table.rows[0].cells[idx].text = h

    rows = [
        ("样本定义", "C43、C44、C48 的组装结果和 ANI 信息", "确定 C43 代表第一次送检样本，C48 代表第二次送检样本"),
        ("单基因系统发育", "全基因组组装序列 + BUSCO 保守基因集 + A. latus 参考基因组", "代表性 BUSCO 单基因系统树"),
        ("FKS1 hotspot 1", "全基因组组装序列 + Af293 FKS1 参考蛋白 + A. latus 参考基因组", "热点区域比对、已报道位点检出结果"),
        ("CYP51A 编码区", "全基因组组装序列 + Af293 CYP51A 参考蛋白 + A. latus 参考基因组", "经典位点检出结果"),
        ("CYP51A 启动子", "CYP51A 上游序列 + 启动子重复筛查", "TR34/TR46 等重复检出结果"),
    ]
    for row in rows:
        cells = table.add_row().cells
        for idx, value in enumerate(row):
            cells[idx].text = value


def main() -> int:
    args = parse_args()
    out = Path(args.out)
    out.parent.mkdir(parents=True, exist_ok=True)

    doc = Document()
    set_default_style(doc)
    set_page(doc)
    add_title(doc, "A. latus 两次送检样本分析流程说明", "客户沟通版")

    paragraph(doc, "本说明用于介绍本次 A. latus 两次送检样本的整体分析思路、使用的数据类型、重点分析模块及结果解释原则，便于结合正式报告理解分析过程。")

    heading(doc, "一、分析目的")
    paragraph(doc, "本次分析围绕两次送检样本展开，重点回答 3 个问题：一是单基因系统发育关系如何；二是 FKS1 基因 hotspot 1 区域是否检出已报道耐药相关位点；三是 CYP51A 编码区及其启动子是否检出已报道的唑类耐药相关位点。")

    heading(doc, "二、样本纳入原则")
    bullet(doc, "第一次送检中，C43 与 C44 的全基因组 ANI 为 0.9995688218073249，提示两者可视为同一株的重复克隆测序结果。")
    bullet(doc, "因此本次正式分析采用 C43 代表第一次送检样本，C48 代表第二次送检样本。")
    bullet(doc, "为判断观察到的差异是样本特异变化还是 A. latus 共有背景特征，本次同步纳入 3 个 A. latus 参考基因组进行对照分析。")

    heading(doc, "三、输入数据与总体框架")
    paragraph(doc, "本次分析的核心输入数据为各样本的全基因组组装序列，即基于测序数据得到的 FASTA 文件。在此基础上分别完成单基因系统发育分析、目标耐药基因定位与序列比对，以及 CYP51A 上游启动子重复筛查。")
    add_framework_table(doc)

    heading(doc, "四、单基因系统发育树分析流程")
    paragraph(doc, "为避免仅依赖全基因组平均相似性，本次进一步采用 BUSCO 保守基因集开展单基因系统发育分析。BUSCO 可用于从基因组中提取一组跨菌株相对稳定、适合系统比较的保守同源基因。")
    bullet(doc, "对 C43、C48 及纳入的参考基因组运行 BUSCO 分析。")
    bullet(doc, "采用 eurotiomycetes_odb10 真菌数据库作为保守基因参考。")
    bullet(doc, "筛选样本中质量较高、可稳定识别的 BUSCO 基因位点。")
    bullet(doc, "对每个位点分别进行多序列比对和单基因系统发育树构建。")
    bullet(doc, "最终选取系统关系清晰的代表性单基因树用于展示。")
    paragraph(doc, "这一部分的主要目的，是观察 C43 与 C48 在单个保守基因层面与 A. latus 参考株之间的聚类关系，并判断是否呈现 A. latus 杂交背景常见的双分支特征。")

    heading(doc, "五、FKS1 hotspot 1 分析流程")
    paragraph(doc, "FKS1 是棘白菌素类药物相关的重要基因。本次重点检查 hotspot 1 区域是否存在已报道的耐药相关热点。")
    bullet(doc, "以公开参考株 A. fumigatus Af293 的 FKS1 蛋白序列作为参照。")
    bullet(doc, "在 C43、C48 及 A. latus 参考基因组中定位 FKS1 同源序列。")
    bullet(doc, "对命中序列进行蛋白水平比对，并按 Af293 的编号体系标注关键位点。")
    bullet(doc, "重点判断已报道热点位点是否检出，例如 F675S。")
    bullet(doc, "同时记录 hotspot 1 邻近区域的其他氨基酸差异，并与 A. latus 参考基因组共同比较。")
    paragraph(doc, "这一部分的重点不是只看样本之间是否不同，而是明确区分某个差异是已报道耐药热点，还是 A. latus 物种背景中普遍存在的共有变化。")

    heading(doc, "六、CYP51A 编码区分析流程")
    paragraph(doc, "CYP51A 是唑类药物耐药分析中的核心基因。本次对其编码区进行了已报道热点位点筛查。")
    bullet(doc, "以公开参考株 A. fumigatus Af293 的 CYP51A 蛋白序列作为参照。")
    bullet(doc, "在 C43、C48 及参考基因组中定位 CYP51A 同源序列。")
    bullet(doc, "对定位结果进行蛋白序列比对。")
    bullet(doc, "按 Af293 编号体系检查 G54、L98、Y121、M220、T289、G448 等已报道热点位点。")
    bullet(doc, "结合 A. latus 参考基因组对照，判断这些变化是否为样本特异变化。")

    heading(doc, "七、CYP51A 启动子分析流程")
    paragraph(doc, "除编码区外，CYP51A 上游启动子重复也是唑类耐药分析的重要内容。本次对每个 CYP51A 命中位点上游约 1500 bp 序列进行了重复筛查。")
    bullet(doc, "提取各 CYP51A 命中位点的上游序列。")
    bullet(doc, "对上游区域进行重复序列分析。")
    bullet(doc, "重点检查已报道的 TR34 和 TR46 型串联重复。")
    bullet(doc, "同时观察是否存在其他明显重复扩增现象。")
    paragraph(doc, "通过这一分析，可判断样本中是否存在已报道的 CYP51A 启动子重复型耐药机制。")

    heading(doc, "八、结果解释原则")
    bullet(doc, "如果某个已报道耐药热点在样本中检出，而在参考中不常见，则需要重点关注。")
    bullet(doc, "如果某个差异在样本和多个 A. latus 参考基因组中均一致存在，则更倾向于物种或谱系共有背景差异。")
    bullet(doc, "如果未检出已报道热点，可表述为当前未检出已报道耐药相关位点。")
    bullet(doc, "由于本次主要基于基因组序列分析，最终耐药表型仍建议结合药敏结果综合判断。")

    heading(doc, "九、本次分析的特点")
    bullet(doc, "不仅比较 C43 与 C48 两次送检样本。")
    bullet(doc, "同时纳入 A. latus 参考基因组进行共同对照。")
    bullet(doc, "分析重点放在已报道耐药热点是否检出。")
    bullet(doc, "可区分样本特异变化与物种共有背景差异。")

    heading(doc, "十、适用范围与建议")
    paragraph(doc, "本次分析结论属于基于全基因组序列的分子水平分析结论，可用于科室会汇报、样本间比较及已报道耐药热点的初步筛查。若需进一步判断耐药表型，仍建议结合 MIC 药敏结果，并在需要时补充更多临床资料或功能验证。")

    doc.save(out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
