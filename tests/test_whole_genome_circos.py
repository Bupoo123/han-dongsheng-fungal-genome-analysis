from pathlib import Path


def parse_tsv(path: Path) -> list[dict[str, str]]:
    lines = path.read_text().strip().splitlines()
    header = lines[0].split("\t")
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def test_sample_inputs_manifest_has_three_samples():
    manifest = Path(
        "/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/metadata/sample_inputs.tsv"
    )
    rows = parse_tsv(manifest)
    assert [row["sample"] for row in rows] == ["C43", "C44", "C48"]


def test_c44_normalized_annotation_has_gene_features():
    path = Path(
        "/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/annotations/C44.pred.gff3"
    )
    gene_count = 0
    for line in path.read_text().splitlines():
        if not line or line.startswith("#"):
            continue
        cols = line.split("\t")
        if len(cols) > 2 and cols[2] == "gene":
            gene_count += 1
    assert gene_count > 100


def test_c43_window_tracks_include_gene_density_and_gc_fraction():
    path = Path(
        "/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/tracks/C43.windows.tsv"
    )
    rows = parse_tsv(path)
    assert rows
    assert {
        "sample",
        "seqid",
        "start",
        "end",
        "gene_density",
        "gc_fraction",
    } <= set(rows[0])


def test_c43_circos_png_exists():
    path = Path(
        "/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/figures/C43_whole_genome_circos.png"
    )
    assert path.exists()
    assert path.stat().st_size > 10_000


def test_all_samples_have_circos_pngs():
    for sample in ["C43", "C44", "C48"]:
        path = Path(
            f"/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/figures/{sample}_whole_genome_circos.png"
        )
        assert path.exists()
        assert path.stat().st_size > 10_000


def test_render_summary_records_three_samples():
    path = Path(
        "/Users/bupoo/Github/知识库/韩东升项目/output/analysis/whole_genome_circos/logs/render_summary.tsv"
    )
    rows = parse_tsv(path)
    assert len(rows) == 3
    assert {row["sample"] for row in rows} == {"C43", "C44", "C48"}
