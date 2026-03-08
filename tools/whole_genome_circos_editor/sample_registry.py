from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path


ROOT = Path("/Users/bupoo/Github/知识库/韩东升项目")


@dataclass(frozen=True)
class SampleConfig:
    sample: str
    track_path: Path
    export_prefix: str


SAMPLE_REGISTRY = {
    "C43": SampleConfig(
        sample="C43",
        track_path=ROOT / "output/analysis/whole_genome_circos/tracks/C43.windows.tsv",
        export_prefix="c43_circos_editor",
    ),
    "C44": SampleConfig(
        sample="C44",
        track_path=ROOT / "output/analysis/whole_genome_circos/tracks/C44.windows.tsv",
        export_prefix="c44_circos_editor",
    ),
    "C48": SampleConfig(
        sample="C48",
        track_path=ROOT / "output/analysis/whole_genome_circos/tracks/C48.windows.tsv",
        export_prefix="c48_circos_editor",
    ),
}

