from __future__ import annotations

import base64
import shutil
import subprocess
import tempfile
from datetime import datetime
from pathlib import Path
from typing import Optional

from tools.panelb_editor.export_inline import inline_svg_uses

EXPORT_DIR = Path('/Users/bupoo/Github/知识库/韩东升项目/tools/panelb_editor/exports')


def _timestamped_name(sample: str, suffix: str) -> str:
    stamp = datetime.now().strftime('%Y%m%d_%H%M%S')
    return f'{sample.lower()}_{stamp}{suffix}'


def save_svg(svg_markup: str, sample: str, output_dir: Optional[Path] = None) -> Path:
    target_dir = Path(output_dir or EXPORT_DIR)
    target_dir.mkdir(parents=True, exist_ok=True)
    path = target_dir / _timestamped_name(sample, '.svg')
    path.write_text(svg_markup, encoding='utf-8')
    return path


def save_png_data_url(data_url: str, sample: str, output_dir: Optional[Path] = None) -> Path:
    if ',' not in data_url:
        raise ValueError('Invalid PNG data URL')
    _, encoded = data_url.split(',', 1)
    binary = base64.b64decode(encoded)
    target_dir = Path(output_dir or EXPORT_DIR)
    target_dir.mkdir(parents=True, exist_ok=True)
    path = target_dir / _timestamped_name(sample, '.png')
    path.write_bytes(binary)
    return path


def save_png_from_svg(svg_markup: str, sample: str, output_dir: Optional[Path] = None, max_size: int = 2400) -> Path:
    sips = shutil.which("sips")
    if not sips:
        raise RuntimeError("sips is not available on this system")
    target_dir = Path(output_dir or EXPORT_DIR)
    target_dir.mkdir(parents=True, exist_ok=True)
    output_path = target_dir / _timestamped_name(sample, ".png")
    flattened = inline_svg_uses(svg_markup)
    with tempfile.TemporaryDirectory() as tmpdir:
        tmp_svg = Path(tmpdir) / f"{sample.lower()}.svg"
        tmp_svg.write_text(flattened, encoding="utf-8")
        result = subprocess.run(
            [sips, "-s", "format", "png", "-Z", str(max_size), str(tmp_svg), "--out", str(output_path)],
            capture_output=True,
            text=True,
            check=False,
        )
    if result.returncode != 0:
        raise RuntimeError(result.stderr.strip() or result.stdout.strip() or "Failed to export PNG")
    return output_path
