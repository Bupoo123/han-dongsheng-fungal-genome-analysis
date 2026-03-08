#!/usr/bin/env python3
from __future__ import annotations

import argparse
import subprocess
from pathlib import Path


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description="Run BUSCO genome mode for multiple assemblies")
    p.add_argument("--lineage", default="eurotiomycetes_odb10")
    p.add_argument("--cpu", type=int, default=8)
    p.add_argument("--out-path", required=True)
    p.add_argument("--download-path", required=True)
    p.add_argument("--env-prefix", default="")
    p.add_argument("items", nargs="+", help="label=/abs/or/rel/path.fa")
    return p.parse_args()


def main() -> int:
    args = parse_args()
    out_path = Path(args.out_path)
    out_path.mkdir(parents=True, exist_ok=True)
    Path(args.download_path).mkdir(parents=True, exist_ok=True)
    for item in args.items:
        label, fasta = item.split("=", 1)
        cmd = [
            "python",
            "-m",
            "busco.run_BUSCO",
            "-i",
            fasta,
            "-o",
            label,
            "-m",
            "genome",
            "-l",
            args.lineage,
            "--cpu",
            str(args.cpu),
            "--out_path",
            str(out_path),
            "--download_path",
            str(Path(args.download_path)),
            "--force",
        ]
        env = None
        if args.env_prefix:
            env = dict(**__import__("os").environ)
            env["MAMBA_ROOT_PREFIX"] = args.env_prefix
        print("Running:", " ".join(cmd), flush=True)
        subprocess.run(cmd, check=True, env=env)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
