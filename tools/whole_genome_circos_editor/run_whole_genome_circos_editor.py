from __future__ import annotations

import argparse
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[2]
if str(ROOT) not in sys.path:
    sys.path.insert(0, str(ROOT))

from tools.whole_genome_circos_editor.server import create_app


DEFAULT_HOST = "127.0.0.1"
DEFAULT_PORT = 8766


def main() -> None:
    parser = argparse.ArgumentParser(description="Run the local whole-genome circos editor.")
    parser.add_argument("--host", default=DEFAULT_HOST)
    parser.add_argument("--port", type=int, default=DEFAULT_PORT)
    args = parser.parse_args()

    app = create_app()
    app.run(host=args.host, port=args.port, debug=False)


if __name__ == "__main__":
    main()

