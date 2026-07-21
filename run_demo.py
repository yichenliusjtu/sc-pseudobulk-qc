from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

from sc_pseudobulk.demo import run


def main() -> None:
    parser = argparse.ArgumentParser(description="运行合成审计基准演示")
    parser.add_argument("--config", type=Path, default=ROOT / "configs/default.yaml")
    parser.add_argument("--output", type=Path, default=ROOT / "artifacts")
    args = parser.parse_args()
    run(args.config, args.output)


if __name__ == "__main__":
    main()
