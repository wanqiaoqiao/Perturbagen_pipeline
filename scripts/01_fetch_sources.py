#!/usr/bin/env python3
"""Fetch raw perturbagen source files into data/raw."""

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = ROOT / "data" / "raw"


def main() -> None:
    sources = ["lincs", "chembl", "iuphar", "vendors"]
    for source in sources:
        path = RAW_DIR / source
        path.mkdir(parents=True, exist_ok=True)
        print(f"Ready: {path}")


if __name__ == "__main__":
    main()
