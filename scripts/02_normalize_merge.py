#!/usr/bin/env python3
"""Normalize raw compound source tables and merge into a processed table."""

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
PROCESSED_DIR = ROOT / "data" / "processed"
MERGED_TABLE = PROCESSED_DIR / "perturbagens_merged.csv"

HEADER = [
    "compound_name",
    "source",
    "source_id",
    "inchikey",
    "smiles",
    "target",
    "mechanism",
]


def main() -> None:
    PROCESSED_DIR.mkdir(parents=True, exist_ok=True)
    if not MERGED_TABLE.exists():
        MERGED_TABLE.write_text(",".join(HEADER) + "\n", encoding="utf-8")
    print(f"Wrote/verified: {MERGED_TABLE}")


if __name__ == "__main__":
    main()
