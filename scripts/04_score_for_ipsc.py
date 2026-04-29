#!/usr/bin/env python3
"""Score enriched perturbagens for iPSC screening readiness."""

from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
OUTPUT_DIR = ROOT / "output"
MASTER_TABLE = OUTPUT_DIR / "perturbagen_master_table.csv"
SCREEN_READY_LIST = OUTPUT_DIR / "stem_cell_screen_ready_list.csv"

MASTER_HEADER = [
    "compound_name",
    "inchikey",
    "smiles",
    "target",
    "mechanism",
    "target_relevance_score",
    "stem_cell_evidence_score",
    "safety_score",
    "vendor_availability_score",
    "identifier_completeness_score",
    "ipsc_priority_score",
]

SCREEN_READY_HEADER = [
    "compound_name",
    "inchikey",
    "smiles",
    "recommended_concentration",
    "vendor",
    "catalog_id",
    "ipsc_priority_score",
]


def ensure_csv(path: Path, header: list[str]) -> None:
    if not path.exists():
        path.write_text(",".join(header) + "\n", encoding="utf-8")


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    ensure_csv(MASTER_TABLE, MASTER_HEADER)
    ensure_csv(SCREEN_READY_LIST, SCREEN_READY_HEADER)
    print(f"Wrote/verified: {MASTER_TABLE}")
    print(f"Wrote/verified: {SCREEN_READY_LIST}")


if __name__ == "__main__":
    main()
