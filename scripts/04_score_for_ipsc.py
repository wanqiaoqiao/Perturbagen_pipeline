#!/usr/bin/env python3
"""Prioritize merged perturbagens for experimental validation."""

from __future__ import annotations

import re
from pathlib import Path

import pandas as pd
import yaml
from rdkit import Chem, DataStructs
from rdkit.Chem import AllChem


ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "config" / "targets.yml"
PROCESSED_DIR = ROOT / "data" / "processed"
OUTPUT_DIR = ROOT / "output"
PROCESSED_MASTER_TABLE = PROCESSED_DIR / "perturbagen_master_table.csv"
OUTPUT_MASTER_TABLE = OUTPUT_DIR / "perturbagen_master_table.csv"
SCREEN_READY_LIST = OUTPUT_DIR / "stem_cell_screen_ready_list.csv"
SMALL_MOLECULE_SCREEN_READY = OUTPUT_DIR / "small_molecule_screen_ready_list.csv"
BIOLOGIC_SCREEN_READY = OUTPUT_DIR / "biologic_screen_ready_list.csv"
TOP_50_VALIDATION = OUTPUT_DIR / "top_50_validation_candidates.csv"
TOP_50_BIOLOGICS = OUTPUT_DIR / "top_50_biologic_candidates.csv"
TOP_200_SCREENING = OUTPUT_DIR / "top_200_screening_candidates.csv"
PATHWAY_BALANCED_PANEL = OUTPUT_DIR / "pathway_balanced_candidate_panel.csv"

FALLBACK_KEYWORDS = [
    "Wnt",
    "GSK3",
    "TGF",
    "Activin",
    "BMP",
    "FGF",
    "Hedgehog",
    "SMO",
    "Notch",
    "retinoic",
    "JAK",
    "STAT",
    "HDAC",
    "DNMT",
    "ROCK",
]


def clean_text(value) -> str:
    if value is None or pd.isna(value):
        return ""
    text = str(value).strip()
    if text.lower() in {"", "nan", "none", "null"}:
        return ""
    return text


def text_value(row: pd.Series, *names: str) -> str:
    return " ".join(clean_text(row.get(name)) for name in names if clean_text(row.get(name)))


def split_values(value) -> list[str]:
    text = clean_text(value)
    if not text:
        return []
    return [item.strip() for item in re.split(r"\s*[|,;]\s*", text) if item.strip()]


def count_values(value) -> int:
    return len(set(split_values(value)))


def has_word(text: str, term: str) -> bool:
    if not text or not term:
        return False
    return re.search(rf"(?<![A-Za-z0-9]){re.escape(term.lower())}(?![A-Za-z0-9])", text.lower()) is not None


def contains_term(text: str, term: str) -> bool:
    return bool(text and term and term.lower() in text.lower())


def load_target_config() -> dict:
    if not CONFIG.exists():
        return {"pathways": [], "genes": [], "keywords": FALLBACK_KEYWORDS}

    with open(CONFIG, "r", encoding="utf-8") as handle:
        config = yaml.safe_load(handle) or {}

    pathways = []
    genes = set()
    keywords = set()
    for pathway, payload in (config.get("pathways") or {}).items():
        pathways.append(str(pathway))
        keywords.add(str(pathway))
        keywords.add(str(pathway).replace("_", " "))
        for gene in payload.get("genes", []) or []:
            genes.add(str(gene).upper())
            keywords.add(str(gene))
        for keyword in payload.get("keywords", []) or []:
            keywords.add(str(keyword))

    if not keywords:
        keywords.update(FALLBACK_KEYWORDS)
    return {
        "pathways": sorted(set(pathways), key=str.lower),
        "genes": sorted(genes),
        "keywords": sorted({keyword for keyword in keywords if keyword}, key=str.lower),
    }


def score_target_relevance(row: pd.Series, target_config: dict) -> int:
    target_gene_text = text_value(row, "target_gene", "target_genes")
    target_text = text_value(row, "target", "targets")
    pathway_text = text_value(row, "pathway", "pathways")
    moa_text = text_value(row, "mode_of_action", "moa", "mechanism", "mechanisms", "actions")
    library_text = text_value(row, "library_name", "library_names")
    name_text = text_value(row, "canonical_name", "compound_name", "synonyms")
    combined_text = " ".join([name_text, target_text, pathway_text, moa_text, library_text])

    exact_gene_hits = sum(1 for gene in target_config["genes"] if has_word(target_gene_text, gene))
    pathway_hits = 0
    for pathway in target_config["pathways"]:
        if contains_term(pathway_text, pathway) or contains_term(pathway_text, pathway.replace("_", " ")):
            pathway_hits += 1

    keyword_hits = 0
    for keyword in target_config["keywords"]:
        if contains_term(combined_text, keyword):
            keyword_hits += 1

    score = min(exact_gene_hits * 8, 24)
    score += min(pathway_hits * 4, 12)
    score += min(keyword_hits * 3, 12)
    return min(score, 30)


def classify_modality(row: pd.Series) -> str:
    perturbagen_type = text_value(row, "perturbagen_type").lower()
    has_structure = bool(text_value(row, "smiles", "inchikey"))

    if "trt_lig" in perturbagen_type or "antibody" in perturbagen_type or "peptide" in perturbagen_type:
        return "biologic"
    if "protein" in perturbagen_type and not has_structure:
        return "biologic"
    if any(term in perturbagen_type for term in ["trt_sh", "trt_oe", "trt_xpr", "ctl_vector"]):
        return "genetic_perturbation"
    if has_structure or any(
        term in perturbagen_type
        for term in ["small molecule", "synthetic organic", "trt_cp", "free base", "salt", "natural product"]
    ):
        return "small_molecule"
    return "other"


def score_biologic_target_relevance(row: pd.Series, target_config: dict) -> int:
    name_text = text_value(row, "canonical_name", "compound_name", "synonyms")
    target_gene_text = text_value(row, "target_gene", "target_genes")
    target_text = text_value(row, "target", "targets")
    pathway_text = text_value(row, "pathway", "pathways")
    combined_text = " ".join([name_text, target_text, pathway_text, text_value(row, "mechanisms", "actions")])

    exact_gene_hits = sum(1 for gene in target_config["genes"] if has_word(target_gene_text, gene))
    pathway_hits = sum(
        1
        for pathway in target_config["pathways"]
        if contains_term(pathway_text, pathway) or contains_term(pathway_text, pathway.replace("_", " "))
    )
    name_keyword_hits = sum(1 for keyword in target_config["keywords"] if contains_term(name_text, keyword))
    evidence_keyword_hits = sum(1 for keyword in target_config["keywords"] if contains_term(combined_text, keyword))

    score = min(exact_gene_hits * 8, 16)
    score += min(pathway_hits * 6, 18)
    score += min(name_keyword_hits * 8, 24)
    score += min(evidence_keyword_hits * 4, 16)
    return min(score, 40)


def score_source_confidence(row: pd.Series) -> int:
    source = text_value(row, "source", "sources")
    score = 0
    if "Selleck" in source or "Tocris" in source:
        score += 8
    if "ChEMBL" in source:
        score += 6
    if "IUPHAR" in source:
        score += 6
    if "LINCS" in source:
        score += 5
    return min(score, 15)


def parse_activity_values(value) -> list[float]:
    values = []
    for item in split_values(value):
        match = re.search(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", item)
        if not match:
            continue
        number = float(match.group(0))
        if number > 0:
            values.append(number)
    return values


def score_potency(row: pd.Series) -> int:
    values = parse_activity_values(row.get("activity_values"))
    if not values:
        return 0

    units = text_value(row, "activity_units").lower()
    min_value = min(values)

    if "nm" in units:
        if min_value <= 10:
            return 20
        if min_value <= 100:
            return 15
        if min_value <= 1000:
            return 10
        if min_value <= 10000:
            return 5
        return 0

    # Some records may carry pChEMBL-like values without units.
    pchembl_like = [value for value in values if 4 <= value <= 12]
    if pchembl_like:
        best = max(pchembl_like)
        if best >= 8:
            return 20
        if best >= 7:
            return 15
        if best >= 6:
            return 10
        if best >= 5:
            return 5
    return 0


def score_vendor_availability(row: pd.Series) -> int:
    source = text_value(row, "source", "sources")
    vendor = text_value(row, "vendor")
    catalog = text_value(row, "catalog_id", "catalog_ids")
    library = text_value(row, "library_name", "library_names")

    score = 0
    if "Selleck" in source or "Selleck" in vendor or "Tocris" in source or "Tocris" in vendor:
        score += 6
    if catalog:
        score += 3
    if library:
        score += 2
    return min(score, 10)


def score_identifier_quality(row: pd.Series) -> int:
    score = 0
    if text_value(row, "inchikey"):
        score += 3
    if text_value(row, "smiles"):
        score += 2
    if text_value(row, "canonical_name", "compound_name"):
        score += 1
    if text_value(row, "source_id", "source_ids"):
        score += 1
    if text_value(row, "target", "targets", "target_gene", "target_genes"):
        score += 2
    return min(score, 8)


def score_biologic_identifier_quality(row: pd.Series) -> int:
    score = 0
    if text_value(row, "canonical_name", "compound_name"):
        score += 3
    if text_value(row, "source_id", "source_ids"):
        score += 2
    if text_value(row, "target", "targets", "target_gene", "target_genes"):
        score += 2
    if text_value(row, "perturbagen_type"):
        score += 1
    return min(score, 8)


def score_pathway_coverage(row: pd.Series, target_config: dict) -> int:
    pathway_text = text_value(row, "pathway", "pathways")
    hits = 0
    for pathway in target_config["pathways"]:
        if contains_term(pathway_text, pathway) or contains_term(pathway_text, pathway.replace("_", " ")):
            hits += 1
    return min(hits * 2, 10)


def score_promiscuity_penalty(row: pd.Series) -> int:
    target_count = max(count_values(row.get("target_genes")), count_values(row.get("targets")))
    pathway_count = count_values(row.get("pathways"))
    raw_record_count = int(float(clean_text(row.get("raw_record_count")) or 0))
    target_text = text_value(row, "targets", "pathways")

    penalty = 0
    if target_count > 20:
        penalty += 10
    elif target_count > 10:
        penalty += 5

    if pathway_count > 6:
        penalty += 6
    elif pathway_count > 4:
        penalty += 3

    if raw_record_count > 100:
        penalty += 10
    elif raw_record_count > 50:
        penalty += 5

    if contains_term(target_text, "Others"):
        penalty += 3
    return penalty


def score_safety_or_assay_risk_penalty(row: pd.Series) -> int:
    penalty = 0
    if not text_value(row, "canonical_name", "compound_name"):
        penalty += 5
    if not text_value(row, "inchikey") and not text_value(row, "smiles"):
        penalty += 4
    if not text_value(row, "target", "targets", "target_gene", "target_genes"):
        penalty += 3
    if contains_term(text_value(row, "targets"), "Others"):
        penalty += 2
    return penalty


def score_biologic_risk_penalty(row: pd.Series) -> int:
    penalty = 0
    if not text_value(row, "canonical_name", "compound_name"):
        penalty += 8
    if not text_value(row, "target", "targets", "target_gene", "target_genes"):
        penalty += 2
    if contains_term(text_value(row, "targets"), "Others"):
        penalty += 2
    return penalty


def score_row_components(row: pd.Series, target_config: dict) -> dict[str, int]:
    modality = classify_modality(row)
    if modality == "biologic":
        components = {
            "target_relevance_score": score_biologic_target_relevance(row, target_config),
            "potency_score": score_potency(row),
            "evidence_score": score_source_confidence(row),
            "vendor_availability_score": score_vendor_availability(row),
            "identifier_quality_score": score_biologic_identifier_quality(row),
            "pathway_coverage_bonus": score_pathway_coverage(row, target_config),
            "promiscuity_penalty": 0,
            "safety_or_assay_risk_penalty": score_biologic_risk_penalty(row),
        }
    elif modality in {"genetic_perturbation", "other"}:
        components = {
            "target_relevance_score": score_target_relevance(row, target_config),
            "potency_score": 0,
            "evidence_score": score_source_confidence(row),
            "vendor_availability_score": 0,
            "identifier_quality_score": score_biologic_identifier_quality(row),
            "pathway_coverage_bonus": score_pathway_coverage(row, target_config),
            "promiscuity_penalty": 0,
            "safety_or_assay_risk_penalty": score_biologic_risk_penalty(row),
        }
    else:
        components = {
            "target_relevance_score": score_target_relevance(row, target_config),
            "potency_score": score_potency(row),
            "evidence_score": score_source_confidence(row),
            "vendor_availability_score": score_vendor_availability(row),
            "identifier_quality_score": score_identifier_quality(row),
            "pathway_coverage_bonus": score_pathway_coverage(row, target_config),
            "promiscuity_penalty": score_promiscuity_penalty(row),
            "safety_or_assay_risk_penalty": score_safety_or_assay_risk_penalty(row),
        }
    positive = sum(value for key, value in components.items() if not key.endswith("_penalty"))
    penalties = components["promiscuity_penalty"] + components["safety_or_assay_risk_penalty"]
    components["modality"] = modality
    components["priority_score"] = max(0, positive - penalties)
    return components


def add_scores(master: pd.DataFrame, target_config: dict) -> pd.DataFrame:
    score_rows = master.apply(lambda row: score_row_components(row, target_config), axis=1)
    score_df = pd.DataFrame(score_rows.tolist(), index=master.index)
    return pd.concat([master.drop(columns=[col for col in score_df.columns if col in master.columns]), score_df], axis=1)


def mol_fingerprint(smiles: str):
    if not smiles:
        return None
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return None
    return AllChem.GetMorganFingerprintAsBitVect(mol, 2, nBits=2048)


def select_diverse(df: pd.DataFrame, n: int, similarity_cutoff: float = 0.85) -> pd.DataFrame:
    selected_indices = []
    selected_fps = []

    for index, row in df.iterrows():
        fp = mol_fingerprint(clean_text(row.get("smiles")))
        if fp is not None and selected_fps:
            similarities = DataStructs.BulkTanimotoSimilarity(fp, selected_fps)
            if max(similarities) >= similarity_cutoff:
                continue
        selected_indices.append(index)
        if fp is not None:
            selected_fps.append(fp)
        if len(selected_indices) >= n:
            break

    return df.loc[selected_indices].copy()


def build_small_molecule_screen_ready(master: pd.DataFrame) -> pd.DataFrame:
    master = master[master["modality"] == "small_molecule"]
    has_identity = master["identifier_quality_score"] >= 5
    has_relevance = master["target_relevance_score"] >= 8
    has_actionability = (master["vendor_availability_score"] >= 3) | (master["potency_score"] >= 10)
    is_high_enough = master["priority_score"] >= 20
    return master[has_identity & has_relevance & has_actionability & is_high_enough].copy()


def build_biologic_screen_ready(master: pd.DataFrame, target_config: dict) -> pd.DataFrame:
    master = master[master["modality"] == "biologic"]
    has_identity = master["identifier_quality_score"] >= 5
    has_relevance = master["target_relevance_score"] >= 8
    has_evidence = master["evidence_score"] >= 5
    is_high_enough = master["priority_score"] >= 15
    genetic_type = master["perturbagen_type"].fillna("").str.contains(r"trt_sh|trt_oe|trt_xpr", case=False, regex=True)
    configured_target_name = master["canonical_name"].fillna("").str.upper().isin(set(target_config["genes"]))
    is_ligand_not_target_gene = ~(genetic_type & configured_target_name)
    return master[has_identity & has_relevance & has_evidence & is_high_enough & is_ligand_not_target_gene].copy()


def build_pathway_balanced_panel(candidates: pd.DataFrame, target_config: dict, per_pathway: int = 15) -> pd.DataFrame:
    selected = []
    selected_keys = set()
    for pathway in target_config["pathways"]:
        pathway_rows = candidates[
            candidates["pathways"].fillna("").str.contains(re.escape(pathway), case=False)
            | candidates["pathways"].fillna("").str.contains(re.escape(pathway.replace("_", " ")), case=False)
        ]
        diverse = select_diverse(pathway_rows, per_pathway, similarity_cutoff=0.85)
        for _, row in diverse.iterrows():
            key = clean_text(row.get("compound_key")) or clean_text(row.get("inchikey")) or clean_text(row.get("canonical_name"))
            if key in selected_keys:
                continue
            selected_keys.add(key)
            selected.append(row)

    if not selected:
        return candidates.head(0).copy()
    panel = pd.DataFrame(selected)
    return panel.sort_values(["priority_score", "target_relevance_score"], ascending=[False, False])


def main() -> None:
    master_path = PROCESSED_MASTER_TABLE if PROCESSED_MASTER_TABLE.exists() else OUTPUT_MASTER_TABLE
    if not master_path.exists():
        raise FileNotFoundError(f"Run scripts/02_normalize_merge.py first: {master_path}")

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    target_config = load_target_config()
    master = pd.read_csv(master_path, low_memory=False)
    master = add_scores(master, target_config)
    master = master.sort_values(
        ["priority_score", "target_relevance_score", "potency_score", "vendor_availability_score", "canonical_name"],
        ascending=[False, False, False, False, True],
        na_position="last",
    )
    master.to_csv(OUTPUT_MASTER_TABLE, index=False)

    small_molecule_ready = build_small_molecule_screen_ready(master)
    biologic_ready = build_biologic_screen_ready(master, target_config)
    screen_ready = pd.concat([small_molecule_ready, biologic_ready], ignore_index=True).sort_values(
        ["priority_score", "target_relevance_score"], ascending=[False, False]
    )
    screen_ready.to_csv(SCREEN_READY_LIST, index=False)
    small_molecule_ready.to_csv(SMALL_MOLECULE_SCREEN_READY, index=False)
    biologic_ready.to_csv(BIOLOGIC_SCREEN_READY, index=False)

    top_200 = small_molecule_ready.head(200).copy()
    top_200.to_csv(TOP_200_SCREENING, index=False)

    top_50 = select_diverse(small_molecule_ready, 50, similarity_cutoff=0.85)
    top_50.to_csv(TOP_50_VALIDATION, index=False)

    top_50_biologics = biologic_ready.head(50).copy()
    top_50_biologics.to_csv(TOP_50_BIOLOGICS, index=False)

    pathway_panel = build_pathway_balanced_panel(small_molecule_ready, target_config, per_pathway=15)
    pathway_panel.to_csv(PATHWAY_BALANCED_PANEL, index=False)

    print(f"Read {master_path}, rows={len(master)}")
    print(f"Wrote {OUTPUT_MASTER_TABLE}, rows={len(master)}")
    print(f"Wrote {SCREEN_READY_LIST}, rows={len(screen_ready)}")
    print(f"Wrote {SMALL_MOLECULE_SCREEN_READY}, rows={len(small_molecule_ready)}")
    print(f"Wrote {BIOLOGIC_SCREEN_READY}, rows={len(biologic_ready)}")
    print(f"Wrote {TOP_200_SCREENING}, rows={len(top_200)}")
    print(f"Wrote {TOP_50_VALIDATION}, rows={len(top_50)}")
    print(f"Wrote {TOP_50_BIOLOGICS}, rows={len(top_50_biologics)}")
    print(f"Wrote {PATHWAY_BALANCED_PANEL}, rows={len(pathway_panel)}")
    print(f"Top priority score={master['priority_score'].max()}")
    print(
        f"Target config: pathways={len(target_config['pathways'])}, "
        f"genes={len(target_config['genes'])}, keywords={len(target_config['keywords'])}"
    )


if __name__ == "__main__":
    main()
