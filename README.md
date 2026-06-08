# Perturbagen Pipeline

Build a target-aware perturbagen library from LINCS/CMap, ChEMBL, IUPHAR/GtoPdb, and vendor libraries.

The main input is `config/targets.yml`. To retarget the library from one differentiation context to another, edit that file and rerun the pipeline.

## Directory Layout

```text
perturbagen_pipeline/
  config/
    targets.yml
  data/
    raw/
    processed/
  scripts/
    01_fetch_sources.py
    02_normalize_merge.py
    03_enrich_ids.py
    04_score_for_ipsc.py
    run_pipeline.py
  output/
    perturbagen_master_table.csv
    stem_cell_screen_ready_list.csv
    small_molecule_screen_ready_list.csv
    biologic_screen_ready_list.csv
    top_50_validation_candidates.csv
    top_50_biologic_candidates.csv
    top_200_screening_candidates.csv
    pathway_balanced_candidate_panel.csv
  runs/
    ipsc/
    beta_cell/
    cardiomyocyte/
```

## Setup

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Configure Targets

Edit `config/targets.yml`:

```yaml
run_name: beta_cell

pathways:
  Example_Pathway:
    genes: [GENE1, GENE2]
    keywords: [keyword one, keyword two]
```

The same config drives:

- ChEMBL target lookup
- ChEMBL activity and molecule metadata retrieval
- IUPHAR target and ligand interaction retrieval
- master-table pathway labels
- final `priority_score` ranking

For a new use case, replace the pathways, genes, and keywords. For example: hepatocyte, beta cell, cardiomyocyte, or RPE.

`run_name` controls where the archived results are stored. Use simple names such as `hepatocyte`, `beta_cell`, `cardiomyocyte`, or `rpe`.

## Run

Full refresh after changing `targets.yml`:

```bash
.venv/bin/python scripts/run_pipeline.py
```

Override the run folder name from the command line:

```bash
.venv/bin/python scripts/run_pipeline.py --run-name cardiomyocyte
```

Reuse existing raw source files and only rebuild the merged/scored outputs:

```bash
.venv/bin/python scripts/run_pipeline.py --skip-fetch
```

Refresh only target-dependent public sources, while reusing LINCS/vendor files:

```bash
.venv/bin/python scripts/01_fetch_sources.py --source chembl
.venv/bin/python scripts/01_fetch_sources.py --source iuphar
.venv/bin/python scripts/run_pipeline.py --skip-fetch
```

## Outputs

- `data/processed/perturbagen_source_records.csv`: unified source-level records
- `data/processed/perturbagen_master_table.csv`: deduplicated master table before scoring
- `output/perturbagen_master_table.csv`: scored master table
- `output/stem_cell_screen_ready_list.csv`: combined small-molecule and biologics screen-ready candidates
- `output/small_molecule_screen_ready_list.csv`: chemistry-focused screen-ready candidates
- `output/biologic_screen_ready_list.csv`: cytokine, protein, peptide, and antibody candidates
- `output/top_50_validation_candidates.csv`: chemically diverse top candidates for first validation
- `output/top_50_biologic_candidates.csv`: top biologics for separate experimental validation
- `output/top_200_screening_candidates.csv`: broader pilot-screen shortlist
- `output/pathway_balanced_candidate_panel.csv`: pathway-balanced panel, useful when each pathway needs representation

The top-level `data/processed/` and `output/` files always represent the latest run.

Each run is also archived under `runs/<run_name>/`:

```text
runs/
  beta_cell/
    config/targets.yml
    data/
      raw/
        chembl/
        iuphar/
      processed/
        perturbagen_source_records.csv
        perturbagens_merged.csv
        perturbagen_master_table.csv
    output/
      perturbagen_master_table.csv
      stem_cell_screen_ready_list.csv
      small_molecule_screen_ready_list.csv
      biologic_screen_ready_list.csv
      top_50_validation_candidates.csv
      top_50_biologic_candidates.csv
      top_200_screening_candidates.csv
      pathway_balanced_candidate_panel.csv
```

This means changing `targets.yml` for a new cell type and rerunning the pipeline will update the latest files, while preserving a named snapshot for that cell type.

## Deduplication

`02_normalize_merge.py` builds a stable `compound_key` using this priority:

1. InChIKey
2. CAS number
3. normalized compound name
4. source ID

## Scoring

`04_score_for_ipsc.py` adds component scores and a final `priority_score`.

Before scoring, each record receives a `modality`:

- `small_molecule`: records with a chemical structure or small-molecule-like source/type annotation
- `biologic`: cytokines, growth factors, proteins, peptides, antibodies, and LINCS `trt_lig` records
- `genetic_perturbation`: LINCS knockdown, overexpression, and expression perturbations
- `other`: records that cannot be confidently assigned

Small molecules and biologics are ranked separately because biologics should not be penalized for missing SMILES or InChIKey. Genetic perturbations remain in the master table but are excluded from molecule/biologic validation shortlists.

Positive components:

- `target_relevance_score`: exact target-gene, pathway, mechanism, and keyword relevance from `config/targets.yml`; capped so broad hits cannot grow without limit
- `potency_score`: prioritizes stronger ChEMBL/IUPHAR activity evidence, especially nM-scale activities
- `evidence_score`: capped support from Selleck/Tocris, LINCS, ChEMBL, and IUPHAR
- `vendor_availability_score`: catalog/vendor/library availability
- `identifier_quality_score`: InChIKey, SMILES, compound name, source IDs, and target annotation completeness
- `pathway_coverage_bonus`: modest bonus for covering configured pathways

Penalty components:

- `promiscuity_penalty`: penalizes compounds with too many targets, too many pathways, or very broad raw activity support
- `safety_or_assay_risk_penalty`: penalizes missing identity, missing structure, missing target annotation, or vague target labels

The final score is:

```text
priority_score =
  target_relevance_score
+ potency_score
+ evidence_score
+ vendor_availability_score
+ identifier_quality_score
+ pathway_coverage_bonus
- promiscuity_penalty
- safety_or_assay_risk_penalty
```

### Component Details

`target_relevance_score`, max 30:

- exact configured target-gene hits: `8` points each, capped at `24`
- configured pathway matches: `4` points each, capped at `12`
- configured keyword/mechanism/library text matches: `3` points each, capped at `12`
- total target relevance is capped at `30`

`potency_score`, max 20:

- activity <= 10 nM: `20`
- activity <= 100 nM: `15`
- activity <= 1000 nM: `10`
- activity <= 10000 nM: `5`
- pChEMBL-like values are also scored when units are missing: >=8 gives `20`, >=7 gives `15`, >=6 gives `10`, >=5 gives `5`

`evidence_score`, max 15:

- Selleck or Tocris: `8`
- ChEMBL: `6`
- IUPHAR/GtoPdb: `6`
- LINCS/CMap: `5`
- total source evidence is capped at `15`

`vendor_availability_score`, max 10:

- Selleck/Tocris source or vendor: `6`
- catalog ID present: `3`
- library name present: `2`

`identifier_quality_score`, max 8:

- InChIKey present: `3`
- SMILES present: `2`
- compound name present: `1`
- source ID present: `1`
- target annotation present: `2`

`pathway_coverage_bonus`, max 10:

- `2` points per configured pathway represented, capped at `10`

`promiscuity_penalty`:

- more than 10 targets: `-5`
- more than 20 targets: `-10`
- more than 4 pathways: `-3`
- more than 6 pathways: `-6`
- more than 50 raw records: `-5`
- more than 100 raw records: `-10`
- vague target label such as `Others`: `-3`

`safety_or_assay_risk_penalty`:

- missing compound name: `-5`
- missing both InChIKey and SMILES: `-4`
- missing target annotation: `-3`
- vague target label such as `Others`: `-2`

### Biologics Scoring

Biologics use a separate policy:

- ligand/cytokine name matches against configured pathway keywords receive strong relevance credit
- receptor target, target-gene, pathway, and mechanism annotations add relevance evidence
- IUPHAR/GtoPdb, LINCS ligand, ChEMBL, and vendor evidence contribute source confidence
- compound/ligand name, source ID, biologic type, and target annotation contribute identifier quality
- missing SMILES and InChIKey do not cause a penalty
- missing biologic name or target annotation can still cause a penalty

Biologic target relevance is capped at `40`:

- configured target-gene hits: `8` points each, capped at `16`
- configured pathway matches: `6` points each, capped at `18`
- keyword matches in the ligand/cytokine name: `8` points each, capped at `24`
- keyword matches across all biologic evidence: `4` points each, capped at `16`

Mixed LINCS records whose names are configured target genes and also contain genetic-perturbation annotations are excluded from the biologics shortlist. This reduces the chance of treating receptor overexpression/knockdown records as cytokine reagents.

### Screen-Ready Filter

`stem_cell_screen_ready_list.csv` is no longer every molecule. It keeps candidates that are identifiable, target-relevant, actionable by vendor or potency evidence, and above the minimum priority threshold.

Current filter:

- `identifier_quality_score >= 5`
- `target_relevance_score >= 8`
- `vendor_availability_score >= 3` or `potency_score >= 10`
- `priority_score >= 20`

Biologics screen-ready filter:

- `modality == biologic`
- `identifier_quality_score >= 5`
- `target_relevance_score >= 8`
- `evidence_score >= 5`
- `priority_score >= 15`

### Candidate Panels

Use the shortlists this way:

- Start with `top_50_validation_candidates.csv` for focused experimental validation.
- Use `top_50_biologic_candidates.csv` to evaluate cytokines, growth factors, peptides, proteins, and antibodies separately.
- Use `pathway_balanced_candidate_panel.csv` when the experiment should cover every configured pathway.
- Use `top_200_screening_candidates.csv` for a broader pilot screen.
- Use `perturbagen_master_table.csv` as the full scored reference table.

`top_50_validation_candidates.csv` is selected from the filtered screen-ready list using RDKit Morgan fingerprints and a Tanimoto similarity cutoff of `0.85`. This improves chemical diversity, but it does not strictly enforce one or two molecules per target gene.

`top_200_screening_candidates.csv` is the highest-ranked filtered candidate set. It can still contain several molecules against the same popular target or pathway.

`pathway_balanced_candidate_panel.csv` selects up to `15` chemically diverse candidates per configured pathway, then removes duplicate compounds. This is the best current output when pathway coverage matters, but it is pathway-balanced rather than strictly target-gene-balanced.
