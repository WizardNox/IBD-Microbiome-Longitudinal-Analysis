# Longitudinal Gut Microbial Fermentation Potential and Intestinal Inflammation

**Independent research project | 2026–present**  
**Status:** In progress — data auditing, cohort construction, and measurement review

## Overview

This project examines whether changes in the inferred fermentation-related functions of the gut microbiome are associated with changes in intestinal inflammation among people with Crohn's disease and ulcerative colitis. The main focus is on *within-patient* variation: when a microbial pathway changes over a person's repeated stool collections, does fecal calprotectin tend to change as well?

The study uses longitudinal shotgun metagenomic profiles and accompanying clinical metadata from the **Integrative Human Microbiome Project (HMP2) / Inflammatory Bowel Disease Multi'omics Database (IBDMDB)**. Butyrate- and propionate-related pathways are of particular interest. Pathway abundance is inferred from microbial DNA; it is **not** a direct measurement of metabolite production, pathway activity, or causal effects on inflammation.

The eventual analysis is intended to distinguish within-patient associations from differences between patients, and to examine whether pathway features improve contemporaneous fecal calprotectin estimation beyond a suitable clinical baseline. These analyses have **not yet been completed**.

## Research questions

1. Are within-patient changes in selected microbial fermentation-pathway abundances associated with changes in fecal calprotectin in Crohn's disease and ulcerative colitis?
2. How do within-patient relationships compare with differences observed between patients?
3. Can appropriately validated microbial pathway features improve estimation of contemporaneous calprotectin beyond clinical information alone?

This is an **observational association study**. It is not designed to establish that changes in microbial fermentation cause changes in intestinal inflammation.

## Data and work completed

The source-data review covered:

- **5,533 metadata records** across **490 fields**, spanning multiple assay types;
- **1,638 metagenomic assay profiles** linked to HUMAnN-derived pathway abundance data;
- **476 named, unstratified metabolic pathways** in the combined pathway matrix.

Collection and measurement audits have examined sample identifiers, repeated sequencing profiles, read-depth information, detected pathways, calprotectin fields, and sampling coverage. They produced a collection-level manifest containing **503 matched stool collections**. After restricting to IBD collections with detected pathways and keeping the two calprotectin metadata fields distinct, the current work includes:

- a **provisional primary-field cohort of 339 collections from 69 participants**; and
- **39 additional IBD collections** retained for calprotectin-field review.

These are *data-preparation counts*, not results of any pathway–inflammation association analysis. The cohort is provisional and may change after measurement verification and sensitivity checks.

## Current work

- Reviewing calprotectin field availability across recruitment sites, diagnoses, participants, and collection weeks.
- Verifying the definitions and comparability of `fecalcal` and `fecalcal_ng_ml` before deciding whether they can be combined.
- Evaluating biologically relevant fermentation-pathway annotations and their detection characteristics without selecting features based on outcome associations.
- Preparing a collection-level analytical dataset and a documented statistical analysis plan.

### Planned analyses (not yet completed)

- Longitudinal models that distinguish within-patient from between-patient pathway associations.
- Sensitivity analyses for measurement definitions, pathway normalization, sampling patterns, and clinical covariates.
- Interpretable prediction models evaluated on participants held out from training.

## Repository structure

```text
.
├── scripts/                # Source-data audits and cohort-construction scripts
├── notebooks/              # Scientific review and exploratory analysis notebooks
│   └── cohort_and_measurement_review.ipynb
├── data/
│   ├── raw/                # Source datasets (not distributed in this repository)
│   ├── interim/            # Audits and provisional cohort tables (not distributed)
│   └── processed/          # Future analysis-ready datasets (not distributed)
├── requirements.txt
└── README.md
```

Additional source-code, testing, documentation, and reporting directories may be used as the project develops. The layout above highlights the current data-review workflow rather than a finished analytical package.

## Getting started

Clone the repository and create a Python virtual environment. From the repository root, activate the environment **before** installing dependencies:

```bash
python -m venv .venv
# Windows Git Bash:
source .venv/Scripts/activate
python -m pip install -r requirements.txt
```

In Windows Command Prompt, activate with `.venv\Scripts\activate.bat` instead; on macOS/Linux, use `source .venv/bin/activate`.

Obtain the original HMP2/IBDMDB data from the [IBDMDB portal](https://ibdmdb.org/) and place the required source files in `data/raw/`. The existing audit workflow expects these source filenames:

```text
data/raw/hmp2_metadata_2018-08-20.csv
data/raw/pathabundances_3.tsv.gz
```

The current workflow is organized in the following script sequence:

```text
scripts/inspect_source_data.py
scripts/audit_calprotectin.py
scripts/audit_collection_repeats.py
scripts/audit_sequencing_profiles.py
scripts/audit_pathway_profile_concordance.py
scripts/review_profile_quality.py
scripts/build_collection_manifest.py
scripts/build_cohort_candidates.py
```

Run the relevant scripts from the repository root using the project's current local configuration. The notebook `notebooks/cohort_and_measurement_review.ipynb` examines outputs from this audit and cohort-construction workflow. A fully automated, independently tested end-to-end reproduction guide is still being developed.

**Data availability:** Original datasets and generated collection-level tables are not redistributed in this repository. Users should obtain source material from the original data provider and follow the applicable data-use terms.

## Interpretation and limitations

- HUMAnN pathway estimates describe **inferred functional potential**, not measured fermentation rates or short-chain fatty acid concentrations.
- Calprotectin is an inflammation-associated biomarker, not a complete measure of intestinal disease activity.
- The meanings and comparability of `fecalcal` and `fecalcal_ng_ml` remain under review.
- Repeated collections from the same individual are not independent patient observations.
- Findings from future observational analyses will not, on their own, establish causal direction.

## Data source and citation

This independent analysis uses data generated by the HMP2/IBDMDB investigators. The original study is:

> Lloyd-Price, J., Arze, C., Ananthakrishnan, A. N., et al. (2019). Multi-omics of the gut microbial ecosystem in inflammatory bowel diseases. *Nature*, 569, 655–662. https://doi.org/10.1038/s41586-019-1237-9

Data portal: https://ibdmdb.org/

The ongoing analysis described here is independent of the original study team. All reported results from this project will be distinguished from findings of the source publication.