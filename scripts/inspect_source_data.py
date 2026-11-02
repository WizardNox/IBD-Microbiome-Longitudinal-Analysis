
from pathlib import Path
import gzip

import pandas as pd


# Locate the project root
PROJECT_ROOT = Path(__file__).resolve().parents[1]

metadata_path = (
    PROJECT_ROOT / "data" / "raw" /
    "hmp2_metadata_2018-08-20.csv"
)

pathways_path = (
    PROJECT_ROOT / "data" / "raw" /
    "pathabundances_3.tsv.gz"
)


# Check that our source files exist
for path in [metadata_path, pathways_path]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing dataset: {path}")


# Load the study metadata
metadata = pd.read_csv(
    metadata_path,
    low_memory=False
)

print("\n=== HMP2 METADATA ===")
print("Rows:", metadata.shape[0])
print("Columns:", metadata.shape[1])

print("\nAssay types:")
print(metadata["data_type"].value_counts())


# Select metagenomic assay records
metagenomics = metadata.loc[
    metadata["data_type"] == "metagenomics"
].copy()

print("\n=== METAGENOMIC RECORDS ===")
print("Records:", len(metagenomics))

print(
    "Unique participants:",
    metagenomics["Participant ID"].nunique()
)

print(
    "Unique collection identifiers:",
    metagenomics["site_sub_coll"].nunique()
)

print("\nDiagnosis distribution:")
print(metagenomics["diagnosis"].value_counts())


# Inspect the compressed pathway file header
# without loading the entire abundance matrix
with gzip.open(pathways_path, "rt", encoding="utf-8") as file:
    header = file.readline().rstrip("\r\n").split("\t")

if header[0] != r"Feature\Sample":
    raise ValueError("Unexpected pathway matrix header")

suffix = "_pathabundance_cpm"

if not all(name.endswith(suffix) for name in header[1:]):
    raise ValueError("Unexpected pathway sample identifier format")

pathway_ids = [
    name.removesuffix(suffix)
    for name in header[1:]
]

print("\n=== PATHWAY DATASET ===")
print("Sample columns:", len(pathway_ids))
print("Unique sample IDs:", len(set(pathway_ids)))


# Verify matching between both datasets
metadata_ids = set(
    metagenomics["External ID"].dropna().astype(str)
)

pathway_id_set = set(pathway_ids)

print("\n=== IDENTIFIER VALIDATION ===")

print(
    "Metadata IDs missing from pathway file:",
    len(metadata_ids - pathway_id_set)
)

print(
    "Pathway IDs missing from metadata:",
    len(pathway_id_set - metadata_ids)
)

print("\nSource inspection complete.")
