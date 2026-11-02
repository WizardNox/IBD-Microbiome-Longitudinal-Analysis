
from pathlib import Path

import pandas as pd


# Project paths
PROJECT_ROOT = Path(__file__).resolve().parents[1]

metadata_path = (
    PROJECT_ROOT
    / "data"
    / "raw"
    / "hmp2_metadata_2018-08-20.csv"
)

metadata = pd.read_csv(metadata_path, low_memory=False)


# Select metagenomic assay records
metagenomics = metadata.loc[
    metadata["data_type"] == "metagenomics"
].copy()


# Identify available calprotectin measurements
calprotectin_fields = ["fecalcal", "fecalcal_ng_ml"]

has_calprotectin = metagenomics[
    calprotectin_fields
].notna().any(axis=1)

matched_assays = metagenomics.loc[
    has_calprotectin
].copy()


# Validate biological collection identifiers
identity_columns = [
    "Participant ID",
    "diagnosis",
    "week_num",
]

identity_variation = (
    matched_assays
    .groupby("site_sub_coll")[identity_columns]
    .nunique(dropna=False)
)

if identity_variation.gt(1).any().any():
    raise ValueError(
        "Conflicting collection-level identifiers detected"
    )


# Count assay records per biological collection
collection_sizes = (
    matched_assays["site_sub_coll"].value_counts()
)


# Summarize disease groups
by_diagnosis = matched_assays.groupby(
    "diagnosis"
).agg(
    assay_records=("External ID", "size"),
    collections=("site_sub_coll", "nunique"),
    participants=("Participant ID", "nunique"),
)


# Examine both calprotectin source fields
first_field = set(
    matched_assays.loc[
        matched_assays["fecalcal"].notna(),
        "site_sub_coll",
    ]
)

second_field = set(
    matched_assays.loc[
        matched_assays["fecalcal_ng_ml"].notna(),
        "site_sub_coll",
    ]
)


# Print research audit
print("\n=== CALPROTECTIN AVAILABILITY ===")

print("Matched assay records:", len(matched_assays))

print(
    "Distinct collections:",
    matched_assays["site_sub_coll"].nunique(),
)

print(
    "Distinct participants:",
    matched_assays["Participant ID"].nunique(),
)

print("\n=== DIAGNOSIS SUMMARY ===")
print(by_diagnosis.to_string())


print("\n=== REPEATED ASSAY RECORDS ===")

print(
    "Collections with multiple assay records:",
    (collection_sizes > 1).sum(),
)

print("\nAssay records per collection:")
print(collection_sizes.value_counts().sort_index())


print("\n=== CALPROTECTIN SOURCE FIELDS ===")

for field in calprotectin_fields:
    print(
        field,
        matched_assays[field].notna().sum(),
        "assay records",
    )

print(
    "Collections represented in both fields:",
    len(first_field & second_field),
)


# Save an audit of the original assay records
# This is NOT yet our final modeling dataset.
output_path = (
    PROJECT_ROOT
    / "data"
    / "interim"
    / "calprotectin_source_audit.csv"
)

output_path.parent.mkdir(parents=True, exist_ok=True)

audit_columns = [
    "Participant ID",
    "site_sub_coll",
    "External ID",
    "diagnosis",
    "week_num",
    "fecalcal",
    "fecalcal_ng_ml",
]

matched_assays[audit_columns].sort_values(
    [
        "Participant ID",
        "week_num",
        "site_sub_coll",
        "External ID",
    ]
).to_csv(output_path, index=False)

print("\nSource audit saved successfully.")
