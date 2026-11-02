
from pathlib import Path

import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parents[1]

metadata_path = (
    PROJECT_ROOT / "data" / "raw"
    / "hmp2_metadata_2018-08-20.csv"
)

audit_path = (
    PROJECT_ROOT / "data" / "interim"
    / "calprotectin_source_audit.csv"
)


# Load sequencing metadata
columns = [
    "data_type",
    "External ID",
    "site_sub_coll",
    "reads_raw",
    "reads_filtered",
    "reads_qc_fail",
    "reads_human",
]

metadata = pd.read_csv(
    metadata_path,
    usecols=columns,
    low_memory=False,
)

metagenomics = metadata.loc[
    metadata["data_type"] == "metagenomics"
].drop(columns="data_type")


# Load our previous source audit
audit = pd.read_csv(audit_path)

if not metagenomics["External ID"].is_unique:
    raise ValueError("Duplicate metagenomic sample IDs")


# Attach sequencing information to the audit
joined = audit.merge(
    metagenomics,
    on=["External ID", "site_sub_coll"],
    how="left",
    validate="one_to_one",
    indicator=True,
)

if not joined["_merge"].eq("both").all():
    raise ValueError("Some assay records could not be matched")


# Isolate collections with multiple sequencing profiles
repeated = joined.loc[
    joined["site_sub_coll"].duplicated(keep=False)
].copy()


# Classify sample identifier suffixes
repeated["profile_suffix"] = (
    repeated["External ID"]
    .str.extract(r"(_TR|_P)$", expand=False)
    .fillna("none")
)


print("\n=== REPEATED PROFILE TYPES ===")

print(
    repeated["profile_suffix"].value_counts().to_string()
)


# Compare filtered-read counts within each collection
review = repeated.groupby("site_sub_coll").agg(
    profile_count=("External ID", "size"),
    profile_ids=(
        "External ID",
        lambda values: ", ".join(values),
    ),
    suffixes=(
        "profile_suffix",
        lambda values: ", ".join(values),
    ),
    minimum_filtered_reads=("reads_filtered", "min"),
    maximum_filtered_reads=("reads_filtered", "max"),
)


review["filtered_read_fold_difference"] = (
    review["maximum_filtered_reads"]
    / review["minimum_filtered_reads"].replace(0, float("nan"))
)


print("\n=== COLLECTION-LEVEL COMPARISON ===")

print(
    review[
        ["profile_count", "suffixes",
         "filtered_read_fold_difference"]
    ].round(2).to_string()
)


# Save detailed sequencing information
output_path = (
    PROJECT_ROOT / "data" / "interim"
    / "sequencing_profile_review.csv"
)

repeated.sort_values(
    ["site_sub_coll", "External ID"]
).to_csv(output_path, index=False)

print("\nSequencing profile review saved.")
print("No records were excluded or combined.")
