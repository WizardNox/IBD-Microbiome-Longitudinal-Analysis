
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
INTERIM = ROOT / "data" / "interim"

sequencing = pd.read_csv(
    INTERIM / "sequencing_profile_review.csv"
)

concordance = pd.read_csv(
    INTERIM / "pathway_profile_concordance.csv"
)


# Reconstruct pathway-detection counts from our last audit
detection_counts = {}

for row in concordance.itertuples(index=False):
    observations = [
        (row.base_id, row.base_detected),
        (row.other_id, row.other_detected),
    ]

    for sample_id, detected in observations:
        detected = int(detected)

        if (
            sample_id in detection_counts
            and detection_counts[sample_id] != detected
        ):
            raise ValueError(
                f"Inconsistent detection count: {sample_id}"
            )

        detection_counts[sample_id] = detected


# Attach pathway detection to sequencing metadata
sequencing["detected_pathways"] = (
    sequencing["External ID"].map(detection_counts)
)

if sequencing["detected_pathways"].isna().any():
    raise ValueError("Missing pathway detection counts")


# Validate read-count information
for column in ["reads_raw", "reads_filtered", "reads_human"]:
    sequencing[column] = pd.to_numeric(
        sequencing[column],
        errors="coerce",
    )

print("\n=== SEQUENCING METADATA COMPLETENESS ===")

print(
    sequencing[
        ["reads_raw", "reads_filtered", "reads_human"]
    ].isna().sum().to_string()
)


# Compare filtered reads against the original profile
originals = sequencing.loc[
    sequencing["profile_suffix"] == "none"
]

if originals["site_sub_coll"].duplicated().any():
    raise ValueError("Multiple unsuffixed profiles per collection")

original_depth = originals.set_index(
    "site_sub_coll"
)["reads_filtered"]

sequencing["original_filtered_reads"] = (
    sequencing["site_sub_coll"].map(original_depth)
)

sequencing["depth_relative_to_original"] = (
    sequencing["reads_filtered"]
    / sequencing["original_filtered_reads"].replace(0, float("nan"))
)


# Summarize pathway detection across profiles
print("\n=== PATHWAY DETECTION SUMMARY ===")

print(
    sequencing.groupby("profile_suffix")[
        "detected_pathways"
    ].agg(["count", "min", "median", "max"]).to_string()
)


# Inspect scientifically important exceptions
focus_collections = [
    "M2068C9",
    "P6018C23",
    "P6009C1",
]

columns = [
    "External ID",
    "profile_suffix",
    "reads_raw",
    "reads_filtered",
    "reads_human",
    "detected_pathways",
    "depth_relative_to_original",
]

for collection in focus_collections:
    subset = sequencing.loc[
        sequencing["site_sub_coll"] == collection,
        columns,
    ].copy()

    print(f"\n=== COLLECTION {collection} ===")

    print(
        subset.round({
            "depth_relative_to_original": 2
        }).to_string(index=False)
    )


# Save the complete neutral QC comparison
output_path = INTERIM / "profile_quality_context.csv"

sequencing.to_csv(output_path, index=False)

print("\nSaved:", output_path.relative_to(ROOT))
print("No profiles have been selected or excluded.")
