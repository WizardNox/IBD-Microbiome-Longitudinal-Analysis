
from pathlib import Path

import pandas as pd


PROJECT_ROOT = Path(__file__).resolve().parents[1]

audit_path = (
    PROJECT_ROOT
    / "data"
    / "interim"
    / "calprotectin_source_audit.csv"
)

audit = pd.read_csv(audit_path, low_memory=False)


# Identify which calprotectin field supplied each value
has_fecal = audit["fecalcal"].notna()
has_ng_ml = audit["fecalcal_ng_ml"].notna()

if not (has_fecal ^ has_ng_ml).all():
    raise ValueError(
        "Expected exactly one calprotectin field per assay"
    )

audit["calprotectin_field"] = "fecalcal_ng_ml"

audit.loc[
    has_fecal, "calprotectin_field"
] = "fecalcal"

# Preserve source information: values are NOT harmonized
audit["recorded_value"] = audit[
    "fecalcal"
].combine_first(audit["fecalcal_ng_ml"])


# Inspect consistency within biological collections
summary = audit.groupby("site_sub_coll").agg(
    assay_count=("External ID", "size"),
    participant_count=("Participant ID", "nunique"),
    diagnosis_count=("diagnosis", "nunique"),
    collection_week_count=("week_num", "nunique"),
    calprotectin_field_count=(
        "calprotectin_field", "nunique"
    ),
    fecalcal_distinct_values=("fecalcal", "nunique"),
    fecalcal_ng_ml_distinct_values=(
        "fecalcal_ng_ml", "nunique"
    ),
)


# Collections represented by multiple assay records
repeated = summary.loc[
    summary["assay_count"] > 1
].copy()


# Detect conflicting source values or identifiers
conflicting = repeated.loc[
    (repeated["participant_count"] > 1)
    | (repeated["diagnosis_count"] > 1)
    | (repeated["collection_week_count"] > 1)
    | (repeated["fecalcal_distinct_values"] > 1)
    | (repeated["fecalcal_ng_ml_distinct_values"] > 1)
]


print("\n=== DUPLICATE COLLECTION REVIEW ===")

print("Collections with multiple assays:", len(repeated))

print(
    "Conflicts within the same source field or identifier:",
    len(conflicting),
)

print("\nAssay-count distribution:")
print(
    repeated["assay_count"]
    .value_counts()
    .sort_index()
)


# Find collections represented in both calprotectin fields
both_fields = repeated.index[
    repeated["calprotectin_field_count"] > 1
]

print("\nCollections with both calprotectin fields:")
print(len(both_fields))

for collection_id in both_fields:
    rows = audit.loc[
        audit["site_sub_coll"] == collection_id,
        [
            "External ID",
            "calprotectin_field",
            "recorded_value",
        ],
    ]

    print(f"\nCollection {collection_id}:")
    print(rows.to_string(index=False))


# Examine the distributions without merging scales
print("\n=== CALPROTECTIN FIELD DISTRIBUTIONS ===")

print(
    audit.groupby("calprotectin_field")[
        "recorded_value"
    ]
    .agg(["count", "min", "median", "max"])
    .round(2)
    .to_string()
)


# Save collection-level review
review_path = (
    PROJECT_ROOT
    / "data"
    / "interim"
    / "repeated_collection_review.csv"
)

repeated.to_csv(
    review_path,
    index_label="site_sub_coll",
)

print("\nCollection review saved successfully.")
print("No assay records were removed or combined.")
