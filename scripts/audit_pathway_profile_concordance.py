
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]

review_path = (
    ROOT / "data/interim/sequencing_profile_review.csv"
)

pathway_path = (
    ROOT / "data/raw/pathabundances_3.tsv.gz"
)


# Load the repeated-profile review from our previous audit
review = pd.read_csv(review_path)

required = {
    "site_sub_coll",
    "External ID",
    "profile_suffix",
}

if not required.issubset(review.columns):
    raise ValueError(
        f"Missing review columns: {required - set(review.columns)}"
    )

sample_ids = review["External ID"].tolist()

if len(sample_ids) != len(set(sample_ids)):
    raise ValueError("Repeated sample identifiers in review file")


# Read only the sequencing profiles we need
suffix = "_pathabundance_cpm"
feature_name = r"Feature\Sample"

columns_to_read = [feature_name] + [
    sample_id + suffix for sample_id in sample_ids
]

profile_table = pd.read_csv(
    pathway_path,
    sep="\t",
    compression="gzip",
    usecols=columns_to_read,
)

profile_table = profile_table.set_index(feature_name)


# Keep community-level metabolic pathways
# Exclude taxonomically stratified and special-category rows
features = profile_table.index

keep = (
    ~features.str.contains("|", regex=False)
    & ~features.isin(["UNMAPPED", "UNINTEGRATED"])
)

pathways = profile_table.loc[keep].copy()

pathways.columns = pathways.columns.str.removesuffix(suffix)
pathways = pathways.apply(pd.to_numeric, errors="raise")


# Validate the abundance measurements
values = pathways.to_numpy()

if not np.isfinite(values).all() or (values < 0).any():
    raise ValueError("Invalid pathway abundance values")


# Compare each suffixed profile with its unsuffixed counterpart
comparison_rows = []

for collection, profiles in review.groupby("site_sub_coll"):

    original = profiles.loc[
        profiles["profile_suffix"] == "none"
    ]

    if len(original) != 1:
        raise ValueError(
            f"Expected one unsuffixed profile: {collection}"
        )

    base_id = original["External ID"].iloc[0]
    base = pathways[base_id]

    for _, record in profiles.loc[
        profiles["profile_suffix"] != "none"
    ].iterrows():

        other_id = record["External ID"]
        other = pathways[other_id]

        base_found = base > 0
        other_found = other > 0

        shared = base_found & other_found
        union = base_found | other_found

        detection_jaccard = (
            shared.sum() / union.sum()
            if union.any()
            else float("nan")
        )

        # Spearman correlation is Pearson correlation
        # calculated on ranked measurements.
        rank_correlation = (
            base.loc[shared].rank().corr(
                other.loc[shared].rank()
            )
            if shared.sum() >= 3
            else float("nan")
        )

        comparison_rows.append({
            "site_sub_coll": collection,
            "base_id": base_id,
            "other_id": other_id,
            "suffix": record["profile_suffix"],
            "base_detected": int(base_found.sum()),
            "other_detected": int(other_found.sum()),
            "shared_detected": int(shared.sum()),
            "detection_jaccard": round(
                float(detection_jaccard), 3
            ),
            "shared_pathway_spearman": round(
                float(rank_correlation), 3
            ),
            "identical_pathway_values": base.equals(other),
        })


comparison = pd.DataFrame(comparison_rows)


# Preserve the comparison results
output_path = (
    ROOT / "data/interim/pathway_profile_concordance.csv"
)

comparison.to_csv(output_path, index=False)


# Report observations
print("\n=== PATHWAY PROFILE CONCORDANCE ===")

print("Unstratified pathways:", len(pathways))

print(
    "Collections compared:",
    comparison["site_sub_coll"].nunique(),
)

print("Profile pairs compared:", len(comparison))

print("\nComparison against unsuffixed profile:")

print(
    comparison[
        [
            "site_sub_coll",
            "suffix",
            "base_detected",
            "other_detected",
            "detection_jaccard",
            "shared_pathway_spearman",
            "identical_pathway_values",
        ]
    ].to_string(index=False)
)

print("\nSaved:", output_path.relative_to(ROOT))
print("No profiles were selected, merged, or excluded.")
