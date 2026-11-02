
from pathlib import Path

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
INTERIM = ROOT / "data" / "interim"

audit = pd.read_csv(
    INTERIM / "calprotectin_source_audit.csv",
    low_memory=False,
)

if audit["External ID"].duplicated().any():
    raise ValueError("Duplicate assay identifiers")


# Build one provisional record per biological collection
records = []

for collection, group in audit.groupby("site_sub_coll"):

    # Verify biological collection consistency
    identity_columns = [
        "Participant ID",
        "diagnosis",
        "week_num",
    ]

    if group[identity_columns].nunique(
        dropna=False
    ).gt(1).any():
        raise ValueError(
            f"Conflicting collection metadata: {collection}"
        )

    # Do not silently combine conflicting values
    for field in ["fecalcal", "fecalcal_ng_ml"]:
        if group[field].nunique(dropna=True) > 1:
            raise ValueError(
                f"Conflicting {field}: {collection}"
            )

    unsuffixed = group.loc[
        ~group["External ID"].str.endswith(("_P", "_TR"))
    ]

    if len(group) == 1:
        selected = group.iloc[0]
        selection_rule = "single_assay"

    elif len(unsuffixed) == 1:
        selected = unsuffixed.iloc[0]
        selection_rule = "provisional_unsuffixed"

    else:
        raise ValueError(
            f"Unresolved profile selection: {collection}"
        )

    fecal = group["fecalcal"].dropna()
    fecal_ng = group["fecalcal_ng_ml"].dropna()

    alternatives = sorted(
        set(group["External ID"])
        - {selected["External ID"]}
    )

    selected_source = (
        "fecalcal"
        if pd.notna(selected["fecalcal"])
        else "fecalcal_ng_ml"
    )

    records.append({
        "site_sub_coll": collection,
        "participant_id": selected["Participant ID"],
        "diagnosis": selected["diagnosis"],
        "week_num": selected["week_num"],
        "selected_external_id": selected["External ID"],
        "assay_record_count": len(group),
        "selection_rule": selection_rule,
        "alternative_external_ids": ";".join(alternatives),
        "fecalcal_original": (
            fecal.iloc[0] if len(fecal) else np.nan
        ),
        "fecalcal_ng_ml_original": (
            fecal_ng.iloc[0] if len(fecal_ng) else np.nan
        ),
        "two_calprotectin_fields": bool(
            len(fecal) and len(fecal_ng)
        ),
        "selected_calprotectin_field": selected_source,
        "selected_calprotectin_raw_value": (
            selected[selected_source]
        ),
    })


manifest = pd.DataFrame(records)

if (
    len(manifest) != audit["site_sub_coll"].nunique()
    or manifest["site_sub_coll"].duplicated().any()
):
    raise ValueError("Invalid collection-level manifest")


# Attach sequencing information for the selected profiles
metadata = pd.read_csv(
    RAW / "hmp2_metadata_2018-08-20.csv",
    usecols=[
        "data_type",
        "External ID",
        "reads_raw",
        "reads_filtered",
        "reads_human",
    ],
)

metadata = metadata.loc[
    metadata["data_type"] == "metagenomics"
].drop(columns="data_type")

manifest = manifest.merge(
    metadata,
    left_on="selected_external_id",
    right_on="External ID",
    how="left",
    validate="one_to_one",
    indicator=True,
)

if not manifest["_merge"].eq("both").all():
    raise ValueError("Missing sequencing metadata")

manifest = manifest.drop(columns=["External ID", "_merge"])


# Count detected unstratified pathways for selected profiles
suffix = "_pathabundance_cpm"
sample_ids = manifest["selected_external_id"].tolist()

sample_columns = [
    sample_id + suffix for sample_id in sample_ids
]

detected_counts = np.zeros(
    len(sample_columns),
    dtype=np.int64,
)

total_pathways = 0

pathway_chunks = pd.read_csv(
    RAW / "pathabundances_3.tsv.gz",
    sep="\t",
    compression="gzip",
    usecols=[r"Feature\Sample"] + sample_columns,
    chunksize=2500,
)

for chunk in pathway_chunks:

    features = chunk[r"Feature\Sample"].astype(str)

    keep = (
        ~features.str.contains("|", regex=False)
        & ~features.isin(["UNMAPPED", "UNINTEGRATED"])
    )

    values = chunk.loc[
        keep, sample_columns
    ].to_numpy(dtype=float)

    if (
        not np.isfinite(values).all()
        or (values < 0).any()
    ):
        raise ValueError("Invalid pathway abundance values")

    detected_counts += (values > 0).sum(axis=0)
    total_pathways += len(values)

if total_pathways != 476:
    raise ValueError(
        f"Unexpected pathway count: {total_pathways}"
    )

manifest["detected_unstratified_pathways"] = (
    detected_counts
)

manifest["zero_detected_pathways"] = (
    manifest["detected_unstratified_pathways"] == 0
)


# Flag multiple collections from the same patient/week
patient_week_counts = manifest.groupby(
    ["participant_id", "week_num"]
)["site_sub_coll"].transform("size")

manifest["participant_week_multiple_collections"] = (
    patient_week_counts > 1
)


# Preserve our provisional research dataset
output_path = INTERIM / "collection_level_manifest.csv"

manifest.to_csv(output_path, index=False)


# Print validation summary
print("\n=== COLLECTION-LEVEL MANIFEST ===")

print("Biological collections:", len(manifest))
print("Participants:", manifest["participant_id"].nunique())

print("\n=== DIAGNOSIS SUMMARY ===")

print(
    manifest.groupby("diagnosis").agg(
        collections=("site_sub_coll", "size"),
        participants=("participant_id", "nunique"),
        zero_pathway_profiles=(
            "zero_detected_pathways", "sum"
        ),
    ).to_string()
)

print("\n=== PROFILE SELECTION ===")
print(manifest["selection_rule"].value_counts())

print("\n=== QUALITY FLAGS ===")

print(
    "Zero-detected-pathway profiles:",
    manifest["zero_detected_pathways"].sum(),
)

print(
    "Collections with both calprotectin fields:",
    manifest["two_calprotectin_fields"].sum(),
)

print(
    "Collections sharing a participant/week:",
    manifest["participant_week_multiple_collections"].sum(),
)

print("\nSaved:", output_path.relative_to(ROOT))
print("All collections retained; selection is provisional.")
