
from pathlib import Path

import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
INTERIM = ROOT / "data" / "interim"

manifest = pd.read_csv(
    INTERIM / "collection_level_manifest.csv",
    low_memory=False,
)


# 1. Validate our collection-level input

required_columns = {
    "site_sub_coll",
    "participant_id",
    "diagnosis",
    "week_num",
    "selected_external_id",
    "fecalcal_original",
    "fecalcal_ng_ml_original",
    "detected_unstratified_pathways",
    "reads_filtered",
}

missing = required_columns - set(manifest.columns)

if missing:
    raise ValueError(f"Missing columns: {missing}")

if manifest["site_sub_coll"].duplicated().any():
    raise ValueError("Duplicate biological collections")

if len(manifest) != 503:
    raise ValueError("Unexpected collection count")


# 2. Preserve the original calprotectin measurements

for field in [
    "fecalcal_original",
    "fecalcal_ng_ml_original",
]:
    manifest[field] = pd.to_numeric(
        manifest[field], errors="raise"
    )

manifest["week_num"] = pd.to_numeric(
    manifest["week_num"], errors="raise"
)

manifest["detected_unstratified_pathways"] = (
    pd.to_numeric(
        manifest["detected_unstratified_pathways"],
        errors="raise",
    )
)

if (
    manifest["participant_id"].isna().any()
    or manifest["week_num"].isna().any()
):
    raise ValueError("Missing participant or collection week")


# 3. Attach clinical metadata without transforming it

clinical_columns = [
    "data_type",
    "External ID",
    "site_name",
    "Antibiotics",
    "Immunosuppressants (e.g. oral corticosteroids)",
]

clinical = pd.read_csv(
    RAW / "hmp2_metadata_2018-08-20.csv",
    usecols=clinical_columns,
    low_memory=False,
)

clinical = clinical.loc[
    clinical["data_type"] == "metagenomics"
].drop(columns="data_type")

manifest = manifest.merge(
    clinical,
    left_on="selected_external_id",
    right_on="External ID",
    how="left",
    validate="one_to_one",
    indicator=True,
)

if not manifest["_merge"].eq("both").all():
    raise ValueError("Incomplete clinical metadata matching")

manifest = manifest.drop(
    columns=["External ID", "_merge"]
)


# 4. Define provisional cohort eligibility

is_ibd = manifest["diagnosis"].isin(["CD", "UC"])

pathway_available = (
    manifest["detected_unstratified_pathways"] > 0
)

has_fecalcal = manifest["fecalcal_original"].notna()

has_other_field = (
    manifest["fecalcal_ng_ml_original"].notna()
)


def classify_collection(row):
    if row["diagnosis"] == "nonIBD":
        return "nonIBD_comparator"

    if row["detected_unstratified_pathways"] == 0:
        return "zero_detected_pathways"

    if pd.notna(row["fecalcal_original"]):
        return "primary_field_candidate"

    if pd.notna(row["fecalcal_ng_ml_original"]):
        return "other_field_review"

    return "missing_calprotectin"


manifest["cohort_status"] = manifest.apply(
    classify_collection, axis=1
)


# 5. Construct provisional primary-field cohort

primary = manifest.loc[
    is_ibd & pathway_available & has_fecalcal
].copy()

primary["participant_distinct_weeks"] = (
    primary.groupby("participant_id")["week_num"]
    .transform("nunique")
)

primary["has_repeated_weeks"] = (
    primary["participant_distinct_weeks"] >= 2
)


# 6. Preserve other-field collections for future review

other_field = manifest.loc[
    is_ibd
    & pathway_available
    & ~has_fecalcal
    & has_other_field
].copy()


# 7. Validate the partition

if len(primary) + len(other_field) != (
    is_ibd & pathway_available
).sum():
    raise ValueError("Candidate cohort partition mismatch")

if primary["site_sub_coll"].duplicated().any():
    raise ValueError("Duplicate primary collections")


# 8. Save our research artifacts

manifest.to_csv(
    INTERIM / "cohort_eligibility_audit.csv",
    index=False,
)

primary.to_csv(
    INTERIM / "ibd_fecalcal_cohort_candidate.csv",
    index=False,
)

other_field.to_csv(
    INTERIM / "ibd_other_calprotectin_field_review.csv",
    index=False,
)


# 9. Print scientific audit summary

print("\n=== COHORT ELIGIBILITY ===")
print(manifest["cohort_status"].value_counts())

print("\n=== PRIMARY-FIELD CANDIDATE ===")
print("Collections:", len(primary))
print("Participants:", primary["participant_id"].nunique())

print("\nDiagnosis summary:")
print(
    primary.groupby("diagnosis").agg(
        collections=("site_sub_coll", "size"),
        participants=("participant_id", "nunique"),
    ).to_string()
)

participant_weeks = primary.groupby(
    "participant_id"
)["week_num"].nunique()

print("\n=== LONGITUDINAL COVERAGE ===")

print(
    "Participants with >= 2 distinct weeks:",
    (participant_weeks >= 2).sum(),
)

print(
    "Participants with >= 3 distinct weeks:",
    (participant_weeks >= 3).sum(),
)

print(
    "Participants with >= 4 distinct weeks:",
    (participant_weeks >= 4).sum(),
)

print("\n=== ADDITIONAL MEASUREMENT REVIEW ===")
print("Collections:", len(other_field))
print("Participants:", other_field["participant_id"].nunique())

print("\n=== CLINICAL METADATA MISSINGNESS ===")

print(
    primary[
        [
            "site_name",
            "Antibiotics",
            "Immunosuppressants (e.g. oral corticosteroids)",
        ]
    ].isna().sum().to_string()
)

print("\nCohort candidate files saved.")
print("No calprotectin fields were combined.")
print("No statistical modeling has been performed.")
