"""Rank synthetic drug-sensitivity records within each cell line."""

from pathlib import Path

import numpy as np
import pandas as pd


PROJECT_DIR = Path(__file__).resolve().parents[1]
INPUT_PATH = PROJECT_DIR / "data" / "raw" / "drug_sensitivity_example.csv"
RANKED_PATH = PROJECT_DIR / "data" / "processed" / "drug_sensitivity_ranked.csv"
SUMMARY_PATH = PROJECT_DIR / "results" / "cellline_sensitivity_summary.csv"

REQUIRED_COLUMNS = {
    "Compound",
    "Target",
    "CellLine",
    "CancerType",
    "Subtype",
    "IC50_uM",
    "R_squared",
    "FitStatus",
}


def validate_input(data: pd.DataFrame) -> None:
    """Validate fields required for sensitivity ranking."""
    missing = sorted(REQUIRED_COLUMNS - set(data.columns))
    if missing:
        raise ValueError(f"Input CSV is missing required columns: {missing}")
    if data.empty:
        raise ValueError("Input CSV contains no records.")


def build_cellline_summary(ranked: pd.DataFrame) -> pd.DataFrame:
    """Summarize the most and least sensitive compound for each cell line."""
    records: list[dict[str, object]] = []
    for cell_line, group in ranked.groupby("CellLine", sort=True):
        ordered = group.sort_values(["IC50_uM", "Compound"], kind="stable")
        most_sensitive = ordered.iloc[0]
        least_sensitive = ordered.iloc[-1]
        records.append(
            {
                "CellLine": cell_line,
                "MostSensitiveCompound": most_sensitive["Compound"],
                "MostSensitiveIC50_uM": most_sensitive["IC50_uM"],
                "LeastSensitiveCompound": least_sensitive["Compound"],
                "LeastSensitiveIC50_uM": least_sensitive["IC50_uM"],
                "MedianIC50_uM": group["IC50_uM"].median(),
            }
        )
    return pd.DataFrame(records)


def main() -> None:
    if not INPUT_PATH.is_file():
        raise FileNotFoundError(f"Input CSV not found: {INPUT_PATH}")

    data = pd.read_csv(INPUT_PATH)
    validate_input(data)
    successful = data.loc[data["FitStatus"].eq("success")].copy()
    if successful.empty:
        raise ValueError("No FitStatus = success records are available for analysis.")

    successful["IC50_uM"] = pd.to_numeric(successful["IC50_uM"], errors="coerce")
    if successful["IC50_uM"].isna().any():
        raise ValueError("Successful records contain missing or non-numeric IC50_uM.")
    if (successful["IC50_uM"] <= 0).any():
        raise ValueError("All IC50_uM values must be positive before log10 conversion.")

    successful["Log10_IC50"] = np.log10(successful["IC50_uM"])
    successful = successful.sort_values(
        ["CellLine", "IC50_uM", "Compound"], kind="stable"
    ).reset_index(drop=True)
    successful["SensitivityRank"] = (
        successful.groupby("CellLine").cumcount() + 1
    )

    summary = build_cellline_summary(successful)
    RANKED_PATH.parent.mkdir(parents=True, exist_ok=True)
    SUMMARY_PATH.parent.mkdir(parents=True, exist_ok=True)
    successful.to_csv(RANKED_PATH, index=False)
    summary.to_csv(SUMMARY_PATH, index=False)

    print("Most sensitive compound by cell line")
    for row in summary.itertuples(index=False):
        print(
            f"{row.CellLine}: {row.MostSensitiveCompound} "
            f"(IC50 = {row.MostSensitiveIC50_uM:g} μM)"
        )
    print(f"\nRanked data: {RANKED_PATH}")
    print(f"Cell-line summary: {SUMMARY_PATH}")


if __name__ == "__main__":
    main()
