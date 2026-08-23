"""Summarize compound selectivity across cell lines using IC50 fold range."""

from pathlib import Path

import pandas as pd


PROJECT_DIR = Path(__file__).resolve().parents[1]
INPUT_PATH = PROJECT_DIR / "data" / "processed" / "drug_sensitivity_ranked.csv"
OUTPUT_PATH = PROJECT_DIR / "results" / "compound_selectivity_summary.csv"
EXPECTED_CELL_LINES_PER_COMPOUND = 4
REQUIRED_COLUMNS = {"Compound", "CellLine", "IC50_uM", "FitStatus"}


def summarize_compound(compound: str, group: pd.DataFrame) -> dict[str, object]:
    """Return IC50 range and the corresponding most/least sensitive cell lines."""
    ordered = group.sort_values(["IC50_uM", "CellLine"], kind="stable")
    most_sensitive = ordered.iloc[0]
    least_sensitive = ordered.iloc[-1]
    minimum = float(most_sensitive["IC50_uM"])
    maximum = float(least_sensitive["IC50_uM"])
    return {
        "Compound": compound,
        "CellLineCount": int(group["CellLine"].nunique()),
        "MinIC50_uM": minimum,
        "MaxIC50_uM": maximum,
        "MedianIC50_uM": float(group["IC50_uM"].median()),
        "SelectivityFold": maximum / minimum,
        "MostSensitiveCellLine": most_sensitive["CellLine"],
        "MostSensitiveIC50_uM": minimum,
        "LeastSensitiveCellLine": least_sensitive["CellLine"],
        "LeastSensitiveIC50_uM": maximum,
    }


def main() -> None:
    if not INPUT_PATH.is_file():
        raise FileNotFoundError(f"Ranked sensitivity file not found: {INPUT_PATH}")

    data = pd.read_csv(INPUT_PATH)
    missing = sorted(REQUIRED_COLUMNS - set(data.columns))
    if missing:
        raise ValueError(f"Ranked sensitivity file is missing columns: {missing}")
    if data.empty:
        raise ValueError("Ranked sensitivity file contains no records.")

    successful = data.loc[data["FitStatus"].eq("success")].copy()
    successful["IC50_uM"] = pd.to_numeric(successful["IC50_uM"], errors="coerce")
    if successful["IC50_uM"].isna().any():
        raise ValueError("Successful records contain missing/non-numeric IC50_uM.")
    if (successful["IC50_uM"] <= 0).any():
        raise ValueError("Selectivity analysis requires positive IC50_uM values.")
    if successful.duplicated(["Compound", "CellLine"]).any():
        raise ValueError("Duplicate Compound × CellLine records were found.")

    cell_line_counts = successful.groupby("Compound")["CellLine"].nunique()
    invalid_counts = cell_line_counts.loc[
        cell_line_counts.ne(EXPECTED_CELL_LINES_PER_COMPOUND)
    ]
    if not invalid_counts.empty:
        details = ", ".join(f"{name}={count}" for name, count in invalid_counts.items())
        raise ValueError(
            f"Every compound must have {EXPECTED_CELL_LINES_PER_COMPOUND} cell lines; "
            f"found {details}."
        )

    records = [
        summarize_compound(str(compound), group)
        for compound, group in successful.groupby("Compound", sort=True)
    ]
    summary = pd.DataFrame(records).sort_values(
        ["SelectivityFold", "Compound"], ascending=[False, True], kind="stable"
    ).reset_index(drop=True)
    summary["SelectivityRank"] = summary.index + 1

    ordered_columns = [
        "Compound",
        "CellLineCount",
        "MinIC50_uM",
        "MaxIC50_uM",
        "MedianIC50_uM",
        "SelectivityFold",
        "SelectivityRank",
        "MostSensitiveCellLine",
        "MostSensitiveIC50_uM",
        "LeastSensitiveCellLine",
        "LeastSensitiveIC50_uM",
    ]
    summary = summary[ordered_columns]
    OUTPUT_PATH.parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(OUTPUT_PATH, index=False)

    print("Compound selectivity across cell lines")
    for row in summary.itertuples(index=False):
        print(
            f"{row.Compound}: most sensitive = {row.MostSensitiveCellLine}, "
            f"Min IC50 = {row.MinIC50_uM:g} μM, "
            f"SelectivityFold = {row.SelectivityFold:.3f}"
        )
    print(f"\nOutput: {OUTPUT_PATH}")


if __name__ == "__main__":
    main()
