"""Run the complete C03 drug-sensitivity analysis and visualization workflow."""

import argparse
from pathlib import Path
import sys

import pandas as pd

import analyze_selectivity
import analyze_sensitivity
import plot_ic50_heatmap
import plot_selectivity


PROJECT_DIR = Path(__file__).resolve().parents[1]
DEFAULT_INPUT = PROJECT_DIR / "data" / "raw" / "drug_sensitivity_example.csv"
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

EXPECTED_OUTPUTS = [
    PROJECT_DIR / "data" / "processed" / "drug_sensitivity_ranked.csv",
    PROJECT_DIR / "results" / "cellline_sensitivity_summary.csv",
    PROJECT_DIR / "results" / "compound_selectivity_summary.csv",
    PROJECT_DIR / "results" / "ic50_matrix.csv",
    PROJECT_DIR / "figures" / "drug_sensitivity_heatmap.png",
    PROJECT_DIR / "figures" / "drug_sensitivity_heatmap.pdf",
    PROJECT_DIR / "figures" / "compound_selectivity.png",
    PROJECT_DIR / "figures" / "compound_selectivity.pdf",
]


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description="Run sensitivity ranking, selectivity analysis, and plots."
    )
    parser.add_argument(
        "--input",
        type=Path,
        default=DEFAULT_INPUT,
        help=f"Input CSV (default: {DEFAULT_INPUT.relative_to(PROJECT_DIR)})",
    )
    return parser.parse_args()


def read_and_validate_input(input_path: Path) -> pd.DataFrame:
    """Read the requested CSV and validate the pipeline's minimum schema."""
    if not input_path.is_file():
        raise FileNotFoundError(f"Input CSV not found: {input_path}")
    try:
        data = pd.read_csv(input_path)
    except (pd.errors.EmptyDataError, pd.errors.ParserError, OSError) as exc:
        raise ValueError(f"Input CSV could not be read: {input_path} ({exc})") from exc
    if data.empty:
        raise ValueError(f"Input CSV contains no records: {input_path}")
    missing = sorted(REQUIRED_COLUMNS - set(data.columns))
    if missing:
        raise ValueError(
            "Input CSV is missing required columns: " + ", ".join(missing)
        )
    return data


def run_pipeline(input_path: Path = DEFAULT_INPUT) -> dict[str, object]:
    """Run existing modules in dependency order and return a concise summary."""
    source = read_and_validate_input(input_path)

    # The first stage accepts the CLI-selected source; all downstream modules consume
    # its standard project outputs. No analysis logic is duplicated here.
    analyze_sensitivity.INPUT_PATH = input_path
    print("\n[1/4] Sensitivity ranking")
    analyze_sensitivity.main()
    print("\n[2/4] Compound selectivity")
    analyze_selectivity.main()
    print("\n[3/4] IC50 heatmap")
    plot_ic50_heatmap.main()
    print("\n[4/4] Selectivity plot")
    plot_selectivity.main()

    missing_outputs = [str(path) for path in EXPECTED_OUTPUTS if not path.is_file()]
    empty_outputs = [
        str(path) for path in EXPECTED_OUTPUTS if path.is_file() and path.stat().st_size == 0
    ]
    if missing_outputs or empty_outputs:
        details = []
        if missing_outputs:
            details.append("missing: " + ", ".join(missing_outputs))
        if empty_outputs:
            details.append("empty: " + ", ".join(empty_outputs))
        raise RuntimeError("Pipeline output validation failed (" + "; ".join(details) + ")")

    ranked = pd.read_csv(analyze_sensitivity.RANKED_PATH)
    selectivity = pd.read_csv(analyze_selectivity.OUTPUT_PATH).sort_values(
        "SelectivityFold", ascending=False
    )
    if selectivity.empty:
        raise RuntimeError("Compound selectivity summary contains no records.")
    top = selectivity.iloc[0]
    generated_figures = sum(
        path.suffix.lower() in {".png", ".pdf"} for path in EXPECTED_OUTPUTS
    )
    return {
        "Total records": int(len(source)),
        "Compounds": int(ranked["Compound"].nunique()),
        "Cell lines": int(ranked["CellLine"].nunique()),
        "Top selective compound": str(top["Compound"]),
        "Most sensitive cell line": str(top["MostSensitiveCellLine"]),
        "SelectivityFold": float(top["SelectivityFold"]),
        "Generated figures": generated_figures,
    }


def main() -> None:
    args = parse_args()
    try:
        summary = run_pipeline(args.input.resolve())
    except (FileNotFoundError, ValueError, RuntimeError, KeyError) as exc:
        print(f"DrugSensitivity Pipeline ERROR: {exc}", file=sys.stderr)
        raise SystemExit(1) from None

    print("\n========================================")
    print("C03 DrugSensitivity Pipeline Completed")
    print("========================================")
    for label in (
        "Total records",
        "Compounds",
        "Cell lines",
        "Top selective compound",
        "Most sensitive cell line",
        "SelectivityFold",
        "Generated figures",
    ):
        value = summary[label]
        if label == "SelectivityFold":
            value = f"{value:.2f}"
        print(f"{label:<28} {value}")
    print("========================================")


if __name__ == "__main__":
    main()
