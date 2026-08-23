"""Plot a Compound x CellLine heatmap of log10 IC50 values."""

import os
from pathlib import Path
import tempfile


PROJECT_DIR = Path(__file__).resolve().parents[1]
os.environ.setdefault(
    "MPLCONFIGDIR", str(Path(tempfile.gettempdir()) / "c03_sensitivity_matplotlib")
)

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


INPUT_PATH = PROJECT_DIR / "data" / "processed" / "drug_sensitivity_ranked.csv"
MATRIX_PATH = PROJECT_DIR / "results" / "ic50_matrix.csv"
PNG_PATH = PROJECT_DIR / "figures" / "drug_sensitivity_heatmap.png"
PDF_PATH = PROJECT_DIR / "figures" / "drug_sensitivity_heatmap.pdf"
EXPECTED_COMPOUNDS = 6
EXPECTED_CELL_LINES = 4


def main() -> None:
    if not INPUT_PATH.is_file():
        raise FileNotFoundError(f"Ranked sensitivity file not found: {INPUT_PATH}")

    data = pd.read_csv(INPUT_PATH)
    required = {"Compound", "CellLine", "IC50_uM", "FitStatus"}
    missing = sorted(required - set(data.columns))
    if missing:
        raise ValueError(f"Ranked sensitivity file is missing columns: {missing}")

    successful = data.loc[data["FitStatus"].eq("success")].copy()
    successful["IC50_uM"] = pd.to_numeric(successful["IC50_uM"], errors="coerce")
    if successful["IC50_uM"].isna().any():
        raise ValueError("Successful records contain missing or non-numeric IC50_uM.")
    if (successful["IC50_uM"] <= 0).any():
        raise ValueError("All IC50_uM values must be positive for log10 conversion.")
    if successful.duplicated(["Compound", "CellLine"]).any():
        raise ValueError("Duplicate Compound × CellLine records prevent matrix creation.")

    matrix = successful.pivot(
        index="Compound", columns="CellLine", values="IC50_uM"
    )
    if matrix.shape != (EXPECTED_COMPOUNDS, EXPECTED_CELL_LINES):
        raise ValueError(
            f"Expected a {EXPECTED_COMPOUNDS} × {EXPECTED_CELL_LINES} IC50 matrix; "
            f"found {matrix.shape[0]} × {matrix.shape[1]}."
        )
    if matrix.isna().any().any():
        raise ValueError("IC50 matrix contains missing Compound × CellLine values.")
    if (matrix <= 0).any().any():
        raise ValueError("IC50 matrix contains non-positive values.")

    MATRIX_PATH.parent.mkdir(parents=True, exist_ok=True)
    matrix.to_csv(MATRIX_PATH)
    log_matrix = np.log10(matrix.to_numpy(dtype=float))

    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.titlesize": 14,
            "axes.labelsize": 11,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
        }
    )
    fig, ax = plt.subplots(figsize=(7.6, 6.0))
    image = ax.imshow(log_matrix, cmap="viridis", aspect="auto")

    ax.set_xticks(np.arange(matrix.shape[1]), labels=matrix.columns)
    ax.set_yticks(np.arange(matrix.shape[0]), labels=matrix.index)
    ax.set_xlabel("Cell Line")
    ax.set_ylabel("Compound")
    ax.set_title("Drug Sensitivity Heatmap", pad=14)
    plt.setp(ax.get_xticklabels(), rotation=35, ha="right", rotation_mode="anchor")

    midpoint = (float(log_matrix.min()) + float(log_matrix.max())) / 2.0
    for row_index in range(matrix.shape[0]):
        for column_index in range(matrix.shape[1]):
            original_ic50 = float(matrix.iloc[row_index, column_index])
            text_color = "white" if log_matrix[row_index, column_index] < midpoint else "black"
            ax.text(
                column_index,
                row_index,
                f"{original_ic50:.4g}",
                ha="center",
                va="center",
                color=text_color,
                fontsize=9,
            )

    colorbar = fig.colorbar(image, ax=ax, fraction=0.046, pad=0.04)
    colorbar.set_label("log10(IC50, μM)")
    ax.tick_params(which="both", length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)

    fig.tight_layout()
    PNG_PATH.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(PNG_PATH, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(PDF_PATH, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    print(f"IC50 matrix: {MATRIX_PATH}")
    print(f"PNG: {PNG_PATH}")
    print(f"PDF: {PDF_PATH}")
    print(f"Matrix dimensions: {matrix.shape[0]} × {matrix.shape[1]}")


if __name__ == "__main__":
    main()
