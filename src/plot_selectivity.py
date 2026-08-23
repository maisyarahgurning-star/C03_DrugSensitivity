"""Plot compound selectivity-fold rankings across cell lines."""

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


INPUT_PATH = PROJECT_DIR / "results" / "compound_selectivity_summary.csv"
PNG_PATH = PROJECT_DIR / "figures" / "compound_selectivity.png"
PDF_PATH = PROJECT_DIR / "figures" / "compound_selectivity.pdf"
EXPECTED_COMPOUNDS = 6


def main() -> None:
    if not INPUT_PATH.is_file():
        raise FileNotFoundError(f"Selectivity summary not found: {INPUT_PATH}")

    data = pd.read_csv(INPUT_PATH)
    required = {
        "Compound",
        "SelectivityFold",
        "SelectivityRank",
        "MostSensitiveCellLine",
    }
    missing = sorted(required - set(data.columns))
    if missing:
        raise ValueError(f"Selectivity summary is missing columns: {missing}")
    if len(data) != EXPECTED_COMPOUNDS or data["Compound"].nunique() != EXPECTED_COMPOUNDS:
        raise ValueError(f"Expected exactly {EXPECTED_COMPOUNDS} unique compounds.")

    data["SelectivityFold"] = pd.to_numeric(data["SelectivityFold"], errors="coerce")
    data["SelectivityRank"] = pd.to_numeric(data["SelectivityRank"], errors="coerce")
    if data[["SelectivityFold", "SelectivityRank"]].isna().any().any():
        raise ValueError("SelectivityFold or SelectivityRank contains invalid values.")
    if (data["SelectivityFold"] < 1).any():
        raise ValueError("All SelectivityFold values must be at least 1.")
    expected_ranks = list(range(1, EXPECTED_COMPOUNDS + 1))
    if sorted(data["SelectivityRank"].astype(int).tolist()) != expected_ranks:
        raise ValueError(f"SelectivityRank must be complete from 1 to {EXPECTED_COMPOUNDS}.")

    ordered = data.sort_values(
        ["SelectivityFold", "Compound"], ascending=[False, True], kind="stable"
    ).reset_index(drop=True)
    if not ordered["SelectivityFold"].is_monotonic_decreasing:
        raise RuntimeError("SelectivityFold sorting validation failed.")

    labels = [
        f"{row.Compound} — {row.MostSensitiveCellLine}"
        for row in ordered.itertuples(index=False)
    ]
    positions = np.arange(len(ordered))
    maximum = float(ordered["SelectivityFold"].max())

    plt.rcParams.update(
        {
            "font.size": 10,
            "axes.titlesize": 14,
            "axes.labelsize": 11,
            "xtick.labelsize": 9,
            "ytick.labelsize": 9,
        }
    )
    fig, ax = plt.subplots(figsize=(8.3, 5.6))
    bars = ax.barh(
        positions,
        ordered["SelectivityFold"],
        color="#3D6D8E",
        edgecolor="white",
        linewidth=0.7,
        height=0.68,
    )
    ax.set_yticks(positions, labels=labels)
    ax.invert_yaxis()
    ax.set_xlim(0, maximum * 1.18)
    ax.set_xlabel("Selectivity Fold (Max IC50 / Min IC50)")
    ax.set_ylabel("Compound — Most Sensitive Cell Line")
    ax.set_title("Compound Selectivity Across Cell Lines", pad=14)
    ax.grid(axis="x", color="#D9D9D9", linewidth=0.7, alpha=0.7)
    ax.set_axisbelow(True)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)

    for bar, value in zip(bars, ordered["SelectivityFold"], strict=True):
        ax.text(
            float(value) + maximum * 0.012,
            bar.get_y() + bar.get_height() / 2,
            f"{value:.2f}",
            va="center",
            ha="left",
            fontsize=9,
            color="#222222",
        )

    fig.tight_layout()
    PNG_PATH.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(PNG_PATH, dpi=300, bbox_inches="tight", facecolor="white")
    fig.savefig(PDF_PATH, bbox_inches="tight", facecolor="white")
    plt.close(fig)

    top = ordered.iloc[0]
    print(f"PNG: {PNG_PATH}")
    print(f"PDF: {PDF_PATH}")
    print(
        f"Rank 1: {top['Compound']} — {top['MostSensitiveCellLine']}; "
        f"SelectivityFold = {top['SelectivityFold']:.2f}"
    )


if __name__ == "__main__":
    main()
