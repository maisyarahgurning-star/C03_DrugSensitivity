# DrugSensitivity

A reproducible Python workflow for comparing drug sensitivity and cell-line selectivity from IC50 data.

## Project Overview

`DrugSensitivity` transforms validated compound–cell-line IC50 records into ranked sensitivity tables, compound selectivity summaries, analysis-ready matrices, and portfolio-quality visualizations. A single command runs the complete workflow, while automated regression tests verify the command-line interface, core numerical results, generated files, error handling, and preservation of the input dataset.

## What the Project Solves

IC50 tables are useful only after their structure, fit status, and numeric values have been checked consistently. This project provides a traceable workflow to:

- validate the required input schema;
- restrict analysis to successful dose–response fits;
- rank compounds by sensitivity within each cell line;
- compare each compound across cell lines using a transparent selectivity metric;
- reshape long-form IC50 data into a complete compound-by-cell-line matrix;
- visualize sensitivity and selectivity without hiding the original IC50 values; and
- reject malformed inputs with concise, non-zero command-line errors.

## Workflow

```mermaid
flowchart TD
    A[Input IC50 data] --> B[Schema and value validation]
    B --> C[Keep FitStatus = success]
    C --> D[Sensitivity ranking within each cell line]
    D --> E[Selectivity analysis across cell lines]
    D --> F[Compound x CellLine IC50 matrix]
    F --> G[log10 IC50 heatmap]
    E --> H[Selectivity ranking plot]
    D --> I[Ranked sensitivity results]
    E --> I
    F --> I
    G --> I
    H --> I
```

## Input Data

The default input is:

```text
data/raw/drug_sensitivity_example.csv
```

The pipeline requires at least these columns:

| Column | Description |
|---|---|
| `Compound` | Compound name |
| `Target` | Reported molecular target |
| `CellLine` | Cell-line name |
| `CancerType` | Cancer type annotation |
| `Subtype` | Cell-line subtype annotation |
| `IC50_uM` | Positive IC50 value in μM |
| `R_squared` | Dose–response fit quality metric |
| `FitStatus` | Fit outcome; only `success` records are analyzed |

Additional columns are retained when the ranked dataset is written. Non-positive or non-numeric IC50 values are rejected before logarithmic transformation or selectivity calculations.

## Sensitivity Ranking

For each cell line, compounds are sorted by `IC50_uM` from smallest to largest:

- `SensitivityRank = 1` indicates the lowest IC50 and therefore the highest sensitivity within that cell line.
- `Log10_IC50` is calculated as `log10(IC50_uM)` for scale-aware comparison.

The workflow also reports the most sensitive compound, least sensitive compound, and median IC50 for every cell line.

## Selectivity Analysis

For every compound, the workflow compares IC50 values across the four cell lines and calculates:

```text
SelectivityFold = MaxIC50_uM / MinIC50_uM
```

A larger `SelectivityFold` indicates a larger difference in sensitivity across the represented cell lines. Compounds are ranked from largest to smallest fold difference, with `SelectivityRank = 1` representing the greatest observed difference. This is a descriptive teaching metric and is not proof of biological selectivity.

## Visualization

The pipeline creates two complementary figures using Matplotlib:

- `figures/drug_sensitivity_heatmap.png` — a 6 × 4 compound-by-cell-line heatmap colored by `log10(IC50_uM)` while each cell displays the original IC50 value.
- `figures/compound_selectivity.png` — a horizontal ranking plot showing each compound's `SelectivityFold` and most sensitive cell line.

Matching PDF files are also generated for vector-quality output.

## Running the Pipeline

From the project directory, run the default teaching dataset:

```bash
python src/run_pipeline.py
```

Run another compatible CSV with:

```bash
python src/run_pipeline.py --input your_file.csv
```

The pipeline runs sensitivity ranking, selectivity analysis, IC50 matrix construction, heatmap generation, and selectivity plotting in dependency order.

## Output Files

| Path | Description |
|---|---|
| `data/processed/drug_sensitivity_ranked.csv` | Successful records with `Log10_IC50` and within-cell-line `SensitivityRank` |
| `results/cellline_sensitivity_summary.csv` | Most/least sensitive compound and median IC50 for each cell line |
| `results/compound_selectivity_summary.csv` | IC50 range, sensitive cell lines, `SelectivityFold`, and rank for each compound |
| `results/ic50_matrix.csv` | Original IC50 values in a Compound × CellLine matrix |
| `figures/drug_sensitivity_heatmap.png` | IC50 sensitivity heatmap |
| `figures/drug_sensitivity_heatmap.pdf` | Vector version of the IC50 heatmap |
| `figures/compound_selectivity.png` | Compound selectivity ranking plot |
| `figures/compound_selectivity.pdf` | Vector version of the selectivity plot |

## Automated Tests

The end-to-end tests use Python's standard-library `unittest` framework:

```bash
python -m unittest discover -s tests -p "test_*.py" -v
```

The suite checks default and explicit input modes, all core outputs, matrix dimensions, ranking completeness, the current example result, clear rejection of a temporary missing-column CSV, and SHA-256 preservation of the formal teaching input.

## Current Example Result

The bundled synthetic teaching dataset currently produces:

- Records: **24**
- Compounds: **6**
- Cell lines: **4**
- Top selective compound: **RSL3**
- Most sensitive cell line for RSL3: **MDA-MB-468**
- RSL3 `SelectivityFold`: **approximately 143.33**

## Project Structure

```text
C03_DrugSensitivity/
├── data/
│   ├── raw/
│   │   ├── c02_dose_response_fit_summary.csv
│   │   └── drug_sensitivity_example.csv
│   └── processed/
│       └── drug_sensitivity_ranked.csv
├── figures/
│   ├── compound_selectivity.png
│   ├── compound_selectivity.pdf
│   ├── drug_sensitivity_heatmap.png
│   └── drug_sensitivity_heatmap.pdf
├── results/
│   ├── cellline_sensitivity_summary.csv
│   ├── compound_selectivity_summary.csv
│   └── ic50_matrix.csv
├── src/
│   ├── analyze_sensitivity.py
│   ├── analyze_selectivity.py
│   ├── plot_ic50_heatmap.py
│   ├── plot_selectivity.py
│   └── run_pipeline.py
├── tests/
│   └── test_pipeline.py
└── README.md
```

## Important Limitations

`data/raw/drug_sensitivity_example.csv` is synthetic teaching/example data. It was deliberately designed to demonstrate IC50 ranking, comparison, selectivity calculations, heatmaps, pipeline orchestration, and regression testing. It must not be used to support real biological, pharmacological, preclinical, or clinical conclusions.

`SelectivityFold` describes only the maximum-to-minimum IC50 range among the included cell lines. It does not account for uncertainty in fitted IC50 values, assay-to-assay variation, tissue exposure, toxicity, or statistical significance. The current workflow does not perform inferential statistics or claim causal mechanisms.

## Skills Demonstrated

- Python scientific workflow development
- pandas data validation, grouping, sorting, ranking, and pivoting
- NumPy logarithmic transformation
- Matplotlib heatmap and ranking-plot design
- IC50 sensitivity comparison
- transparent selectivity metric implementation
- command-line interfaces with `argparse`
- fail-fast validation and clear error handling
- modular pipeline orchestration
- automated regression testing with `unittest`
- reproducible output and input-integrity checks
