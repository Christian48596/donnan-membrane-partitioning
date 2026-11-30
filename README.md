# Donnan membrane partitioning

Reproducible equilibrium calculations for ion uptake in charged polymer membranes.
The repository contains the published input tables, physical models, numerical
checks, sensitivity analyses and all eight figures in one workflow.

The experimental comparison uses 30 single-salt sorption measurements for
Nafion 117 and CR-61 in NaCl, MgCl₂, Na₂SO₄ and MgSO₄. Calculations compare ideal
and Manning membrane activities, explicit sulfate species equilibrium and a
weighted association closure. Further analyses examine charge transferability,
parameter compensation, mechanism identifiability and conditional Li/Na exchange.
The source dataset contains no lithium measurements.

## Install and run

Use Python 3.12. From the repository directory:

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements-reproduced.txt
bash run_all.sh
```

Alternatively, use the supplied conda environment:

```bash
conda env create -f environment.yml
conda activate donnan-partitioning
bash run_all.sh
```

`run_all.sh` runs the scientific tests, all numerical analyses, figure and table
exports, and output verification. The run log is `results/reproduction.log`.
Inputs are included; reproduction does not require downloading source papers.
PDF and SVG retain vector text and lines; the dense Li/Na colour map uses an
embedded raster field. PNG and TIFF exports use 600 dpi.

## Outputs

| Path | Contents |
| --- | --- |
| `results/partitioning.csv` | Ideal and Manning predictions for all 30 observations |
| `results/ion_pairing.csv` | Sulfate species, analytical totals and equilibrium checks |
| `results/series_summary.csv`, `results/metrics.json` | Baseline residual summaries and conservation diagnostics |
| `results/charge/` | Pointwise errors, weighted summaries, common-charge scenarios, holdouts and transfer/activity compensation |
| `results/sulfate/` | Constant-association comparison, neutral-pair profiles, bounds and input sensitivities |
| `results/identifiability/` | Salinity-basis ranks, informative singular values and prospective power robustness |
| `results/lithium/` | Independent selective-capacity calculations, Li/Na sensitivity, a constructed binary design example and finite-bath inventories |
| `results/operating_conditions/` | Conditional temperature/feed calculations, mixed activities and constructed-brine charge bookkeeping |
| `results/tables/` | Three comparison tables, one conditional lithium design table and an index of additional numerical sources |
| `figures/` | All eight figures in PDF, SVG, PNG and TIFF |
| `figures/source_data/` | CSV values used to draw each figure |
| `figures/manifest.json` | Figure export settings, provenance and hashes |
| `results/reproduction_verification.json` | Output verification results |

The [table index](results/tables/README.md) identifies every exported comparison
and its numerical sources. The three comparison tables are
`table1_stoichiometry.csv`, `table2_nacl_benchmark.csv` and
`table3_series_residuals.csv`. `table4_lithium_design.csv` lists affinity
requirements for a constructed binary feed; `numerical_sources.json` records
the numerical sources and provenance.

Residuals are `ln(observed/predicted)`; positive values mean underprediction.
The baseline unweighted RMS log residuals are approximately 4.93 for ideal
membrane activities and 2.14 for Manning/Donnan. Sulfate observations are
**analytical total sulfate**, including free ions and pairs. Charge-balance
inputs share the underlying sorption measurements, so these comparisons are
conditional reanalyses rather than independent material-property validation.

The Li/Na model uses an independently specified selective capacity. Its value
is not determined by Manning condensation. Sensitivity ranges and finite-bath
examples are conditional calculations, not measured lithium separation
performance. The constructed brine in `results/operating_conditions/` is an
unmeasured composition used for charge and ionic-strength bookkeeping; the
code does not predict its multicomponent membrane uptake. Prospective detection
power similarly describes a specified
measurement design, effect size and error model.

The binary design example specifies elemental Li at 100 mg/L and Na at
50 g/L, with independent selective capacity `s = 0.1` and assumed
`q = Gamma_f = 1` at 298.15 K. With no co-ion dilution of that population,
equilibrium selectivities of 5 and 10 require `K_ex = 53.42` and `193.77`;
20 exceeds the conditional capacity ceiling of 17.88. The complete values
and co-ion sensitivity are in `results/lithium/design_example.csv` and
[Model details](docs/MODEL_DETAILS.md#constructed-binary-design-example).
This is a prescribed design scenario, not a fit to a natural brine.
Its exchange free energy compares Li-for-Na exchange between populations,
rather than isolated lithium binding. Equilibrium enrichment does not specify
permeation, recovery or cascade-stage performance; the
[literature examples](docs/REFERENCES.md#equilibrium-selectivity-feasible-conditions-and-resource-recovery)
give context for those distinct questions.

## Figures

Click a preview to open its PDF. Definitions and numerical source tables are
listed in [Figures and source data](docs/FIGURES.md).

| | |
| --- | --- |
| **1. Dilute screening reference**<br>[<img src="figures/fig1_screening_regimes.png" width="330" alt="Dilute screening reference">](figures/fig1_screening_regimes.pdf) | **2. Chloride and total sulfate sorption**<br>[<img src="figures/fig2_coion_sorption.png" width="330" alt="Measured and calculated sorption">](figures/fig2_coion_sorption.pdf) |
| **3. Residuals and series means**<br>[<img src="figures/fig3_residuals.png" width="330" alt="Residuals and their range across conditions">](figures/fig3_residuals.pdf) | **4. Identifiability and prospective power**<br>[<img src="figures/fig4_identifiability.png" width="330" alt="Prospective power and informative singular values">](figures/fig4_identifiability.pdf) |
| **5. Charge transfer and conditional Li/Na exchange**<br>[<img src="figures/fig5_dle.png" width="330" alt="Charge transferability and conditional exchange">](figures/fig5_dle.pdf) | **S1. Transfer/activity compensation**<br>[<img src="figures/figS1_charge_compensation.png" width="330" alt="Transfer and membrane activity compensation">](figures/figS1_charge_compensation.pdf) |
| **S2. Sulfate transfer sensitivity**<br>[<img src="figures/figS2_sulfate_sensitivity.png" width="330" alt="Neutral-pair transfer sensitivity">](figures/figS2_sulfate_sensitivity.pdf) | **S3. Selective capacity and free-ion preference**<br>[<img src="figures/figS3_lithium_capacity.png" width="330" alt="Conditional lithium capacity and preference map">](figures/figS3_lithium_capacity.pdf) |

## Repository layout

| Directory | Purpose |
| --- | --- |
| `data/` | Input tables and [measurement provenance](data/README.md) |
| `code/hpm/` | Reusable equilibrium, activity, association and exchange models |
| `code/` | Numerical entry points, plotting, table export and verification |
| `tests/` | Conservation, equilibrium, limiting-case and numerical consistency checks |
| `config/` | Figure style and captions |
| `assets/fonts/` | Plotting fonts and their separate licence |
| `docs/` | [Model details](docs/MODEL_DETAILS.md), [figure definitions](docs/FIGURES.md) and [references](docs/REFERENCES.md) |

## Individual commands

The ordered workflow is:

```bash
python -m unittest discover -s tests -v
python code/analysis.py
python code/dle.py
python code/checks.py
python code/charge_sensitivity.py
python code/sulfate_sensitivity.py
python code/identifiability.py
python code/ion_specific.py
python code/operating_conditions.py
python code/make_figures.py
python code/make_tables.py
python code/verify_outputs.py
```

For a lightweight artwork preview after the numerical calculations:

```bash
python code/make_figures.py --formats png --dpi 180 --output-dir preview
```

GitHub Actions is configured to run the complete workflow on Linux and macOS.

Use `bash run_all.sh` after changing models or input data so dependent results
are regenerated together. To add a model, put its reusable equations in
`code/hpm/`, add conservation and limiting-case checks in `tests/`, and export
its numerical values before adding a plot. The developer notes in
[Model details](docs/MODEL_DETAILS.md#extending-the-calculations) describe the
conventions to preserve.

## Citation and licence

Software metadata is in [CITATION.cff](CITATION.cff). Cite the underlying
measurements and constitutive models when reusing their data or equations;
[References](docs/REFERENCES.md) and [BibTeX](docs/references.bib) identify them.
The software is distributed under the [MIT licence](LICENSE). Bundled fonts
retain the licence in `assets/fonts/LICENSE.txt`.
