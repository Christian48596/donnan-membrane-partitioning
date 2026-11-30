# Figures and source data

`code/make_figures.py` generates all eight figures from numerical result tables.
It also exports the plotted values to `figures/source_data/`. Figure styling is
configured in `config/figure_style.json`, and complete captions are in
`config/figure_captions.json`.

## Data mapping

The CSV names below are relative to `figures/source_data/`.

| Figure | Numerical source files | Main quantity |
| --- | --- | --- |
| 1 | `fig1_screening_curve.csv`, `fig1_screening_ranges.csv` | Dilute Debye reference and calculated ionic-strength ranges |
| 2 | `fig2_sorption.csv` | Measured chloride/total sulfate and four conditional model treatments |
| 3 | `fig3_residuals.csv`, `fig3_series_means.csv` | Log residuals and their range over five concentrations |
| 4 | `fig4_identifiability_basis.csv`, `fig4_identifiability_power.csv` | Informative singular values and prospective detection power |
| 5 | `fig5_apparent_charge.csv`, `fig5_transferability.csv`, `fig5_exchange_curves.csv` | Apparent charge, cross-salt transfer and independent-capacity Li/Na exchange |
| S1 | `figS1_charge_compensation.csv` | Transfer/activity combinations giving the same uptake |
| S2 | `figS2_constant_association.csv`, `figS2_neutral_pair_profile.csv`, `figS2_neutral_pair_constraints.csv`, `figS2_species_comparison.csv` | Sulfate association and neutral-pair transfer sensitivities |
| S3 | `figS3_lithium_capacity.csv` | Conditional Li/Na selectivity versus selective weight and free-ion preference |

`figures/source_data/manifest.json` records the generating input files and
hashes for each table and maps the tables to figures. `figures/manifest.json`
records artwork settings and export hashes. The screening-range table is
provided for numerical context; Figure 1 plots the dilute reference curve.

## Interpretation

**Figure 1.** The shaded region marks a dilute Debye length below the assumed
0.30 nm ion diameter. This molecular-scale comparison does not measure a
screening length inside a membrane.

**Figure 2.** Open markers are observations, with reported co-ion standard
deviations. Sulfate ordinates denote analytical total sulfate, including pairs.
The green curves use the equal-paired-fraction weighted closure; the purple
curves use statewise species equilibrium with unit neutral-pair partitioning.
Neither curve identifies a separately measured membrane species distribution.

**Figure 3.** Log residuals use `ln(observed/predicted)`. Panel (c) shows the mean
and minimum-to-maximum range across the five feed concentrations. These ranges
are **not uncertainty of the mean** or model confidence intervals.

**Figure 4.** The singular-value panel measures variance directions after
projection onto the specified nuisance span. The power panel varies the
synthetic effect amplitude and counterion/co-ion error correlation over a
matched 0.1–3 mol/L ionic-strength window. The reference four-salt design has
approximately 0.484 power with the co-ion activity nuisance term. Intervals
are Monte Carlo 95% Wilson intervals, not uncertainty on an experimental
variance mechanism. See `results/identifiability/` for the complete robustness
grid, including onset, radius and salinity-basis scenarios.

**Figure 5.** Panel (a) retains negative apparent-charge inversions; panel (b)
transfers a NaCl-calibrated ideal charge to MgCl₂. Panels (c,d) specify an
independent selective fraction `s = 0.6774193548`, with `q = Gamma_f = 1`.
The selective weight is `w = s/(1 + c_coion/C_A)`. Dashed asymptotes are
conditional reservoir limits of that model, not measured Li/Na performance.
The selective-population reference is `alpha_sel = K_ex * Gamma_f * q`,
which equals the total-population result when `w = 1`; it retains the
exchange/activity assumptions. The shared grey dotted reference is exported
as `alpha_selective` in `fig5_exchange_curves.csv`. Its comparison with the finite-weight curves
shows dilution by the free population. The separate tabulated binary design
example uses `s = 0.1`; its prescribed feed and capacity are not inferred
from these reference curves. None of these equilibrium curves specifies a
permeation or cascade-stage selectivity.

**Figure S1.** Each curve gives the co-ion transfer factor that exactly matches
one uptake value as the Manning parameter varies. The sulfate curve is a
fully dissociated diagnostic calculation. The curves demonstrate parameter
compensation; they are not confidence contours or fitted material properties.

**Figure S2.** Constant-association and statewise calculations distinguish
external chemistry from membrane pair transfer. Neutral-pair profiles vary
`k_P` while preserving the association cycle. Pointwise bounds that vary uptake
by ±2 reported standard deviations condition on the other model inputs.
Separate input-sensitivity grids are available in `results/sulfate/`.

**Figure S3.** Selectivity is mapped against independent selective-population
weight `w` and free-ion preference `q`. All plotted values are conditional;
no measured lithium operating domain is assigned to Nafion or CR-61.

## Artwork and reproduction

| Figure | Stem | Canvas, mm |
| --- | --- | --- |
| 1 | `fig1_screening_regimes` | 83 × 85 |
| 2 | `fig2_coion_sorption` | 171 × 226 |
| 3 | `fig3_residuals` | 171 × 190 |
| 4 | `fig4_identifiability` | 171 × 96 |
| 5 | `fig5_dle` | 171 × 190 |
| S1 | `figS1_charge_compensation` | 171 × 85 |
| S2 | `figS2_sulfate_sensitivity` | 171 × 177 |
| S3 | `figS3_lithium_capacity` | 171 × 93 |

Each stem has `.pdf`, `.svg`, `.png` and `.tif` exports. PDF and SVG retain
vector text and lines, with an embedded raster field for the dense Li/Na
colour map. PNG and LZW-compressed TIFF use 600 dpi. Nimbus Sans fonts are bundled
with their licence. Axis labels, ticks, legends and panel letters use 9 pt.
Multi-panel figures use `(a)`, `(b)`, … labels. The current configuration and
manifest are authoritative for physical dimensions.

To regenerate everything, run `bash run_all.sh` from the repository root.
After numerical results exist, artwork alone can be regenerated with:

```bash
python code/make_figures.py
python code/verify_outputs.py
```

For a separate quick preview:

```bash
python code/make_figures.py --formats png --dpi 180 --output-dir preview
```

Preview settings do not replace the publication-export configuration.
