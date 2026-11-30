# Input data and provenance

Original tabulated inputs are retained separately from calculated results.
Comments beginning with `#` document source details inside the CSV files.

| File | Contents |
| --- | --- |
| `sorption_published.csv` | 30 sorption observations, charge-balance inputs and reported co-ion standard deviations |
| `solution_properties.csv` | Solution densities and conductivity-derived sulfate association fractions at 298.15 K |
| `published_model_output.csv` | Source NaCl predictions and observations used for the implementation comparison |
| `mixed_alkali_activities.csv` | Published equimolar LiCl/NaCl mean activity coefficients and their source metadata |

## Sorption observations

The chloride data are from Sujanani et al., *Journal of Membrane Science*
**638** (2021), 119687,
[DOI 10.1016/j.memsci.2021.119687](https://doi.org/10.1016/j.memsci.2021.119687).
The sulfate data are from Sujanani et al., *Journal of Physical Chemistry B*
**127** (2023), 1842–1855, SI Tables S3, S4, S7 and S8,
[DOI 10.1021/acs.jpcb.2c07900](https://doi.org/10.1021/acs.jpcb.2c07900).
Values are transcribed from tables; no measured values are digitized from plots.

Each of the six series contains external formula-salt concentrations 0.01,
0.03, 0.10, 0.30 and 1.00 mol/L. The series are Nafion 117/NaCl,
Nafion 117/MgCl₂, Nafion 117/Na₂SO₄, CR-61/Na₂SO₄, Nafion 117/MgSO₄ and
CR-61/MgSO₄.

| Column | Meaning |
| --- | --- |
| `membrane` | Membrane identity |
| `salt_system` | Analytical salt formula |
| `c_external_M` | External analytical formula-salt concentration, mol/L solution |
| `C_fixed_M` | Charge-balance magnitude, mol of elementary charges/L sorbed water |
| `c_coion_M` | Chloride or analytical total sulfate, mol/L sorbed water |
| `c_coion_sd` | Reported co-ion standard deviation on the same basis |
| `coion` | Analytical co-ion identity |
| `z_coion` | Positive co-ion charge magnitude in the fully dissociated reference |
| `source` | Source publication attribution |

Sulfate totals include free sulfate and pairs. `C_fixed_M` is reconstructed
from source ion inventories; it is not an independent chemical charge
measurement. Published co-ion standard deviations are retained, but complete
counter-ion/hydration uncertainties and their covariance are not present.
Assumed uncertainty scenarios must not be represented as reported experimental
confidence intervals.

## External solution properties

NaCl/sulfate densities and sulfate paired fractions are transcribed from
Sujanani et al. (2023), SI Table S2. The paired fractions are inferred from
conductivity with mobility assumptions, rather than measured species counts.
The code interpolates linearly in formula-salt concentration and rejects
requests outside the tabulated interval.

MgCl₂ densities are approximate values calculated with constant apparent molar
volume 19.77 mL/mol, using the pure-salt anchor at 298.15 K, 0.1 MPa and
1.0003 mol/kg from Zezin et al. (2014), SI Table 1S,
[DOI 10.1021/je500371u](https://doi.org/10.1021/je500371u).
They are not density measurements at every listed concentration.

The constant-association parameters exported to `results/sulfate/` are
calculated from the reservoir association/activity inputs. They do not add
independent experimental association constants to this directory.

## Published NaCl model comparison

Source-model predictions are from Sujanani et al. (2023), SI Tables S13/S14.
CR-61 NaCl is an additional implementation check and does not enter the primary
30-point sorption comparison. Its approximate charge input is 3 mol/L,
associated with the separate CR-61 characterization of Galizia et al. (2017),
[DOI 10.1016/j.memsci.2017.04.007](https://doi.org/10.1016/j.memsci.2017.04.007).

At external 0.1 M for CR-61, the source table prints 0.092 mol/L. The input
column `C_mobile_manning_published` retains that printed value; the separate
column `C_mobile_manning_decimal_hypothesis` records 0.0092 mol/L only for
that condition. Both alternatives are exported in
`results/charge/benchmark_both_interpretations.csv` and
`results/tables/table2_nacl_benchmark.csv`. The smaller value is not an author-confirmed
correction. These model-to-model checks do not validate sulfate species
populations or lithium selectivity.

## Additional reference data and conditional outputs

Published mixed LiCl/NaCl mean activity coefficients are attributed to
El Guendouzi et al., *Calphad* **28** (2004), 97–103,
[DOI 10.1016/j.calphad.2004.05.004](https://doi.org/10.1016/j.calphad.2004.05.004).
These rounded mean coefficients are published Pitzer calculations at 298.15 K
and an equimolar mixture, not direct single-ion measurements. Their use concerns
the external mixture activity ratio. It does not supply a membrane transfer
factor or lithium exchange capacity. The calculated ratios are exported to
`results/operating_conditions/mixed_alkali_activity_ratios.csv`.

There are no empirical lithium sorption measurements in this dataset.
Li/Na maps, temperature/feed examples and finite-bath inventories are
conditional calculations. The constructed brine exported to
`results/operating_conditions/constructed_brine_composition.csv` is an
unmeasured, explicitly prescribed feed; its charge balance and ionic strength
are bookkeeping outputs, not membrane predictions. Identifiability power panels use simulated
observations. These outputs reside in `results/`; the exact plotted values
are copied or derived into `figures/source_data/`, with input hashes recorded
in its manifest. Full citation metadata is in `docs/references.bib`.

The separate binary design scenario in `results/lithium/design_example.csv`
prescribes elemental Li at 100 mg/L and Na at 50,000 mg/L, independent
selective fraction `s = 0.1`, `q = Gamma_f = 1` and 298.15 K. These are
constructed inputs, not a measured natural-brine composition or fitted
membrane properties. The molar masses used for conversion are exported with
the results. Target-selectivity inversions and assumed co-ion dilution of the
selective population are calculated outputs; `results/tables/table4_lithium_design.csv`
contains the zero-co-ion subset. Neither this scenario nor the qualitative
cascade literature adds empirical lithium data to the sorption dataset.
