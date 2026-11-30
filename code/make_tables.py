"""Export numbered manuscript tables and an index of numerical SI sources.

All numerical entries are derived from generated results or the canonical salt
stoichiometry. The Supporting Information index links existing outputs instead
of copying each numerical table into another directory. Run this after the
analysis, sensitivity, identifiability, lithium and operating-condition scripts.
"""
from __future__ import annotations

from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd

from hpm.manning import STOICH

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"
OUT = RESULTS / "tables"

# This registry describes interpretation, not numerical outcomes. Row counts,
# column schemas and content hashes are read from the current generated files.
SOURCE_DESCRIPTIONS = {
    "charge/apparent_charge_sign_sensitivity.csv": (
        "Signs of apparent charge under activity, transfer and uptake perturbations",
        "Prescribed sensitivity ranges; not independent charge measurements or confidence intervals."),
    "charge/benchmark_both_interpretations.csv": (
        "NaCl implementation comparison under both reference-entry interpretations",
        "The decimal alternative is unconfirmed; the two interpretations are not independent observations."),
    "charge/common_charge_pointwise.csv": (
        "Pointwise sorption predictions with common charge inputs",
        "Common charges are constructed from the same ion-balance inputs; this is not independent IEC validation."),
    "charge/common_charge_summary.csv": (
        "Residual summaries for common charge-input scenarios",
        "Descriptive sensitivity to charge provenance; shared measurement information remains."),
    "charge/compensation_profile.csv": (
        "Transfer/activity compensation profiles at representative conditions",
        "Exact-fit parameter combinations are conditional on other inputs and are not confidence contours."),
    "charge/constitutive_pointwise.csv": (
        "Pointwise sensitivity to constitutive and concentration-basis inputs",
        "One-at-a-time prescribed scenarios, not an inferred joint parameter uncertainty."),
    "charge/constitutive_summary.csv": (
        "Residual summaries for constitutive and concentration-basis scenarios",
        "Scenario ranges cannot be interpreted as calibrated confidence bounds."),
    "charge/error_summary.csv": (
        "Weighted and unweighted prediction-error descriptors",
        "Weights use reported co-ion uncertainty conditional on model inputs; they do not include charge-input covariance."),
    "charge/flagship_deterministic.csv": (
        "Deterministic sensitivity of the dilute-NaCl charge discrepancy",
        "Input perturbations are conditional scenarios; charge balance is not an independent chemical charge measurement."),
    "charge/flagship_joint_sensitivity.csv": (
        "Joint uncertainty scenarios for the dilute-NaCl charge discrepancy",
        "Counter-ion and hydration errors and their covariance are assumed scenarios where unavailable."),
    "charge/holdout_predictions.csv": (
        "Pointwise predictions using charges estimated without held conditions",
        "Charge-only holdouts are not a fully independent predictive validation of the constitutive model."),
    "charge/holdout_summary.csv": (
        "Held-salt and held-concentration residual summaries",
        "Training charge estimates still originate in the sorption ion inventory."),
    "charge/pointwise_errors.csv": (
        "Pointwise absolute, fold and logarithmic sorption errors",
        "Conditional prediction errors; analytical sulfate includes free and paired species."),
    "sulfate/constant_association_parameters.csv": (
        "Reservoir association quotients and the constant-association control",
        "Constants are calibrated to reservoir speciation inputs only and remain activity-model dependent."),
    "sulfate/species_model_comparison.csv": (
        "Pointwise separation of external-activity and species-partitioning changes",
        "Calculated membrane species fractions are not independently measured or validated speciation."),
    "sulfate/species_residual_summary.csv": (
        "Sulfate residuals for nested activity and association closures",
        "Lower conditional residuals do not uniquely identify the correct activity or species model."),
    "sulfate/neutral_pair_fits.csv": (
        "Common and membrane-specific neutral-pair transfer fits",
        "Descriptive log-error fits; transfer energies assume unit neutral-pair activity coefficients."),
    "sulfate/neutral_pair_point_constraints.csv": (
        "Pointwise neutral-pair partition constraints",
        "Uptake plus/minus reported standard deviations is propagated with other model inputs fixed; not a joint confidence region."),
    "sulfate/neutral_pair_profile.csv": (
        "Residual profiles over neutral-pair partition coefficients",
        "Descriptive profiles, not profile likelihoods; the association cycle is retained."),
    "sulfate/neutral_pair_sensitivity_pointwise.csv": (
        "Pointwise neutral-pair sensitivity to speciation and free activities",
        "Paired-fraction and activity ranges are prescribed scenarios, not measured errors."),
    "sulfate/neutral_pair_sensitivity_summary.csv": (
        "Residual summaries for neutral-pair sensitivity scenarios",
        "Common perturbations are applied across conditions; fitted parameters are conditional."),
    "sulfate/neutral_pair_independent_scenario_intervals.csv": (
        "Neutral-pair intervals with independently varying condition inputs",
        "Intervals scan stated model-input ranges and uptake plus/minus two SD; they are not probabilistic confidence bounds."),
    "identifiability/identifiability_basis_grid.csv": (
        "Design ranks and informative singular values across salinity bases",
        "Structural results apply to the stated shared response functions and prospective measurement channels."),
    "identifiability/power_robustness.csv": (
        "Prospective power across effect amplitude, onset, covariance and salinity window",
        "Synthetic design probabilities are not evidence that electrostatic variance occurs in the measured membranes."),
    "identifiability/power_basis_robustness.csv": (
        "Prospective power for alternative salinity bases",
        "Effects and covariance are prescribed; the result is conditional on the diagnostic response model."),
    "identifiability/radius_robustness.csv": (
        "Sensitivity of design conditioning and power to illustrative Born radii",
        "Radius perturbations are scenarios, not measured membrane cavity uncertainties."),
    "lithium/reference_curves.csv": (
        "Conditional Li/Na reference exchange curves and asymptotes",
        "The selective capacity is an independent assumption; no lithium data validate these curves."),
    "lithium/li_sensitivity.csv": (
        "Li/Na selectivity over selective weight, free preference and affinity",
        "Reservoir equilibrium illustration; no dynamic flux or finite-feed recovery is inferred."),
    "lithium/li_Gamma_sensitivity.csv": (
        "Li/Na sensitivity to the free-population activity ratio",
        "Activity and transfer factors remain conditional model inputs rather than measured properties."),
    "lithium/capacity_preference_map.csv": (
        "Li/Na selectivity map in independent selective weight and free preference",
        "Hypothetical capacity/preference domain; it is not an attainable-material or process-performance map."),
    "lithium/finite_bath.csv": (
        "Finite-bath lithium and sodium balances for Na-preloaded membranes",
        "Inventories are conserved under prescribed capacity, co-ion uptake and exchange parameters; this is not a transport or cycling model."),
    "lithium/design_example.csv": (
        "Worked binary Li/Na capacity and exchange-affinity design targets",
        "Constructed feed and independent selective-capacity assumptions; reservoir equilibrium targets do not predict recovery or flux. Blank affinity/energy values denote a capacity limit, not zero affinity."),
    "lithium/requirements.csv": (
        "Inverse capacity and affinity requirements for target equilibrium selectivity",
        "Targets depend on specified reservoir composition and independent selective capacity; infeasible targets have no finite solution."),
    "operating_conditions/constructed_brine_composition.csv": (
        "Constructed charge-balanced multicomponent feed inventory",
        "Unmeasured illustrative composition; charge and ionic-strength bookkeeping only, with no membrane or recovery prediction."),
    "operating_conditions/conditional_temperature_feed.csv": (
        "Conditional binary temperature and feed-composition sensitivity",
        "Fixed exchange free energy, selective weight and free preference; xi varies at fixed permittivity and charge spacing only."),
    "operating_conditions/mixed_alkali_activity_ratios.csv": (
        "Reservoir Li/Na activity ratios from published equimolar mixture coefficients",
        "Equimolar LiCl/NaCl at 298.15 K, molal ionic strength; the external ratio alone does not determine membrane preference q."),
}


def stoichiometry_table(partitioning):
    """Use the salt definitions for exactly the systems in the main data."""
    rows = []
    for salt in partitioning.salt.drop_duplicates():
        species = STOICH[salt]
        if species.nu_g * species.z_g != species.nu_c * species.z_c:
            raise ValueError(f"Non-neutral salt stoichiometry: {salt}")
        rows.append(dict(
            salt=salt, Zg=species.z_g, Zc=species.z_c,
            nu_g=species.nu_g, nu_c=species.nu_c,
            DM_minus_Xi_over_xi=species.z_g * species.z_c * (species.nu_g + species.nu_c),
        ))
    return pd.DataFrame(rows)


def nacl_benchmark_table(validation):
    """Expand the one uncertain printed entry without adding an observation.

    Ten unique conditions supply eleven display rows: one unconfirmed decimal
    alternative reuses the same observation_id and is explicitly excluded from
    the unique-observation count. Ratios always use the displayed reference.
    """
    required = {"membrane", "c_ext", "experiment", "published_raw", "published_model",
                "our_model", "charge_input_status", "decimal_hypothesis_used"}
    missing = required.difference(validation.columns)
    if missing:
        raise ValueError(f"Run analysis.py with the current benchmark schema; missing {sorted(missing)}")
    if validation.duplicated(["membrane", "c_ext"]).any():
        raise ValueError("NaCl benchmark conditions must be unique before expanding the decimal hypothesis")
    rows = []
    for row in validation.itertuples():
        changed = not np.isclose(row.published_raw, row.published_model, rtol=1e-13, atol=0.)
        if changed != bool(row.decimal_hypothesis_used):
            raise ValueError("Benchmark decimal-hypothesis flag does not match its reference values")
        observation_id = f"{row.membrane}:NaCl:{row.c_ext:g}M"
        choices = [("as_printed", row.published_raw, True)]
        if changed:
            choices.append(("unconfirmed_decimal_alternative", row.published_model, False))
        for interpretation, reference, count_once in choices:
            ratio = row.our_model / reference
            rows.append(dict(
                observation_id=observation_id,
                membrane=row.membrane,
                c_external_M=row.c_ext,
                observed_chloride_M=row.experiment,
                published_reference_M=reference,
                calculated_chloride_M=row.our_model,
                ratio=ratio,
                relative_difference_pct=100. * (ratio - 1.),
                reference_interpretation=interpretation,
                count_as_unique_observation=count_once,
                decimal_hypothesis_used=not count_once,
                charge_input_status=row.charge_input_status,
                measured_data_source=("Sujanani2021_Nafion; reproduced_in_Sujanani2023_SI_S13"
                                      if row.membrane == "Nafion117" else "Sujanani2023_SI_S14"),
                reference_prediction_source=("Sujanani2023_SI_S13"
                                             if row.membrane == "Nafion117" else "Sujanani2023_SI_S14"),
                limitation=("Unconfirmed alternative for the same observation, not an author-confirmed correction"
                            if not count_once else "Implementation comparison; does not validate sulfate speciation"),
            ))
    result = pd.DataFrame(rows)
    if len(result) != 11 or result.observation_id.nunique() != 10:
        raise ValueError("Expected ten NaCl conditions and one additional decimal-alternative display row")
    if result.count_as_unique_observation.sum() != result.observation_id.nunique():
        raise ValueError("Benchmark alternative was incorrectly counted as another observation")
    return result


def series_residual_table(partitioning, pairing):
    """Means for six five-point series plus the two 30-point RMS descriptors."""
    identity = ["membrane", "salt", "c_ext"]
    if partitioning.duplicated(identity).any() or pairing.duplicated(identity).any():
        raise ValueError("Residual source tables must contain one row per condition")
    merged = partitioning.merge(
        pairing[identity + ["r_paired", "r_published_equal_alpha"]],
        on=identity, how="left", validate="one_to_one",
    )
    rows = []
    for (membrane, salt), group in merged.groupby(["membrane", "salt"], sort=False):
        rows.append(dict(
            membrane=membrane, salt=salt, statistic="mean_log_residual",
            n_observations=len(group),
            ideal=group.r_ideal.mean(), manning_donnan=group.r_manning.mean(),
            conditional_species=group.r_paired.mean(),
            weighted_equal_fraction=group.r_published_equal_alpha.mean(),
            n_association_observations=int(group.r_paired.notna().sum()),
        ))
    rows.append(dict(
        membrane="all", salt="all", statistic="RMS_log_residual",
        n_observations=len(partitioning),
        ideal=np.sqrt(np.mean(partitioning.r_ideal ** 2)),
        manning_donnan=np.sqrt(np.mean(partitioning.r_manning ** 2)),
        conditional_species=np.nan, weighted_equal_fraction=np.nan,
        n_association_observations=0,
    ))
    result = pd.DataFrame(rows)
    if len(rows) != 7 or result.iloc[:-1].n_observations.ne(5).any():
        raise ValueError("Expected six five-point residual series and one all-condition RMS row")
    return result



def lithium_design_table(design):
    """Select the four primary no-co-ion targets without recalculating results.

    The complete source retains the additional co-ion dilution scenarios.
    Unreachable targets retain their missing K_ex and exchange-energy values,
    together with the explicit capacity_limit status.
    """
    required = {
        "Li_mg_L", "Na_mg_L", "molar_mass_Li_g_mol", "molar_mass_Na_g_mol",
        "c_Li_M", "c_Na_M", "y", "temperature_K", "selective_fraction", "w",
        "coion_to_fixed_charge", "q", "Gamma_f", "target_alpha",
        "target_membrane_Li_fraction", "conditional_ceiling", "K_ex",
        "DeltaG_kJ_mol", "finite_exchange_reachable", "status",
    }
    missing = required.difference(design.columns)
    if missing:
        raise ValueError(f"Run ion_specific.py with the worked design example; missing {sorted(missing)}")
    primary = design.loc[np.isclose(design.coion_to_fixed_charge, 0.0)].copy()
    primary = primary.sort_values("target_alpha").reset_index(drop=True)
    if len(primary) != 4 or primary.target_alpha.nunique() != 4:
        raise ValueError("Expected four distinct primary no-co-ion design targets")
    scenario_columns = ["Li_mg_L", "Na_mg_L", "molar_mass_Li_g_mol",
                        "molar_mass_Na_g_mol", "c_Li_M", "c_Na_M", "y",
                        "temperature_K", "selective_fraction", "w", "q", "Gamma_f"]
    if any(primary[column].nunique() != 1 for column in scenario_columns):
        raise ValueError("The primary design targets must share one feed and capacity scenario")
    reachable = primary.finite_exchange_reachable
    if not reachable.isin([True, False]).all():
        raise ValueError("Design reachability must be recorded as a boolean")
    if primary.loc[reachable, ["K_ex", "DeltaG_kJ_mol"]].isna().any().any():
        raise ValueError("Finite reachable targets require affinity and exchange-energy values")
    if primary.loc[~reachable, ["K_ex", "DeltaG_kJ_mol"]].notna().any().any():
        raise ValueError("Unreachable targets must not be assigned finite affinity or energy")
    if not primary.loc[~reachable, "status"].eq("capacity_limit").all():
        raise ValueError("Unreachable targets must explicitly identify the capacity limit")
    return primary


def source_entry(path, title, limitations, *, table_number=None, inputs=None):
    """Read metadata from an existing numerical table without copying its data."""
    path = Path(path)
    if not path.is_file():
        raise FileNotFoundError(f"Required numerical source is absent: {path.relative_to(ROOT)}")
    data = pd.read_csv(path)
    entry = dict(
        path=path.relative_to(ROOT).as_posix(), title=title,
        limitations=limitations, rows=len(data), columns=list(data.columns),
        sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
    )
    if table_number is not None:
        entry["manuscript_table"] = table_number
    if inputs is not None:
        entry["inputs"] = inputs
    return entry


def numerical_index():
    """Link every generated numerical SI source using its current schema."""
    entries = [source_entry(RESULTS / relative, title, limits)
               for relative, (title, limits) in SOURCE_DESCRIPTIONS.items()]
    directories = {Path(name).parts[0] for name in SOURCE_DESCRIPTIONS}
    actual = {p.relative_to(RESULTS).as_posix()
              for directory in directories for p in (RESULTS / directory).glob("*.csv")}
    unknown = actual.difference(SOURCE_DESCRIPTIONS)
    if unknown:
        raise ValueError(f"Add descriptions for unindexed numerical SI tables: {sorted(unknown)}")
    return entries


def write_readme(manuscript, supporting):
    lines = [
        "# Numerical tables", "",
        "Generated by `python code/make_tables.py`. Numerical values are read from the current",
        "analysis outputs; the index links SI sources without making duplicate copies.", "",
        "`numerical_sources.json` records source paths, column names, row counts, content hashes,",
        "and interpretation limits. Paths in that JSON are relative to the repository root.", "",
        "## Principal comparison tables", "",
        "| Table | Numerical file | Contents |", "| --- | --- | --- |",
    ]
    for entry in manuscript:
        filename = Path(entry["path"]).name
        lines.append(f"| {entry['manuscript_table']} | [{filename}]({filename}) | {entry['title']} |")
    lines.extend([
        "", "Table 2 has eleven display rows for ten unique observations. The unconfirmed decimal",
        "alternative shares its observation identifier with the printed entry and has",
        "`count_as_unique_observation=false`. It must not be counted as an extra measurement.", "",
        "Table 3 distinguishes six series means from the final 30-point RMS row using `statistic`.",
        "Blank association entries mean that the model or the all-30 summary is not applicable.", "",
        "Table 4 copies the four no-co-ion targets from the worked binary design example.",
        "It retains the feed, capacity and activity assumptions beside each target. Missing exchange",
        "constants and energies with `status=capacity_limit` denote an unreachable target, not zero affinity.", "",
        "## Additional numerical sources", "",
        "These files contain conditional calculations and prescribed sensitivity scenarios.",
        "The limitations below remain part of their interpretation.", "",
        "| Source | Contents | Interpretation limit |", "| --- | --- | --- |",
    ])
    for entry in supporting:
        relative = Path(entry["path"]).relative_to("results").as_posix()
        lines.append(f"| [{relative}](../{relative}) | {entry['title']} | {entry['limitations']} |")
    (OUT / "README.md").write_text("\n".join(lines) + "\n")


def main():
    """Generate numbered tables and their source index; no work runs on import."""
    partitioning = pd.read_csv(RESULTS / "partitioning.csv")
    validation = pd.read_csv(RESULTS / "validation.csv")
    pairing = pd.read_csv(RESULTS / "ion_pairing.csv")
    design = pd.read_csv(RESULTS / "lithium" / "design_example.csv")
    supporting = numerical_index()
    tables = {
        "table1_stoichiometry.csv": stoichiometry_table(partitioning),
        "table2_nacl_benchmark.csv": nacl_benchmark_table(validation),
        "table3_series_residuals.csv": series_residual_table(partitioning, pairing),
        "table4_lithium_design.csv": lithium_design_table(design),
    }
    OUT.mkdir(parents=True, exist_ok=True)
    for name, frame in tables.items():
        frame.to_csv(OUT / name, index=False)
    descriptions = [
        ("table1_stoichiometry.csv", "Salt stoichiometry and Manning denominator coefficients",
         "Fully dissociated reference salts; association is treated separately.",
         ["code/hpm/manning.py", "results/partitioning.csv"]),
        ("table2_nacl_benchmark.csv", "NaCl benchmark with printed and unconfirmed decimal alternatives",
         "Eleven display rows represent ten unique observations; this is an implementation check.",
         ["results/validation.csv"]),
        ("table3_series_residuals.csv", "Series-mean and overall RMS natural-log uptake residuals",
         "Unweighted descriptive errors conditional on shared charge inputs; association is evaluated only for sulfate.",
         ["results/partitioning.csv", "results/ion_pairing.csv"]),
        ("table4_lithium_design.csv", "Worked binary Li/Na targets at negligible co-ion uptake",
         "Conditional reservoir calculation for the stated feed, selective capacity and activity factors; capacity-limited targets have no finite exchange solution.",
         ["results/lithium/design_example.csv"]),
    ]
    manuscript = [source_entry(OUT / name, title, limits, table_number=index, inputs=inputs)
                  for index, (name, title, limits, inputs) in enumerate(descriptions, start=1)]
    index = dict(
        generation="python code/make_tables.py",
        path_basis="repository_root", manuscript_tables=manuscript,
        supporting_information_sources=supporting,
        note="SI entries link existing numerical outputs; statistical uncertainty is not implied by scenario ranges.",
    )
    (OUT / "numerical_sources.json").write_text(json.dumps(index, indent=2) + "\n")
    write_readme(manuscript, supporting)
    print(f"Exported {len(tables)} comparison tables and indexed {len(supporting)} SI numerical sources in {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
