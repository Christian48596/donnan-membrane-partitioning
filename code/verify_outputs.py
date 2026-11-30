"""Verify measured inputs, conditional calculations and all publication exports.

These checks establish reproducibility of the stated equations and assumptions.
They do not validate membrane constitutive parameters or lithium performance.
"""
from pathlib import Path
import hashlib
import json

import numpy as np
import pandas as pd
from PIL import Image

from hpm.association import (external_species, truesdell_jones, paired_partition)
from hpm.properties import solution_property

ROOT = Path(__file__).resolve().parents[1]
IDENTITY = ["membrane", "salt", "c_ext"]
FIGURE_STEMS = {
    "fig1_screening_regimes", "fig2_coion_sorption", "fig3_residuals",
    "fig4_identifiability", "fig5_dle", "figS1_charge_compensation",
    "figS2_sulfate_sensitivity", "figS3_lithium_capacity",
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def csv(relative):
    return pd.read_csv(ROOT / relative)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_primary_data():
    measured = pd.read_csv(ROOT / "data/sorption_published.csv", comment="#")
    predictions = csv("results/partitioning.csv")
    require(len(measured) == len(predictions) == 30, "Expected 30 measured conditions")
    reference = measured.rename(columns={"salt_system": "salt", "c_external_M": "c_ext"})
    joined = predictions.merge(reference, on=IDENTITY, validate="one_to_one")
    require(len(joined) == 30, "A predicted condition is absent from the source data")
    np.testing.assert_allclose(joined.co_obs, joined.c_coion_M, rtol=0, atol=1e-15)
    np.testing.assert_allclose(joined.C_fixed, joined.C_fixed_M, rtol=0, atol=1e-14)
    np.testing.assert_allclose(joined.co_sd, joined.c_coion_sd, rtol=0, atol=1e-15)
    require((predictions.groupby(["membrane", "salt"]).size() == 5).all(),
            "Every measured series must contain five conditions")
    for model in ("ideal", "manning"):
        np.testing.assert_allclose(predictions[f"r_{model}"],
            np.log(predictions.co_obs / predictions[f"co_{model}"]), atol=1e-12)
    values = json.loads((ROOT / "results/metrics.json").read_text())
    expected = json.loads((ROOT / "tests/reference_metrics.json").read_text())
    for key in ("n_measurements", "rms_log_ideal", "rms_log_manning",
                "largest_ideal_underprediction", "mobile_I_min_M", "mobile_I_max_M",
                "mobile_I_association_bound_min_M", "crossover_M"):
        np.testing.assert_allclose(values[key], expected[key], rtol=1e-7, atol=1e-10,
                                   err_msg=f"Numerical regression: {key}")
    pairs = csv("results/ion_pairing.csv")
    require(len(pairs) == 20, "Expected 20 sulfate species calculations")
    require(pairs.charge_error_M.abs().max() < 1e-9, "Species charge balance failed")
    require(pairs.cycle_error.abs().max() < 1e-9, "Species association cycle failed")
    require(values["max_charge_error_M"] < 1e-9, "Reported charge error exceeds tolerance")
    require(values["max_association_cycle_relative_error"] < 1e-9,
            "Reported association-cycle error exceeds tolerance")
    np.testing.assert_allclose(values["rms_log_manning"],
                               np.sqrt(np.mean(predictions.r_manning**2)))
    return predictions


def check_design():
    grid = csv("results/identifiability/identifiability_basis_grid.csv")
    powers = csv("results/identifiability/power_robustness.csv")
    summary = json.loads((ROOT / "results/identifiability/summary.json").read_text())
    coions = grid.loc[~grid.both_signs]
    both = grid.loc[grid.both_signs]
    require(len(coions) > 0 and len(both) > 0, "Missing co-ion or both-sign design panels")
    require((coions.variance_rank_gain == 0).all(),
            "A co-ion-only panel unexpectedly identifies the variance term")
    require((both.variance_rank_gain > 0).all(), "Both-sign panel loses variance rank")
    require((both.smin_informative > 0).all(), "Both-sign informative singular value vanished")
    primary = powers.loc[(powers.scenario == "primary") & (powers.amplitude == 1.)
                         & (powers.onset_M == 1.) & (powers.rho == 0.)
                         & (powers.Imax_M == 3.)]
    require(len(primary) == 1, "Expected one central 3 M prospective design")
    p = primary.iloc[0]
    require(p.trials == 3000 and summary["random_seed"] == 0,
            "Central power regression requires its stated trial count and seed")
    np.testing.assert_allclose(p.power, .484, rtol=0, atol=1/3000 + 1e-12,
                               err_msg="Central prospective-power regression")
    np.testing.assert_allclose(powers.power, powers.rejections / powers.trials,
                               rtol=0, atol=1e-14)
    require(((powers.wilson_low <= powers.power) &
             (powers.power <= powers.wilson_high)).all(), "Invalid Monte Carlo interval")
    np.testing.assert_allclose(summary["primary_power"], p.power, rtol=0, atol=1e-14)
    np.testing.assert_allclose(summary["primary_power_wilson95"],
                               [p.wilson_low, p.wilson_high], rtol=0, atol=1e-12)
    return {"status": "passed for the specified synthetic design",
            "coion_only_variance_rank_gain": 0,
            "central_power": float(p.power), "central_trials": int(p.trials),
            "central_Imax_M": float(p.Imax_M), "seed": int(summary["random_seed"])}


def check_lithium():
    curves = csv("results/lithium/reference_curves.csv")
    sensitivity = csv("results/lithium/li_sensitivity.csv")
    finite = csv("results/lithium/finite_bath.csv")
    # Selective capacity is supplied as s; its weight is diluted by co-ion uptake.
    np.testing.assert_allclose(curves.w,
        curves.selective_fraction / (1 + curves.coion_to_fixed_charge), atol=1e-14)
    f = curves.q * curves.y / (1 - curves.y + curves.q * curves.y)
    affinity = curves.K_ex * curves.Gamma_f * curves.q
    require('alpha_selective' in curves.columns,
            'Missing selective-population reference in lithium curves')
    np.testing.assert_allclose(curves.alpha_selective, affinity, rtol=1e-13)
    x = affinity * curves.y / (1 - curves.y + affinity * curves.y)
    total = (1-curves.w)*f + curves.w*x
    np.testing.assert_allclose(curves.alpha,
        total/(1-total)*(1-curves.y)/curves.y, rtol=1e-11, atol=1e-12)
    zero_capacity = sensitivity.loc[sensitivity.w == 0]
    require(len(zero_capacity) > 0, "Missing zero-selective-capacity limit")
    np.testing.assert_allclose(zero_capacity.alpha, zero_capacity.q, atol=1e-13)
    # Reconstruct both conserved inventories from the finite-contact output.
    # These benchmark contacts prescribe zero membrane co-ion uptake and start
    # with sodium-loaded membranes; the preload must be counted in total Na.
    require(len(finite) == 9, "Expected nine finite-bath benchmark contacts")
    bath_initial_mmol = 1000 * finite.bath_L * finite.bath_cation_M
    membrane_initial_mmol = 1000 * finite.membrane_water_L * finite.CA_M
    li_initial = bath_initial_mmol * finite.y_initial
    na_initial = bath_initial_mmol * (1-finite.y_initial) + membrane_initial_mmol
    li_error = (finite.Li_membrane_mmol + finite.Li_bath_mmol - li_initial) / 1000
    na_error = (finite.Na_membrane_mmol + finite.Na_bath_mmol - na_initial) / 1000
    require(max(li_error.abs().max(), na_error.abs().max()) < 1e-11,
            "Finite-bath elemental inventory does not close")
    np.testing.assert_allclose(finite.Li_initial_mmol, li_initial, atol=1e-12)
    np.testing.assert_allclose(finite.Li_membrane_mmol + finite.Na_membrane_mmol,
                               membrane_initial_mmol, atol=1e-10)
    np.testing.assert_allclose(finite.recovery, finite.Li_membrane_mmol/li_initial,
                               atol=1e-12)
    require(finite.recovery.between(0, 1).all(), "Recovery lies outside conserved inventory")
    require(finite.y_equilibrium.between(0, 1, inclusive="neither").all(),
            "Invalid final bath composition")
    np.testing.assert_allclose(finite.y_equilibrium,
        finite.Li_bath_mmol/(finite.Li_bath_mmol+finite.Na_bath_mmol), atol=1e-12)
    design = csv('results/lithium/design_example.csv')
    expected_cases = {(co, target) for co in (0., .5, 1.) for target in (2., 5., 10., 20.)}
    require(len(design) == 12 and set(zip(design.coion_to_fixed_charge,design.target_alpha)) == expected_cases,
            'Missing or duplicate constructed-reservoir target cases')
    for name, value in [('Li_mg_L',100.),('Na_mg_L',50000.),
                        ('molar_mass_Li_g_mol',6.94),('molar_mass_Na_g_mol',22.98976928),
                        ('temperature_K',298.15),('selective_fraction',.1),
                        ('q',1.),('Gamma_f',1.)]:
        np.testing.assert_allclose(design[name],value,rtol=0,atol=1e-14,err_msg=name)
    c_li = design.Li_mg_L*1e-3/design.molar_mass_Li_g_mol
    c_na = design.Na_mg_L*1e-3/design.molar_mass_Na_g_mol
    y = c_li/(c_li+c_na)
    w = design.selective_fraction/(1+design.coion_to_fixed_charge)
    np.testing.assert_allclose(design.c_Li_M,c_li,rtol=1e-13)
    np.testing.assert_allclose(design.c_Na_M,c_na,rtol=1e-13)
    np.testing.assert_allclose(design.y,y,rtol=1e-13)
    np.testing.assert_allclose(design.w,w,rtol=1e-13)
    np.testing.assert_allclose(design.conditional_ceiling,1+w/((1-w)*y),rtol=1e-13)
    target_fraction = design.target_alpha*y/(1-y+design.target_alpha*y)
    np.testing.assert_allclose(design.target_membrane_Li_fraction,target_fraction,rtol=1e-13)
    denominator = w-(design.target_alpha-1)*(1-w)*y
    reachable = denominator>0
    require((design.finite_exchange_reachable == reachable).all(),
            'Constructed-reservoir reachability violates the capacity limit')
    require((design.loc[reachable,'status'] == 'finite_exchange').all()
            and (design.loc[~reachable,'status'] == 'capacity_limit').all(),
            'Constructed-reservoir target statuses are inconsistent')
    require(design.loc[~reachable,['K_ex','DeltaG_kJ_mol']].isna().all().all(),
            'Unattainable targets must have undefined affinity and energy')
    # Independent closed-form inversion for the explicitly unit-q/Gamma case.
    K = 1+(design.loc[reachable,'target_alpha']-1)/denominator[reachable]
    np.testing.assert_allclose(design.loc[reachable,'K_ex'],K,rtol=1e-12)
    np.testing.assert_allclose(design.loc[reachable,'DeltaG_kJ_mol'],
        -.00831446261815324*design.loc[reachable,'temperature_K']*np.log(K),rtol=1e-12)
    x = K*y[reachable]/(1-y[reachable]+K*y[reachable])
    np.testing.assert_allclose((1-w[reachable])*y[reachable]+w[reachable]*x,
                               target_fraction[reachable],rtol=1e-12)
    central = design.loc[(design.coion_to_fixed_charge==0)&(design.target_alpha==10)].iloc[0]
    diluted = design.loc[(design.coion_to_fixed_charge==.5)&(design.target_alpha==10)].iloc[0]
    np.testing.assert_allclose([central.K_ex,central.DeltaG_kJ_mol],
                               [193.76767304795064,-13.055823531567258],rtol=1e-12)
    np.testing.assert_allclose([diluted.K_ex,diluted.DeltaG_kJ_mol],
                               [791.827356632008,-16.545410449751838],rtol=1e-12)
    return {"capacity_weight_and_zero_capacity_limit": "passed",
            "selective_population_reference": "alpha_selective=K_ex*q*Gamma_f checked",
            "constructed_reservoir_targets": len(design),
            "constructed_reservoir_finite_targets": int(reachable.sum()),
            "constructed_reservoir_mass_conversion_and_inverse": "passed",
            "finite_bath_contacts": len(finite),
            "largest_recomputed_element_error_mol": float(max(li_error.abs().max(), na_error.abs().max())),
            "inventory_includes_initial_membrane_sodium": True,
            "scope": "conditional equilibrium contacts; no transport or elution validation"}


def check_sulfate():
    constants = csv("results/sulfate/constant_association_parameters.csv")
    comparison = csv("results/sulfate/species_model_comparison.csv")
    scenarios = csv("results/sulfate/neutral_pair_sensitivity_pointwise.csv")
    maxima = []
    ka_values = {}
    for salt, group in constants.groupby("salt", sort=False):
        require(len(group) == 5, "Expected five reservoir states per sulfate chemistry")
        cation, pair = ("Na+", "NaSO4-") if salt == "Na2SO4" else ("Mg2+", "MgSO4")
        reservoir_K = []
        for r in group.itertuples():
            alpha = solution_property(salt, r.C_external_M, "association_fraction")
            cs = external_species(salt, r.C_external_M, alpha)
            gs = truesdell_jones(cs)
            # c_standard=1 mol/L; no membrane content or hydrated charge enters.
            ka = gs[pair]*cs[pair] / (gs[cation]*cs[cation]*gs["SO4-2"]*cs["SO4-2"])
            reservoir_K.append(ka)
            np.testing.assert_allclose(r.alpha_input, alpha, atol=1e-14)
            np.testing.assert_allclose(r.K_eff, ka, rtol=1e-12)
        constant = float(np.exp(np.mean(np.log(reservoir_K))))
        np.testing.assert_allclose(group.Ka_constant, constant, rtol=1e-12)
        ka_values[salt] = constant
    require(len(comparison) == 20, "Expected 20 constant-association membrane predictions")
    measured = pd.read_csv(ROOT / "data/sorption_published.csv", comment="#")
    for r in comparison.itertuples():
        source = measured.loc[(measured.membrane == r.membrane) &
            (measured.salt_system == r.salt) & (measured.c_external_M == r.C_external_M)]
        require(len(source) == 1, "Unmatched sulfate prediction")
        charge = float(source.iloc[0].C_fixed_M)
        xi = {"Nafion117": 3.1, "CR-61": 1.83}[r.membrane]
        state = paired_partition(r.salt, r.C_external_M, charge, xi,
                                 K_a=ka_values[r.salt])
        np.testing.assert_allclose(r.constant_K_species, state["total"], rtol=1e-10)
        np.testing.assert_allclose(state["K_a_solution"], ka_values[r.salt], rtol=1e-9)
        np.testing.assert_allclose(state["K_a_membrane"], state["K_a_solution"], rtol=1e-9)
        maxima.append(abs(state["cycle_error"]))
    require(comparison.cycle_error_constant.abs().max() < 1e-9,
            "Constant-K association cycle failed")
    require(scenarios.cycle_error.abs().max() < 1e-9,
            "Non-unit neutral-pair-transfer association cycle failed")
    return {"constant_association_fit": "reconstructed from reservoir speciation only",
            "Ka_dimensionless": ka_values, "membrane_predictions_checked": len(comparison),
            "largest_constant_cycle_relative_error": float(max(maxima)),
            "largest_neutral_transfer_cycle_relative_error": float(scenarios.cycle_error.abs().max()),
            "scope": "thermodynamic consistency of conditional closures, not species validation"}


def check_benchmark():
    table = csv("results/charge/benchmark_both_interpretations.csv")
    require(len(table) == 10, "Expected ten separate NaCl implementation comparisons")
    source = pd.read_csv(ROOT / "data/published_model_output.csv", comment="#").rename(
        columns={"c_external_M": "c_ext"})
    joined = table.merge(source, on=["membrane", "c_ext"], validate="one_to_one")
    require(len(joined) == 10, "Unmatched published benchmark rows")
    np.testing.assert_allclose(joined.published_raw, joined.C_mobile_manning_published,
                               rtol=0, atol=1e-15)
    adopted = joined.C_mobile_manning_decimal_hypothesis.fillna(joined.C_mobile_manning_published)
    np.testing.assert_allclose(joined.published_model, adopted, rtol=0, atol=1e-15)
    np.testing.assert_allclose(table.ratio_to_printed, table.our_model/table.published_raw,
                               atol=1e-13)
    np.testing.assert_allclose(table.ratio, table.our_model/table.published_model, atol=1e-13)
    disputed = table.loc[(table.membrane == "CR-61") & (table.c_ext == .1)]
    require(len(disputed) == 1, "Missing disputed CR-61 benchmark condition")
    p = disputed.iloc[0]
    np.testing.assert_allclose([p.published_raw, p.published_model], [.092, .0092], atol=1e-15)
    np.testing.assert_allclose(p.ratio, 10*p.ratio_to_printed, atol=1e-13)
    return {"both_source_interpretations_retained": True,
            "CR61_0p1M_ratio_to_printed": float(p.ratio_to_printed),
            "CR61_0p1M_ratio_to_decimal_hypothesis": float(p.ratio),
            "source_correction_confirmed": False}


def check_numerical_tables():
    manifest = json.loads((ROOT / "results/tables/numerical_sources.json").read_text())
    require(manifest["path_basis"] == "repository_root", "Unrecognised numerical table path basis")
    main_tables = manifest["manuscript_tables"]
    supporting = manifest["supporting_information_sources"]
    require({entry["manuscript_table"] for entry in main_tables} == {1, 2, 3, 4}
            and len(main_tables) == 4, "Expected four manuscript tables")
    entries = main_tables + supporting
    require(len({entry["path"] for entry in entries}) == len(entries),
            "Duplicate entries in numerical source manifest")
    for entry in entries:
        path = ROOT / entry["path"]
        table = pd.read_csv(path)
        require(len(table) == entry["rows"], f"Changed numerical table rows: {entry['path']}")
        require(list(table.columns) == entry["columns"],
                f"Changed numerical table schema: {entry['path']}")
        require(digest(path) == entry["sha256"], f"Changed numerical table content: {entry['path']}")
    benchmark = csv("results/tables/table2_nacl_benchmark.csv")
    require(len(benchmark) == 11 and benchmark.observation_id.nunique() == 10,
            "Table 2 must display eleven rows for ten unique observations")
    unique = benchmark.loc[benchmark.count_as_unique_observation]
    require(len(unique) == 10 and unique.observation_id.nunique() == 10,
            "Table 2 incorrectly counts the decimal alternative as another observation")
    require(benchmark.decimal_hypothesis_used.sum() == 1,
            "Table 2 must identify exactly one unconfirmed decimal alternative")
    duplicate = benchmark.loc[benchmark.observation_id.duplicated(keep=False)]
    require(len(duplicate) == 2 and duplicate.observed_chloride_M.nunique() == 1
            and duplicate.calculated_chloride_M.nunique() == 1,
            "The two benchmark interpretations must share one observation and calculation")
    np.testing.assert_allclose(benchmark.ratio,
        benchmark.calculated_chloride_M/benchmark.published_reference_M, rtol=1e-12)
    design = csv('results/lithium/design_example.csv')
    design_primary = design.loc[design.coion_to_fixed_charge==0].reset_index(drop=True)
    table4 = csv('results/tables/table4_lithium_design.csv')
    pd.testing.assert_frame_equal(table4,design_primary,check_exact=False,
                                  rtol=1e-12,atol=1e-14)
    return {"manuscript_tables": len(main_tables), "supporting_numerical_sources": len(supporting),
            "hashes_schemas_and_row_counts": "passed", "table2_display_rows": 11,
            "table2_unique_observations": 10,
            "table4_constructed_targets": len(table4)}


def check_operating_conditions():
    activities = csv("results/operating_conditions/mixed_alkali_activity_ratios.csv")
    source = pd.read_csv(ROOT / "data/mixed_alkali_activities.csv", comment="#")
    joined = activities.merge(source, on="I_molal", suffixes=("_output", "_source"),
                               validate="one_to_one")
    require(len(joined) == len(source) == 4, "Missing mixed-alkali source rows")
    for coefficient in ("gamma_NaCl", "gamma_LiCl"):
        np.testing.assert_allclose(joined[coefficient+"_output"],
                                   joined[coefficient+"_source"], rtol=0, atol=1e-15)
    np.testing.assert_allclose(activities.gamma_Li_over_Na,
                               (activities.gamma_LiCl/activities.gamma_NaCl)**2,
                               rtol=1e-13)
    brine = csv("results/operating_conditions/constructed_brine_composition.csv")
    charge = brine.charge_number*brine.concentration_M
    ionic_strength = .5*brine.charge_number**2*brine.concentration_M
    np.testing.assert_allclose(brine.charge_contribution_M, charge, atol=1e-14)
    np.testing.assert_allclose(brine.ionic_strength_contribution_M, ionic_strength, atol=1e-14)
    np.testing.assert_allclose(charge.sum(), 0., rtol=0, atol=1e-12)
    np.testing.assert_allclose(ionic_strength.sum(), 1.19, rtol=0, atol=1e-12)
    temperature = csv("results/operating_conditions/conditional_temperature_feed.csv")
    require(len(temperature) == 9, "Missing binary temperature/feed scenarios")
    np.testing.assert_allclose(temperature.w, .1, rtol=0, atol=1e-15)
    np.testing.assert_allclose(temperature.Kex, np.exp(-temperature.DeltaG_over_RT), rtol=1e-12)
    np.testing.assert_allclose(temperature.x_selective,
        temperature.Kex*temperature.y/(1-temperature.y+temperature.Kex*temperature.y), rtol=1e-12)
    return {"mixed_activity_input_rows_preserved": len(source),
            "single_ion_ratio_from_squared_mean_salt_ratio": "passed",
            "constructed_feed_charge_residual_M": float(charge.sum()),
            "constructed_feed_stoichiometric_I_M": float(ionic_strength.sum()),
            "temperature_selective_weight": .1,
            "scope": "input and equation integrity; binary examples are separate from the constructed brine"}


def check_figures(predictions):
    manifest = json.loads((ROOT / "figures/manifest.json").read_text())
    source_manifest = json.loads((ROOT / "figures/source_data/manifest.json").read_text())
    generators = manifest["generator_sha256"]
    required_generators = {"code/make_figures.py", "code/figure_data.py", "code/figstyle.py",
                           "config/figure_style.json", "config/figure_captions.json"}
    require(required_generators <= set(generators), "Incomplete figure-generator provenance")
    for name, sha in generators.items():
        require(digest(ROOT/name) == sha, f"Figure generator changed after export: {name}")
    require(manifest["figure_data"] == source_manifest, "Figure manifests disagree")
    require({f["stem"] for f in manifest["figures"]} == FIGURE_STEMS
            and len(manifest["figures"]) == 8, "Expected five main and three supplementary figures")
    for name, sha in source_manifest["input_sha256"].items():
        require(digest(ROOT/name) == sha, f"Stale figure input: {name}")
    source_tables = {entry["file"] for entry in source_manifest["tables"]}
    require(set(source_manifest["figure_tables"]) == FIGURE_STEMS,
            "Every figure must have its source-table mapping")
    for stem, sources in source_manifest["figure_tables"].items():
        require(bool(sources) and set(sources) <= source_tables, f"Missing source table for {stem}")
    for entry in source_manifest["tables"]:
        path = ROOT / "figures/source_data" / entry["file"]
        table = pd.read_csv(path)
        require(len(table) == entry["rows"], f"Changed figure-data row count: {entry['file']}")
        require(list(table.columns) == entry["columns"], f"Changed figure-data schema: {entry['file']}")
        require(digest(path) == entry["sha256"], f"Changed figure-data content: {entry['file']}")
    plotdata = csv("figures/source_data/fig2_sorption.csv")
    source_join = plotdata.merge(predictions, on=IDENTITY, suffixes=("_plot", "_result"),
                                 validate="one_to_one")
    require(len(source_join) == 30, "Incomplete measured figure source")
    np.testing.assert_allclose(source_join.co_obs_plot, source_join.co_obs_result,
                               rtol=0, atol=1e-15)
    require(plotdata.measurement_reference.notna().all(), "Unattributed measurement series")
    means = csv("figures/source_data/fig3_series_means.csv")
    for _, r in means.iterrows():
        group = plotdata.loc[(plotdata.membrane == r.membrane) & (plotdata.salt == r.salt)]
        for prefix, residual in (("manning", "r_manning"), ("conditional", "r_paired"),
                                 ("published", "r_published_equal_alpha")):
            np.testing.assert_allclose([r[prefix+"_mean"], r[prefix+"_min"], r[prefix+"_max"]],
                [group[residual].mean(), group[residual].min(), group[residual].max()], equal_nan=True)
    exchange_plot = csv('figures/source_data/fig5_exchange_curves.csv')
    exchange_result = csv('results/lithium/reference_curves.csv')
    keys = ['y','coion_to_fixed_charge','K_ex']
    fields = keys+['selective_fraction','w','q','Gamma_f','alpha','alpha_asymptote','alpha_selective']
    require(set(fields)<=set(exchange_plot.columns),
            'Figure 5 source omits the selective-population reference or its assumptions')
    require(len(exchange_plot)==len(exchange_result),
            'Figure 5 exchange source has missing or duplicated curves')
    np.testing.assert_allclose(exchange_plot.sort_values(keys)[fields],
                               exchange_result.sort_values(keys)[fields],rtol=1e-12,atol=1e-14)
    np.testing.assert_allclose(exchange_plot.alpha_selective,
                               exchange_plot.K_ex*exchange_plot.q*exchange_plot.Gamma_f,rtol=1e-13)
    exports = 0
    for figure in manifest["figures"]:
        width = 83 if figure["stem"] == "fig1_screening_regimes" else 171
        np.testing.assert_allclose(figure["width_mm"], width, atol=1e-8)
        require(figure["height_mm"] <= 233, f"Figure too high: {figure['stem']}")
        require(figure["minimum_text_pt"] >= manifest["style"]["minimum_text_pt"],
                f"Figure text below minimum: {figure['stem']}")
        require(figure["layout_bounds_check"] == "passed", "Figure layout bounds not checked")
        require(len(figure["files"]) == 4 and
                {Path(f["path"]).suffix for f in figure["files"]} == {".pdf", ".svg", ".png", ".tif"},
                f"Missing export format: {figure['stem']}")
        for entry in figure["files"]:
            path = ROOT / "figures" / entry["path"]
            require(digest(path) == entry["sha256"], f"Changed figure export: {path.name}")
            exports += 1
            if path.suffix in (".png", ".tif"):
                with Image.open(path) as image:
                    dpi = image.info["dpi"]
                    require(all(abs(v-600) < .1 for v in dpi), f"Incorrect raster DPI: {path.name}")
                    require(abs(image.width/dpi[0]*25.4-width) < .08,
                            f"Incorrect raster physical width: {path.name}")
    require(exports == 32, "Expected 32 publication exports")
    return {"source_data_tables": len(source_tables), "figure_data_hashes": "passed",
            "figure_generator_hashes": "passed",
            "figure_exports": exports,
            "print_widths_mm": {f["stem"]: f["width_mm"] for f in manifest["figures"]},
            "minimum_text_pt": manifest["style"]["minimum_text_pt"],
            "font_family": manifest["style"]["font_family"], "raster_dpi": 600,
            "layout_bounds": "passed; automated canvas-bound check, not a substitute for visual review"}


def main():
    predictions = check_primary_data()
    report = {"measurement_rows_preserved": len(predictions),
              "numerical_regression": "passed",
              "baseline_charge_and_association_cycles": "passed",
              "prospective_design": check_design(),
              "lithium_equilibrium": check_lithium(),
              "sulfate_closures": check_sulfate(),
              "published_benchmark": check_benchmark(),
              "numerical_tables": check_numerical_tables(),
              "operating_condition_integrity": check_operating_conditions(),
              **check_figures(predictions),
              "scope": "numerical reproducibility and conditional thermodynamic bookkeeping; no independent material or DLE validation"}
    output = ROOT / "results/reproduction_verification.json"
    output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print("Verified 30 measured conditions, numerical regressions and conditional thermodynamic checks.")
    print(f"Verified {report['source_data_tables']} figure-data tables and 32 exports at 83/171 mm and 600 DPI.")
    print("The verification establishes implementation consistency, not experimental model validation.")


if __name__ == "__main__":
    main()
