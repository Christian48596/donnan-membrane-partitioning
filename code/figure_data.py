"""Export numerical tables used by plotting; no digitisation or fitted smoothing."""
from pathlib import Path
import hashlib
import json
import numpy as np
import pandas as pd
from hpm.screening import debye_length, crossover_concentration

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"


def export_figure_data(output_dir=None):
    out = (Path(output_dir) if output_dir else ROOT / "figures") / "source_data"
    out.mkdir(parents=True, exist_ok=True)
    part = pd.read_csv(RESULTS / "partitioning.csv")
    pairs = pd.read_csv(RESULTS / "ion_pairing.csv")
    interior = pd.read_csv(RESULTS / "interior_ionic_strength.csv")
    identity = ["membrane", "salt", "c_ext"]
    merged = part.merge(pairs[identity+["paired", "published_closure_equal_alpha",
                                       "r_paired", "r_published_equal_alpha"]],
                        on=identity, how="left", validate="one_to_one")
    measurements = pd.read_csv(ROOT / "data/sorption_published.csv", comment="#").rename(
        columns={"salt_system": "salt", "c_external_M": "c_ext"})
    merged = merged.merge(measurements[identity+["source"]], on=identity,
                          validate="one_to_one")
    year = merged.source.str.extract(r"Sujanani (2021|2023)", expand=False)
    if year.isna().any():
        raise ValueError("Every measured series must have a traceable author and year")
    merged["measurement_reference"] = "Sujanani et al. (" + year + ")"
    if len(merged) != 30:
        raise ValueError("Expected 30 source sorption rows")
    tables = {}
    I = np.geomspace(1e-3, 12, 500)
    tables["fig1_screening_curve.csv"] = pd.DataFrame({
        "I_M": I, "lambda_D_nm": debye_length(I, 78.3)*1e9,
        "ion_diameter_nm": .30, "I_crossover_M": crossover_concentration(78.3),
        "temperature_K": 298.15, "relative_permittivity": 78.3})
    ranges = [dict(environment="External solution", lower_M=part.I_ext.min(),
                   upper_M=part.I_ext.max(), basis="fully dissociated reference")]
    for membrane in ("Nafion117", "CR-61"):
        group = interior[interior.membrane == membrane]
        ranges.append(dict(environment=membrane,
                           lower_M=group.I_mobile_min_association_M.min(),
                           upper_M=group.I_mobile_dissociated_M.max(),
                           basis="mobile-ion reconstruction with association bounds"))
    tables["fig1_screening_ranges.csv"] = pd.DataFrame(ranges)
    tables["fig2_sorption.csv"] = merged
    tables["fig3_residuals.csv"] = merged
    summary = []
    for (membrane, salt), group in merged.groupby(["membrane", "salt"], sort=False):
        summary.append(dict(membrane=membrane, salt=salt, n=len(group),
                            manning_mean=group.r_manning.mean(),
                            manning_min=group.r_manning.min(),
                            manning_max=group.r_manning.max(),
                            conditional_mean=group.r_paired.mean(),
                            conditional_min=group.r_paired.min(),
                            conditional_max=group.r_paired.max(),
                            published_mean=group.r_published_equal_alpha.mean(),
                            published_min=group.r_published_equal_alpha.min(),
                            published_max=group.r_published_equal_alpha.max()))
    tables["fig3_series_means.csv"] = pd.DataFrame(summary)
    tables["fig4_identifiability_basis.csv"] = pd.read_csv(
        RESULTS / "identifiability/identifiability_basis_grid.csv")
    tables["fig4_identifiability_power.csv"] = pd.read_csv(
        RESULTS / "identifiability/power_robustness.csv")
    tables["fig5_apparent_charge.csv"] = pd.read_csv(RESULTS / "apparent_fixed_charge.csv")
    tables["fig5_transferability.csv"] = pd.read_csv(RESULTS / "dle_transferability.csv").merge(
        part.query('membrane == "Nafion117" and salt == "MgCl2"')[["c_ext", "co_sd"]],
        on="c_ext", validate="one_to_one")
    curves = pd.read_csv(RESULTS / "lithium/reference_curves.csv")
    if "alpha_selective" not in curves:
        raise ValueError("Run ion_specific.py to export the selective-population reference")
    np.testing.assert_allclose(curves.alpha_selective,
                               curves.K_ex * curves.q * curves.Gamma_f,
                               rtol=1e-12, atol=0)
    tables["fig5_exchange_curves.csv"] = curves.copy()
    required = {(y, co) for y in (.01, .1, .5) for co in (0., .5, 1.)}
    present = set(zip(tables["fig5_exchange_curves.csv"].y,
                      tables["fig5_exchange_curves.csv"].coion_to_fixed_charge))
    if not required <= present:
        raise ValueError("Run ion_specific.py to generate every plotted exchange case")
    supplemental = {
        "figS1_charge_compensation.csv": "charge/compensation_profile.csv",
        "figS2_constant_association.csv": "sulfate/constant_association_parameters.csv",
        "figS2_neutral_pair_profile.csv": "sulfate/neutral_pair_profile.csv",
        "figS2_neutral_pair_constraints.csv": "sulfate/neutral_pair_point_constraints.csv",
        "figS2_species_comparison.csv": "sulfate/species_model_comparison.csv",
        "figS3_lithium_capacity.csv": "lithium/capacity_preference_map.csv",
    }
    for name, relative in supplemental.items():
        tables[name] = pd.read_csv(RESULTS / relative)
    # Every exported table names the exact generated or measured inputs from
    # which it was copied or derived.  The hashes make stale plots detectable.
    sorption_inputs = ["results/partitioning.csv", "results/ion_pairing.csv",
                       "data/sorption_published.csv"]
    origins = {
        "fig1_screening_curve.csv": ["code/hpm/screening.py", "code/hpm/constants.py"],
        "fig1_screening_ranges.csv": ["results/partitioning.csv", "results/interior_ionic_strength.csv"],
        "fig2_sorption.csv": sorption_inputs,
        "fig3_residuals.csv": sorption_inputs,
        "fig3_series_means.csv": sorption_inputs,
        "fig4_identifiability_basis.csv": ["results/identifiability/identifiability_basis_grid.csv"],
        "fig4_identifiability_power.csv": ["results/identifiability/power_robustness.csv"],
        "fig5_apparent_charge.csv": ["results/apparent_fixed_charge.csv"],
        "fig5_transferability.csv": ["results/dle_transferability.csv", "results/partitioning.csv"],
        "fig5_exchange_curves.csv": ["results/lithium/reference_curves.csv"],
        **{name: ["results/" + relative] for name, relative in supplemental.items()},
    }
    figure_tables = {
        "fig1_screening_regimes": ["fig1_screening_curve.csv", "fig1_screening_ranges.csv"],
        "fig2_coion_sorption": ["fig2_sorption.csv"],
        "fig3_residuals": ["fig3_residuals.csv", "fig3_series_means.csv"],
        "fig4_identifiability": ["fig4_identifiability_basis.csv", "fig4_identifiability_power.csv"],
        "fig5_dle": ["fig5_apparent_charge.csv", "fig5_transferability.csv", "fig5_exchange_curves.csv"],
        "figS1_charge_compensation": ["figS1_charge_compensation.csv"],
        "figS2_sulfate_sensitivity": [name for name in supplemental if name.startswith("figS2_")],
        "figS3_lithium_capacity": ["figS3_lithium_capacity.csv"],
    }
    entries = []
    for name, table in tables.items():
        path = out / name
        table.to_csv(path, index=False)
        entries.append(dict(file=name, rows=len(table), columns=list(table.columns),
                            inputs=origins[name],
                            sha256=hashlib.sha256(path.read_bytes()).hexdigest()))
    inputs = {name: hashlib.sha256((ROOT / name).read_bytes()).hexdigest()
              for name in sorted({p for paths in origins.values() for p in paths})}
    manifest = {"tables": entries, "input_sha256": inputs,
                "figure_tables": figure_tables,
                "sorption_lines": "straight connections of calculated points; no fitted smoothing",
                "measurement_error_bars": "reported co-ion standard deviations only",
                "residual_range_bars": "min-to-max of five concentration-dependent residuals for each model; not statistical uncertainty",
                "power_error_bars": "95% Wilson intervals for Monte Carlo proportions",
                "screening_curve": "dilute Debye reference, not a measured membrane decay length",
                "lithium_curves": "independent assumed selective capacity; conditional reservoir illustration, no lithium validation",
                "lithium_selective_reference": "alpha_selective=K_ex*q*Gamma_f; selective-population ratio and limiting total selectivity at w=1, finite-capacity membrane curves shown separately; clipped at the existing plotted limits",
                "supplemental_uncertainty": "FigS2 whiskers vary uptake by reported +/-2 SD with other model inputs fixed; FigS1 exact-fit curves are not confidence contours",
                "generation": "python code/make_figures.py"}
    (out / "manifest.json").write_text(json.dumps(manifest, indent=2)+"\n")
    print(f"  exported {len(tables)} numerical figure tables to {out}")
    return out


if __name__ == "__main__":
    export_figure_data()
