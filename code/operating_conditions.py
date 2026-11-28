"""Conditional temperature, feed-composition and reservoir-activity examples.

The temperature/feed calculation is a binary exchange illustration with fixed
selective population weight, free-ion preference and exchange free energy. It
is not a multicomponent brine model or a prediction of process recovery.

The mixed-alkali table uses published mean salt activity coefficients; it does
not fit or infer membrane activities. Run ``python code/operating_conditions.py``
from the repository root to write its numerical tables.
"""
from __future__ import annotations

from pathlib import Path
import json

import numpy as np
import pandas as pd

from hpm.exchange import R_KJ_MOL_K, populations, separation_factor

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "results" / "operating_conditions"


def temperature_feed_table():
    """Return conditional binary equilibrium values at prescribed T and y.

    DeltaG is fixed to give K_ex=100 at 298.15 K. The xi column assumes fixed
    permittivity and fixed charge spacing; xi does not determine w. The chosen
    w=0.1 is an independent selective-capacity scenario.
    """
    reference_temperature = 298.15
    delta_g = -R_KJ_MOL_K * reference_temperature * np.log(100.0)
    rows = []
    for temperature in [278.15, 298.15, 318.15]:
        for y in [0.001, 0.01, 0.1]:
            k_ex = np.exp(-delta_g / (R_KJ_MOL_K * temperature))
            q, weight = 1.0, 0.1
            _, selective_fraction, _ = populations(k_ex, y, weight, q=q)
            rows.append(
                dict(
                    T_K=temperature,
                    y=y,
                    DeltaG_kJ_mol=delta_g,
                    DeltaG_over_RT=delta_g / (R_KJ_MOL_K * temperature),
                    Kex=k_ex,
                    xi_fixed_epsilon=3.1 * reference_temperature / temperature,
                    w=weight,
                    x_selective=selective_fraction,
                    alpha=separation_factor(k_ex, y, weight, q=q),
                )
            )
    return pd.DataFrame(rows)


def mixed_alkali_activity_ratios(input_path=None):
    """Calculate gamma_Li/gamma_Na from published equimolar mean coefficients.

    With the common chloride activity coefficient, the single-ion ratio equals
    (gamma_pm_LiCl/gamma_pm_NaCl)^2. The common molality-to-molarity scale factor
    cancels. The ratio alone does not give free-population preference q because
    membrane activity and standard transfer ratios are still required.

    These four inputs are rounded published Pitzer calculations, not direct
    single-ion measurements, and apply only to equimolar LiCl/NaCl at 298.15 K.
    """
    input_path = ROOT / "data" / "mixed_alkali_activities.csv" if input_path is None else Path(input_path)
    frame = pd.read_csv(input_path, comment="#")
    required = {"I_molal", "gamma_NaCl", "gamma_LiCl", "T_K", "y_NaCl", "source_doi", "source_table"}
    missing = required.difference(frame.columns)
    if missing:
        raise ValueError(f"Missing mixed-alkali input columns: {sorted(missing)}")
    numeric = frame[["I_molal", "gamma_NaCl", "gamma_LiCl", "T_K", "y_NaCl"]].to_numpy()
    if not np.isfinite(numeric).all() or (numeric <= 0).any():
        raise ValueError("Mixed-alkali inputs must be finite and positive")
    if not np.allclose(frame.T_K, 298.15) or not np.allclose(frame.y_NaCl, 0.5):
        raise ValueError("This input table is restricted to 298.15 K equimolar LiCl/NaCl")
    frame["gamma_Li_over_Na"] = (frame.gamma_LiCl / frame.gamma_NaCl) ** 2
    # Preserve the four numerical columns used in the supporting-information
    # table first; retain the source fields beside every computed ratio.
    return frame[["I_molal", "gamma_NaCl", "gamma_LiCl", "gamma_Li_over_Na",
                  "T_K", "y_NaCl", "source_doi", "source_table"]]



def constructed_brine():
    """Return a charge-balanced illustrative feed, not a membrane prediction.

    Species and formal charges are fixed by this explicit scenario. The quoted
    pH is an operating-condition label; H+/OH- are not resolved in the analytical
    salt inventory. No activity, complexation or membrane occupancy is inferred.
    """
    species = (("Li+", 1, 0.010), ("Na+", 1, 1.000),
               ("Mg2+", 2, 0.050), ("Ca2+", 2, 0.010),
               ("Cl-", -1, 1.130))
    rows = [dict(species=name, charge_number=charge, concentration_M=concentration,
                 charge_contribution_M=charge * concentration,
                 ionic_strength_contribution_M=0.5 * charge**2 * concentration)
            for name, charge, concentration in species]
    frame = pd.DataFrame(rows)
    charge_residual = float(frame.charge_contribution_M.sum())
    if abs(charge_residual) > 1.e-12:
        raise ValueError("Constructed feed is not charge balanced")
    summary = dict(
        status="constructed_unmeasured_illustration",
        temperature_K=298.15, nominal_pH=7.0,
        charge_balance_residual_M=charge_residual,
        stoichiometric_ionic_strength_M=float(frame.ionic_strength_contribution_M.sum()),
        concentration_basis="mol per litre of external solution",
        ionic_strength_basis="fully dissociated listed analytical salt species; H+/OH- omitted",
        interpretation="Feed-composition bookkeeping only; no multicomponent membrane prediction or DLE recovery is calculated",
        required_extensions=["mixed-electrolyte activities and speciation", "competitive membrane and site balances",
                             "hydration and charge-state changes", "temperature- and pH-dependent constitutive data"],
    )
    return frame, summary


def main():
    """Write numerical tables only; importing this module has no file effects."""
    OUT.mkdir(parents=True, exist_ok=True)
    temperature_feed_table().to_csv(OUT / "conditional_temperature_feed.csv", index=False)
    mixed_alkali_activity_ratios().to_csv(OUT / "mixed_alkali_activity_ratios.csv", index=False)
    brine, brine_summary = constructed_brine()
    brine.to_csv(OUT / "constructed_brine_composition.csv", index=False)
    summary = dict(
        constructed_brine=brine_summary,
        binary_temperature_feed="Separate conditional binary calculation, not the constructed multicomponent feed",
        mixed_alkali_activities="Published equimolar LiCl/NaCl at 298.15 K; not the constructed brine",
    )
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(f"Operating-condition tables: {OUT.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
