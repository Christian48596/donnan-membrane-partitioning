#!/usr/bin/env python3
"""Generate prospective identifiability and power tables without plotting.

Run ``python code/identifiability.py`` from any working directory. Inputs are
explicit hypothetical designs, not measured membrane-potential variances.
"""
from pathlib import Path
import json

import numpy as np
import pandas as pd

from hpm.design import (BASIS_NAMES, ION, identifiability_diagnostics,
                        simulate_power, simulate_smooth_power)

OUT = Path(__file__).resolve().parents[1] / "results" / "identifiability"


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    I = np.geomspace(.1, 3., 5)
    grid = [identifiability_diagnostics(I, basis, n, both)
            for basis in BASIS_NAMES for n in (3, 4) for both in (False, True)]
    pd.DataFrame(grid).to_csv(OUT / "identifiability_basis_grid.csv", index=False)

    powers = [dict(scenario="primary", **simulate_power(I, amplitude, onset, rho))
              for amplitude in (.25, .5, 1.) for onset in (.3, 1., 2.)
              for rho in (-.5, 0., .5)]
    # The 6 M endpoint is a mathematical comparison only, not a proposed window.
    powers.append(dict(scenario="extended_mathematical_window",
                       **simulate_power(np.geomspace(.1, 6., 5), 1., 1., 0.)))
    powers += [dict(scenario="null_check", **simulate_power(I, 0., 1., rho))
               for rho in (-.5, 0., .5)]
    powers += [dict(scenario="truncated_window",
                    **simulate_power(np.geomspace(.1, 1., 5), 1., onset, rho))
               for onset in (.3, 1.) for rho in (-.5, 0., .5)]
    pd.DataFrame(powers).to_csv(OUT / "power_robustness.csv", index=False)

    smooth = [simulate_smooth_power(I, basis, endpoint, rho)
              for basis in BASIS_NAMES for endpoint in (.25, .5, 1.)
              for rho in (-.5, 0., .5)]
    pd.DataFrame(smooth).to_csv(OUT / "power_basis_robustness.csv", index=False)

    radius_rows = []
    for bits in range(16):
        radii = {ion: radius * (1.1 if bits & (1 << j) else .9)
                 for j, (ion, (_, radius)) in enumerate(ION.items())}
        diagnostic = identifiability_diagnostics(I, radii=radii)
        power = simulate_power(I, radii=radii)
        radius_rows.append(dict(pattern=bits, **radii,
                                smin_informative=diagnostic["smin_informative"],
                                power=power["power"]))
    pd.DataFrame(radius_rows).to_csv(OUT / "radius_robustness.csv", index=False)

    primary = next(p for p in powers if p["scenario"] == "primary"
                   and p["amplitude"] == 1 and p["onset_M"] == 1 and p["rho"] == 0)
    summary = dict(
        interpretation="Synthetic design diagnostics; not evidence of a variance mechanism",
        ionic_strength_grid_M=I.tolist(),
        salt_order=["NaCl", "MgCl2", "Na2SO4", "MgSO4"],
        maximum_formula_concentrations_M=[3., 1., 1., .75],
        trials=3000, random_seed=0, sigma_log=.1,
        covariance="paired counter-ion/co-ion log errors at the same salt and strength; otherwise independent",
        primary_power=primary["power"],
        primary_power_wilson95=[primary["wilson_low"], primary["wilson_high"]],
        coion_rank_gains=sorted({d["variance_rank_gain"] for d in grid if not d["both_signs"]}),
        radius_smin_range=[min(d["smin_informative"] for d in radius_rows),
                           max(d["smin_informative"] for d in radius_rows)],
        radius_power_range=[min(d["power"] for d in radius_rows),
                            max(d["power"] for d in radius_rows)],
        extended_window_status="6 M is a mathematical comparison, not the principal experimental design")
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
