"""Generate conditional lithium exchange results from the canonical exchange model.

Run from any directory: python code/ion_specific.py
No lithium measurements or Manning-derived selective capacities are used.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from hpm.exchange import (population_weight, populations, separation_factor,
                          ceiling, required_K, required_energy, solve_finite_bath)

RESULTS = Path(__file__).resolve().parents[1]/'results'/'lithium'
# Stipulated reference capacity, retained solely for comparison of illustrations.
# It is not a material measurement or a function of the Manning parameter.
REFERENCE_SELECTIVE_FRACTION = 0.6774193548387097


def finite_bath_case(selective_fraction=.1, K_ex=100., *, q=1., Gamma_f=1.):
    """One equilibrium contact with an initially sodium-preloaded membrane."""
    Vb, Vm, CA, co, Cb, y0 = 1., .01, 4., 0., .1, .01
    bath_inventory = Vb*Cb
    membrane_inventory = Vm*(CA+co)
    initial_li = bath_inventory*y0
    initial_na = bath_inventory*(1-y0)+membrane_inventory
    r = solve_finite_bath(initial_li, initial_na, Vb, Vm, CA, co,
                          selective_fraction, K_ex, q=q, Gamma_f=Gamma_f)
    return dict(y_initial=y0, y_equilibrium=r['y_final'],
                selective_fraction=selective_fraction, q=q, Kex=K_ex,
                Gamma_f=Gamma_f, membrane_water_L=Vm, bath_L=Vb, CA_M=CA,
                bath_cation_M=Cb, Li_initial_mmol=1000*initial_li,
                Li_membrane_mmol=1000*r['Li_membrane_mol'],
                Li_bath_mmol=1000*r['Li_bath_mol'],
                Na_membrane_mmol=1000*r['Na_membrane_mol'],
                Na_bath_mmol=1000*r['Na_bath_mol'],
                recovery=r['Li_membrane_mol']/initial_li,
                alpha_equilibrium=r['alpha'],
                Li_uptake_mol_per_L_membrane_water=r['Li_membrane_mol']/Vm,
                Li_balance_error_mol=r['Li_balance_error_mol'],
                Na_balance_error_mol=r['Na_balance_error_mol'])


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)
    curves = []
    s = REFERENCE_SELECTIVE_FRACTION
    for y in (.01, .1, .5):
        for coion_ratio in (0., .5, 1.):
            w = population_weight(s, 1., coion_ratio)
            for K in np.logspace(-1, 5, 300):
                curves.append(dict(selective_fraction=s, w=w, y=y,
                    coion_to_fixed_charge=coion_ratio, K_ex=K,
                    alpha=separation_factor(K, y, w),
                    alpha_asymptote=ceiling(y, w), q=1., Gamma_f=1.))
    pd.DataFrame(curves).to_csv(RESULTS/'reference_curves.csv', index=False)

    sensitivity = [dict(y=y, w=w, q=q, Kex=K, Gamma_f=1.,
                        alpha=separation_factor(K,y,w,q=q))
        for y in [.001,.01,.1,.5] for w in [0.,.01,.05,.1,.25,.5,.75]
        for q in [.3,1.,3.] for K in [.1,1.,10.,100.,1000.]]
    pd.DataFrame(sensitivity).to_csv(RESULTS/'li_sensitivity.csv', index=False)

    # A change in the free membrane activity ratio alone preserves q*Gamma_f.
    gamma_sensitivity = [dict(y=y,w=w,Gamma_f=G,q=1/G,q_Gamma=1.,Kex=K,
                              alpha=separation_factor(K,y,w,q=1/G,Gamma_f=G))
        for y in [.001,.01,.1,.5] for w in [.01,.1,.5]
        for G in [.5,1.,2.] for K in [10.,100.,1000.]]
    pd.DataFrame(gamma_sensitivity).to_csv(RESULTS/'li_Gamma_sensitivity.csv', index=False)

    W,Q = np.meshgrid(np.linspace(0,.8,161), np.geomspace(.1,10,161))
    maps = []
    for y in [.01,.5]:
        maps.append(pd.DataFrame(dict(y=y,w=W.ravel(),q=Q.ravel(),Kex=100.,
                                      Gamma_f=1.,alpha=separation_factor(100.,y,W,q=Q).ravel())))
    pd.concat(maps,ignore_index=True).to_csv(RESULTS/'capacity_preference_map.csv', index=False)

    finite = [finite_bath_case(s,K) for s in [.01,.1,.5] for K in [10.,100.,1000.]]
    pd.DataFrame(finite).to_csv(RESULTS/'finite_bath.csv', index=False)

    targets = []
    for s in [.01,.1,.5,REFERENCE_SELECTIVE_FRACTION,.75]:
        for y in [.01,.1,.5]:
            for co in [0.,.5,1.]:
                w = population_weight(s,1.,co)
                for target in [1.5,2.,3.,5.,10.]:
                    K = required_K(target,y,w)
                    targets.append(dict(selective_fraction=s,w=w,y=y,
                        coion_to_fixed_charge=co,target_alpha=target,
                        K_ex=K,DeltaG_kJ_mol=required_energy(target,y,w),
                        finite_exchange_reachable=K is not None,
                        conditional_ceiling=ceiling(y,w),q=1.,Gamma_f=1.))
    pd.DataFrame(targets).to_csv(RESULTS/'requirements.csv', index=False)
    summary = dict(
        status='Conditional equilibrium calculations; no lithium validation',
        selective_capacity_definition='s=C_sel/C_A, independently specified; w=s/(1+c_coion/C_A)',
        reference_selective_fraction=REFERENCE_SELECTIVE_FRACTION,
        reference_limits={str(y):ceiling(y,REFERENCE_SELECTIVE_FRACTION) for y in [.5,.1,.01]},
        finite_bath_example=finite_bath_case(),
        finite_bath_inventory='1 mmol Li + 99 mmol Na in bath, plus 40 mmol preloaded membrane Na',
        recovery_definition='fraction of initial bath lithium loaded into membrane; excludes elution',
        largest_element_balance_error_mol=max(max(abs(r['Li_balance_error_mol']),abs(r['Na_balance_error_mol'])) for r in finite),
        map_domain='all w/q values assumed; no measured lithium operating domain',
        Gamma_sensitivity='q*Gamma_f=1 held fixed when only free membrane activity ratio changes')
    (RESULTS/'summary.json').write_text(json.dumps(summary,indent=2,allow_nan=False)+'\n')
    print(f'Lithium equilibrium results: {RESULTS}')


if __name__ == '__main__':
    main()
