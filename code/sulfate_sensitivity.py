#!/usr/bin/env python3
"""Conditional sulfate sensitivity supplement; no new experimental data.
Run: python code/sulfate_sensitivity.py from the repository root.
Uses the pinned input CSVs and constitutive functions in code/hpm.
All sensitivity ranges are scenarios, not estimated experimental uncertainty.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
from scipy.optimize import brentq,minimize_scalar
ROOT=Path(__file__).resolve().parents[1]
from hpm.association import (paired_partition,external_species,external_association,
 truesdell_jones,manning_species,CHARGES)
from hpm.properties import solution_property,solution_gamma
from hpm.manning import solve_mobile_salt
from hpm.thermodynamics import association_constant
OUT=ROOT/'results'/'sulfate'
XI={'Nafion117':3.1,'CR-61':1.83}
RT=8.31446261815324*298.15/1000

def residual_metrics(obs,pred,sd):
 r=np.log(np.asarray(obs)/np.asarray(pred));s=np.asarray(sd)/np.asarray(obs)
 return {'n':len(r),'mean_log_residual':float(r.mean()),'RMS_log_residual':float(np.sqrt(np.mean(r*r))),
         'weighted_RMS_log':float(np.sqrt(np.sum((r/s)**2)/np.sum(1/s**2))),
         'RMS_standardized_log':float(np.sqrt(np.mean((r/s)**2))),
         'max_fold_error':float(np.exp(np.max(abs(r))))}

def mg_case(row, kp=1.,alpha_factor=1.,activity_factor=1.,Ka=None):
 C=float(row.c_external_M);A=float(row.C_fixed_M);xi=XI[row.membrane]
 if Ka is None:
  alpha=min(solution_property('MgSO4',C,'association_fraction')*alpha_factor,1-1e-9)
  cs=external_species('MgSO4',C,alpha);gs=truesdell_jones(cs)
 else:
  alpha,cs,gs=external_association('MgSO4',C,Ka)
 gs={n:g*(activity_factor if CHARGES[n] else 1.) for n,g in gs.items()}
 a={n:cs[n]*gs[n] for n in cs};pair=kp*cs['MgSO4']
 def composition(logS):
  S=np.exp(logS);return {'Mg2+':A/2+S,'SO4-2':S,'MgSO4':pair}
 def fun(logS):
  cm=composition(logS);gm=manning_species(cm,A,xi,'Mg2+')
  return np.log(gm['Mg2+']*cm['Mg2+']*gm['SO4-2']*cm['SO4-2']/(a['Mg2+']*a['SO4-2']))
 logS=brentq(fun,-100,np.log(max(10,A,C)),xtol=1e-12);cm=composition(logS)
 gm=manning_species(cm,A,xi,'Mg2+');gm['MgSO4']=1.
 ks=association_constant(cs['Mg2+'],cs['SO4-2'],cs['MgSO4'],gs['Mg2+'],gs['SO4-2'],1.)
 km=association_constant(cm['Mg2+'],cm['SO4-2'],cm['MgSO4'],gm['Mg2+'],gm['SO4-2'],1.)
 cycle=km/ks/kp-1
 assert abs(cycle)<1e-9
 assert abs(sum(CHARGES[n]*c for n,c in cm.items())-A)<1e-10
 return dict(total=cm['SO4-2']+pair,free=cm['SO4-2'],pair=pair,alpha=alpha,Ks=ks,Km=km,cycle_error=cycle)

def main():
    """Generate conditional sulfate tables; no files are written on import."""
    OUT.mkdir(parents=True, exist_ok=True)
    D = pd.read_csv(ROOT / 'data' / 'sorption_published.csv', comment='#')
    D = D[D.salt_system.isin(['Na2SO4', 'MgSO4'])].copy()
    # One Ka per chemistry, calibrated ONLY to reservoir speciation over the five
    # matched concentrations. OLS in log mass-action residual = geometric mean Ka.
    ka_rows=[];constant_K={};point_rows=[]
    for salt in ['Na2SO4','MgSO4']:
     states=[]
     for C in sorted(D[D.salt_system==salt].c_external_M.unique()):
      p=paired_partition(salt,C,4.,3.1)
      states.append((C,p['alpha'],p['K_a_solution']))
     K=float(np.exp(np.mean(np.log([s[2] for s in states]))));constant_K[salt]=K
     for C,alpha,Keff in states:
      ahat,cs,gs=external_association(salt,C,K)
      ka_rows.append(dict(salt=salt,C_external_M=C,alpha_input=alpha,K_eff=Keff,
           Ka_constant=K,alpha_constant=ahat,alpha_residual=alpha-ahat))
     for row in D[D.salt_system==salt].itertuples():
      p=paired_partition(salt,row.c_external_M,row.C_fixed_M,XI[row.membrane])
      pc=paired_partition(salt,row.c_external_M,row.C_fixed_M,XI[row.membrane],K_a=K)
      assert abs(pc['cycle_error'])<1e-9 and abs(pc['charge_error_M'])<1e-10
      cs0=external_species(salt,row.c_external_M,0.)
      gs0=truesdell_jones(cs0)
      M='Na+' if salt=='Na2SO4' else 'Mg2+'
      gp=(gs0[M]**2*gs0['SO4-2'])**(1/3) if salt=='Na2SO4' else (gs0[M]*gs0['SO4-2'])**.5
      tj=solve_mobile_salt(salt,row.C_fixed_M,row.c_external_M,gp,XI[row.membrane])
      pitzer=solve_mobile_salt(salt,row.C_fixed_M,row.c_external_M,solution_gamma(salt,row.c_external_M),XI[row.membrane])
      point_rows.append(dict(membrane=row.membrane,salt=salt,C_external_M=row.c_external_M,
       observed_M=row.c_coion_M,sd_M=row.c_coion_sd,fully_dissociated_Pitzer=pitzer,
       fully_dissociated_TJ=tj,statewise_species=p['total'],constant_K_species=pc['total'],
       alpha_m_statewise=p['pair']/p['total'],alpha_m_constant=pc['pair']/pc['total'],
       alpha_s_constant=pc['alpha'],cycle_error_constant=pc['cycle_error']))
    KDF=pd.DataFrame(ka_rows);KDF.to_csv(OUT/'constant_association_parameters.csv',index=False)
    P=pd.DataFrame(point_rows);P.to_csv(OUT/'species_model_comparison.csv',index=False)
    summary=[]
    for (mem,salt),g in P.groupby(['membrane','salt'],sort=False):
     for name in ['fully_dissociated_Pitzer','fully_dissociated_TJ','statewise_species','constant_K_species']:
      summary.append(dict(membrane=mem,salt=salt,model=name,**residual_metrics(g.observed_M,g[name],g.sd_M)))
    S=pd.DataFrame(summary);S.to_csv(OUT/'species_residual_summary.csv',index=False)

    # Independent closure cross-checks: custom neutral solver against original
    # species solver, and zero-pair species solver against TJ fully dissociated.
    for row in D.itertuples():
     if row.salt_system=='MgSO4':
      custom=mg_case(row)
      original=paired_partition('MgSO4',row.c_external_M,row.C_fixed_M,XI[row.membrane])
      assert np.isclose(custom['total'],original['total'],rtol=1e-10,atol=1e-13)
      for k_test in [.2,.6,1.2]:
       direct=mg_case(row,kp=k_test)
       assert np.isclose(direct['total'],custom['free']+k_test*custom['pair'],rtol=1e-10)
     else:
      zero=paired_partition('Na2SO4',row.c_external_M,row.C_fixed_M,XI[row.membrane],alpha=0.)
      selected=P[(P.membrane==row.membrane)&(P.salt==row.salt_system)&(P.C_external_M==row.c_external_M)].iloc[0]
      assert np.isclose(zero['total'],selected.fully_dissociated_TJ,rtol=1e-10,atol=1e-13)

    # Neutral pair transfer profile, common and membrane-specific fits, pair bounds.
    MG=D[D.salt_system=='MgSO4'];fits=[];bounds=[];profile=[]
    for name,g in [('both',MG),*[(m,MG[MG.membrane==m]) for m in XI]]:
     for variant in ['statewise','constant_K']:
      ka=constant_K['MgSO4'] if variant=='constant_K' else None
      base=[mg_case(r,Ka=ka) for r in g.itertuples()]
      F=np.array([p['free'] for p in base]);B=np.array([p['pair'] for p in base])
      objective=lambda logk: np.mean(np.log(g.c_coion_M.values/(F+np.exp(logk)*B))**2)
      opt=minimize_scalar(objective,bounds=(-5,2),method='bounded',options={'xatol':1e-12});k=np.exp(opt.x)
      fits.append(dict(membrane=name,variant=variant,kP=k,Delta_mu_kJ_mol=-RT*np.log(k),
         **residual_metrics(g.c_coion_M,F+k*B,g.c_coion_sd)))
      for kp in np.linspace(.2,1.2,101):
       profile.append(dict(membrane=name,variant=variant,kP=kp,Delta_mu_kJ_mol=-RT*np.log(kp),
         **residual_metrics(g.c_coion_M,F+kp*B,g.c_coion_sd)))
      if name=='both' and variant=='statewise':
       for row,f,b in zip(g.itertuples(),F,B):
        bounds.append(dict(membrane=row.membrane,C_external_M=row.c_external_M,
          kP_exact=(row.c_coion_M-f)/b,kP_upper_no_free=row.c_coion_M/b,
          kP_1sd_low=(row.c_coion_M-row.c_coion_sd-f)/b,
          kP_1sd_high=(row.c_coion_M+row.c_coion_sd-f)/b,
          kP_2sd_low=(row.c_coion_M-2*row.c_coion_sd-f)/b,
          kP_2sd_high=(row.c_coion_M+2*row.c_coion_sd-f)/b))
    FD=pd.DataFrame(fits);FD.to_csv(OUT/'neutral_pair_fits.csv',index=False)
    BD=pd.DataFrame(bounds);BD.to_csv(OUT/'neutral_pair_point_constraints.csv',index=False)
    PD=pd.DataFrame(profile);PD.to_csv(OUT/'neutral_pair_profile.csv',index=False)

    # Simultaneous, transparent model-input scenarios. Pair fraction and free ion
    # activities vary independently. Association constants are recalculated so the
    # cycle remains satisfied; this is NOT a joint thermodynamic uncertainty model.
    sens=[];scenario=[]
    for af in [.8,1.,1.2]:
     for gf in [.85,1.,1.15]:
      base=[mg_case(r,alpha_factor=af,activity_factor=gf) for r in MG.itertuples()]
      F=np.array([p['free'] for p in base]);B=np.array([p['pair'] for p in base])
      for kp in [.2,.4,.6,.8,1.,1.2]:
       pred=F+kp*B
       for row,p,v in zip(MG.itertuples(),base,pred):
        sens.append(dict(membrane=row.membrane,C_external_M=row.c_external_M,
          alpha_factor=af,gamma_free_factor=gf,kP=kp,predicted_M=v,
          observed_M=row.c_coion_M,log_residual=np.log(row.c_coion_M/v),
          alpha=p['alpha'],cycle_error=p['cycle_error']))
       scenario.append(dict(alpha_factor=af,gamma_free_factor=gf,kP=kp,
         **residual_metrics(MG.c_coion_M,pred,MG.c_coion_sd)))
      opt=minimize_scalar(lambda u:np.mean(np.log(MG.c_coion_M.values/(F+np.exp(u)*B))**2),bounds=(-5,2),method='bounded')
      k=np.exp(opt.x)
      scenario.append(dict(alpha_factor=af,gamma_free_factor=gf,kP=k,fitted=True,
         **residual_metrics(MG.c_coion_M,F+k*B,MG.c_coion_sd)))
    pd.DataFrame(sens).to_csv(OUT/'neutral_pair_sensitivity_pointwise.csv',index=False)
    SD=pd.DataFrame(scenario);SD.to_csv(OUT/'neutral_pair_sensitivity_summary.csv',index=False)

    # Conservative interval comparison allowing input scenarios independently at
    # every state, with reported uptake ±2 SD (not a formal confidence region).
    independent_intervals=[]
    for row in MG.itertuples():
     vals=[]
     for af in np.linspace(.8,1.2,41):
      for gf in [.85,1.15]:
       p=mg_case(row,alpha_factor=af,activity_factor=gf)
       for offset in [-2,2]:
        vals.append((row.c_coion_M+offset*row.c_coion_sd-p['free'])/p['pair'])
     independent_intervals.append(dict(membrane=row.membrane,C_external_M=row.c_external_M,
                                      k_min=min(vals),k_max=max(vals)))
    ID=pd.DataFrame(independent_intervals)
    ID.to_csv(OUT/'neutral_pair_independent_scenario_intervals.csv',index=False)

    # Summary machine-readable audit.
    info={'Ka_constant':constant_K,'constant_K_fit_definition':'geometric mean of five statewise Ka; OLS log mass-action residual, reservoir inputs only',
          'gamma_scenario':'common multiplicative external free-ion coefficient, neutral pair gamma=1',
          'scenario_not_confidence_interval':True,
          'max_constant_cycle_error':float(abs(P.cycle_error_constant).max()),
          'kP_nominal_2sd_intersection':[float(BD.kP_2sd_low.max()),float(BD.kP_2sd_high.min())],
          'kP_fit_scenario_range':[float(SD[SD.fitted==True].kP.min()),float(SD[SD.fitted==True].kP.max())],
          'nominal_kP_exact_range':[float(BD.kP_exact.min()),float(BD.kP_exact.max())],
          'independent_scenario_intersection':[float(ID.k_min.max()),float(ID.k_max.min())]}
    (OUT/'summary.json').write_text(json.dumps(info,indent=2))
    print(f"Sulfate sensitivity: {len(P)} conditions; outputs in {OUT.relative_to(ROOT)}")
    return info


if __name__ == '__main__':
    main()
