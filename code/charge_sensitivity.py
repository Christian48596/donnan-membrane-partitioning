"""Conditional charge, error, and transfer sensitivity; no new experimental data.
Run with ``python code/charge_sensitivity.py`` from the repository root.
Inputs retain published co-ion standard deviations only; assumed covariance
sensitivities are not confidence intervals. Importing this module performs no
calculations and writes no files.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import analysis as A
from hpm.manning import STOICH, solve_mobile_salt, coion_concentration, gamma_counterion, gamma_coion
from hpm.properties import solution_gamma,solution_property
from hpm.pitzer import molar_activity_product
from hpm.association import paired_partition,published_equal_association

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'results' / 'charge'

def predict(r,model,CA=None,xi_scale=1.,hg=1.,hc=1.,vol=1.):
    CA=r.C_fixed_M if CA is None else CA
    xi=A.XI[r.membrane]*xi_scale
    if model=='ideal': return A.ideal_donnan_coion(r.salt_system,r.c_external_M,CA)
    if model=='Manning': return vol*coion_concentration(r.salt_system,solve_mobile_salt(r.salt_system,CA/vol,r.c_external_M,solution_gamma(r.salt_system,r.c_external_M),xi,h_g=hg,h_c=hc))
    if r.salt_system not in ('Na2SO4','MgSO4'): return np.nan
    p=paired_partition(r.salt_system,r.c_external_M,CA,xi)
    if model=='species': return p['total']
    if model=='weighted_closure': return published_equal_association(r.salt_system,r.c_external_M,CA,xi,p['alpha'])
    raise ValueError(model)

def row(r,model,pred,**extra):
    rlog=np.log(r.c_coion_M/pred); sig=r.c_coion_sd/r.c_coion_M
    return dict(membrane=r.membrane,salt=r.salt_system,c_ext=r.c_external_M,model=model,C_charge=r.C_fixed_M,obs=r.c_coion_M,sd=r.c_coion_sd,pred=pred,residual_log=rlog,absolute_error=abs(pred-r.c_coion_M),signed_error=pred-r.c_coion_M,fold_error=np.exp(abs(rlog)),observed_over_predicted=np.exp(rlog),sigma_log_conditional=sig,standardised_log_residual=rlog/sig,**extra)

def stats(g):
    r=g.residual_log.to_numpy(); s=g.sigma_log_conditional.to_numpy(); w=1/s**2
    return dict(n=len(g),mean_log_residual=np.mean(r),RMS_log=np.sqrt(np.mean(r*r)),weighted_RMS_log=np.sqrt(np.sum(w*r*r)/np.sum(w)),standardised_RMS_log=np.sqrt(np.mean((r/s)**2)),mean_absolute_error_M=g.absolute_error.mean(),geometric_mean_fold_error=np.exp(np.mean(np.abs(r))),max_fold_error=g.fold_error.max())



def main():
    OUT.mkdir(parents=True, exist_ok=True)
    D = A.sorption_data()
    rows=[]
    for r in D.itertuples():
        for model in ('ideal','Manning','species','weighted_closure'):
            pred=predict(r,model)
            if np.isfinite(pred): rows.append(row(r,model,pred))
    points=pd.DataFrame(rows); points.to_csv(OUT/'pointwise_errors.csv',index=False)
    summ=[]
    for (mem,salt,model),g in points.groupby(['membrane','salt','model'],sort=False): summ.append(dict(membrane=mem,salt=salt,model=model,**stats(g)))
    for model,g in points.groupby('model',sort=False): summ.append(dict(membrane='all',salt='all',model=model,**stats(g)))
    summary=pd.DataFrame(summ); summary.to_csv(OUT/'error_summary.csv',index=False)

    # Shared charge inputs replaced by predetermined common scenarios (not new measurements).
    rows=[]
    fixed={'Nafion117':3.96,'CR-61':3.0}
    for r in D.itertuples():
        for model in ('ideal','Manning','species'):
            p=predict(r,model,CA=fixed[r.membrane])
            if np.isfinite(p): rows.append(row(r,model,p,C_charge_used=fixed[r.membrane],scenario='common_per_membrane'))
    fixed_points=pd.DataFrame(rows); fixed_points.to_csv(OUT/'common_charge_pointwise.csv',index=False)
    fixed_summary=[]
    for model,g in fixed_points.groupby('model',sort=False):fixed_summary.append(dict(model=model,membrane='all',salt='all',**stats(g)))
    for (mem,salt,model),g in fixed_points.groupby(['membrane','salt','model'],sort=False):fixed_summary.append(dict(model=model,membrane=mem,salt=salt,**stats(g)))
    pd.DataFrame(fixed_summary).to_csv(OUT/'common_charge_summary.csv',index=False)

    # Genuine deletion of held-ion inventory from the charge estimator. Still not an independent IEC.
    rows=[]
    for scheme in ('leave_salt_out','leave_concentration_out'):
        for r in D.itertuples():
            train=D[D.membrane==r.membrane]
            if scheme=='leave_salt_out':train=train[train.salt_system!=r.salt_system]
            else:train=train[train.c_external_M!=r.c_external_M]
            charge=float(train.C_fixed_M.mean())
            for model in ('ideal','Manning','species'):
                p=predict(r,model,CA=charge)
                if np.isfinite(p): rows.append(row(r,model,p,scheme=scheme,training_n=len(train),C_charge_used=charge))
    hold=pd.DataFrame(rows);hold.to_csv(OUT/'holdout_predictions.csv',index=False)
    hs=[]
    for (scheme,model),g in hold.groupby(['scheme','model'],sort=False):hs.append(dict(scheme=scheme,model=model,**stats(g)))
    pd.DataFrame(hs).to_csv(OUT/'holdout_summary.csv',index=False)

    # Perturb external gamma and co-ion concentration without using CA in apparent inversion.
    rows=[]
    for r in D.itertuples():
        s=STOICH[r.salt_system]
        rhs=molar_activity_product(r.salt_system,r.c_external_M,solution_property(r.salt_system,r.c_external_M))
        def cap(c,g=1.):return s.z_g*(rhs*g**(s.nu_g+s.nu_c)/c**s.nu_c)**(1/s.nu_g)-s.z_c*c
        c_lo=max(r.c_coion_M-2*r.c_coion_sd,r.c_coion_M*.001);c_hi=r.c_coion_M+2*r.c_coion_sd
        rows.append(dict(membrane=r.membrane,salt=r.salt_system,c_ext=r.c_external_M,apparent=cap(r.c_coion_M),apparent_low_co2sd=cap(c_hi),apparent_high_co2sd=cap(c_lo),apparent_low_joint=cap(c_hi,.85),apparent_high_joint=cap(c_lo,1.15),negative_under_all_co2sd=cap(c_lo)<0,negative_under_all_joint=cap(c_lo,1.15)<0))
    neg=pd.DataFrame(rows);neg.to_csv(OUT/'apparent_charge_sign_sensitivity.csv',index=False)

    # Flagship ratio joint sensitivity, positively distributed multiplicative errors.
    # Both ion concentrations share the same water-volume multiplier. Sodium
    # content and water volume each have an assumed 5% coefficient of variation.
    # For the flagship chloride observation, allocate its reported marginal
    # concentration CV between independent water-volume and residual content terms.
    # Only this illustrative covariance decomposition is imposed; it is not measured.
    r=D[(D.membrane=='Nafion117')&(D.salt_system=='NaCl')&(D.c_external_M==.01)].iloc[0]
    co0=r.c_coion_M;ct0=r.C_fixed_M+co0;rhs=molar_activity_product('NaCl',.01,solution_property('NaCl',.01))
    rng=np.random.default_rng(20261127); z=rng.standard_normal((200000,3)); rows=[]
    for corr in (-.5,0.,.5):
        sigv=np.sqrt(np.log1p(.05**2)); signa=sigv
        logna=signa*z[:,0]-signa**2/2
        sigcl_total=np.sqrt(np.log1p((r.c_coion_sd/co0)**2))
        sigcl=np.sqrt(sigcl_total**2-sigv**2)
        logcl=sigcl*(corr*z[:,0]+np.sqrt(1-corr*corr)*z[:,1])-sigcl**2/2
        vol=np.exp(sigv*z[:,2]-sigv**2/2)
        ct=ct0*np.exp(logna)/vol;co=co0*np.exp(logcl)/vol
        ca=ct-co; app=rhs/co-co; ratio=ca/app
        for name,arr in [('charge_ratio',ratio),('charge_balance_M',ca),('apparent_charge_M',app)]:
            lo,med,hi=np.quantile(arr,[.025,.5,.975]);rows.append(dict(content_error_correlation=corr,quantity=name,q025=lo,median=med,q975=hi,n=len(arr),sigma_ln_counterion_content_assumed=signa,sigma_ln_coion_content_assumed=sigcl,sigma_ln_coion_concentration_reported=sigcl_total,sigma_ln_volume_assumed=sigv))
    mc=pd.DataFrame(rows);mc.to_csv(OUT/'flagship_joint_sensitivity.csv',index=False)

    # Deterministic flagship sensitivities include common hydration basis.
    fl=[]
    for label,co_scale,ct_scale,v,g in [('baseline',1,1,1,1),('chloride_minus_2sd',1-2*r.c_coion_sd/co0,1,1,1),('chloride_plus_2sd',1+2*r.c_coion_sd/co0,1,1,1),('water_volume_minus10pct',1,1,.9,1),('water_volume_plus10pct',1,1,1.1,1),('external_gamma_minus15pct',1,1,1,.85),('external_gamma_plus15pct',1,1,1,1.15),('one_ion_h_0p8',1,1,1,np.sqrt(.8)),('one_ion_h_1p2',1,1,1,np.sqrt(1.2))]:
        co=co0*co_scale/v;ct=ct0*ct_scale/v;ca=ct-co;app=rhs*g*g/co-co
        fl.append(dict(scenario=label,charge_balance=ca,apparent=app,ratio=ca/app))
    pd.DataFrame(fl).to_csv(OUT/'flagship_deterministic.csv',index=False)

    # One-at-a-time constitutive sensitivities (not physical uncertainty intervals).
    settings=[('baseline',1,1,1,1),('xi_minus15pct',.85,1,1,1),('xi_plus15pct',1.15,1,1,1),('counterion_h_0p8',1,.8,1,1),('counterion_h_1p2',1,1.2,1,1),('coion_h_0p8',1,1,.8,1),('coion_h_1p2',1,1,1.2,1),('accessible_fraction_0p8',1,1,1,.8),('accessible_fraction_0p9',1,1,1,.9)]
    rows=[]
    for label,xi,hg,hc,vol in settings:
        for r in D.itertuples():rows.append(row(r,'Manning',predict(r,'Manning',xi_scale=xi,hg=hg,hc=hc,vol=vol),scenario=label,xi_scale=xi,h_g=hg,h_c=hc,accessible_fraction=vol))
    sens=pd.DataFrame(rows);sens.to_csv(OUT/'constitutive_pointwise.csv',index=False)
    ss=[]
    for label,g in sens.groupby('scenario',sort=False):ss.append(dict(scenario=label,membrane='all',salt='all',**stats(g)))
    for (label,mem,salt),g in sens.groupby(['scenario','membrane','salt'],sort=False):ss.append(dict(scenario=label,membrane=mem,salt=salt,**stats(g)))
    pd.DataFrame(ss).to_csv(OUT/'constitutive_summary.csv',index=False)

    # Analytic transfer-activity compensation ridge at an observed NaCl or sulfate total.
    rows=[]
    for salt,cext in [('NaCl',.01),('Na2SO4',.1)]:
        r=D[(D.membrane=='Nafion117')&(D.salt_system==salt)&(D.c_external_M==cext)].iloc[0]
        s=STOICH[salt];co=r.c_coion_M;ct=(r.C_fixed_M+s.z_c*co)/s.z_g
        rhs=molar_activity_product(salt,cext,solution_property(salt,cext))
        for xi in np.linspace(1.1,5,120):
            Xi=r.C_fixed_M/(co/s.nu_c)
            gg=gamma_counterion(Xi,s,xi);gc=gamma_coion(Xi,s,xi)
            hc=((gg*ct)**s.nu_g*(gc*co)**s.nu_c/rhs)**(1/s.nu_c)
            check=predict(r,'Manning',xi_scale=xi/A.XI[r.membrane],hc=hc)
            assert abs(np.log(check/co))<1e-8
            rows.append(dict(salt=salt,c_ext=cext,xi=xi,h_counterion=1,h_coion_exactfit=hc,pred=check,obs=co))
    profile=pd.DataFrame(rows);profile.to_csv(OUT/'compensation_profile.csv',index=False)
    # Benchmark printed vs hypothesized source value: never silently correct.
    val=A.validation();val['ratio_to_printed']=val.our_model/val.published_raw;val['relative_error_printed_pct']=100*(val.ratio_to_printed-1);val['relative_error_hypothesis_pct']=100*(val.ratio-1);val.to_csv(OUT/'benchmark_both_interpretations.csv',index=False)

    meta={'fixed_scenarios_M':fixed,'seed':20261127,'MC_n':200000,'negative_baseline':int((neg.apparent<0).sum()),'negative_co2sd':int(neg.negative_under_all_co2sd.sum()),'negative_co2sd_gamma15':int(neg.negative_under_all_joint.sum()),'weights':'s_i=reported coion SD/observed coion; w_i=1/s_i^2; conditional descriptive weights only','holdout':'training average CA for same membrane, excluding held salt or held concentration across all salts; no held inventory input','MC_status':'assumed content/volume dispersions; sensitivity quantiles, not confidence intervals'}
    (OUT/'metadata.json').write_text(json.dumps(meta,indent=2)+'\n')
    print(f"Charge sensitivity: {len(points)} pointwise model comparisons, "
          f"{len(hold)} held-condition predictions and {len(profile)} compensation points.")
    print(f"Apparent-charge negative counts: {meta['negative_baseline']} baseline, "
          f"{meta['negative_co2sd']} with co-ion variation, "
          f"{meta['negative_co2sd_gamma15']} with activity variation.")
    print("Saved charge, covariance and conditional error tables to results/charge/.")



if __name__ == '__main__':
    main()
