"""Conditional Li/Na equilibrium with independently specified selective capacity.

The selective fraction s=C_sel/C_A is a chemical input. It is not inferred
from Manning condensation. The population weight w=C_sel/(C_A+c_coion)
accounts for dilution by nonselective salt uptake. All concentrations are per
litre of membrane water; the model contains monovalent Li, Na and co-ions.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import brentq
from scipy.special import expit, logit

R_KJ_MOL_K = 8.31446261815324e-3
RT_KJ_MOL = R_KJ_MOL_K * 298.15


def _result(value):
    value = np.asarray(value)
    return float(value) if value.ndim == 0 else value


def _bounded(value, name, lower, upper, *, interior=False):
    a = np.asarray(value, dtype=float)
    outside = (a <= lower) | (a >= upper) if interior else (a < lower) | (a > upper)
    if np.any(~np.isfinite(a) | outside):
        bounds = '<' if interior else '<='
        raise ValueError(f'{name} requires {lower} {bounds} {name} {bounds} {upper}')
    return a


def _positive(value, name, *, allow_infinity=False):
    a = np.asarray(value, dtype=float)
    invalid = np.isnan(a) | (a <= 0)
    if not allow_infinity:
        invalid |= ~np.isfinite(a)
    if np.any(invalid):
        raise ValueError(f'{name} must be positive' + ('' if allow_infinity else ' and finite'))
    return a


def population_weight(selective_fraction, fixed_charge_M=1., coion_M=0.):
    """Return w from independent s, hydrated charge and monovalent co-ion uptake."""
    s = _bounded(selective_fraction, 'selective_fraction', 0., 1.)
    charge = _positive(fixed_charge_M, 'fixed_charge_M')
    coion = np.asarray(coion_M, dtype=float)
    if np.any(~np.isfinite(coion) | (coion < 0)):
        raise ValueError('coion_M must be finite and nonnegative')
    return _result(s * charge / (charge + coion))


def _fractions(K_ex, y, w, q, Gamma_f):
    K = _positive(K_ex, 'K_ex', allow_infinity=True)
    y = _bounded(y, 'y', 0., 1.)
    w = _bounded(w, 'w', 0., 1.)
    q = _positive(q, 'q')
    gamma = _positive(Gamma_f, 'Gamma_f')
    K, y, w, q, gamma = np.broadcast_arrays(K, y, w, q, gamma)
    with np.errstate(divide='ignore', invalid='ignore'):
        free_log_odds = np.log(q) + logit(y)
        selective_log_odds = np.log(K) + np.log(gamma) + free_log_odds
    f, fc = expit(free_log_odds), expit(-free_log_odds)
    x, xc = expit(selective_log_odds), expit(-selective_log_odds)
    # Resolve the pure-feed endpoints before using the formal infinite-K limit.
    x = np.where(y == 0, 0., np.where(y == 1, 1., x))
    xc = np.where(y == 0, 1., np.where(y == 1, 0., xc))
    return y, w, f, fc, x, xc


def populations(K_ex, y, w, q=1., Gamma_f=1.):
    """Return free, selective, and total membrane lithium fractions (f,x,p).

    Parameters accept NumPy broadcasting. K_ex may be +infinity for a
    reservoir limit. A finite bath requires finite K_ex. If only the free
    membrane activity ratio changes, q*Gamma_f must be held fixed.
    """
    _, w, f, _, x, _ = _fractions(K_ex, y, w, q, Gamma_f)
    return tuple(_result(a) for a in (f, x, (1-w)*f+w*x))


def separation_factor(K_ex, y, w, *, q=1., Gamma_f=1.):
    """Analytical equilibrium Li/Na selectivity at the final reservoir y."""
    _bounded(y, 'y', 0., 1., interior=True)
    y, w, f, fc, x, xc = _fractions(K_ex, y, w, q, Gamma_f)
    with np.errstate(divide='ignore', invalid='ignore'):
        alpha = ((1-y)/y) * ((1-w)*f+w*x) / ((1-w)*fc+w*xc)
    return _result(alpha)


def ceiling(y, w, *, q=1.):
    """Model-conditional strong-exchange limit; infinite when all ions are selective."""
    y = _bounded(y, 'y', 0., 1., interior=True)
    w = _bounded(w, 'w', 0., 1.)
    q = _positive(q, 'q')
    with np.errstate(divide='ignore'):
        alpha = q + w/(1-w) * (1-y+q*y)/y
    return _result(alpha)


def required_K(alpha, y, w, *, q=1., Gamma_f=1.):
    """Unique finite positive exchange constant for a scalar target, or None.

    None means the target is outside the finite-exchange interval, or w=0
    makes exchange unidentifiable. For w=0 the achieved selectivity is q for
    every exchange constant; no unique required affinity exists.
    """
    target = float(_positive(alpha, 'alpha'))
    y = float(_bounded(y, 'y', 0., 1., interior=True))
    w = float(_bounded(w, 'w', 0., 1.))
    q = float(_positive(q, 'q'))
    gamma = float(_positive(Gamma_f, 'Gamma_f'))
    if w == 0:
        return None
    f, _, _ = populations(1., y, w, q, gamma)
    p = float(expit(np.log(target)+logit(y)))
    x = (p-(1-w)*f)/w
    tol = 8*np.finfo(float).eps
    if x <= tol or x >= 1-tol:
        return None
    return x/(1-x) * (1-y)/(gamma*q*y)


def required_energy(alpha, y, w, *, q=1., Gamma_f=1., temperature_K=298.15):
    """Standard exchange free energy in kJ/mol for a scalar finite target."""
    temperature = float(_positive(temperature_K, 'temperature_K'))
    K = required_K(alpha, y, w, q=q, Gamma_f=Gamma_f)
    return None if K is None else -R_KJ_MOL_K*temperature*np.log(K)


def solve_finite_bath(total_Li_mol, total_Na_mol, bath_volume_L,
                      membrane_water_L, fixed_charge_M, coion_M,
                      selective_fraction, K_ex, *, q=1., Gamma_f=1.):
    """Conserve both elements with prescribed hydration, co-ion uptake and s.

    Total inventories include initial bath AND membrane ions. In particular,
    a sodium-preloaded membrane adds C_plus*membrane_water_L moles of sodium.
    The scalar solution is the final bath composition, not the initial feed.
    Fixed phase volumes and monovalent exchange keep the prescribed total
    membrane counter-ion population constant. No transport or elution model
    is implied. Selectivity is NaN for a pure-element final bath.
    """
    Li, Na = float(total_Li_mol), float(total_Na_mol)
    if not np.isfinite([Li, Na]).all() or min(Li, Na) < 0:
        raise ValueError('element inventories must be finite and nonnegative')
    bath_volume = float(_positive(bath_volume_L, 'bath_volume_L'))
    membrane_volume = float(_positive(membrane_water_L, 'membrane_water_L'))
    charge = float(_positive(fixed_charge_M, 'fixed_charge_M'))
    K = float(_positive(K_ex, 'K_ex'))
    w = float(population_weight(selective_fraction, charge, coion_M))
    n_mem = (charge+float(coion_M))*membrane_volume
    n_bath = Li+Na-n_mem
    if n_bath <= 0:
        raise ValueError('total inventory must fill the membrane and leave a positive bath')

    def balance(y):
        return y*n_bath+populations(K, y, w, q, Gamma_f)[2]*n_mem-Li

    y = float(brentq(balance, 0., 1., xtol=np.finfo(float).tiny, rtol=1e-13))
    f, x, p = populations(K, y, w, q, Gamma_f)
    li_mem, na_mem = p*n_mem, (1-p)*n_mem
    li_bath, na_bath = y*n_bath, (1-y)*n_bath
    return dict(y_final=y, f=f, x=x, w=w,
                selective_fraction=float(selective_fraction),
                Li_bath_mol=li_bath, Na_bath_mol=na_bath,
                Li_membrane_mol=li_mem, Na_membrane_mol=na_mem,
                bath_cations_M=n_bath/bath_volume,
                alpha=separation_factor(K,y,w,q=q,Gamma_f=Gamma_f) if 0<y<1 else np.nan,
                Li_balance_error_mol=li_bath+li_mem-Li,
                Na_balance_error_mol=na_bath+na_mem-Na)
