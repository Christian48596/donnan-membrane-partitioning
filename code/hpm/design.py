"""Identifiability and prospective power for conditional partition responses.

The residual response columns are mean potential (-z), Born transfer (z²/r),
variance (z²/2), and co-ion Manning error (z²/Z_g² for co-ions only). All
mechanisms share one salinity basis. These are prospective diagnostic models,
not fits establishing potential variance in the sorption observations.

Born radii are illustrative and measured in nm. Covariance describes paired
counter-ion/co-ion log errors at one salt and concentration; different
conditions are independent. Numerical simulations treat that covariance shape
as known and estimate a common variance scale through the nested-model F test.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Mapping

import numpy as np
from scipy.linalg import solve_triangular
from scipy.stats import f as f_distribution

ION = {"Na": (1, .102), "Mg": (2, .072), "Cl": (-1, .181), "SO4": (-2, .230)}
SALTS = (("Na", "Cl"), ("Mg", "Cl"), ("Na", "SO4"), ("Mg", "SO4"))
BASIS_NAMES = ("log", "sqrt", "log_quadratic", "free_levels")


@dataclass(frozen=True)
class DesignMatrices:
    """Whitened nested designs and their unwhitened ion responses.

    Rows have (salt index, ionic-strength index, chemical identity). Response
    columns are mean, Born, variance and Manning error, in that order.
    ``cholesky`` is the lower factor of the relative observation covariance;
    multiplying a whitened vector by it restores observation coordinates.
    """
    rows: tuple[tuple[int, int, str], ...]
    cholesky: np.ndarray
    null: np.ndarray
    alternative: np.ndarray
    responses: np.ndarray


def _ionic_strengths(I):
    I = np.asarray(I, dtype=float)
    if (I.ndim != 1 or len(I) < 2 or not np.all(np.isfinite(I))
            or np.any(I <= 0) or np.any(np.diff(I) <= 0)):
        raise ValueError("ionic strengths must be finite, positive, strictly increasing, and contain at least two points")
    return I


def salinity_basis(I, name="free_levels"):
    """Return a shared salinity basis that vanishes at the first strength."""
    I = _ionic_strengths(I)
    if name == "log":
        return np.log(I / I[0])[:, None]
    if name == "sqrt":
        return (np.sqrt(I) - np.sqrt(I[0]))[:, None]
    if name == "log_quadratic":
        v = np.log(I / I[0])
        return np.column_stack([v, v * v])
    if name == "free_levels":
        return np.eye(len(I))[:, 1:]
    raise ValueError(f"unknown salinity basis {name!r}; choose from {BASIS_NAMES}")


def build_design(I, basis_name="free_levels", n_salts=4, both_signs=True,
                 radii: Mapping[str, float] | None = None, rho=0.):
    """Construct nuisance and variance-augmented designs with covariance whitening.

    Salt order is NaCl, MgCl2, Na2SO4, MgSO4. ``n_salts`` selects the
    corresponding leading subset. Ion-identity offsets are shared across salts.
    Radius overrides use the chemical identities in ``ION``. Co-ion-only designs
    have no counter-ion/co-ion pairs and therefore require ``rho=0``.
    """
    I = _ionic_strengths(I)
    if isinstance(n_salts, (bool, np.bool_)) or not isinstance(n_salts, (int, np.integer)) or not 1 <= n_salts <= len(SALTS):
        raise ValueError("n_salts must be an integer from 1 to 4")
    if not isinstance(both_signs, (bool, np.bool_)):
        raise ValueError("both_signs must be boolean")
    if not np.isfinite(rho) or not -1 < rho < 1:
        raise ValueError("paired-error correlation must be finite and strictly between -1 and 1")
    if not both_signs and rho != 0:
        raise ValueError("paired-error correlation requires both charge signs")
    radii = {} if radii is None else dict(radii)
    if set(radii) - set(ION):
        raise ValueError("radius overrides must use known chemical identities")
    if any(not np.isfinite(r) or r <= 0 for r in radii.values()):
        raise ValueError("Born radii must be finite and positive")

    rows = tuple((si, j, ion)
                 for si, (cation, anion) in enumerate(SALTS[:n_salts])
                 for j in range(len(I))
                 for ion in ((cation, anion) if both_signs else (anion,)))
    identities = sorted({row[2] for row in rows})
    offsets = np.array([[float(ion == identity) for identity in identities]
                        for _, _, ion in rows])
    B = salinity_basis(I, basis_name)
    responses = np.array([
        [-ION[ion][0], ION[ion][0] ** 2 / radii.get(ion, ION[ion][1]),
         ION[ion][0] ** 2 / 2,
         float(ION[ion][0] < 0) * ION[ion][0] ** 2 / ION[SALTS[si][0]][0] ** 2]
        for si, _, ion in rows])
    terms = [np.array([responses[k, t] * B[j]
                       for k, (_, j, _) in enumerate(rows)]) for t in range(4)]
    null = np.column_stack([offsets, terms[0], terms[1], terms[3]])
    alternative = np.column_stack([null, terms[2]])
    covariance = np.eye(len(rows))
    if both_signs:
        for k in range(0, len(rows), 2):
            covariance[k, k + 1] = covariance[k + 1, k] = rho
    L = np.linalg.cholesky(covariance)
    return DesignMatrices(rows, L, solve_triangular(L, null, lower=True),
                          solve_triangular(L, alternative, lower=True), responses)


def column_space(X):
    """Return an orthonormal column-space basis and numerical matrix rank."""
    X = np.asarray(X, dtype=float)
    if X.ndim != 2 or min(X.shape) == 0 or not np.all(np.isfinite(X)):
        raise ValueError("matrix must be finite, two dimensional and nonempty")
    u, s, _ = np.linalg.svd(X, full_matrices=False)
    rank = int(np.sum(s > max(X.shape) * np.finfo(float).eps * s[0]))
    return u[:, :rank], rank


def identifiability_diagnostics(I, basis_name="free_levels", n_salts=4,
                                both_signs=True, radii=None, rho=0.):
    """Report rank gains and normalized, nuisance-projected singular values.

    Each whitened variance column is normalized before nuisance projection.
    Informative singular values are dimensionless design diagnostics, not
    confidence intervals. A zero added rank makes a variance test undefined.
    """
    d = build_design(I, basis_name, n_salts, both_signs, radii, rho)
    Q0, r0 = column_space(d.null)
    _, r1 = column_space(d.alternative)
    V = d.alternative[:, d.null.shape[1]:]
    V = V / np.linalg.norm(V, axis=0)
    residual = V - Q0 @ (Q0.T @ V)
    values = np.linalg.svd(residual, compute_uv=False)
    informative = values[values > 1e-10]
    return dict(basis=basis_name, n_salts=n_salts, both_signs=bool(both_signs),
                rho=float(rho), n_obs=len(d.rows), rank_null=r0, rank_alt=r1,
                variance_rank_gain=r1 - r0, residual_df=len(d.rows) - r1,
                smin_informative=float(min(informative)) if len(informative) else 0.,
                smax_informative=float(max(informative)) if len(informative) else 0.)


def _simulation_settings(trials, sigma, alpha):
    if isinstance(trials, (bool, np.bool_)) or not isinstance(trials, (int, np.integer)) or trials <= 0:
        raise ValueError("trials must be a positive integer")
    if not np.isfinite(sigma) or sigma <= 0 or not np.isfinite(alpha) or not 0 < alpha < 1:
        raise ValueError("positive finite log-noise and test level strictly between zero and one required")


def _profile_power(d, psi, *, trials, sigma, alpha, seed, manning_error_ratio):
    _simulation_settings(trials, sigma, alpha)
    if not np.isfinite(manning_error_ratio):
        raise ValueError("Manning-error ratio must be finite")
    Q0, r0 = column_space(d.null)
    Q1, r1 = column_space(d.alternative)
    gain, df = r1 - r0, len(d.rows) - r1
    if gain <= 0 or df <= 0:
        return dict(power=float("nan"), rejections=None,
                    wilson_low=float("nan"), wilson_high=float("nan"),
                    df_gain=gain, df_residual=df, test_defined=False)
    mu = np.array([(d.responses[k, 2] + manning_error_ratio * d.responses[k, 3]) * psi[j]
                   for k, (_, j, _) in enumerate(d.rows)])
    mu = solve_triangular(d.cholesky, mu, lower=True)
    rng = np.random.default_rng(seed)
    Y = mu[:, None] + sigma * rng.standard_normal((len(d.rows), trials))
    rss0 = np.sum((Y - Q0 @ (Q0.T @ Y)) ** 2, axis=0)
    rss1 = np.sum((Y - Q1 @ (Q1.T @ Y)) ** 2, axis=0)
    F = np.maximum(0., rss0 - rss1) / gain / (rss1 / df)
    n = int(np.sum(F > f_distribution.ppf(1 - alpha, gain, df)))
    p = n / trials
    z = 1.95996398454  # 95% Wilson interval for Monte Carlo rejection fractions.
    denominator = 1 + z * z / trials
    center = (p + z * z / (2 * trials)) / denominator
    half = z * np.sqrt(p * (1 - p) / trials + z * z / (4 * trials ** 2)) / denominator
    return dict(power=p, rejections=n, wilson_low=center - half,
                wilson_high=center + half, df_gain=gain, df_residual=df,
                test_defined=True)


def simulate_power(I, amplitude=1., onset=1., rho=0., radii=None,
                   trials=3000, seed=0, *, n_salts=4, both_signs=True,
                   sigma=.1, alpha=.05, manning_error_ratio=.5):
    """Simulate a prescribed onset alternative with a free-change salinity basis.

    psi2(I)=amplitude*max(0,log10(I/onset)). The flexible basis plus offsets
    contains this alternative and the prescribed Manning nuisance exactly.
    The onset must be at or above the reference strength, where all fitted
    salinity changes vanish; no salt-dependent constant nuisance is inferred.
    Errors are generated in whitened coordinates. No observational data enter.
    """
    I = _ionic_strengths(I)
    if not np.isfinite(amplitude) or amplitude < 0 or not np.isfinite(onset) or onset <= 0:
        raise ValueError("amplitude must be finite and nonnegative; onset must be finite and positive")
    if onset < I[0]:
        raise ValueError("onset must not precede the reference ionic strength in this reference-fixed response model")
    d = build_design(I, "free_levels", n_salts, both_signs, radii, rho)
    psi = amplitude * np.maximum(0., np.log10(I / onset))
    result = _profile_power(d, psi, trials=trials, sigma=sigma, alpha=alpha,
                            seed=seed, manning_error_ratio=manning_error_ratio)
    info = identifiability_diagnostics(I, "free_levels", n_salts, both_signs, radii, rho)
    return dict(amplitude=amplitude, onset_M=onset, rho=rho, Imax_M=float(max(I)),
                trials=trials, sigma_log=sigma,
                smin_informative=info["smin_informative"], **result)


def simulate_smooth_power(I, basis_name, endpoint=.5, rho=0., trials=3000,
                          seed=0, *, sigma=.1, alpha=.05, manning_error_ratio=.5):
    """Compare bases with smooth truth exactly represented by each alternative.

    The square-root basis uses a square-root ramp; all other bases use the
    same logarithmic ramp. Each has the prescribed endpoint psi2 and zero
    reference effect. This separates flexibility costs from onset misspecification.
    """
    I = _ionic_strengths(I)
    if not np.isfinite(endpoint) or endpoint < 0:
        raise ValueError("endpoint effect must be finite and nonnegative")
    d = build_design(I, basis_name, 4, True, rho=rho)
    ramp = np.sqrt(I) - np.sqrt(I[0]) if basis_name == "sqrt" else np.log(I / I[0])
    psi = endpoint * ramp / ramp[-1]
    result = _profile_power(d, psi, trials=trials, sigma=sigma, alpha=alpha,
                            seed=seed, manning_error_ratio=manning_error_ratio)
    return dict(basis=basis_name, truth_shape="sqrt" if basis_name == "sqrt" else "log",
                endpoint_psi2=endpoint, rho=rho, trials=trials, **result)
