# Models and numerical conventions

The calculations describe equilibrium uptake in negatively charged membranes.
The measured comparison contains six membrane/salt series with five external
concentrations each. [Data provenance](../data/README.md) distinguishes
observations, source-model predictions and conditional model inputs.

## Concentrations and charge

Superscripts $m$ and $s$ denote sorbed membrane water and external solution.
Concentrations are mol/L of the corresponding phase. $C_A$ is the positive
magnitude of negative polymer charge, expressed as mol of elementary charges
per litre of sorbed water. Mobile species with signed charges $z_i$ satisfy

$$\sum_i z_i c_i^m=C_A.$$

Baseline values of $C_A$ come from source ion balances. They are not fitted to
co-ion uptake, but share the underlying ion-content measurements and hydration
basis with that uptake. Association conserves charge, so total elemental
inventories give the same balance when all retained species are counted.

A fixed dry ion-exchange capacity and a fixed hydrated concentration are
different assumptions. Independent dry IEC and water uptake $w_u$ would give
$C_A=\mathrm{IEC}\,\rho_w/w_u$ on consistent mass units. The included inputs do
not contain a complete independent IEC/hydration/counter-ion covariance
dataset. Common-charge scenarios and assumed covariance calculations therefore
remain sensitivity tests.

## Species equilibrium and standard states

With $\psi_D=F(\phi_m-\phi_s)/(RT)$ and
$h_i=\exp[-(\mu_i^{m,\circ}-\mu_i^{s,\circ})/(RT)]$,

$$\frac{c_i^m}{c_i^s}=h_i\frac{\gamma_i^s}{\gamma_i^m}
\exp(-z_i\psi_D).$$

Activities use $a_i=\gamma_i c_i/c^\circ$, with $c^\circ=1$ mol/L and
phase-specific standard chemical potentials. The baseline uses $h_i=1$;
transfer sensitivities change it explicitly. Only the product of transfer and
activity factors is identified by a single partition measurement. Measuring
uptake alone cannot separate $h_i$ from $\gamma_i^m$.

For a neutral pair, $k_P=h_P\gamma_P^s/\gamma_P^m$. Neutrality removes its
Donnan factor but does not require $k_P=1$.

## Fully dissociated binary models

For positive valence magnitudes $Z_g,Z_c$ and formula stoichiometries
$\nu_g,\nu_c$, with $\nu_g Z_g=\nu_c Z_c$, the membrane formula-salt
concentration $C_m$ gives

$$c_g^m=C_A/Z_g+\nu_g C_m,\qquad c_c^m=\nu_c C_m.$$

The ideal membrane closure sets membrane activity coefficients to one.
Manning/Donnan instead uses $\Xi=C_A/C_m$ and the Manning parameter $\xi$:

$$D_M=\Xi+Z_g Z_c\xi(\nu_g+\nu_c),$$

$$\gamma_g^m=
\frac{\Xi/(Z_g\xi)+Z_g\nu_g}{\Xi+Z_g\nu_g}
\exp\!\left[-\frac{\Xi}{2D_M}\right],\qquad
\gamma_c^m=\exp\!\left[-\frac{\Xi}{2D_M}
\left(\frac{Z_c}{Z_g}\right)^2\right].$$

The reference parameters are $\xi=3.1$ for Nafion 117 and $1.83$ for CR-61.
These condensed-regime expressions assume $Z_g\xi>1$. The salt-equilibrium
product is solved self-consistently in `code/hpm/manning.py` using a positive
logarithmic concentration and Brent's method. Chloride uptake in MgCl₂ equals
$2C_m$; the fully dissociated co-ion uptake for the other salts equals $C_m$.

## External activities

Binary Pitzer activities are evaluated at 298.15 K. Both the molality argument
and its coefficient are converted for the concentration-based equations:

$$m=\frac{C_s}{\rho_s-C_sM_s},\qquad
\gamma_{\pm,c}=\gamma_{\pm,m}(m)
\frac{\rho_w}{\rho_s-C_sM_s}.$$

Here $M_s$ is kg/mol, densities are kg/L and
$\rho_w=0.9970474$ kg/L. The concentration-scale coefficient is normalized to
one at infinite dilution, with the corresponding standard-state conversion
absorbed in $\mu^\circ$; the dimensionless activity uses $c^\circ=1$ mol/L.

| Salt | $\beta_0$ | $\beta_1$ | $C_\phi$ | $\beta_2$ |
| --- | ---: | ---: | ---: | ---: |
| NaCl | 0.0765 | 0.2664 | 0.00127 | 0 |
| MgCl₂ | 0.35235 | 1.6815 | 0.00519 | 0 |
| Na₂SO₄ | 0.01958 | 1.113 | 0.00497 | 0 |
| MgSO₄ | 0.221 | 3.343 | 0.025 | -37.23 |
| LiCl | 0.1494 | 0.3074 | 0.00359 | 0 |
| CaCl₂ | 0.3159 | 1.614 | -0.00034 | 0 |

The constants are $A_\phi=0.3915$ and $b=1.2$ on the molal scale.
$\alpha_1=2$ for salts with a monovalent ion; MgSO₄ uses
$\alpha_1=1.4$, $\alpha_2=12$. See `code/hpm/pitzer.py` and
`code/hpm/properties.py` for the dimensional conventions.

NaCl and sulfate densities and paired fractions are interpolated from the
included source tables. MgCl₂ uses the explicitly approximate constant apparent
molar volume 19.77 mL/mol. The experimental calculation spans 0.01–1 mol/L
formula salt. Property interpolation limits and strict-mode validation are
implemented in `code/hpm/properties.py`; a strict property request does not
silently approve an approximate density.

Mixed LiCl/NaCl external activity ratios are tabulated separately from the
published mixture coefficients of El Guendouzi et al. A common chloride
coefficient cancels, giving
$\gamma_{\rm Li}/\gamma_{\rm Na}=(\gamma_{\pm,\rm LiCl}/
\gamma_{\pm,\rm NaCl})^2$ within the same mixture. This does not determine
membrane free-ion preference without membrane activities and transfer factors.

## Sulfate association and transfer

Retained species are Mg²⁺, SO₄²⁻ and neutral MgSO₄, or Na⁺, SO₄²⁻ and
charged NaSO₄⁻. All charged species share one Donnan potential and enter
charge balance. The observed quantity is analytical total sulfate: free
sulfate plus sulfate in pairs.

The statewise calculation reconstructs an effective association parameter
from conductivity-derived external paired fractions and Truesdell–Jones
species activities. It transfers that parameter at each external state while
enforcing the association cycle

$$\frac{K_a^m}{K_a^s}=\frac{h_P}{h_g h_{\rm SO_4}}.$$

This statewise parameter is not an independently measured thermodynamic
constant. A separate calculation uses one concentration-independent
association parameter for each salt, calibrated only to the five reservoir
states by the geometric mean of their effective $K_a$. The resulting
reference values are approximately 28.691 for Na₂SO₄ and 246.042 for MgSO₄
on the stated dimensionless activity convention. These are conditional
activity-model fits, not measured universal constants.

Generalized Manning membrane activities follow Sujanani et al., SI S39/S40.
The weighted comparator evaluates SI S57/S70 with equal paired fractions
in both phases. It does not reproduce the source authors' fitted membrane
paired fractions. Fully dissociated Pitzer, fully dissociated Truesdell–Jones,
statewise species and constant-$K_a$ calculations are exported separately,
so changing external activities can be distinguished from resolving species.

Neutral MgSO₄ transfer is varied over $k_P=0.2$–1.2, with illustrative
paired-fraction multipliers 0.8–1.2 and charged-species activity multipliers
0.85–1.15. Pair-transfer energies use $\Delta\mu_P^\circ=-RT\ln k_P$
under unit neutral activity coefficients. The association cycle is preserved
when transfer factors change. Common and membrane-specific profile fits,
pointwise bounds and sensitivity scenarios are written to `results/sulfate/`.
These ranges are not confidence intervals on a calibrated uncertainty model.

## Charge, residuals and compensation

For every observation,

$$r_i=\ln(c_i^{\rm obs}/c_i^{\rm pred}),\qquad
\sigma_{\ln,i}\simeq\sigma_{c,i}/c_i^{\rm obs},\qquad
w_i=1/\sigma_{\ln,i}^2.$$

The summaries distinguish $\sqrt{\sum_i r_i^2/n}$,
$\sqrt{\sum_i w_i r_i^2/\sum_i w_i}$ and
$\sqrt{\sum_i(r_i/\sigma_{\ln,i})^2/n}$. The last quantity is a
standardized residual descriptor, not a reduced chi-square with inferred
model degrees of freedom. These weights condition on the charge input;
they do not incorporate its shared measurement errors.

`results/charge/` contains absolute and fold errors, common-per-membrane
charge scenarios (3.96 and 3.0 mol/L), and holdouts that estimate charge using
only other salts or concentrations of the same membrane. Held observations
are excluded from that charge estimator; the remaining charge information
still comes from sorption, not independent IEC measurements. The flagship
covariance calculation assumes content/volume errors and reports sensitivity
quantiles rather than empirical confidence limits.

Constitutive scenarios change $\xi$ by ±15%, an individual transfer factor to
0.8 or 1.2, or accessible-water fraction to 0.8 or 0.9. For accessible fraction
$v$, the internal calculation uses $C_A/v$ and the predicted concentration is
returned to the original sorbed-water basis by multiplication by $v$.
A compensation profile reports the co-ion transfer factor that reproduces
one uptake value as $\xi$ changes. The sulfate profile deliberately uses the
fully dissociated diagnostic closure, not an identified sulfate chemistry.

Apparent charge is the signed inversion of the ideal binary model. Negative
values are retained: they mean that this closure cannot fit the observation
with a negative polymer charge. The cross-salt illustration transfers the
NaCl-derived apparent charge at 0.01 mol/L to MgCl₂.

## Screening and mechanism identifiability

Mobile ionic strength is $I=\frac12\sum_i z_i^2c_i$; it excludes immobile
polymer charge and neutral pairs. The dilute Debye reference uses relative
permittivity 78.3, 298.15 K and illustrative ion diameter 0.30 nm. It is not
a measured screening length inside the membrane.

The linear diagnostic includes shared ion offsets, mean-potential,
radius-weighted Born and potential-variance responses, with a
co-ion Manning-error nuisance response included in every rank/power analysis. Salinity bases include a single logarithmic
or square-root term, two logarithmic terms and four free salinity changes.
The co-ion variance response remains in the specified nuisance span for
these bases; this is more specific than claiming that all possible models
are unidentifiable.

The prospective design uses both charge signs in three or four salts at five
matched ionic strengths from 0.1 to 3 mol/L. Formula concentrations are
0.1–3 M NaCl, 0.0333–1 M MgCl₂/Na₂SO₄ and 0.025–0.75 M MgSO₄.
Sulfate totals are treated as species channels only for a favorable structural
information test; the existing analytical totals do not supply these free-ion
observations directly.

The reference synthetic alternative is
$\psi_2(I)=\max[0,\log_{10}(I/(1\;\mathrm{mol\,L^{-1}}))]$, with Gaussian
log-noise standard deviation 0.10. The co-ion baseline error has
amplitude $0.5\psi_2$. Nested-model tests use numerical rank degrees of
freedom; undefined tests remain undefined. The four-salt reference power
with this nuisance response is approximately 0.484 over the feasible window.
Robustness calculations vary effect size, onset, within-condition error
correlation, radii and salinity basis. Exported informative singular values
measure variance directions after nuisance projection and column scaling.
Power and its Monte Carlo intervals describe the assumed design, not evidence
that a variance mechanism exists.

## Independent selective capacity and Li/Na exchange

For Li⁺ and Na⁺ the common Donnan factor cancels. Define the chemically
selective fraction of the charge capacity as $s=C_{\rm sel}/C_A$ and its
weight among all counter-ions as

$$w=\frac{C_{\rm sel}}{C_A+c_-}=\frac{s}{1+c_-/C_A}.$$

$s$ is an independent model input, not a Manning condensed fraction. The
reference illustration uses $s=0.6774193548$; its numerical value carries no
claim that Nafion has this selective population.

Let $y$ be the reservoir Li fraction, $q$ the free-ion Li/Na concentration
preference, $\Gamma_f$ the free-population activity-coefficient ratio and
$K_{\rm ex}$ the selective/free exchange constant. With ideal mixing in the
selective population,

$$f=\frac{qy}{1-y+qy},\qquad
x=\frac{K_{\rm ex}\Gamma_f f}{1-f+K_{\rm ex}\Gamma_f f},\qquad
p=wx+(1-w)f,$$

$$\alpha=\frac{1-y}{y}\frac{p}{1-p}.$$

Here $f,x,p$ are Li fractions in the free, selective and total membrane
counter-ion populations. The conventions give
$\Gamma_f=\gamma_{\rm Li,f}^m/\gamma_{\rm Na,f}^m$ and
$q\Gamma_f=(h_{\rm Li}/h_{\rm Na})(\gamma_{\rm Li}^s/\gamma_{\rm Na}^s)$.
When varying only the free membrane activity ratio, the sensitivity table holds
$q\Gamma_f$ fixed; independent variation would represent additional changes
in solution activities or transfer. For $w<1$, the strong-exchange limit is

$$\alpha_\infty=\frac{q+w(1-y)/y}{1-w}.$$

For $q=1$ this reduces to $1+w/[y(1-w)]$. Limits such as 5.2, 22 and 211
therefore follow from the specified capacity and feed composition; they are
not measured membrane selectivities or general bounds from condensation.
If $w=0$, $\alpha=q$ independently of $K_{\rm ex}$.

For the selective population alone, the same equations give

$$\alpha_{\rm sel}=\frac{1-y}{y}\frac{x}{1-x}
=K_{\rm ex}\Gamma_f q.$$

This is also the total-population result for $w=1$. Figure 5 includes it
as a reference to show how adding the free population changes selectivity.
It retains the specified exchange and activity assumptions; it is not a
model with all thermodynamic constraints removed.

The standard exchange free energy is $\Delta G_{\rm ex}^{\circ}=-RT\ln
K_{\rm ex}$ for Li in the free population exchanging with Na in the selective
population. It compares both ions in both environments. Hydration,
dehydration and interactions with the membrane enter through their relative
standard-state contributions to exchange and transfer. An isolated Li binding
energy cannot be substituted for this relative exchange free energy. A
favourable affinity must also act over enough selective capacity to produce
the desired total-population enrichment.

Sensitivity maps vary $w$, $q$ and $\Gamma_f$, including small selective
populations. Finite-bath calculations conserve Li and Na inventories in bath
and membrane and use the final bath composition in the selectivity definition.
The example starts with 1 mmol Li and 99 mmol Na in a 1 L bath and a
sodium-preloaded membrane holding 40 mmol Na in 0.01 L of sorbed water.
Absolute uptake, equilibrium enrichment and the fraction of initial feed Li
transferred are reported separately. Their prescribed capacity and co-ion
uptake do not constitute a transport or regeneration model.

### Constructed binary design example

`results/lithium/design_example.csv` specifies elemental Li at 100 mg/L and
Na at 50,000 mg/L, using molar masses 6.94 and 22.98976928 g/mol. These are
element masses per solution volume, not salt masses or mass-fraction ppm.
The corresponding concentrations are 0.01440922 and 2.17488046 mol/L, giving
$y=0.00658168812$. At 298.15 K the scenario independently prescribes $s=0.1$
and $q=\Gamma_f=1$. It does not infer these quantities from the constructed
feed, Nafion measurements or Manning condensation.

With $c_-/C_A=0$, $w=0.1$ and the conditional strong-exchange ceiling is
17.881856. The inverse equilibrium calculation gives:

| Target $\alpha$ | Required $K_{\rm ex}$ | $\Delta G_{\rm ex}^{\circ}$, kJ/mol | Outcome |
| ---: | ---: | ---: | --- |
| 5 | 53.42 | −9.86 | Finite exchange constant |
| 10 | 193.77 | −13.06 | Finite exchange constant |
| 20 | — | — | Above the capacity ceiling |

At unchanged $s$ and reservoir composition, increasing $c_-/C_A$ to 0.5
dilutes the selective population among the counter-ions: $w=0.0666667$.
The ceiling falls to 11.852622, and reaching $\alpha=10$ requires
$K_{\rm ex}=791.83$, or $\Delta G_{\rm ex}^{\circ}=-16.55$ kJ/mol.
At $c_-/C_A=1$, $w=0.05$ and the ceiling is 8.996669, making that target
unreachable. This population dilution is an assumed co-ion-uptake change;
it is not a calculation of how adding water changes a real brine or membrane.

The output contains all combinations of $c_-/C_A=0,0.5,1$ and targets
$\alpha=2,5,10,20$. Targets beyond the ceiling have `NaN` affinity/energy
and `status = capacity_limit`. `results/tables/table4_lithium_design.csv`
selects the four rows with $c_-/C_A=0$. This prescribed-reservoir example
illustrates a capacity–affinity trade-off, not measured separation performance
or a natural-brine fit. Nonideal activities, specific transfer and competing
ions would require additional inputs.

### Equilibrium enrichment and membrane stages

The reported $\alpha$ compares equilibrium Li/Na ratios in membrane and
reservoir. Permeability additionally depends on mobility. For the dense
polymer system studied by [Warnock et al. (2021)](https://doi.org/10.1073/pnas.2022197118),
the solution–diffusion relation is $P_s=K_sD_s$: favourable sorption of one
salt does not ensure its preferential permeation. Their mixed-salt results
also show that similar solubility selectivity need not preserve the
single-salt permeability selectivity.

[Ai et al. (2026)](https://doi.org/10.1038/s41467-026-71579-6) demonstrate a
multistage simulated-brine experiment using commercial nanofiltration followed
by three niobate-membrane stages for Na removal and three composite-membrane
stages for K removal. This provides qualitative context for combining
complementary membrane functions. It does not establish cascade performance
for Nafion, CR-61 or this equilibrium model. Predicting stage enrichment,
recovery or stage count would require mixed-ion transport, operating
conditions and stagewise mass balances; $\alpha$ is not a measured stage
separation factor.

## Operating conditions

The operating-condition table varies temperature (278.15, 298.15 and 318.15 K)
and reservoir Li fraction (0.001, 0.01 and 0.1). It holds an illustrative
exchange free energy fixed at the value giving $K_{\rm ex}=100$ at 298.15 K
and uses $w=0.1$, $q=\Gamma_f=1$. The accompanying $\xi\propto1/T$ calculation
holds permittivity and charge spacing fixed; it does not assign selective
capacity from $\xi$.

`results/operating_conditions/constructed_brine_composition.csv` records an
unmeasured illustrative feed containing Li 0.010 M, Na 1.000 M, Mg 0.050 M,
Ca 0.010 M and Cl 1.130 M at 298.15 K and nominal pH 7. Its analytical charge
balance closes and its fully dissociated ionic strength is 1.190 M for the
listed species, with H⁺/OH⁻ omitted, as recorded
in `results/operating_conditions/summary.json`. This is a constructed
bookkeeping example; it does not calculate multicomponent membrane uptake.

A multicomponent brine prediction would require temperature-dependent solution
and membrane activities, transfer energies, hydration, charge regulation and
competitive occupancy by Mg²⁺/Ca²⁺. None of these conditional binary examples
predicts flux, dynamic recovery, stability or process cost.

## Benchmark provenance and verification

The NaCl implementation comparison uses Sujanani SI S13/S14. The CR-61 NaCl
rows are additional checks outside the primary 30 observations, with an
approximate 3 mol/L charge input. Both the printed 0.092 mol/L value at
external 0.1 M and the hypothesized 0.0092 interpretation are retained in
comparison outputs. No source-author correction is claimed.

The workflow checks charge/element conservation, association cycles, positive
solutions, scale conversion, limiting cases and numerical consistency. Figure
and table verification checks provenance and required outputs. These checks
establish implementation consistency under the stated closures, not physical
validation of unknown transfer factors or lithium affinity.

## Reusable exchange API

`code/hpm/exchange.py` keeps the selective capacity independent from the
Manning parameter. The main calls are `population_weight(s, fixed_charge_M,
coion_M)`, `populations(K_ex, y, w, q=1, Gamma_f=1)`,
`separation_factor(K_ex, y, w, q=1, Gamma_f=1)` and `ceiling(y, w, q=1)`.
`required_K` and `required_energy` invert a target selectivity; no unique
finite positive affinity is represented by `None`. `solve_finite_bath` takes
total Li/Na inventories, both phase volumes, charge, co-ion uptake, independent
selective fraction and exchange constant. Check the function signatures for
keyword-only options before calling them.

## Extending the calculations

1. Put reusable equations in `code/hpm/` and keep file writing in analysis entry
   points. State the concentration basis and activity standard in function
   documentation.
2. Preserve the original observations in `data/`. Add separately attributed
   inputs for a new dataset; never overwrite a measured column with predictions.
3. Enforce charge, elemental inventories and the association cycle whenever
   adding species. Test independent limits or conservation relations.
4. Export numerical results to a named directory under `results/`. Plots should
   consume these tables and export the values they use to `figures/source_data/`.
5. Add the analysis to `run_all.sh` before its dependent plots and tables, update
   captions and provenance, then run the complete workflow.
