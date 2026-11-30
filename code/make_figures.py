"""Generate all five main and three supplementary figures from canonical results."""
from pathlib import Path
import argparse
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, NullFormatter
from figure_data import export_figure_data
from figstyle import (BLUE, ORANGE, PURPLE, GREEN, INK, INK2, MUTED,
                      use_paper_style, style_axes, panel_label, journal_figure,
                      legend_axes, save, write_export_manifest)

ROOT = Path(__file__).resolve().parents[1]
SALT_LABEL = {"NaCl": "NaCl", "MgCl2": r"MgCl$_2$",
              "Na2SO4": r"Na$_2$SO$_4$", "MgSO4": r"MgSO$_4$"}
MEM_LABEL = {"Nafion117": "Nafion 117", "CR-61": "CR-61"}
SALT_COLOR = dict(zip(SALT_LABEL, (BLUE, ORANGE, GREEN, PURPLE)))
SALT_MARKER = dict(zip(SALT_LABEL, ("o", "s", "^", "D")))
ORDER = [("Nafion117", "NaCl"), ("Nafion117", "MgCl2"),
         ("Nafion117", "Na2SO4"), ("CR-61", "Na2SO4"),
         ("Nafion117", "MgSO4"), ("CR-61", "MgSO4")]
MODELS = [("co_ideal", BLUE, (0, (5, 2.2)), "Ideal"),
          ("co_manning", ORANGE, "-", "Manning-Donnan"),
          ("paired", PURPLE, (0, (5, 1.6, 1.2, 1.6)), "Conditional species equilibrium"),
          ("published_closure_equal_alpha", GREEN, (0, (1.2, 1.5)),
           "Sujanani et al. (2023)\n"+r"$\alpha^{\rm m}=\alpha^{\rm s}$")]
CONCENTRATION = r"(mol L$^{-1}$)"


def series_handles(*, multiline=False, points_only=False):
    handles = []
    for membrane, salt in ORDER:
        color = SALT_COLOR[salt]
        label = MEM_LABEL[membrane] + ("\n" if multiline else " / ") + SALT_LABEL[salt]
        handles.append(Line2D(
            [], [], color=color, marker=SALT_MARKER[salt],
            linestyle="" if points_only else ("--" if membrane == "CR-61" else "-"),
            linewidth=1, markersize=4.5,
            markerfacecolor="white" if membrane == "CR-61" else color,
            label=label))
    return handles


def model_handles():
    return [Line2D([], [], color=color, linestyle=style, label=label)
            for _, color, style, label in MODELS]


def local_legend(ax, handles, *, loc="upper left", ncol=1, **kwargs):
    kwargs.setdefault("handlelength", 1.9)
    return ax.legend(handles=handles, loc=loc, ncol=ncol, borderaxespad=.3,
                     labelspacing=.35, **kwargs)


def fig1_screening(source):
    curve = pd.read_csv(source / "fig1_screening_curve.csv")
    fig = journal_figure(85, single_column=True)
    ax = fig.add_axes([.22, .18, .75, .655])
    Istar = curve.I_crossover_M.iloc[0]
    ax.axvspan(Istar, 12, facecolor="#EEF0F2", zorder=0)
    ax.plot(curve.I_M, curve.lambda_D_nm, color=BLUE, linewidth=1.5)
    ax.axhline(.30, color=INK2, linestyle="--", linewidth=1)
    ax.axvline(Istar, color=MUTED, linestyle=":", linewidth=.8)
    ax.plot(Istar, .30, "o", color=INK, markersize=4, markeredgecolor="white")
    ax.text(np.sqrt(Istar*12), 2, "Below\nion size", ha="center", va="center", color=INK2)
    ax.set(xscale="log", yscale="log", xlim=(1e-3, 12), ylim=(.07, 12),
           xlabel=r"$I$ "+CONCENTRATION, ylabel=r"$\lambda_{\rm D}$ (nm)")
    style_axes(ax)
    legend_axes(fig, [.14, .91, .84, .075],
                [Line2D([], [], color=BLUE, label="Debye ref."),
                 Line2D([], [], color=INK2, linestyle="--", label=r"$d=0.30$ nm")],
                ncol=2, columnspacing=.8, handlelength=1.7)
    save(fig, "fig1_screening_regimes")


def fig2_sorption(source):
    table = pd.read_csv(source / "fig2_sorption.csv")
    fig = journal_figure(226)
    legend_axes(fig, [.10, .94, .885, .05], model_handles(), ncol=2,
                columnspacing=1.7, labelspacing=.5)
    gs = fig.add_gridspec(3, 2, left=.13, right=.985, bottom=.067, top=.835,
                         hspace=.78, wspace=.43)
    for k, (membrane, salt) in enumerate(ORDER):
        ax = fig.add_subplot(gs[k//2, k%2])
        group = table[(table.membrane == membrane) & (table.salt == salt)].sort_values("c_ext")
        for key, color, style, _ in MODELS:
            if group[key].notna().any():
                ax.plot(group.c_ext, group[key], color=color, linestyle=style, linewidth=1.3)
        ax.errorbar(group.c_ext, group.co_obs, yerr=group.co_sd, fmt="o", markersize=4.3,
                    markerfacecolor="white", markeredgecolor=INK, markeredgewidth=.9,
                    ecolor=INK, elinewidth=.8, capsize=2, capthick=.8, zorder=5)
        references = group.measurement_reference.unique()
        if len(references) != 1:
            raise ValueError("A panel must identify one measurement source")
        local_legend(ax, [Line2D([], [], color=INK, marker="o", linestyle="",
                                markerfacecolor="white", markersize=4.3,
                                label=MEM_LABEL[membrane]+" / "+SALT_LABEL[salt]+"\n"+references[0])],
                     loc="lower right", bbox_to_anchor=(1, 1.01))
        ax.set(xscale="log", yscale="log", xlim=(.006, 1.6), ylim=(3e-8, 2.5),
               xlabel=r"$C_s^{\rm s}$ "+CONCENTRATION,
               ylabel=(r"Cl$^-$ uptake " if salt in ("NaCl", "MgCl2") else
                       "Total sulfate (all species)\n")+CONCENTRATION)
        ax.yaxis.set_major_locator(FixedLocator([1e-6, 1e-4, 1e-2, 1]))
        ax.yaxis.set_minor_formatter(NullFormatter())
        style_axes(ax); panel_label(ax, "abcdef"[k])
    save(fig, "fig2_coion_sorption")


def fig3_residuals(source):
    table = pd.read_csv(source / "fig3_residuals.csv")
    summary = pd.read_csv(source / "fig3_series_means.csv")
    fig = journal_figure(190)
    legend_axes(fig, [.07, .895, .915, .095], series_handles(), ncol=2,
                columnspacing=1.7, labelspacing=.4)
    for left, residual, letter in [(.16, "r_ideal", "a"),
                                   (.655, "r_manning", "b")]:
        ax = fig.add_axes([left, .565, .33, .275])
        ax.axhline(0, color=MUTED, linestyle="--", linewidth=.8)
        for membrane, salt in ORDER:
            group = table[(table.membrane == membrane) & (table.salt == salt)].sort_values("I_ext")
            color = SALT_COLOR[salt]
            ax.plot(group.I_ext, group[residual], color=color, marker=SALT_MARKER[salt],
                    markersize=4.5, markeredgewidth=.85, linewidth=1,
                    linestyle="--" if membrane == "CR-61" else "-",
                    markerfacecolor="white" if membrane == "CR-61" else color)
        ax.set(xscale="log", xlim=(.006, 6), ylim=(-1.15, 8.6), yticks=[0, 2, 4, 6, 8],
               xlabel=r"$I^{\rm s}$ "+CONCENTRATION, ylabel=r"$r$ (-)")
        style_axes(ax); panel_label(ax, letter)
    legend_axes(fig, [.16, .445, .825, .055],
                [Line2D([], [], color=color, marker=marker, linestyle="", label=label)
                 for color, marker, label in [(ORANGE, "o", "Manning-Donnan"),
                 (PURPLE, "D", "Conditional species\nequilibrium"),
                 (GREEN, "s", "Sujanani et al. (2023)\n"+
                  r"$\alpha^{\rm m}=\alpha^{\rm s}$")]],
                ncol=3, columnspacing=1.2, handlelength=1)
    ax = fig.add_axes([.16, .095, .825, .325])
    ax.axvline(0, color=MUTED, linestyle="--", linewidth=.8)
    labels = []
    for y, (membrane, salt) in enumerate(ORDER[::-1]):
        row = summary[(summary.membrane == membrane) & (summary.salt == salt)].iloc[0]
        for key, offset, color, marker in [
                ("manning", .23, ORANGE, "o"), ("conditional", 0, PURPLE, "D"),
                ("published", -.23, GREEN, "s")]:
            mean = row[key+"_mean"]
            if np.isfinite(mean):
                ax.errorbar(mean, y+offset,
                            xerr=[[mean-row[key+"_min"]], [row[key+"_max"]-mean]],
                            fmt=marker, markersize=4.2, color=color,
                            linewidth=1.1, capsize=2)
        if y < 5:
            ax.axhline(y+.5, color="#E8EAEC", linewidth=.45, zorder=0)
        labels.append(MEM_LABEL[membrane]+"\n"+SALT_LABEL[salt])
    ax.set_yticks(range(6), labels)
    ax.set(ylim=(-.55, 5.6), xlim=(-1.4, 4.4),
           xlabel=r"$\bar r$ (-)", ylabel="Membrane / salt")
    style_axes(ax, grid="x"); panel_label(ax, "c")
    fig.text(.16, .018,
             "Whiskers: range across conditions, not uncertainty of the mean.",
             ha="left", va="bottom", color=INK2)
    save(fig, "fig3_residuals")


def fig4_identifiability(source):
    basis = pd.read_csv(source / "fig4_identifiability_basis.csv")
    power = pd.read_csv(source / "fig4_identifiability_power.csv")
    fig = journal_figure(96)
    ax = fig.add_axes([.115, .20, .355, .65])
    names = ["log", "sqrt", "log_quadratic", "free_levels"]
    for n, color in [(3, BLUE), (4, ORANGE)]:
        selected = basis[(basis.n_salts == n) & basis.both_signs & np.isclose(basis.rho, 0)]
        values = selected.set_index("basis").loc[names, "smin_informative"]
        ax.plot(range(4), values, "o-", color=color, markersize=4,
                label=f"{n} salts, both signs")
    ax.set_xticks(range(4), [r"$\log I$", r"$\sqrt{I}$", "Quadratic\n"+r"$\log I$", "Free\nlevels"])
    ax.set(xlim=(-.15, 3.15), ylim=(0, .14),
           ylabel="Smallest informative\nsingular value")
    local_legend(ax, ax.get_legend_handles_labels()[0], loc="upper right")
    style_axes(ax); panel_label(ax, "a")
    ax = fig.add_axes([.63, .20, .35, .65])
    for rho, color in [(-.5, BLUE), (0, ORANGE), (.5, GREEN)]:
        group = power[np.isclose(power.rho, rho) & np.isclose(power.onset_M, 1) &
                      np.isclose(power.Imax_M, 3) & (power.amplitude > 0)].sort_values("amplitude")
        ax.errorbar(group.amplitude, group.power,
                    yerr=np.array([group.power-group.wilson_low, group.wilson_high-group.power]),
                    marker="o", color=color, markersize=4, capsize=2, label=rf"$\rho={rho:g}$")
    ax.set(xlabel="Variance-effect amplitude", ylabel="Conditional detection probability",
           ylim=(0, 1.02), xlim=(.2, 1.05), xticks=[.25, .5, 1])
    local_legend(ax, ax.get_legend_handles_labels()[0], loc="upper left")
    style_axes(ax); panel_label(ax, "b")
    fig.text(.5, .035, r"$I=0.1$–$3.0$ mol L$^{-1}$; hypothetical measurements of both charge signs.",
             ha="center", va="bottom", color=INK2)
    save(fig, "fig4_identifiability")


def fig5_charge_and_exchange(source):
    charge = pd.read_csv(source / "fig5_apparent_charge.csv")
    transfer = pd.read_csv(source / "fig5_transferability.csv")
    curves = pd.read_csv(source / "fig5_exchange_curves.csv")
    fig = journal_figure(190)
    ax = fig.add_axes([.145, .57, .34, .255])
    ax.axhspan(-1.2, 0, color="#EEF0F2")
    ax.axhline(0, color=INK2, linewidth=.8)
    ax.text(.96, .31, "Negative apparent\ncharge", transform=ax.transAxes,
            ha="right", va="center", color=INK2)
    for (salt, membrane), group in charge.groupby(["salt", "membrane"], sort=False):
        ax.plot(group.C_fixed, group.C_apparent, linestyle="", marker=SALT_MARKER[salt],
                markersize=4.5, color=SALT_COLOR[salt], markeredgewidth=.85,
                markerfacecolor="white" if membrane == "CR-61" else SALT_COLOR[salt])
    ax.plot([3, 4.9], [3, 4.9], color=MUTED, linestyle="--", linewidth=1)
    ax.set_yscale("symlog", linthresh=.05, linscale=.8)
    ax.set(xlim=(3, 4.9), ylim=(-1.2, 10), xticks=[3, 3.5, 4, 4.5],
           xlabel=r"$C_A$ "+CONCENTRATION,
           ylabel=r"$C_{A,\rm app}$ "+CONCENTRATION)
    ax.set_yticks([-1, -.1, 0, .1, 1, 10], ["-1", "-0.1", "0", "0.1", "1", "10"])
    ax.yaxis.set_minor_locator(FixedLocator([]))
    style_axes(ax); panel_label(ax, "a")
    legend_axes(fig, [.06, .875, .46, .105],
                series_handles(points_only=True)+
                [Line2D([], [], color=MUTED, linestyle="--", label="Identity")],
                ncol=2, columnspacing=1.1, labelspacing=.3, handlelength=1.3)
    ax = fig.add_axes([.645, .57, .34, .255])
    ax.plot(transfer.c_ext, transfer.ideal_transferred, color=BLUE, linestyle="--")
    ax.plot(transfer.c_ext, transfer.manning_measured, color=ORANGE)
    ax.errorbar(transfer.c_ext, transfer.obs, yerr=transfer.co_sd, fmt="o", markersize=4.5,
                markerfacecolor="white", markeredgecolor=INK, ecolor=INK,
                elinewidth=.8, capsize=2, zorder=4)
    ax.set(xscale="log", yscale="log", xlim=(.006, 1.5), ylim=(1e-3, 2),
           xlabel=r"$C_s^{\rm s}$ "+CONCENTRATION,
           ylabel=r"$c_{\rm Cl}^{\rm m}$ "+CONCENTRATION)
    style_axes(ax); panel_label(ax, "b")
    legend_axes(fig, [.635, .855, .35, .135],
                [Line2D([], [], color=INK, marker="o", linestyle="", markerfacecolor="white",
                        label="Measured Cl$^-$ uptake\nSujanani et al. (2021)"),
                 Line2D([], [], color=BLUE, linestyle="--", label=r"Ideal ($C_{A,\rm app}$)"),
                 Line2D([], [], color=ORANGE, label=r"Manning-Donnan ($C_A$)")], ncol=1)
    reference = curves[["K_ex", "alpha_selective"]].drop_duplicates().sort_values("K_ex")
    if reference.K_ex.duplicated().any():
        raise ValueError("The shared selective-population reference requires one value per K_ex")
    reference_style = (0, (1, 2))
    for col in range(2):
        ax = fig.add_axes([.145 if not col else .645, .10, .34, .275])
        ax.plot(reference.K_ex, reference.alpha_selective, color="#777777",
                linestyle=reference_style, linewidth=1.2, zorder=1)
        handles = []
        cases = (.5, .1, .01) if col == 0 else (0., .5, 1.)
        for value, color in zip(cases, (BLUE, ORANGE, PURPLE)):
            selected = (np.isclose(curves.y, value) & np.isclose(curves.coion_to_fixed_charge, 0)
                        if col == 0 else np.isclose(curves.y, .5) &
                        np.isclose(curves.coion_to_fixed_charge, value))
            group = curves[selected].sort_values("K_ex")
            ax.plot(group.K_ex, group.alpha, color=color, linewidth=1.45)
            ax.axhline(group.alpha_asymptote.iloc[0], color=color, linestyle=(0, (3, 2)), linewidth=.8)
            label = f"$y={value:g}$" if not col else rf"$c_-^{{\rm m}}/C_A^{{\rm m}}={value:g}$"
            handles.append(Line2D([], [], color=color, label=label))
        handles.append(Line2D([], [], color=INK2, linestyle=(0, (3, 2)),
                              label="Model-conditional\n"+r"$\alpha_\infty$"))
        ax.set(xscale="log", xlim=(.1, 1e5),
               xlabel=r"$K_{\rm ex}$ (-)", ylabel=r"$\alpha_{\rm Li/Na}$ (-)")
        if not col:
            ax.set(yscale="log", ylim=(.25, 400))
        else:
            ax.set(ylim=(.25, 5.85), yticks=[1, 2, 3, 4, 5])
        style_axes(ax); panel_label(ax, "cd"[col])
        legend_axes(fig, [.125 if not col else .62, .405, .375, .08],
                    handles, ncol=2, columnspacing=.7, handlelength=1.5)
    legend_axes(fig, [.11, .482, .88, .035],
                [Line2D([], [], color="#777777", linestyle=reference_style,
                        linewidth=1.2, label="Selective-population reference: "+
                        r"$\alpha_{\rm sel}=K_{\rm ex}$"+" (continues above axes)")],
                ncol=1, handlelength=2.4)
    fig.text(.145, .018,
             r"Assumed $s=0.6774$, $q=\Gamma_f=1$; no lithium measurements.",
             ha="left", va="bottom", color=INK2)
    save(fig, "fig5_dle")


def figS1_charge_compensation(source):
    table = pd.read_csv(source / "figS1_charge_compensation.csv")
    fig = journal_figure(85)
    for k, (salt, color) in enumerate([("NaCl", BLUE), ("Na2SO4", ORANGE)]):
        ax = fig.add_axes([.12 + .51*k, .20, .35, .64])
        group = table[table.salt == salt].sort_values("xi")
        ax.plot(group.xi, group.h_coion_exactfit, color=color)
        ax.axvline(3.1, color=MUTED, linestyle=":", linewidth=.8)
        ax.axhline(1, color=MUTED, linestyle="--", linewidth=.8)
        ax.set(yscale="log", xlabel=r"$\xi$", ylabel=r"$h_{\rm co}$ for exact uptake")
        handle = Line2D([], [], color=color,
                        label=SALT_LABEL[salt]+f", {group.c_ext.iloc[0]:g} M")
        local_legend(ax, [handle], loc="upper right")
        style_axes(ax); panel_label(ax, "ab"[k])
    fig.text(.5, .035, "Exact compensation curves; not confidence contours.",
             ha="center", va="bottom", color=INK2)
    save(fig, "figS1_charge_compensation")


def figS2_sulfate_sensitivity(source):
    constants = pd.read_csv(source / "figS2_constant_association.csv")
    profiles = pd.read_csv(source / "figS2_neutral_pair_profile.csv")
    constraints = pd.read_csv(source / "figS2_neutral_pair_constraints.csv")
    species = pd.read_csv(source / "figS2_species_comparison.csv")
    fig = journal_figure(177)
    axes = [fig.add_axes([left, bottom, .35, .32])
            for bottom in [.58, .10] for left in [.12, .63]]
    ax = axes[0]
    handles = []
    for salt, color in [("Na2SO4", BLUE), ("MgSO4", ORANGE)]:
        group = constants[constants.salt == salt].sort_values("C_external_M")
        ax.plot(group.C_external_M, group.alpha_input, "o", color=color, markersize=4)
        ax.plot(group.C_external_M, group.alpha_constant, "-", color=color)
        handles += [Line2D([], [], color=color, marker="o", linestyle="",
                           label=SALT_LABEL[salt]+" input"),
                    Line2D([], [], color=color, label=SALT_LABEL[salt]+r" constant $K_a$")]
    ax.set(xscale="log", xlabel="External salt "+CONCENTRATION,
           ylabel="Reservoir paired sulfate\nfraction", ylim=(0, 1.02))
    local_legend(ax, handles, loc="upper left", handlelength=1.2)
    ax = axes[1]
    for membrane, color in [("Nafion117", BLUE), ("CR-61", ORANGE), ("both", INK)]:
        group = profiles[(profiles.membrane == membrane) & (profiles.variant == "statewise")].sort_values("kP")
        ax.plot(group.kP, group.RMS_log_residual, color=color,
                label=MEM_LABEL.get(membrane, "Both membranes"))
    ax.set(xlabel=r"Neutral-pair partition coefficient $k_P$", ylabel="RMS log residual")
    local_legend(ax, ax.get_legend_handles_labels()[0], loc="upper right")
    ax = axes[2]
    for membrane, color in [("Nafion117", BLUE), ("CR-61", ORANGE)]:
        group = constraints[constraints.membrane == membrane].sort_values("C_external_M")
        ax.errorbar(group.C_external_M, group.kP_exact,
                    yerr=[group.kP_exact-group.kP_2sd_low, group.kP_2sd_high-group.kP_exact],
                    fmt="o-", color=color, markersize=4, capsize=2,
                    label=MEM_LABEL[membrane])
    ax.set(xscale="log", xlabel=r"External MgSO$_4$ "+CONCENTRATION,
           ylabel=r"Pointwise required $k_P$")
    local_legend(ax, ax.get_legend_handles_labels()[0], loc="upper right")
    ax = axes[3]
    for salt, marker in [("Na2SO4", "o"), ("MgSO4", "s")]:
        for membrane, color in [("Nafion117", BLUE), ("CR-61", ORANGE)]:
            group = species[(species.salt == salt) & (species.membrane == membrane)].sort_values("C_external_M")
            ax.plot(group.C_external_M, group.alpha_m_constant, marker+"-", color=color,
                    markersize=4, label=MEM_LABEL[membrane]+" / "+SALT_LABEL[salt])
    ax.set(xscale="log", xlabel="External salt "+CONCENTRATION,
           ylabel="Membrane paired sulfate\nfraction, constant "+r"$K_a$", ylim=(0, 1.02))
    local_legend(ax, ax.get_legend_handles_labels()[0], loc="lower left", handlelength=1.3)
    for ax, letter in zip(axes, "abcd"):
        style_axes(ax); panel_label(ax, letter)
    fig.text(.5, .02, "Panel (c) whiskers: reported uptake ±2 SD; other inputs fixed.",
             ha="center", va="bottom", color=INK2)
    save(fig, "figS2_sulfate_sensitivity")


def figS3_lithium_capacity(source):
    table = pd.read_csv(source / "figS3_lithium_capacity.csv")
    fig = journal_figure(93)
    for k, y in enumerate([.01, .5]):
        ax = fig.add_axes([.10 + .44*k, .205, .30, .64])
        group = table[np.isclose(table.y, y)]
        grid = group.pivot(index="q", columns="w", values="alpha").sort_index().sort_index(axis=1)
        w, q, alpha = grid.columns.to_numpy(), grid.index.to_numpy(), grid.to_numpy()
        if not np.isfinite(alpha).all():
            raise ValueError("The lithium capacity/preference map must be a complete finite grid")
        mesh = ax.pcolormesh(w, q, np.log10(alpha), shading="auto", cmap="viridis",
                             vmin=-1, vmax=2, rasterized=True)
        contour = ax.contour(w, q, alpha, levels=[1, 3, 10, 30], colors="white", linewidths=.6)
        # Place one horizontal label per contour as far from the map edges as
        # possible; automatic placements clip labels on the narrow top corner.
        label_positions = []
        for segments in contour.allsegs:
            vertices = np.vstack([segment for segment in segments if len(segment)])
            xnorm = vertices[:, 0] / .8
            ynorm = (np.log10(vertices[:, 1]) + 1) / 2
            margin = np.minimum.reduce([xnorm, 1-xnorm, ynorm, 1-ynorm])
            label_positions.append(tuple(vertices[np.argmax(margin)]))
        labels = ax.clabel(contour, manual=label_positions, fontsize=9,
                           fmt="%g", use_clabeltext=False)
        for label in labels:
            label.set_rotation(0)
        ax.set(yscale="log", xlim=(0, .8), ylim=(.1, 10), xticks=[0, .4, .8],
               xlabel=r"Selective fraction $w$", ylabel=r"Free-ion preference $q$")
        ax.text(.04, .93, rf"$y={y:g}$", transform=ax.transAxes, color=INK, va="top")
        style_axes(ax, grid=None); panel_label(ax, "ab"[k])
    cax = fig.add_axes([.885, .205, .022, .64])
    colorbar = fig.colorbar(mesh, cax=cax, ticks=[-1, 0, 1, 2])
    colorbar.set_label(r"$\log_{10}\alpha_{\rm Li/Na}$", labelpad=5)
    colorbar.ax.tick_params(length=2, width=.7, pad=3)
    fig.text(.5, .035, r"Assumed $K_{\rm ex}=100$, $\Gamma_f=1$; no lithium measurements.",
             ha="center", va="bottom", color=INK2)
    save(fig, "figS3_lithium_capacity")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=ROOT/"figures")
    parser.add_argument("--formats", nargs="+", choices=["pdf", "svg", "png", "tif"])
    parser.add_argument("--dpi", type=int)
    args = parser.parse_args()
    use_paper_style(output_dir=args.output_dir, dpi=args.dpi, formats=args.formats)
    source = export_figure_data(args.output_dir)
    fig1_screening(source)
    fig2_sorption(source)
    fig3_residuals(source)
    fig4_identifiability(source)
    fig5_charge_and_exchange(source)
    figS1_charge_compensation(source)
    figS2_sulfate_sensitivity(source)
    figS3_lithium_capacity(source)
    write_export_manifest()


if __name__ == "__main__":
    main()

