# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

"""Compare PyPSA and reference statistics by carrier on logarithmic axes.

Run `snakemake -j 1 plot_regression` to generate plots from the comparison
tables produced by `make_comparison`. Each point pairs the PyPSA and reference
values for a region and carrier. The reference is on the x-axis and PyPSA is
on the y-axis.

Configure the plots under `regression_plots` in `config.yaml`:

- `metrics`: select `electricity_generation` (TWh), `installed_capacity` (GW),
  or both.
- `carriers`: use `all` for one plot per available carrier, a list of carrier
  names from the comparison table for selected plots, or `[]` to skip
  individual plots.
- `combined`: set to `true` to plot all available carriers together,
  independently of the individual carrier selection.

The workflow writes PNGs to
`results/<validation name>/figures/regression/<metric>/`. The combined plot
is `all_carriers.png`, and individual plots are in the `carriers/` subfolder.

The dashed line shows perfect agreement. Individual plots include a linear
fit in log–log space when at least two distinct positive reference values
are available among the plotted pairs. Pairs with non-positive or non-finite
values are omitted and counted on the plot.
"""

from pathlib import Path
from urllib.parse import quote

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from helpers import configure_logging, read_csv_nafix

# Comparison table units are GWh and MW. Display TWh and GW.
METRICS = {
    "electricity_generation": ("generation", "Electricity generation", "TWh"),
    "installed_capacity": ("capacity", "Installed capacity", "GW"),
}


def plot_comparison(data, metric, output, colors, carrier=None):
    """Plot the one-to-one line and, for individual carriers, a log–log fit."""
    suffix, label, unit = METRICS[metric]
    x = f"reference_{suffix}"
    y = f"network_{suffix}"
    values = data[[x, y]].to_numpy(dtype=float)
    valid = (np.isfinite(values) & (values > 0)).all(axis=1)
    points = data.loc[valid]
    sources = ", ".join(sorted(data["reference_source"].dropna().unique()))
    reference = {
        "ember": "Ember",
        "irena": "IRENA",
        "ourworldindata": "OWID",
    }.get(sources, sources or "Reference")

    fig, ax = plt.subplots(figsize=(8, 5), layout="constrained")
    ax.set(xscale="log", yscale="log")
    for name, group in points.groupby("carrier"):
        ax.scatter(group[x], group[y], color=colors[name], alpha=0.6, label=name)

    if not points.empty:
        limits = np.array([values[valid].min(), values[valid].max()])
        if limits[0] == limits[1]:
            limits *= [0.8, 1.25]
        ax.plot(limits, limits, "r--", label="1:1")

        if carrier is not None and points[x].nunique() > 1:
            log_x = np.log10(points[x])
            log_y = np.log10(points[y])
            slope, intercept = np.polyfit(log_x, log_y, 1)
            fit_x = np.array([points[x].min(), points[x].max()])
            ax.plot(
                fit_x,
                10 ** (intercept + slope * np.log10(fit_x)),
                color=colors[carrier],
                label=f"Log–log fit (slope {slope:.2f})",
            )

        ax.set_xlim(limits[0] / 1.25, limits[1] * 1.25)
        ax.set_ylim(ax.get_xlim())
        ax.legend(loc="upper left", fontsize="small")
    else:
        ax.text(
            0.5,
            0.5,
            "No positive, finite pairs",
            transform=ax.transAxes,
            ha="center",
        )

    omitted = len(data) - len(points)
    if omitted:
        ax.text(
            0.98,
            0.02,
            f"Pairs omitted (non-positive or missing/non-finite): {omitted}",
            transform=ax.transAxes,
            ha="right",
            fontsize="small",
        )

    title = f"{label}: PyPSA vs {reference}"
    if carrier is not None:
        title += f" ({carrier})"
    ax.set(title=title, xlabel=f"{reference} ({unit})", ylabel=f"PyPSA ({unit})")
    ax.grid(which="major", alpha=0.5)
    ax.set_axisbelow(True)
    fig.savefig(output, dpi=150)
    plt.close(fig)


def plot_regressions(comparison, output, metric, carriers, combined):
    """Write the combined plot and the requested individual carrier plots."""
    suffix, _, _ = METRICS[metric]
    columns = [f"reference_{suffix}", f"network_{suffix}"]
    data = read_csv_nafix(comparison)
    data[columns] = data[columns].astype(float) / 1000
    available = sorted(data["carrier"].dropna().unique())
    selected = available if carriers == "all" else carriers
    if not isinstance(selected, list):
        raise ValueError('regression_plots.carriers must be "all" or a list of names')
    unknown = set(selected).difference(available)
    if unknown:
        raise ValueError(f"{metric}: unknown carriers {', '.join(sorted(unknown))}")

    palette = plt.get_cmap("tab20").colors
    colors = {name: palette[i % len(palette)] for i, name in enumerate(available)}
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    if combined:
        plot_comparison(data, metric, output / "all_carriers.png", colors)
    if selected:
        carrier_dir = output / "carriers"
        carrier_dir.mkdir(exist_ok=True)
        for carrier in sorted(set(selected)):
            filename = f"{quote(carrier, safe='')}.png"
            plot_comparison(
                data.loc[data["carrier"] == carrier],
                metric,
                carrier_dir / filename,
                colors,
                carrier,
            )


if __name__ == "__main__":
    configure_logging(snakemake)
    plot_regressions(
        snakemake.input.comparison,
        snakemake.output.plots,
        snakemake.wildcards.metric,
        snakemake.params.carriers,
        snakemake.params.combined,
    )
