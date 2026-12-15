# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

"""Summarize PyPSA and reference comparisons by carrier.

Run `snakemake -j 1 build_carrier_summaries` to write one CSV per metric
listed under `regression_plots.metrics` in `config.yaml`. The output is
`results/<validation name>/tables/<metric>_carrier_summary.csv` and includes
all carriers and finite pairs, including zero values. Differences are PyPSA
minus reference, and absolute differences are taken per region before aggregation. Weighted Error and Weighted
Absolute Error divide the sum of signed and absolute differences, respectively,
by the total reference value and express it as a percentage. A zero reference
total yields a signed infinity for a nonzero numerator and a blank for zero
divided by zero. Average Absolute Error is the unweighted mean of the regional
absolute differences, in the same units as the totals.
"""

from pathlib import Path

import numpy as np
from helpers import (
    CARRIER_COMPARISON_METRICS,
    configure_logging,
    read_carrier_comparison,
)


def write_carrier_summary(comparison, metric, output):
    """Write totals and regional error statistics for each carrier."""
    data = read_carrier_comparison(comparison, metric)
    suffix, _, unit = CARRIER_COMPARISON_METRICS[metric]
    reference = f"reference_{suffix}"
    network = f"network_{suffix}"
    valid = np.isfinite(data[[reference, network]]).all(axis=1)
    pairs = data.loc[valid, ["carrier", reference, network]].copy()
    pairs["difference"] = pairs[network] - pairs[reference]
    pairs["absolute_difference"] = pairs["difference"].abs()

    summary = pairs.groupby("carrier").agg(
        reference_total=(reference, "sum"),
        network_total=(network, "sum"),
        total_difference=("difference", "sum"),
        total_absolute_difference=("absolute_difference", "sum"),
        average_absolute_error=("absolute_difference", "mean"),
    )
    summary["Weighted Error (%)"] = (
        100 * summary["total_difference"] / summary["reference_total"]
    )
    summary["Weighted Absolute Error (%)"] = (
        100 * summary["total_absolute_difference"] / summary["reference_total"]
    )
    summary = summary.rename(
        columns={
            "reference_total": f"Reference Total ({unit})",
            "network_total": f"PyPSA Total ({unit})",
            "total_difference": f"Total Difference ({unit})",
            "total_absolute_difference": f"Total Absolute Difference ({unit})",
            "average_absolute_error": f"Average Absolute Error ({unit})",
        }
    )
    average_absolute_error = f"Average Absolute Error ({unit})"
    summary[average_absolute_error] = summary.pop(average_absolute_error)
    summary = summary.reindex(sorted(data["carrier"].dropna().unique()))
    Path(output).parent.mkdir(parents=True, exist_ok=True)
    summary.to_csv(output, index_label="carrier")


if __name__ == "__main__":
    configure_logging(snakemake)
    write_carrier_summary(
        snakemake.input.comparison,
        snakemake.wildcards.metric,
        snakemake.output.summary,
    )
