# SPDX-FileCopyrightText:  PyPSA-Earth and PyPSA-Eur Authors
#
# SPDX-License-Identifier: AGPL-3.0-or-later

import os
from shutil import copyfile


configfile: "config.yaml"


storage HTTP:
    provider="http",


validation_config = config["network_validation"]

network_path = validation_config["network_path"]
countries = validation_config["countries"]
years = validation_config["year"]

validation_name = validation_config["name"]

reference_statistics_dir = "resources/reference_statistics"
network_statistics_dir = "resources/network_statistics"
results_dir = "results"
logs_dir = "logs"

if validation_name:
    reference_statistics_dir += f"/{validation_name}"
    network_statistics_dir += f"/{validation_name}"
    results_dir += f"/{validation_name}"
    logs_dir += f"/{validation_name}"


onstart:
    # Preserve the standalone health report before Snakemake removes old outputs.
    health_status_path = "results/health_status.csv"
    if os.path.exists(health_status_path):
        copyfile(health_status_path, f"{health_status_path}.tmp")


rule clean:
    run:
        try:
            shell("snakemake -j 1 visualize_data --delete-all-output")
        except:
            pass


rule download_ember_data:
    input:
        ember_data=storage.HTTP(
            "https://files.ember-energy.org/public-downloads/generation/outputs/release_generation_yearly_global.csv"
        ),
    output:
        ember_data="data/ember/release_generation_yearly_global.csv",
    run:
        os.makedirs(
            os.path.dirname(output.ember_data),
            exist_ok=True,
        )
        copyfile(
            input.ember_data,
            output.ember_data,
        )


rule build_reference_demand_ember:
    input:
        demand_ember="data/ember/release_generation_yearly_global.csv",
    output:
        demand_ember="resources/clean/ember_demand_data.csv",
    log:
        "logs/build_reference_demand_ember.log",
    script:
        "scripts/build_reference_demand_ember.py"


rule build_reference_installed_capacity_ember:
    input:
        cap_ember="data/ember/release_generation_yearly_global.csv",
    output:
        cap_ember="resources/clean/ember_capacity_data.csv",
    log:
        "logs/build_reference_installed_capacity_ember.log",
    script:
        "scripts/build_reference_installed_capacity_ember.py"


rule build_reference_generation_ember:
    input:
        gen_ember="data/ember/release_generation_yearly_global.csv",
    output:
        gen_ember="resources/clean/ember_generation_data.csv",
    log:
        "logs/build_reference_generation_ember.log",
    script:
        "scripts/build_reference_generation_ember.py"


rule build_reference_demand_ourworldindata:
    input:
        # Source: https://nyc3.digitaloceanspaces.com/owid-public/data/energy/owid-energy-data.csv
        demand_owid=workflow.source_path("data/electricity_demand/owid-energy-data.csv"),
    output:
        demand_owid="resources/clean/owid_demand_data.csv",
    log:
        "logs/build_reference_demand_ourworldindata.log",
    script:
        "scripts/build_reference_demand_ourworldindata.py"


rule build_reference_installed_capacity_irena:
    input:
        # Source: https://pxweb.irena.org/pxweb/en/IRENASTAT/IRENASTAT__Power%20Capacity%20and%20Generation/Country_ELECSTAT_2024_H2.px/
        cap_irena=workflow.source_path(
            "data/installed_capacity/ELECSTAT_20240808-144258.csv"
        ),
    output:
        cap_irena="resources/clean/irena_capacity_data.csv",
    log:
        "logs/build_reference_installed_capacity_irena.log",
    script:
        "scripts/build_reference_installed_capacity_irena.py"


rule retrieve_reference_generation_irena:
    input:
        generation_irena=storage.HTTP(
            "https://raw.githubusercontent.com/"
            "pypsa-meets-earth/temporary_storage/main/"
            "datasets/C-ELECGEN_20260713-113435.csv"
        ),
    output:
        generation_irena="data/electricity_generation/C-ELECGEN_20260713-113435.csv",
    run:
        os.makedirs(
            os.path.dirname(output.generation_irena),
            exist_ok=True,
        )
        copyfile(
            input.generation_irena,
            output.generation_irena,
        )


rule build_reference_generation_irena:
    input:
        # Source: https://pxweb.irena.org/pxweb/en/IRENASTAT/IRENASTAT__Power%20Capacity%20and%20Generation/Country_ELECGEN_2025_H2_v-PX%201.px/
        generation_irena="data/electricity_generation/C-ELECGEN_20260713-113435.csv",
    output:
        generation_irena="resources/clean/irena_generation_data.csv",
    log:
        "logs/build_reference_generation_irena.log",
    script:
        "scripts/build_reference_generation_irena.py"


grid_reference_inputs = dict(
    buscodes=workflow.source_path(
        "data/electricity_transmission/Input - Center points.csv"
    ),
    lineexist=workflow.source_path(
        "data/electricity_transmission/GTD-v1.1_regional_existing.csv"
    ),
    lineplan=workflow.source_path(
        "data/electricity_transmission/GTD-v1.1_regional_planned.csv"
    ),
    country_coverage=f"{network_statistics_dir}/countries.csv",
    shapefile=(
        [validation_config["shapefile"]] if validation_config["shapefile"] else []
    ),
)


rule build_network_geojson:
    input:
        **grid_reference_inputs,
        network_path=network_path,
    output:
        network_existing=f"{reference_statistics_dir}/network_exist.geojson",
        network_planned=f"{reference_statistics_dir}/network_planned.geojson",
        network_model=f"{network_statistics_dir}/network_model.geojson",
    log:
        f"{logs_dir}/build_network_geojson.log",
    params:
        countries=countries,
        validate_cross_border_capacity=validation_config[
            "validate_cross_border_capacity"
        ],
    script:
        "scripts/build_network_geojson.py"


rule build_reference_statistics:
    input:
        country_coverage=f"{network_statistics_dir}/countries.csv",
        demand_ourworldindata="resources/clean/owid_demand_data.csv",
        demand_ember="resources/clean/ember_demand_data.csv",
        cap_irena="resources/clean/irena_capacity_data.csv",
        cap_ember="resources/clean/ember_capacity_data.csv",
        gen_ember="resources/clean/ember_generation_data.csv",
        gen_irena="resources/clean/irena_generation_data.csv",
    output:
        demand=f"{reference_statistics_dir}/demand.csv",
        installed_capacity=f"{reference_statistics_dir}/installed_capacity.csv",
        electricity_generation=(
            f"{reference_statistics_dir}/electricity_generation.csv"
        ),
    log:
        f"{logs_dir}/build_reference_statistics.log",
    params:
        datasets=config["datasets"],
        year=years,
        countries=countries,
    script:
        "scripts/build_reference_statistics.py"


rule build_network_statistics:
    input:
        network_path=network_path,
    output:
        country_coverage=f"{network_statistics_dir}/countries.csv",
        demand=f"{network_statistics_dir}/demand.csv",
        installed_capacity=f"{network_statistics_dir}/installed_capacity.csv",
        optimal_capacity=f"{network_statistics_dir}/optimal_capacity.csv",
        electricity_generation=f"{network_statistics_dir}/electricity_generation.csv",
    log:
        f"{logs_dir}/build_network_statistics.log",
    script:
        "scripts/build_network_statistics.py"


comparison_tables = dict(
    demand_comparison=f"{results_dir}/tables/demand.csv",
    installed_capacity_comparison=f"{results_dir}/tables/installed_capacity.csv",
    optimal_capacity_comparison=f"{results_dir}/tables/optimal_capacity.csv",
    electricity_generation_comparison=f"{results_dir}/tables/electricity_generation.csv",
    network_comparison_geojson=f"{results_dir}/network_comparison.geojson",
)


rule make_comparison:
    input:
        demand_network=f"{network_statistics_dir}/demand.csv",
        installed_capacity_network=f"{network_statistics_dir}/installed_capacity.csv",
        optimal_capacity_network=f"{network_statistics_dir}/optimal_capacity.csv",
        electricity_generation_network=(
            f"{network_statistics_dir}/electricity_generation.csv"
        ),
        network_geojson_network=f"{network_statistics_dir}/network_model.geojson",
        demand_reference=f"{reference_statistics_dir}/demand.csv",
        installed_capacity_reference=(
            f"{reference_statistics_dir}/installed_capacity.csv"
        ),
        electricity_generation_reference=(
            f"{reference_statistics_dir}/electricity_generation.csv"
        ),
        network_geojson_reference=f"{reference_statistics_dir}/network_exist.geojson",
    output:
        **comparison_tables,
    log:
        f"{logs_dir}/make_comparison.log",
    params:
        datasets=config["datasets"],
    script:
        "scripts/make_comparison.py"



rule plot_regression:
    input:
        expand(
            f"{results_dir}/figures/regression/{{metric}}",
            metric=config["regression_plots"]["metrics"],
        ),


rule plot_carrier_regression:
    input:
        comparison=lambda wildcards: comparison_tables[
            f"{wildcards.metric}_comparison"
        ],
    output:
        plots=directory(f"{results_dir}/figures/regression/{{metric}}"),
    log:
        f"{logs_dir}/plot_carrier_regression/{{metric}}.log",
    params:
        carriers=config["regression_plots"]["carriers"],
        combined=config["regression_plots"]["combined"],
    wildcard_constraints:
        metric="electricity_generation|installed_capacity",
    script:
        "scripts/plot_carrier_regression.py"


rule build_carrier_summaries:
    input:
        expand(
            f"{results_dir}/tables/{{metric}}_carrier_summary.csv",
            metric=config["regression_plots"]["metrics"],
        )


rule build_carrier_summary:
    input:
        comparison=lambda wildcards: comparison_tables[
            f"{wildcards.metric}_comparison"
        ],
    output:
        summary=f"{results_dir}/tables/{{metric}}_carrier_summary.csv",
    log:
        f"{logs_dir}/build_carrier_summary/{{metric}}.log",
    wildcard_constraints:
        metric="electricity_generation|installed_capacity",
    script:
        "scripts/build_carrier_summary.py"


visualization_outputs = dict(
    plot_demand=f"{results_dir}/figures/demand_comparison.png",
    plot_installed_capacity=(
        f"{results_dir}/figures/installed_capacity_comparison.png"
    ),
    plot_electricity_generation=(
        f"{results_dir}/figures/electricity_generation_comparison.png"
    ),
    plot_capacity_mix=f"{results_dir}/figures/capacity_mix_comparison.png",
    plot_capacity_grid=f"{results_dir}/figures/capacity_grid_comparison.png",
    plot_grid_network=f"{results_dir}/figures/grid_network.png",
    line_length_by_voltage=f"{results_dir}/tables/line_length_by_voltage.csv",
)


rule visualize_data:
    input:
        **comparison_tables,
        osm_lines=os.path.join(
            config["plot_osm_grid_network"]["grid_path"],
            "all_clean_lines.geojson",
        ),
        osm_substations=os.path.join(
            config["plot_osm_grid_network"]["grid_path"],
            "all_clean_substations.geojson",
        ),
    output:
        **visualization_outputs,
    log:
        f"{logs_dir}/visualize_data.log",
    params:
        line_voltages=config["plot_osm_grid_network"]["line_voltages"],
        voltage_colors=config["plot_osm_grid_network"]["voltage_colors"],
        plot_circuits=config["plot_osm_grid_network"]["plot_circuits"],
    script:
        "scripts/visualize_data.py"


rule create_example_DE:
    output:
        "resources/example_DE.nc",
    log:
        "logs/create_example_DE.log",
    run:
        import pypsa

        n = pypsa.examples.scigrid_de()
        n.buses["country"] = "DE"
        n.export_to_netcdf(output[0])
        print(f"Created example network at {output[0]}")


rule build_health_status:
    input:
        demand_ourworldindata="resources/clean/owid_demand_data.csv",
        demand_ember="resources/clean/ember_demand_data.csv",
        cap_irena="resources/clean/irena_capacity_data.csv",
        cap_ember="resources/clean/ember_capacity_data.csv",
        gen_ember="resources/clean/ember_generation_data.csv",
        gen_irena="resources/clean/irena_generation_data.csv",
    output:
        health_status="results/health_status.csv",
    log:
        "logs/build_health_status.log",
    params:
        networks=config["network_validation"].get("networks", {}),
        year=config["network_validation"]["year"],
        datasets=config.get("datasets", {}),
        fallback_pypsa_earth_version=config["network_validation"].get(
            "fallback_pypsa_earth_version", ""
        ),
    script:
        "scripts/build_health_status.py"
