
"""
End-to-end pipeline for many-to-many building footprint matching.

Pipeline stages:
1. Load and preprocess datasets.
2. Build the intersection graph.
3. Identify matched connected components.
4. Build inclusion graphs and hierarchy trees.
5. Generate candidates and run Canzar matching.
6. Export matching results and run statistics.
"""

import json
from pathlib import Path

import geopandas as gpd

from .config import (
    OSM_PATH,
    MICROSOFT_PATH,
    METRIC_CRS,
    OUTPUT_CRS,
    OUTPUT_DIR,
    MATCH_LAMBDA,
)
from .data_loader import load_buildings
from .preprocessing import prepare_pair
from .intersection_graph import (
    build_intersection_graph,
    get_component_summary,
)
from .inclusion_graph import build_inclusion_graph
from .hierarchy_builder import (
    HierarchyState,
    build_hierarchies,
)
from .candidate_graph import build_candidate_graph
from .canzar import canzar_matching_3_approx
from .evaluation import (
    timed,
    graph_metrics,
    hierarchy_metrics,
)


def _write_qgis_style(style_path):
    """Write a QGIS categorized style for OSM and Microsoft buildings."""

    qml = """<?xml version="1.0" encoding="UTF-8"?>
<qgis version="3.34.0" styleCategories="Symbology">
  <renderer-v2 type="categorizedSymbol"
               attr="dataset"
               symbollevels="0"
               enableorderby="0"
               forceraster="0">
    <categories>
      <category value="OSM" label="OSM" symbol="0" render="true"/>
      <category value="Microsoft" label="Microsoft" symbol="1" render="true"/>
    </categories>
    <symbols>
      <symbol name="0" type="fill" alpha="1" clip_to_extent="1">
        <layer class="SimpleFill" enabled="1" locked="0" pass="0">
          <prop k="color" v="245,158,11,0"/>
          <prop k="outline_color" v="217,119,6,255"/>
          <prop k="outline_style" v="dash"/>
          <prop k="outline_width" v="0.35"/>
          <prop k="outline_width_unit" v="MM"/>
          <prop k="style" v="no"/>
          <prop k="joinstyle" v="round"/>
        </layer>
      </symbol>

      <symbol name="1" type="fill" alpha="1" clip_to_extent="1">
        <layer class="SimpleFill" enabled="1" locked="0" pass="0">
          <prop k="color" v="37,99,235,0"/>
          <prop k="outline_color" v="37,99,235,255"/>
          <prop k="outline_style" v="solid"/>
          <prop k="outline_width" v="0.45"/>
          <prop k="outline_width_unit" v="MM"/>
          <prop k="style" v="no"/>
          <prop k="joinstyle" v="round"/>
        </layer>
      </symbol>
    </symbols>
  </renderer-v2>
</qgis>
"""

    style_path.write_text(qml, encoding="utf-8")


def _node_sort_key(node):
    """Provide deterministic ordering for original building nodes."""
    return node[0], str(node[1])


def _serialize_nodes(nodes):
    """Convert original building node identifiers to JSON-compatible data."""
    return [
        {
            "dataset": dataset,
            "building_id": index,
        }
        for dataset, index in sorted(nodes, key=_node_sort_key)
    ]


def _hierarchy_summary(tree):
    """Return JSON-compatible hierarchy statistics."""
    metrics = hierarchy_metrics(tree)

    return {
        "nodes": metrics["nodes"],
        "edges": metrics["edges"],
        "is_directed_acyclic": metrics["is_directed_acyclic"],
        "roots": [repr(node) for node in metrics["roots"]],
        "leaves": [repr(node) for node in metrics["leaves"]],
    }


def run_pipeline(
    osm_path=OSM_PATH,
    microsoft_path=MICROSOFT_PATH,
    output_dir=OUTPUT_DIR,
    metric_crs=METRIC_CRS,
    output_crs=OUTPUT_CRS,
    match_lambda=MATCH_LAMBDA,
):
    """
    Run the complete building footprint matching workflow.

    Returns a dictionary containing the summary and output file paths.
    """

    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)

    timings = []

    # -----------------------------------------------------
    # Stage 1: Load and preprocess datasets
    # -----------------------------------------------------

    with timed("load_and_preprocess", timings):
        osm_raw, microsoft_raw = load_buildings(
            osm_path,
            microsoft_path,
        )

        osm, microsoft = prepare_pair(
            osm_raw,
            microsoft_raw,
            metric_crs,
        )

    # -----------------------------------------------------
    # Stage 2: Build intersection graph
    # -----------------------------------------------------

    with timed("intersection_graph", timings):
        intersection_graph = build_intersection_graph(
            osm,
            microsoft,
        )

        component_summary = get_component_summary(
            intersection_graph,
        )

        matched_components = component_summary["matched_components"]

    # -----------------------------------------------------
    # Stage 3: Process every matched component
    # -----------------------------------------------------

    match_records = []
    geometry_records = []
    component_records = []

    total_candidates = 0
    total_selected_matches = 0

    represented_osm_buildings = set()
    represented_microsoft_buildings = set()

    with timed("hierarchy_and_matching", timings):

        for component_number, component in enumerate(
            matched_components,
            start=1,
        ):

            # Build the inclusion graph for this component.
            inclusion_graph = build_inclusion_graph(
                osm,
                microsoft,
                component,
            )

            # Initialize and construct the hierarchy trees.
            state = HierarchyState.from_inclusion_graph(
                inclusion_graph,
            )

            merge_history = build_hierarchies(state)

            osm_tree = state.trees["OSM"]
            microsoft_tree = state.trees["Microsoft"]

            # Generate candidate matching edges.
            candidates = build_candidate_graph(
                osm_tree,
                microsoft_tree,
                match_lambda,
            )

            total_candidates += len(candidates)

            # Run the Canzar matching algorithm.
            selected_edge_ids = canzar_matching_3_approx(
                osm_tree,
                microsoft_tree,
                candidates,
            )

            candidates_by_id = {
                edge["edge_id"]: edge
                for edge in candidates
            }

            component_selected = 0

            for edge_id in selected_edge_ids:

                edge = candidates_by_id[edge_id]

                osm_node = edge["osm_node"]
                microsoft_node = edge["microsoft_node"]

                osm_members = set(
                    osm_tree.nodes[osm_node]["members"]
                )

                microsoft_members = set(
                    microsoft_tree.nodes[microsoft_node]["members"]
                )

                # Check that original buildings are not reused.
                if represented_osm_buildings.intersection(osm_members):
                    raise AssertionError(
                        "An original OSM building appears in multiple matches."
                    )

                if represented_microsoft_buildings.intersection(
                    microsoft_members
                ):
                    raise AssertionError(
                        "An original Microsoft building appears in multiple matches."
                    )

                represented_osm_buildings.update(osm_members)
                represented_microsoft_buildings.update(
                    microsoft_members
                )

                match_id = total_selected_matches + 1

                osm_ids = sorted(
                    index for dataset, index in osm_members
                    if dataset == "OSM"
                )

                microsoft_ids = sorted(
                    index for dataset, index in microsoft_members
                    if dataset == "Microsoft"
                )

                # Record one row for each selected matching group.
                match_records.append({
                    "match_id": match_id,
                    "component_id": component_number,
                    "candidate_edge_id": edge_id,
                    "osm_node": repr(osm_node),
                    "microsoft_node": repr(microsoft_node),
                    "osm_building_ids": json.dumps(osm_ids),
                    "microsoft_building_ids": json.dumps(
                        microsoft_ids
                    ),
                    "osm_building_count": len(osm_ids),
                    "microsoft_building_count": len(microsoft_ids),
                    "iou": float(edge["iou"]),
                    "weight": float(edge["weight"]),
                })

                # Export each original OSM building geometry.
                for building_id in osm_ids:
                    geometry_records.append({
                        "match_id": match_id,
                        "component_id": component_number,
                        "dataset": "OSM",
                        "building_id": building_id,
                        "counterpart_ids": json.dumps(
                            microsoft_ids
                        ),
                        "geometry": osm.geometry.iloc[building_id],
                    })

                # Export each original Microsoft building geometry.
                for building_id in microsoft_ids:
                    geometry_records.append({
                        "match_id": match_id,
                        "component_id": component_number,
                        "dataset": "Microsoft",
                        "building_id": building_id,
                        "counterpart_ids": json.dumps(osm_ids),
                        "geometry": microsoft.geometry.iloc[building_id],
                    })

                total_selected_matches += 1
                component_selected += 1

            component_records.append({
                "component_id": component_number,
                "intersection_nodes": len(component),
                "inclusion_nodes": inclusion_graph.number_of_nodes(),
                "inclusion_edges": inclusion_graph.number_of_edges(),
                "hierarchy_merges": len(merge_history),
                "osm_tree": _hierarchy_summary(osm_tree),
                "microsoft_tree": _hierarchy_summary(
                    microsoft_tree
                ),
                "candidate_edges": len(candidates),
                "selected_matches": component_selected,
            })


    # -----------------------------------------------------
    # Stage 4: Export CSV
    # -----------------------------------------------------

    with timed("export_results", timings):

        matches_path = output_dir / "matches.csv"

        matches_gdf_path = output_dir / "matched_buildings.geojson"

        qgis_style_path = output_dir / "matched_buildings.qml"

        summary_path = output_dir / "run_summary.json"

        # Build the GeoDataFrame, including the empty-result case.
        if geometry_records:
            matches_gdf = gpd.GeoDataFrame(
                geometry_records,
                geometry="geometry",
                crs=metric_crs,
            )
        else:
            matches_gdf = gpd.GeoDataFrame(
                {
                    "match_id": [],
                    "component_id": [],
                    "dataset": [],
                    "building_id": [],
                    "counterpart_ids": [],
                },
                geometry=gpd.GeoSeries([], crs=metric_crs),
                crs=metric_crs,
            )

        matches_gdf = matches_gdf.to_crs(output_crs)

        # Write the matching table.
        import pandas as pd

        matches_df = pd.DataFrame(match_records)

        matches_df.to_csv(
            matches_path,
            index=False,
            encoding="utf-8",
        )

        # Write original matched building geometries.
        matches_gdf.to_file(
            matches_gdf_path,
            driver="GeoJSON",
        )

        # Generate categorized QGIS styling.
        _write_qgis_style(qgis_style_path)


    # -----------------------------------------------------
    # Stage 5: Build run summary
    # -----------------------------------------------------

    summary = {
        "parameters": {
            "metric_crs": metric_crs,
            "output_crs": output_crs,
            "match_lambda": match_lambda,
            "canzar_local_ratio_threshold": 3.0,
            "theoretical_approximation_factor_from_paper": 3.0,
            "lp_solver": "highs-ds",
        },
        "datasets": {
            "osm_buildings": len(osm),
            "microsoft_buildings": len(microsoft),
        },
        "intersection_graph": {
            **graph_metrics(intersection_graph),
            "matched_components": len(matched_components),
            "isolated_nodes": component_summary[
                "isolated_node_count"
            ],
        },
        "matching": {
            "components_processed": len(component_records),
            "components_with_candidates": sum(
                c["candidate_edges"] > 0
                for c in component_records
            ),
            "components_without_candidates": sum(
                c["candidate_edges"] == 0
                for c in component_records
            ),
            "total_candidate_edges": total_candidates,
            "selected_matches": total_selected_matches,
            "represented_osm_buildings": len(
                represented_osm_buildings
            ),
            "represented_microsoft_buildings": len(
                represented_microsoft_buildings
            ),
        },
        "components": component_records,
        "timings": timings,
        "outputs": {
            "matches_csv": str(matches_path),
            "matched_buildings_geojson": str(matches_gdf_path),
            "matched_buildings_qml": str(qgis_style_path),
            "summary_json": str(summary_path),
        },
    }

    with open(summary_path, "w", encoding="utf-8") as file:
        json.dump(
            summary,
            file,
            indent=2,
            ensure_ascii=False,
        )

    return {
        "summary": summary,
        "matches_path": matches_path,
        "geojson_path": matches_gdf_path,
        "qgis_style_path": qgis_style_path,
        "summary_path": summary_path,
    }


if __name__ == "__main__":

    result = run_pipeline()

    print("\nBUILDING FOOTPRINT MATCHING COMPLETED")
    print("-------------------------------------")

    print(
        "OSM buildings:",
        result["summary"]["datasets"]["osm_buildings"],
    )

    print(
        "Microsoft buildings:",
        result["summary"]["datasets"]["microsoft_buildings"],
    )

    print(
        "Matched components:",
        result["summary"]["matching"]["components_processed"],
    )

    print(
        "Candidate edges:",
        result["summary"]["matching"]["total_candidate_edges"],
    )

    print(
        "Selected matches:",
        result["summary"]["matching"]["selected_matches"],
    )

    print("\nOutput files:")

    print(result["matches_path"])
    print(result["geojson_path"])
    print(result["summary_path"])
