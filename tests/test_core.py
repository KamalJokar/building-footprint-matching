
import networkx as nx
from shapely.geometry import box

from src.inclusion_graph import vertex_score
from src.hierarchy_builder import (
    HierarchyState,
    merge_predecessors,
    build_hierarchies,
    select_merge_candidate,
)
from src.tree_constraints import build_path_constraints
from src.fractional_lp import solve_fractional_lp
from src.conflict_graph import get_conflicting_edge_indices
from src.canzar import (
    canzar_matching,
    _maximum_weight_antichain,
    _maximum_weight_independent_set_matching,
)
from src.tree_matching import tree_constrained_matching


# ---------------------------------------------------------
# Phase 0 and Phase 1 tests
# ---------------------------------------------------------

def test_vertex_score():
    g = nx.DiGraph()
    g.add_edge("a", "c", weight=0.2)
    g.add_edge("b", "c", weight=0.7)

    assert abs(vertex_score(g, "c") - 0.9) < 1e-12



def test_select_merge_candidate_ignores_ineligible_vertices():
    graph = nx.DiGraph()

    ineligible = ("OSM", 1)
    eligible = ("Microsoft", 2)
    child_a = ("OSM", 3)
    child_b = ("OSM", 4)

    graph.add_node(ineligible, score=100.0)
    graph.add_node(eligible, score=0.0)
    graph.add_edge(child_a, eligible, weight=0.0)
    graph.add_edge(child_b, eligible, weight=0.0)

    assert select_merge_candidate(graph) == eligible


def test_select_merge_candidate_raises_without_eligible_vertex():
    graph = nx.DiGraph()
    graph.add_edge(("OSM", 1), ("Microsoft", 1), weight=0.0)

    try:
        select_merge_candidate(graph)
    except ValueError as exc:
        assert "at least two predecessors" in str(exc)
    else:
        raise AssertionError("Expected ValueError for no eligible vertex.")

def test_merge():
    g = nx.DiGraph()

    a, b, target = ("OSM", 1), ("OSM", 2), ("Microsoft", 7)

    for node, geom in [
        (a, box(0, 0, 1, 1)),
        (b, box(1, 0, 2, 1)),
        (target, box(0, 0, 2, 1)),
    ]:
        g.add_node(
            node,
            dataset=node[0],
            geometry=geom,
            members=frozenset({node}),
            score=0.0,
        )

    for child in (a, b):
        g.add_edge(
            child,
            target,
            weight=1.0,
            intersection_area=1.0,
        )
        g.add_edge(
            target,
            child,
            weight=1.0,
            intersection_area=1.0,
        )

    state = HierarchyState.from_inclusion_graph(g)
    result = merge_predecessors(state, target)

    assert result["parent"] in state.inclusion_graph
    assert a not in state.inclusion_graph
    assert b not in state.inclusion_graph
    assert state.trees["OSM"].has_edge(result["parent"], a)
    assert state.trees["OSM"].has_edge(result["parent"], b)




def test_merge_updates_parent_geometry_weights_and_scores():
    graph = nx.DiGraph()

    a = ("OSM", 1)
    b = ("OSM", 2)
    target = ("Microsoft", 1)
    other = ("Microsoft", 2)

    geometries = {
        a: box(0, 0, 1, 1),
        b: box(1, 0, 2, 1),
        target: box(0, 0, 2, 1),
        other: box(0, 0, 0.5, 1),
    }

    for node, geometry in geometries.items():
        graph.add_node(
            node,
            dataset=node[0],
            geometry=geometry,
            members=frozenset({node}),
            score=0.0,
        )

    for source, destination, weight in [
        (a, target, 1.0),
        (target, a, 0.5),
        (b, target, 1.0),
        (target, b, 0.5),
        (a, other, 0.5),
        (other, a, 1.0),
    ]:
        graph.add_edge(source, destination, weight=weight)

    state = HierarchyState.from_inclusion_graph(graph)
    result = merge_predecessors(state, target)

    parent = result["parent"]
    parent_geometry = state.inclusion_graph.nodes[parent]["geometry"]

    assert parent_geometry.equals(geometries[a].union(geometries[b]))
    assert abs(parent_geometry.area - 2.0) < 1e-12

    assert abs(state.inclusion_graph[parent][target]["weight"] - 1.0) < 1e-12
    assert abs(state.inclusion_graph[target][parent]["weight"] - 1.0) < 1e-12
    assert abs(state.inclusion_graph[parent][other]["weight"] - 0.25) < 1e-12
    assert abs(state.inclusion_graph[other][parent]["weight"] - 1.0) < 1e-12

    assert abs(state.inclusion_graph.nodes[parent]["score"] - 2.0) < 1e-12
    assert state.inclusion_graph.nodes[target]["score"] == 0.0
    assert state.inclusion_graph.nodes[other]["score"] == 0.0

def test_boundary_touching_component_builds_hierarchy():
    import geopandas as gpd

    from src.intersection_graph import (
        build_intersection_graph,
        get_component_summary,
    )
    from src.inclusion_graph import build_inclusion_graph

    osm = gpd.GeoDataFrame(
        geometry=[
            box(0, 0, 1, 1),
            box(2, 0, 3, 1),
        ],
        crs="EPSG:25833",
    )

    microsoft = gpd.GeoDataFrame(
        geometry=[box(1, 0, 2, 1)],
        crs="EPSG:25833",
    )

    intersection_graph = build_intersection_graph(osm, microsoft)
    summary = get_component_summary(intersection_graph)

    assert summary["matched_component_count"] == 1

    component = summary["matched_components"][0]
    inclusion_graph = build_inclusion_graph(osm, microsoft, component)

    assert all(
        data["weight"] == 0.0
        for _, _, data in inclusion_graph.edges(data=True)
    )

    state = HierarchyState.from_inclusion_graph(inclusion_graph)
    history = build_hierarchies(state)

    assert len(history) == 1
    assert state.inclusion_graph.number_of_nodes() == 2
    assert state.trees["OSM"].number_of_nodes() == 3
    assert state.trees["Microsoft"].number_of_nodes() == 1


def test_intersection_graph_separates_components_and_isolates():
    import geopandas as gpd

    from src.intersection_graph import (
        build_intersection_graph,
        get_component_summary,
    )

    osm = gpd.GeoDataFrame(
        geometry=[
            box(0, 0, 1, 1),
            box(10, 0, 11, 1),
            box(20, 0, 21, 1),
        ],
        crs="EPSG:25833",
    )

    microsoft = gpd.GeoDataFrame(
        geometry=[
            box(0.2, 0.2, 0.8, 0.8),
            box(10.2, 0.2, 10.8, 0.8),
            box(30, 0, 31, 1),
        ],
        crs="EPSG:25833",
    )

    graph = build_intersection_graph(osm, microsoft)
    summary = get_component_summary(graph)

    assert graph.number_of_nodes() == 6
    assert graph.number_of_edges() == 2
    assert summary["matched_component_count"] == 2
    assert summary["isolated_node_count"] == 2
    assert summary["total_components"] == 4
    assert all(len(component) == 2 for component in summary["matched_components"])

def test_first_eight_merges_match_notebook():
    from src.config import OSM_PATH, MICROSOFT_PATH, METRIC_CRS
    from src.data_loader import load_buildings
    from src.preprocessing import prepare_pair
    from src.intersection_graph import (
        build_intersection_graph,
        get_component_summary,
    )
    from src.inclusion_graph import build_inclusion_graph
    from src.hierarchy_builder import merge_predecessors, HierarchyState

    osm, microsoft = load_buildings(OSM_PATH, MICROSOFT_PATH)
    osm, microsoft = prepare_pair(osm, microsoft, METRIC_CRS)

    intersection_graph = build_intersection_graph(osm, microsoft)
    summary = get_component_summary(intersection_graph)
    component = max(summary["matched_components"], key=len)

    inclusion_graph = build_inclusion_graph(osm, microsoft, component)
    state = HierarchyState.from_inclusion_graph(inclusion_graph)

    expected_merges = [
        (("OSM", 1886), ("OSM", 1901)),
        (("OSM", 1914), ("OSM", 1948)),
        (("OSM", 1951), ("OSM", 765)),
        (("OSM", 779), ("OSM", 780)),
        (("OSM", 786), ("OSM", 1885)),
        (("OSM", "merge_4"), ("OSM", 1887)),
        (("OSM", 1891), ("OSM", 1895)),
        (("OSM", "merge_6"), ("OSM", 1898)),
    ]

    actual_merges = []

    for _ in range(8):
        result = merge_predecessors(state)
        actual_merges.append(result["children"])

    assert actual_merges == expected_merges


# ---------------------------------------------------------
# Synthetic hierarchy for Phase 2 fractional LP tests
# ---------------------------------------------------------

def make_fractional_test_trees():
    osm = nx.DiGraph()

    osm.add_node(
        ("OSM", "root"),
        members=frozenset({
            ("OSM", "a"),
            ("OSM", "c"),
        }),
    )
    osm.add_node(
        ("OSM", "a"),
        members=frozenset({("OSM", "a")}),
    )
    osm.add_node(
        ("OSM", "c"),
        members=frozenset({("OSM", "c")}),
    )

    osm.add_edge(("OSM", "root"), ("OSM", "a"))
    osm.add_edge(("OSM", "root"), ("OSM", "c"))

    ms = nx.DiGraph()

    ms.add_node(
        ("Microsoft", "root"),
        members=frozenset({
            ("Microsoft", "b"),
            ("Microsoft", "d"),
            ("Microsoft", "e"),
        }),
    )
    ms.add_node(
        ("Microsoft", "bc"),
        members=frozenset({
            ("Microsoft", "b"),
            ("Microsoft", "d"),
        }),
    )
    ms.add_node(
        ("Microsoft", "b"),
        members=frozenset({("Microsoft", "b")}),
    )
    ms.add_node(
        ("Microsoft", "d"),
        members=frozenset({("Microsoft", "d")}),
    )
    ms.add_node(
        ("Microsoft", "e"),
        members=frozenset({("Microsoft", "e")}),
    )

    ms.add_edge(("Microsoft", "root"), ("Microsoft", "bc"))
    ms.add_edge(("Microsoft", "root"), ("Microsoft", "e"))
    ms.add_edge(("Microsoft", "bc"), ("Microsoft", "b"))
    ms.add_edge(("Microsoft", "bc"), ("Microsoft", "d"))

    candidates = [
        {
            "edge_id": 0,
            "osm_node": ("OSM", "root"),
            "microsoft_node": ("Microsoft", "e"),
            "iou": 1.0,
            "weight": 1.0,
        },
        {
            "edge_id": 1,
            "osm_node": ("OSM", "a"),
            "microsoft_node": ("Microsoft", "bc"),
            "iou": 1.0,
            "weight": 1.0,
        },
        {
            "edge_id": 2,
            "osm_node": ("OSM", "c"),
            "microsoft_node": ("Microsoft", "b"),
            "iou": 1.0,
            "weight": 1.0,
        },
    ]

    return osm, ms, candidates


def test_path_constraints_use_individual_capacities():
    osm, ms, candidates = make_fractional_test_trees()

    capacities = {
        ("OSM", ("OSM", "a")): 0.7,
        ("OSM", ("OSM", "c")): 0.8,
        ("Microsoft", ("Microsoft", "b")): 0.6,
        ("Microsoft", ("Microsoft", "d")): 0.9,
        ("Microsoft", ("Microsoft", "e")): 0.5,
    }

    constraints = build_path_constraints(
        osm,
        ms,
        candidates,
        capacities=capacities,
    )

    for constraint in constraints:
        key = (constraint["dataset"], constraint["leaf"])
        assert abs(constraint["rhs"] - capacities[key]) < 1e-10

    result = solve_fractional_lp(candidates, constraints)

    assert result["success"]

    for constraint in constraints:
        total = sum(
            result["x"][i]
            for i in constraint["candidate_indices"]
        )
        assert total <= constraint["rhs"] + 1e-8

# ---------------------------------------------------------
# Phase 2 tests
# ---------------------------------------------------------

def test_fractional_lp_solution():
    osm, ms, candidates = make_fractional_test_trees()

    constraints = build_path_constraints(osm, ms, candidates)
    result = solve_fractional_lp(candidates, constraints)

    assert result["success"]
    assert abs(result["objective"] - 1.5) < 1e-8
    assert len(result["x"]) == 3

    for value in result["x"]:
        assert abs(float(value) - 0.5) < 1e-8


def test_conflict_sets_are_symmetric():
    osm, ms, candidates = make_fractional_test_trees()

    conflict_sets = [
        set(
            get_conflicting_edge_indices(
                osm, ms, candidates, i
            )
        )
        for i in range(len(candidates))
    ]

    for i, conflicts in enumerate(conflict_sets):
        assert i not in conflicts

        for j in conflicts:
            assert i in conflict_sets[j]


def test_incomparable_endpoints_do_not_conflict():
    osm = nx.DiGraph()
    osm.add_edges_from([
        (("OSM", "root"), ("OSM", "a")),
        (("OSM", "root"), ("OSM", "c")),
    ])

    ms = nx.DiGraph()
    ms.add_edges_from([
        (("Microsoft", "root"), ("Microsoft", "x")),
        (("Microsoft", "root"), ("Microsoft", "y")),
    ])

    candidates = [
        {
            "edge_id": 0,
            "osm_node": ("OSM", "a"),
            "microsoft_node": ("Microsoft", "x"),
            "weight": 1.0,
        },
        {
            "edge_id": 1,
            "osm_node": ("OSM", "c"),
            "microsoft_node": ("Microsoft", "x"),
            "weight": 1.0,
        },
        {
            "edge_id": 2,
            "osm_node": ("OSM", "c"),
            "microsoft_node": ("Microsoft", "y"),
            "weight": 1.0,
        },
    ]

    assert get_conflicting_edge_indices(
        osm, ms, candidates, 0
    ) == [1]

    assert get_conflicting_edge_indices(
        osm, ms, candidates, 1
    ) == [0, 2]

    assert get_conflicting_edge_indices(
        osm, ms, candidates, 2
    ) == [1]



def test_canzar_fractional_matching():
    osm, ms, candidates = make_fractional_test_trees()

    matching = canzar_matching(osm, ms, candidates)

    assert matching == [0]
    assert len(matching) == len(set(matching))

    candidate_by_id = {
        edge["edge_id"]: edge
        for edge in candidates
    }

    used_osm = set()
    used_ms = set()

    for edge_id in matching:
        edge = candidate_by_id[edge_id]

        osm_members = osm.nodes[
            edge["osm_node"]
        ]["members"]

        ms_members = ms.nodes[
            edge["microsoft_node"]
        ]["members"]

        assert not used_osm.intersection(osm_members)
        assert not used_ms.intersection(ms_members)

        used_osm.update(osm_members)
        used_ms.update(ms_members)


def test_tree_constrained_matching_public_interface():
    osm = nx.DiGraph()
    ms = nx.DiGraph()

    osm.add_node(
        ("OSM", 1),
        geometry=box(0, 0, 2, 2),
        members=frozenset({("OSM", 1)}),
    )

    ms.add_node(
        ("Microsoft", 1),
        geometry=box(0, 0, 2, 2),
        members=frozenset({("Microsoft", 1)}),
    )

    matching = tree_constrained_matching(
        osm,
        ms,
        match_lambda=0.3,
    )

    assert len(matching) == 1
    assert matching[0]["osm_node"] == ("OSM", 1)
    assert matching[0]["microsoft_node"] == ("Microsoft", 1)
    assert abs(matching[0]["iou"] - 1.0) < 1e-12
    assert abs(matching[0]["weight"] - 0.7) < 1e-12


def test_tree_constrained_matching_empty_candidates():
    osm = nx.DiGraph()
    ms = nx.DiGraph()

    osm.add_node(
        ("OSM", 1),
        geometry=box(0, 0, 1, 1),
        members=frozenset({("OSM", 1)}),
    )

    ms.add_node(
        ("Microsoft", 1),
        geometry=box(2, 2, 3, 3),
        members=frozenset({("Microsoft", 1)}),
    )

    matching = tree_constrained_matching(
        osm,
        ms,
        match_lambda=0.3,
    )

    assert matching == []


# ---------------------------------------------------------
# Additional validation tests
# ---------------------------------------------------------


def test_build_inclusion_graph_creates_correct_directed_edges():
    import geopandas as gpd

    from src.inclusion_graph import build_inclusion_graph

    osm = gpd.GeoDataFrame(
        geometry=[
            box(0, 0, 2, 2),
            box(1, 0, 4, 2),
        ],
        crs="EPSG:25833",
    )

    microsoft = gpd.GeoDataFrame(
        geometry=[
            box(1, 0, 2, 2),
            box(3, 0, 5, 2),
        ],
        crs="EPSG:25833",
    )

    component = {
        ("OSM", 0),
        ("OSM", 1),
        ("Microsoft", 0),
        ("Microsoft", 1),
    }

    graph = build_inclusion_graph(osm, microsoft, component)

    assert graph.number_of_nodes() == 4
    assert graph.number_of_edges() == 6

    expected_weights = {
        (("OSM", 0), ("Microsoft", 0)): 0.5,
        (("Microsoft", 0), ("OSM", 0)): 1.0,
        (("OSM", 1), ("Microsoft", 0)): 1.0 / 3.0,
        (("Microsoft", 0), ("OSM", 1)): 1.0,
        (("OSM", 1), ("Microsoft", 1)): 1.0 / 3.0,
        (("Microsoft", 1), ("OSM", 1)): 0.5,
    }

    for (source, target), expected in expected_weights.items():
        assert graph.has_edge(source, target)
        assert abs(graph[source][target]["weight"] - expected) < 1e-12

    assert not graph.has_edge(("OSM", 0), ("Microsoft", 1))
    assert not graph.has_edge(("Microsoft", 1), ("OSM", 0))

    assert all(
        source[0] != target[0]
        for source, target in graph.edges()
    )

def test_directed_inclusion_weights_use_source_area():
    from src.inclusion_graph import directed_inclusion_weight

    geometry_a = box(0, 0, 2, 2)
    geometry_b = box(1, 0, 4, 2)

    weight_a_to_b = directed_inclusion_weight(
        geometry_a, geometry_b
    )
    weight_b_to_a = directed_inclusion_weight(
        geometry_b, geometry_a
    )

    assert abs(weight_a_to_b - 0.5) < 1e-12
    assert abs(weight_b_to_a - (1.0 / 3.0)) < 1e-12
    assert weight_a_to_b != weight_b_to_a


def test_candidate_graph_threshold_boundary():
    from src.candidate_graph import build_candidate_graph

    osm = nx.DiGraph()
    ms = nx.DiGraph()

    osm.add_node(
        ("OSM", 1),
        geometry=box(0, 0, 2, 2),
    )

    ms.add_node(
        ("Microsoft", 1),
        geometry=box(0, 0, 2, 2),
    )

    # Identical geometries have IoU = 1.
    candidates = build_candidate_graph(osm, ms, 0.999)

    assert len(candidates) == 1
    assert candidates[0]["iou"] == 1.0

    # A threshold of exactly 1 is invalid.
    try:
        build_candidate_graph(osm, ms, 1.0)
    except ValueError:
        pass
    else:
        raise AssertionError("Expected ValueError for match_lambda=1.0")

    # A negative threshold is also invalid.
    try:
        build_candidate_graph(osm, ms, -0.1)
    except ValueError:
        pass
    else:
        raise AssertionError("Expected ValueError for negative match_lambda")

def test_candidate_graph_multiple_pairs_and_strict_threshold():
    from src.candidate_graph import build_candidate_graph

    osm = nx.DiGraph()
    microsoft = nx.DiGraph()

    osm.add_node(("OSM", 0), geometry=box(0, 0, 2, 2))
    osm.add_node(("OSM", 1), geometry=box(10, 0, 12, 2))

    microsoft.add_node(
        ("Microsoft", 0),
        geometry=box(0, 0, 1, 2),
    )
    microsoft.add_node(
        ("Microsoft", 1),
        geometry=box(10, 0, 12, 2),
    )

    candidates = build_candidate_graph(osm, microsoft, 0.4)

    assert len(candidates) == 2
    assert [edge["edge_id"] for edge in candidates] == [0, 1]

    assert candidates[0]["osm_node"] == ("OSM", 0)
    assert candidates[0]["microsoft_node"] == ("Microsoft", 0)
    assert abs(candidates[0]["iou"] - 0.5) < 1e-12
    assert abs(candidates[0]["weight"] - 0.1) < 1e-12

    assert candidates[1]["osm_node"] == ("OSM", 1)
    assert candidates[1]["microsoft_node"] == ("Microsoft", 1)
    assert abs(candidates[1]["iou"] - 1.0) < 1e-12
    assert abs(candidates[1]["weight"] - 0.6) < 1e-12

    strict_candidates = build_candidate_graph(osm, microsoft, 0.5)

    assert len(strict_candidates) == 1
    assert strict_candidates[0]["edge_id"] == 0
    assert strict_candidates[0]["osm_node"] == ("OSM", 1)

def test_completed_hierarchies_are_valid_trees():
    from src.config import OSM_PATH, MICROSOFT_PATH, METRIC_CRS
    from src.data_loader import load_buildings
    from src.preprocessing import prepare_pair
    from src.intersection_graph import (
        build_intersection_graph,
        get_component_summary,
    )
    from src.inclusion_graph import build_inclusion_graph
    from src.hierarchy_builder import (
        HierarchyState,
        build_hierarchies,
    )

    # Load and prepare the real Berlin datasets.
    osm, microsoft = load_buildings(
        OSM_PATH,
        MICROSOFT_PATH,
    )
    osm, microsoft = prepare_pair(
        osm,
        microsoft,
        METRIC_CRS,
    )

    # Select the largest matched component.
    intersection_graph = build_intersection_graph(
        osm,
        microsoft,
    )
    summary = get_component_summary(intersection_graph)
    component = max(summary["matched_components"], key=len)

    # Build both hierarchy trees completely.
    inclusion_graph = build_inclusion_graph(
        osm,
        microsoft,
        component,
    )
    state = HierarchyState.from_inclusion_graph(inclusion_graph)

    build_hierarchies(state)

    # The inclusion graph should finish with two roots.
    assert state.inclusion_graph.number_of_nodes() == 2

    for dataset in ("OSM", "Microsoft"):
        tree = state.trees[dataset]

        # Exactly one root.
        roots = [
            node for node in tree
            if tree.in_degree(node) == 0
        ]
        assert len(roots) == 1

        # Every non-root node has exactly one parent.
        for node in tree:
            if node not in roots:
                assert tree.in_degree(node) == 1

        # The hierarchy must be acyclic and connected.
        assert nx.is_directed_acyclic_graph(tree)
        assert nx.is_connected(tree.to_undirected())

        # A tree with N nodes has N - 1 edges.
        assert tree.number_of_edges() == tree.number_of_nodes() - 1

# ---------------------------------------------------------
# Input validation tests
# ---------------------------------------------------------

def test_load_buildings_rejects_missing_osm_file(tmp_path):
    import pytest
    from src.data_loader import load_buildings

    osm_path = tmp_path / "missing_osm.geojson"
    microsoft_path = tmp_path / "microsoft.geojson"
    microsoft_path.write_text("placeholder", encoding="utf-8")

    with pytest.raises(FileNotFoundError, match="OSM input file"):
        load_buildings(osm_path, microsoft_path)


def test_load_buildings_rejects_missing_microsoft_file(tmp_path):
    import pytest
    from src.data_loader import load_buildings

    osm_path = tmp_path / "osm.geojson"
    microsoft_path = tmp_path / "missing_microsoft.geojson"
    osm_path.write_text("placeholder", encoding="utf-8")

    with pytest.raises(FileNotFoundError, match="Microsoft input file"):
        load_buildings(osm_path, microsoft_path)


# ---------------------------------------------------------
# CRS validation tests
# ---------------------------------------------------------


def test_prepare_buildings_rejects_missing_crs():
    import geopandas as gpd
    import pytest
    from src.preprocessing import prepare_buildings

    buildings = gpd.GeoDataFrame(
        geometry=[box(0, 0, 1, 1)],
    )

    with pytest.raises(ValueError, match="has no CRS"):
        prepare_buildings(buildings, "EPSG:25833")


def test_prepare_buildings_rejects_missing_geometry():
    import geopandas as gpd
    import pytest
    from src.preprocessing import prepare_buildings

    buildings = gpd.GeoDataFrame(
        geometry=[None],
        crs="EPSG:25833",
    )

    with pytest.raises(ValueError, match="missing geometries"):
        prepare_buildings(buildings, "EPSG:25833")


def test_prepare_buildings_rejects_empty_geometry():
    import geopandas as gpd
    import pytest
    from shapely.geometry import Polygon
    from src.preprocessing import prepare_buildings

    buildings = gpd.GeoDataFrame(
        geometry=[Polygon()],
        crs="EPSG:25833",
    )

    with pytest.raises(ValueError, match="empty geometries"):
        prepare_buildings(buildings, "EPSG:25833")


def test_prepare_buildings_rejects_invalid_geometry():
    import geopandas as gpd
    import pytest
    from shapely.geometry import Polygon
    from src.preprocessing import prepare_buildings

    invalid_polygon = Polygon([
        (0, 0), (2, 2), (0, 2), (2, 0), (0, 0)
    ])
    buildings = gpd.GeoDataFrame(
        geometry=[invalid_polygon],
        crs="EPSG:25833",
    )

    with pytest.raises(ValueError, match="invalid geometries"):
        prepare_buildings(buildings, "EPSG:25833")


def test_prepare_buildings_rejects_zero_area_projected_geometry():
    import geopandas as gpd
    import pytest
    from shapely.geometry import LineString
    from src.preprocessing import prepare_buildings

    buildings = gpd.GeoDataFrame(
        geometry=[LineString([(0, 0), (1, 1)])],
        crs="EPSG:25833",
    )

    with pytest.raises(ValueError, match="zero-area geometries"):
        prepare_buildings(buildings, "EPSG:25833")

def test_prepare_buildings_rejects_invalid_target_crs():
    import geopandas as gpd
    import pytest
    from src.preprocessing import prepare_buildings

    buildings = gpd.GeoDataFrame(
        {"building_id": [1]},
        geometry=[box(13.40, 52.51, 13.41, 52.52)],
        crs="EPSG:4326",
    )

    with pytest.raises(ValueError, match="Invalid target CRS"):
        prepare_buildings(buildings, "not-a-valid-crs")


def test_prepare_buildings_rejects_geographic_target_crs():
    import geopandas as gpd
    import pytest
    from src.preprocessing import prepare_buildings

    buildings = gpd.GeoDataFrame(
        {"building_id": [1]},
        geometry=[box(13.40, 52.51, 13.41, 52.52)],
        crs="EPSG:4326",
    )

    with pytest.raises(ValueError, match="Target CRS must be projected"):
        prepare_buildings(buildings, "EPSG:4326")


def test_prepare_buildings_accepts_projected_target_crs():
    import geopandas as gpd
    from src.preprocessing import prepare_buildings

    buildings = gpd.GeoDataFrame(
        {"building_id": [1]},
        geometry=[box(13.40, 52.51, 13.41, 52.52)],
        crs="EPSG:4326",
    )

    result = prepare_buildings(buildings, "EPSG:25833")

    assert result.crs.to_epsg() == 25833
    assert len(result) == 1
    assert result.geometry.iloc[0].is_valid
    assert result.geometry.iloc[0].area > 0

def test_maximum_weight_antichain_dynamic_programming():
    tree = nx.DiGraph()
    tree.add_edges_from([
        ("root", "a"),
        ("root", "b"),
    ])

    # Selecting the two children (5 + 6) is better than root (8).
    selected, total_weight = _maximum_weight_antichain(
        tree,
        {
            "root": 8.0,
            "a": 5.0,
            "b": 6.0,
        },
        tolerance=1e-8,
    )

    assert set(selected) == {"a", "b"}
    assert abs(total_weight - 11.0) < 1e-8

    # A heavier parent must be selected instead of its descendants.
    selected, total_weight = _maximum_weight_antichain(
        tree,
        {
            "root": 12.0,
            "a": 5.0,
            "b": 6.0,
        },
        tolerance=1e-8,
    )

    assert selected == ["root"]
    assert abs(total_weight - 12.0) < 1e-8


def test_canzar_performs_multiple_bfs_updates(monkeypatch):
    import src.canzar as canzar_module

    original_conflict_function = (
        canzar_module.get_conflicting_edge_indices
    )
    neighborhood_checks = []

    def counted_conflict_function(
        osm_tree,
        microsoft_tree,
        candidates,
        edge_index,
    ):
        neighborhood_checks.append(edge_index)
        return original_conflict_function(
            osm_tree,
            microsoft_tree,
            candidates,
            edge_index,
        )

    monkeypatch.setattr(
        canzar_module,
        "get_conflicting_edge_indices",
        counted_conflict_function,
    )

    osm = nx.DiGraph()
    ms = nx.DiGraph()

    osm_leaves = [
        ("OSM", "a"),
        ("OSM", "b"),
        ("OSM", "c"),
    ]
    ms_leaves = [
        ("Microsoft", "x"),
        ("Microsoft", "y"),
        ("Microsoft", "z"),
    ]

    for root, leaves in [
        (("OSM", "root"), osm_leaves),
        (("Microsoft", "root"), ms_leaves),
    ]:
        tree = osm if root[0] == "OSM" else ms
        tree.add_node(root, members=frozenset(leaves))

        for leaf in leaves:
            tree.add_node(leaf, members=frozenset({leaf}))
            tree.add_edge(root, leaf)

    candidates = [
        {
            "edge_id": index,
            "osm_node": osm_leaves[index],
            "microsoft_node": ms_leaves[index],
            "iou": 1.0,
            "weight": 1.0,
        }
        for index in range(3)
    ]

    constraints = build_path_constraints(osm, ms, candidates)
    lp_result = solve_fractional_lp(candidates, constraints)

    assert lp_result["success"]
    assert all(abs(float(value) - 1.0) < 1e-8 for value in lp_result["x"])

    matching = canzar_matching(osm, ms, candidates)

    assert matching == [0, 1, 2]
    assert len(neighborhood_checks) == 3

def test_mwis_base_case_reconstructs_candidate_edges():
    osm, ms, _ = make_fractional_test_trees()

    candidates = [
        {
            "edge_id": 10,
            "osm_node": ("OSM", "a"),
            "microsoft_node": ("Microsoft", "e"),
            "weight": 5.0,
        },
        {
            "edge_id": 11,
            "osm_node": ("OSM", "c"),
            "microsoft_node": ("Microsoft", "d"),
            "weight": 6.0,
        },
    ]

    candidates_by_id = {
        edge["edge_id"]: edge
        for edge in candidates
    }

    matching = _maximum_weight_independent_set_matching(
        osm,
        ms,
        [10, 11],
        candidates_by_id,
        {
            10: 5.0,
            11: 6.0,
        },
        tolerance=1e-8,
    )

    assert matching == {10, 11}
