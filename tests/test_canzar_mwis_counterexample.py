import sys
import numpy as np
import networkx as nx

import src.canzar as canzar_module

from src.conflict_graph import get_conflicting_edge_indices
from src.fractional_lp import solve_fractional_lp
from src.tree_constraints import build_path_constraints


def make_lemma4_tree(prefix, child_count):
    tree = nx.DiGraph()
    root = f"{prefix}_root"
    tree.add_node(root, members=set())

    groups = {}

    for group_index in range(child_count):
        parent = f"{prefix}_parent_{group_index}"
        leaves = [
            f"{prefix}_leaf_{group_index}_{child_index}"
            for child_index in range(child_count)
        ]

        tree.add_node(parent, members=set(leaves))
        tree.add_edge(root, parent)
        groups[group_index] = leaves

        for leaf in leaves:
            tree.add_node(leaf, members={leaf})
            tree.add_edge(parent, leaf)

    tree.nodes[root]["members"] = {
        leaf
        for leaves in groups.values()
        for leaf in leaves
    }

    return tree, groups


def make_lemma4_instance():
    # The paper's construction uses k-1 children per internal node.
    # With k=5, each tree has four root children and four leaves
    # beneath each of those children.
    child_count = 4

    osm_tree, osm_groups = make_lemma4_tree("osm", child_count)
    microsoft_tree, microsoft_groups = make_lemma4_tree(
        "ms",
        child_count,
    )

    candidates = []
    edge_id = 0

    # Every OSM leaf connects to the correspondingly indexed
    # child of the Microsoft root.
    for leaves in osm_groups.values():
        for child_index, leaf in enumerate(leaves):
            candidates.append({
                "edge_id": edge_id,
                "osm_node": leaf,
                "microsoft_node": f"ms_parent_{child_index}",
                "weight": 1.0,
            })
            edge_id += 1

    # Symmetric construction from Microsoft leaves to OSM root children.
    for leaves in microsoft_groups.values():
        for child_index, leaf in enumerate(leaves):
            candidates.append({
                "edge_id": edge_id,
                "osm_node": f"osm_parent_{child_index}",
                "microsoft_node": leaf,
                "weight": 1.0,
            })
            edge_id += 1

    return osm_tree, microsoft_tree, candidates


def test_lemma4_mwis_reconstruction_exposes_two_tree_conflict(
    monkeypatch,
):
    osm_tree, microsoft_tree, candidates = make_lemma4_instance()

    constraints = build_path_constraints(
        osm_tree,
        microsoft_tree,
        candidates,
    )

    lp_result = solve_fractional_lp(candidates, constraints)
    assert lp_result["success"], lp_result["message"]
    x = np.asarray(lp_result["x"], dtype=float)

    # Verify that the LP solution is a basic feasible solution.
    matrix = np.zeros((len(constraints), len(candidates)))

    for row_index, constraint in enumerate(constraints):
        for edge_index in constraint["candidate_indices"]:
            matrix[row_index, edge_index] = 1.0

    active_rows = np.isclose(matrix @ x, 1.0, atol=1e-8)
    active_lower = np.isclose(x, 0.0, atol=1e-8)
    active_upper = np.isclose(x, 1.0, atol=1e-8)

    active_matrix = np.vstack([
        matrix[active_rows],
        np.eye(len(x))[active_lower],
        np.eye(len(x))[active_upper],
    ])

    assert len(candidates) == 32
    assert len(constraints) == 32
    assert np.allclose(x, 0.2, atol=1e-8)
    assert np.linalg.matrix_rank(active_matrix) == len(candidates)

    # Verify the support-leaf structure used in Lemma 1.
    osm_mass = {
        node: sum(
            x[i]
            for i, edge in enumerate(candidates)
            if edge["osm_node"] == node
        )
        for node in osm_tree
    }
    microsoft_mass = {
        node: sum(
            x[i]
            for i, edge in enumerate(candidates)
            if edge["microsoft_node"] == node
        )
        for node in microsoft_tree
    }

    osm_support_leaves = {
        node
        for node in osm_tree
        if osm_mass[node] > 1e-8
        and all(
            osm_mass[descendant] <= 1e-8
            for descendant in nx.descendants(osm_tree, node)
        )
    }
    microsoft_support_leaves = {
        node
        for node in microsoft_tree
        if microsoft_mass[node] > 1e-8
        and all(
            microsoft_mass[descendant] <= 1e-8
            for descendant in nx.descendants(microsoft_tree, node)
        )
    }

    assert len(osm_support_leaves) == 16
    assert len(microsoft_support_leaves) == 16

    # Lemma 1: every support leaf has exactly one positive incident edge.
    for tree, endpoint_key, support_leaves in [
        (osm_tree, "osm_node", osm_support_leaves),
        (microsoft_tree, "microsoft_node", microsoft_support_leaves),
    ]:
        for node in support_leaves:
            positive_degree = sum(
                x[i] > 1e-8
                for i, edge in enumerate(candidates)
                if edge[endpoint_key] == node
            )
            assert positive_degree == 1, (
                f"Support leaf {node!r} has {positive_degree} "
                "positive incident edges."
            )

    # Every positive edge has exactly one support-leaf endpoint.
    F1 = {
        i for i, edge in enumerate(candidates)
        if x[i] > 1e-8 and edge["osm_node"] in osm_support_leaves
    }
    F2 = {
        i for i, edge in enumerate(candidates)
        if x[i] > 1e-8
        and edge["microsoft_node"] in microsoft_support_leaves
    }

    assert len(F1) == 16
    assert len(F2) == 16
    assert F1.isdisjoint(F2)
    assert F1 | F2 == set(np.flatnonzero(x > 1e-8))

    assert all(
        candidates[i]["microsoft_node"] not in microsoft_support_leaves
        for i in F1
    )
    assert all(
        candidates[i]["osm_node"] not in osm_support_leaves
        for i in F2
    )

    # Verify that every edge satisfies the MWIS base-case condition.
    for edge_index in range(len(candidates)):
        conflicts = get_conflicting_edge_indices(
            osm_tree,
            microsoft_tree,
            candidates,
            edge_index,
        )
        neighborhood_mass = x[edge_index] + sum(
            x[index] for index in conflicts
        )
        assert np.isclose(neighborhood_mass, 2.2, atol=1e-8)

    # Record the actual MWIS base-case invocation during Canzar execution.
    original_mwis = (
        canzar_module._maximum_weight_independent_set_matching
    )
    mwis_calls = []

    def recording_mwis(*args, **kwargs):
        selected = original_mwis(*args, **kwargs)
        mwis_calls.append({
            "active_edge_ids": set(args[2]),
            "selected_edge_ids": set(selected),
        })
        return selected

    monkeypatch.setattr(
        canzar_module,
        "_maximum_weight_independent_set_matching",
        recording_mwis,
    )

    matching = set(
        canzar_module.canzar_matching(
            osm_tree,
            microsoft_tree,
            candidates,
        )
    )

    assert len(mwis_calls) == 1
    assert len(mwis_calls[0]["active_edge_ids"]) == 32
    assert matching == mwis_calls[0]["selected_edge_ids"]

    # Document whether the reconstructed edges conflict in either tree.
    selected_indices = [
        index
        for index, edge in enumerate(candidates)
        if edge["edge_id"] in matching
    ]

    conflicting_pairs = []

    for index in selected_indices:
        conflicts = set(get_conflicting_edge_indices(
            osm_tree,
            microsoft_tree,
            candidates,
            index,
        ))

        for other_index in selected_indices:
            if other_index > index and other_index in conflicts:
                conflicting_pairs.append((index, other_index))

    print("\n=== LEMMA 4 MWIS COUNTEREXAMPLE ===")
    print("Candidate edges:", len(candidates))
    print("LP variables:", len(x))
    print("LP value:", np.unique(np.round(x, 10)))
    print("Active constraint rank:", np.linalg.matrix_rank(active_matrix))
    print("MWIS base-case calls:", len(mwis_calls))
    print("Selected edges:", len(matching))
    print("Conflicting selected pairs:", len(conflicting_pairs))
    print("Example conflicts:", conflicting_pairs[:10])

    # The implementation breaks the tie in favour of the OSM-side MWIS.
    # In this construction, that reconstructs edges 0 through 15.
    assert matching == set(range(16))

    selected_edges = [
        candidates[index]
        for index in selected_indices
    ]
    assert len({edge["osm_node"] for edge in selected_edges}) == 16
    assert len({edge["microsoft_node"] for edge in selected_edges}) == 4

    selected_microsoft_nodes = {
        edge["microsoft_node"] for edge in selected_edges
    }
    assert selected_microsoft_nodes == {
        f"ms_parent_{i}" for i in range(4)
    }
    assert all(
        microsoft_tree.out_degree(node) > 0
        for node in selected_microsoft_nodes
    )
    # This is the exact conflict count for the reconstructed set.
    assert len(conflicting_pairs) == 24, (
        f"Expected 24 conflicting pairs, found {len(conflicting_pairs)}."
    )

    print("OSM support leaves:", len(osm_support_leaves))
    print("Microsoft support leaves:", len(microsoft_support_leaves))
    print("F1 edges:", len(F1))
    print("F2 edges:", len(F2))


def test_canzar_3_approximation_on_lemma4_instance():
    osm_tree, microsoft_tree, candidates = make_lemma4_instance()

    matching_ids = canzar_module.canzar_matching_3_approx(
        osm_tree,
        microsoft_tree,
        candidates,
    )

    constraints = build_path_constraints(
        osm_tree,
        microsoft_tree,
        candidates,
    )
    lp_result = solve_fractional_lp(candidates, constraints)

    assert lp_result["success"], lp_result["message"]

    index_by_id = {
        edge["edge_id"]: index
        for index, edge in enumerate(candidates)
    }

    assert len(matching_ids) == len(set(matching_ids))
    assert all(edge_id in index_by_id for edge_id in matching_ids)

    matching_set = set(matching_ids)
    conflicting_pairs = []

    for edge_id in matching_ids:
        edge_index = index_by_id[edge_id]

        conflicts = get_conflicting_edge_indices(
            osm_tree,
            microsoft_tree,
            candidates,
            edge_index,
        )

        for other_index in conflicts:
            other_id = candidates[other_index]["edge_id"]

            if other_id in matching_set and edge_id < other_id:
                conflicting_pairs.append((edge_id, other_id))

    assert not conflicting_pairs, (
        f"The returned matching contains conflicts: {conflicting_pairs}"
    )

    matching_weight = sum(
        candidates[index_by_id[edge_id]]["weight"]
        for edge_id in matching_ids
    )

    assert matching_weight + 1e-8 >= lp_result["objective"] / 3.0


def test_support_partition_mwis_on_lemma4_instance(monkeypatch):
    osm_tree, microsoft_tree, candidates = make_lemma4_instance()

    constraints = build_path_constraints(
        osm_tree,
        microsoft_tree,
        candidates,
    )
    lp_result = solve_fractional_lp(candidates, constraints)

    assert lp_result["success"], lp_result["message"]

    # Confirm the expected fractional objective for this construction.
    x = np.asarray(lp_result["x"], dtype=float)
    assert np.allclose(x, 0.2, atol=1e-8)

    lp_objective = float(lp_result["objective"])
    assert np.isclose(lp_objective, 6.4, atol=1e-8)

    # Record that the new fallback is actually reached.
    original_fallback = (
        canzar_module._support_partition_mwis_matching
    )
    fallback_calls = []

    def recording_fallback(*args, **kwargs):
        selected = original_fallback(*args, **kwargs)
        fallback_calls.append({
            "active_edge_ids": set(args[2]),
            "selected_edge_ids": set(selected),
        })
        return selected

    monkeypatch.setattr(
        canzar_module,
        "_support_partition_mwis_matching",
        recording_fallback,
    )

    matching_ids = (
        canzar_module.canzar_matching_support_partition(
            osm_tree,
            microsoft_tree,
            candidates,
        )
    )

    assert len(fallback_calls) == 1
    assert len(fallback_calls[0]["active_edge_ids"]) == 32

    index_by_id = {
        edge["edge_id"]: index
        for index, edge in enumerate(candidates)
    }

    assert len(matching_ids) == len(set(matching_ids))
    assert all(edge_id in index_by_id for edge_id in matching_ids)

    # Check feasibility in both trees using the conflict definition.
    matching_set = set(matching_ids)
    conflicting_pairs = []

    for edge_id in matching_ids:
        edge_index = index_by_id[edge_id]

        conflicts = get_conflicting_edge_indices(
            osm_tree,
            microsoft_tree,
            candidates,
            edge_index,
        )

        for other_index in conflicts:
            other_id = candidates[other_index]["edge_id"]

            if other_id in matching_set and str(edge_id) < str(other_id):
                conflicting_pairs.append((edge_id, other_id))

    assert not conflicting_pairs, (
        f"Support-partition matching contains conflicts: "
        f"{conflicting_pairs}"
    )

    matching_weight = sum(
        candidates[index_by_id[edge_id]]["weight"]
        for edge_id in matching_ids
    )

    assert matching_weight + 1e-8 >= lp_objective / 2.0

    # For this symmetric instance, either partition gives weight four.
    assert np.isclose(matching_weight, 4.0, atol=1e-8)
    assert len(matching_ids) == 4

    print("\n=== SUPPORT-PARTITION LEMMA 4 TEST ===")
    print("LP objective:", lp_objective)
    print("Half-LP bound:", lp_objective / 2.0)
    print("Fallback calls:", len(fallback_calls))
    print("Active edges:", len(fallback_calls[0]["active_edge_ids"]))
    print("Selected edge IDs:", matching_ids)
    print("Matching weight:", matching_weight)
    print("Conflicting pairs:", len(conflicting_pairs))



def test_support_partition_mwis_after_bfs_update(monkeypatch):
    osm_tree, microsoft_tree, candidates = make_lemma4_instance()

    # Add one independent leaf to each tree.
    osm_tree.add_node("osm_extra_leaf", members={"osm_extra_leaf"})
    osm_tree.add_edge("osm_root", "osm_extra_leaf")
    osm_tree.nodes["osm_root"]["members"].add("osm_extra_leaf")

    microsoft_tree.add_node(
        "ms_extra_leaf",
        members={"ms_extra_leaf"},
    )
    microsoft_tree.add_edge("ms_root", "ms_extra_leaf")
    microsoft_tree.nodes["ms_root"]["members"].add("ms_extra_leaf")

    # This edge has a closed-neighborhood LP mass of one.
    candidates.append({
        "edge_id": 32,
        "osm_node": "osm_extra_leaf",
        "microsoft_node": "ms_extra_leaf",
        "weight": 1.0,
    })

    original_fallback = (
        canzar_module._support_partition_mwis_matching
    )
    fallback_calls = []

    def recording_fallback(*args, **kwargs):
        fallback_calls.append({
            "active_ids": set(args[2]),
            "x_by_id": dict(args[5]),
        })
        return original_fallback(*args, **kwargs)

    monkeypatch.setattr(
        canzar_module,
        "_support_partition_mwis_matching",
        recording_fallback,
    )

    matching_ids = set(
        canzar_module.canzar_matching_support_partition(
            osm_tree,
            microsoft_tree,
            candidates,
        )
    )

    # The independent edge must be removed from the residual problem
    # after its BFS update, before the fallback receives the other edges.
    assert len(fallback_calls) == 1
    assert fallback_calls[0]["active_ids"] == set(range(32))
    assert np.isclose(fallback_calls[0]["x_by_id"][32], 0.0)

    # The recursive result must restore the independent edge.
    assert 32 in matching_ids

    # Check that the final matching is feasible in both trees.
    index_by_id = {
        edge["edge_id"]: index
        for index, edge in enumerate(candidates)
    }

    for edge_id in matching_ids:
        conflicts = get_conflicting_edge_indices(
            osm_tree,
            microsoft_tree,
            candidates,
            index_by_id[edge_id],
        )
        conflicting_ids = {
            candidates[index]["edge_id"]
            for index in conflicts
        }
        assert not (matching_ids & conflicting_ids)

    matching_weight = sum(
        candidates[index_by_id[edge_id]]["weight"]
        for edge_id in matching_ids
    )

    assert np.isclose(matching_weight, 5.0, atol=1e-8)

    print("\n=== SUPPORT-PARTITION AFTER BFS UPDATE ===")
    print("Fallback calls:", len(fallback_calls))
    print("Fallback active edges:", len(fallback_calls[0]["active_ids"]))
    print("Updated edge LP value:", fallback_calls[0]["x_by_id"][32])
    print("Selected edge IDs:", sorted(matching_ids))
    print("Matching weight:", matching_weight)


def test_support_partition_selects_heavier_F2_matching():
    osm_tree, microsoft_tree, candidates = make_lemma4_instance()

    for edge in candidates:
        if edge["edge_id"] >= 16:
            edge["weight"] = 2.0

    constraints = build_path_constraints(
        osm_tree, microsoft_tree, candidates
    )
    lp_result = solve_fractional_lp(candidates, constraints)
    assert lp_result["success"], lp_result["message"]

    matching_ids = set(
        canzar_module.canzar_matching_support_partition(
            osm_tree, microsoft_tree, candidates
        )
    )

    # The heavier F2 partition must be selected.
    assert matching_ids
    assert matching_ids.isdisjoint(set(range(16)))
    assert matching_ids.issubset(set(range(16, 32)))

    matching_weight = sum(
        edge["weight"]
        for edge in candidates
        if edge["edge_id"] in matching_ids
    )

    assert np.isclose(matching_weight, 8.0, atol=1e-8)
    assert matching_weight + 1e-8 >= lp_result["objective"] / 2.0

    index_by_id = {
        edge["edge_id"]: index
        for index, edge in enumerate(candidates)
    }
    for edge_id in matching_ids:
        conflicts = get_conflicting_edge_indices(
            osm_tree, microsoft_tree, candidates, index_by_id[edge_id]
        )
        conflicting_ids = {
            candidates[index]["edge_id"] for index in conflicts
        }
        assert matching_ids.isdisjoint(conflicting_ids)


def test_canzar_3_approx_preserves_bfs_after_every_update():
    osm_tree, microsoft_tree, candidates = make_lemma4_instance()
    ordered = sorted(candidates, key=lambda edge: str(edge["edge_id"]))
    constraints = build_path_constraints(
        osm_tree, microsoft_tree, ordered
    )

    lp_result = solve_fractional_lp(ordered, constraints)
    assert lp_result["success"], lp_result["message"]

    updates = []

    def trace(frame, event, arg):
        if frame.f_code.co_name == "update_bfs" and event == "return":
            local = frame.f_locals
            updates.append((
                local["edge_id"],
                dict(local["capacities"]),
                dict(local["x_by_id"]),
            ))
        return trace

    previous_trace = sys.gettrace()
    try:
        sys.settrace(trace)
        matching = canzar_module.canzar_matching_3_approx(
            osm_tree, microsoft_tree, candidates
        )
    finally:
        sys.settrace(previous_trace)

    def check_bfs_and_feasibility(values, capacities):
        x = np.array(
            [values[edge["edge_id"]] for edge in ordered],
            dtype=float,
        )
        rows = []

        for constraint in constraints:
            row = np.zeros(len(x))
            row[constraint["candidate_indices"]] = 1.0
            key = (constraint["dataset"], constraint["leaf"])
            total = row @ x
            rhs = capacities[key]

            assert total <= rhs + 1e-8

            if np.isclose(total, rhs, atol=1e-8):
                rows.append(row)

        for index, value in enumerate(x):
            if (
                np.isclose(value, 0.0, atol=1e-8)
                or np.isclose(value, 1.0, atol=1e-8)
            ):
                row = np.zeros(len(x))
                row[index] = 1.0
                rows.append(row)

        rank = np.linalg.matrix_rank(np.asarray(rows))
        assert rank == len(x), (
            f"Updated LP solution is not a BFS: rank={rank}, "
            f"variables={len(x)}"
        )

    initial_values = {
        edge["edge_id"]: float(lp_result["x"][index])
        for index, edge in enumerate(ordered)
    }
    initial_capacities = {
        (constraint["dataset"], constraint["leaf"]):
            float(constraint["rhs"])
        for constraint in constraints
    }

    check_bfs_and_feasibility(initial_values, initial_capacities)

    assert len(updates) == 4
    assert [update[0] for update in updates] == [0, 1, 10, 11]

    for edge_id, capacities, values in updates:
        check_bfs_and_feasibility(values, capacities)

    assert len(matching) == 4
