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

    # This is deliberately a diagnostic assertion: the test passes
    # when it reproduces the suspected feasibility discrepancy.
    assert conflicting_pairs, (
        "The expected MWIS reconstruction conflict was not reproduced."
    )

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
