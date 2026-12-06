import math

import networkx as nx

from .tree_constraints import build_path_constraints
from .fractional_lp import solve_fractional_lp
from .conflict_graph import get_conflicting_edge_indices


LOCAL_RATIO_THRESHOLD = 2.0


def _maximum_weight_antichain(tree, node_weights, tolerance):
    """
    Find a maximum-weight antichain in a rooted hierarchy tree.

    Comparable nodes (ancestor/descendant) cannot both be selected.
    The tree DP compares selecting a node with selecting its children.
    """
    if not tree:
        return [], 0.0

    order = list(nx.topological_sort(tree))
    dp = {}

    for node in reversed(order):
        children = sorted(tree.successors(node), key=str)

        include_weight = float(node_weights.get(node, 0.0))
        exclude_weight = sum(dp[child] for child in children)

        dp[node] = max(include_weight, exclude_weight)

    roots = sorted(
        (node for node in tree if tree.in_degree(node) == 0),
        key=str,
    )

    selected = []
    stack = list(reversed(roots))

    while stack:
        node = stack.pop()
        children = sorted(tree.successors(node), key=str)

        include_weight = float(node_weights.get(node, 0.0))
        exclude_weight = sum(dp[child] for child in children)

        # Deterministic tie-breaking: prefer excluding the parent.
        if include_weight > exclude_weight + tolerance:
            selected.append(node)
        else:
            stack.extend(reversed(children))

    total_weight = sum(
        float(node_weights.get(node, 0.0))
        for node in selected
    )

    return selected, total_weight


def _maximum_weight_independent_set_matching(
    osm_tree,
    microsoft_tree,
    active_edge_ids,
    candidates_by_id,
    weights,
    tolerance,
):
    """
    Apply the MWIS base case of Canzar et al. Algorithm 1.

    An independent set in the comparability graph of a tree is
    a maximum-weight antichain in that tree.
    """
    osm_node_weights = {}
    microsoft_node_weights = {}

    for edge_id in active_edge_ids:
        edge = candidates_by_id[edge_id]
        weight = weights[edge_id]

        osm_node = edge["osm_node"]
        microsoft_node = edge["microsoft_node"]

        osm_node_weights[osm_node] = max(
            osm_node_weights.get(osm_node, 0.0),
            weight,
        )
        microsoft_node_weights[microsoft_node] = max(
            microsoft_node_weights.get(microsoft_node, 0.0),
            weight,
        )

    osm_nodes, osm_weight = _maximum_weight_antichain(
        osm_tree,
        osm_node_weights,
        tolerance,
    )

    microsoft_nodes, microsoft_weight = _maximum_weight_antichain(
        microsoft_tree,
        microsoft_node_weights,
        tolerance,
    )

    def reconstruct(selected_nodes, endpoint_key):
        selected_ids = set()

        for node in selected_nodes:
            incident_ids = [
                edge_id
                for edge_id in active_edge_ids
                if candidates_by_id[edge_id][endpoint_key] == node
            ]

            if not incident_ids:
                raise RuntimeError(
                    f"Selected hierarchy node {node!r} "
                    "has no active incident candidate."
                )

            best_edge_id = min(
                incident_ids,
                key=lambda edge_id: (
                    -weights[edge_id],
                    str(edge_id),
                ),
            )

            selected_ids.add(best_edge_id)

        return selected_ids

    # Deterministic tie-breaking: choose the OSM tree on equal weight.
    if osm_weight >= microsoft_weight - tolerance:
        return reconstruct(osm_nodes, "osm_node")

    return reconstruct(microsoft_nodes, "microsoft_node")



def _support_partition_mwis_matching(
    osm_tree,
    microsoft_tree,
    active_edge_ids,
    candidates_by_id,
    weights,
    x_by_id,
    tolerance,
):
    """
    Derived MWIS fallback using the support-leaf partition.

    F1 contains active edges whose OSM endpoint is a support leaf.
    F2 contains active edges whose Microsoft endpoint is a support leaf.

    The F1 antichain is computed in the Microsoft tree, and the F2
    antichain is computed in the OSM tree. Reconstruction is restricted
    to the corresponding edge partition.
    """

    def support_leaves(tree, endpoint_key):
        incident_mass = {
            node: 0.0
            for node in tree
        }

        for edge_id, edge in candidates_by_id.items():
            value = x_by_id[edge_id]

            if value > tolerance:
                incident_mass[edge[endpoint_key]] += value

        return {
            node
            for node in tree
            if incident_mass[node] > tolerance
            and all(
                incident_mass[descendant] <= tolerance
                for descendant in nx.descendants(tree, node)
            )
        }

    osm_support_leaves = support_leaves(
        osm_tree,
        "osm_node",
    )
    microsoft_support_leaves = support_leaves(
        microsoft_tree,
        "microsoft_node",
    )

    F1 = set()
    F2 = set()

    for edge_id in active_edge_ids:
        edge = candidates_by_id[edge_id]

        osm_is_support_leaf = (
            edge["osm_node"] in osm_support_leaves
        )
        microsoft_is_support_leaf = (
            edge["microsoft_node"] in microsoft_support_leaves
        )

        if osm_is_support_leaf == microsoft_is_support_leaf:
            raise RuntimeError(
                "Support-partition invariant failed: active edge "
                f"{edge_id!r} has either zero or two support-leaf endpoints."
            )

        if osm_is_support_leaf:
            F1.add(edge_id)
        else:
            F2.add(edge_id)

    if F1 | F2 != set(active_edge_ids) or F1 & F2:
        raise RuntimeError(
            "Support-partition does not partition the active edges."
        )

    # Every support leaf must have exactly one positive-x incident edge.
    for _, endpoint_key, support_leaves_set in [
        (osm_tree, "osm_node", osm_support_leaves),
        (
            microsoft_tree,
            "microsoft_node",
            microsoft_support_leaves,
        ),
    ]:
        for node in support_leaves_set:
            positive_incident = [
                edge_id
                for edge_id, edge in candidates_by_id.items()
                if (
                    edge[endpoint_key] == node
                    and x_by_id[edge_id] > tolerance
                )
            ]

            if len(positive_incident) != 1:
                raise RuntimeError(
                    "Support-leaf uniqueness invariant failed for "
                    f"{node!r}: {len(positive_incident)} positive edges."
                )

    def solve_partition(partition, tree, endpoint_key):
        node_weights = {}

        for edge_id in partition:
            node = candidates_by_id[edge_id][endpoint_key]
            node_weights[node] = max(
                node_weights.get(node, 0.0),
                weights[edge_id],
            )

        selected_nodes, total_weight = _maximum_weight_antichain(
            tree,
            node_weights,
        tolerance,
        )

        selected_ids = set()

        for node in selected_nodes:
            incident_ids = [
                edge_id
                for edge_id in partition
                if candidates_by_id[edge_id][endpoint_key] == node
            ]

            if not incident_ids:
                raise RuntimeError(
                    f"Selected node {node!r} has no partition edge."
                )

            best_edge_id = min(
                incident_ids,
                key=lambda edge_id: (
                    -weights[edge_id],
                    str(edge_id),
                ),
            )
            selected_ids.add(best_edge_id)

        return selected_ids, total_weight

    # F1: support leaves in OSM; antichain in Microsoft.
    matching_F1, weight_F1 = solve_partition(
        F1,
        microsoft_tree,
        "microsoft_node",
    )

    # F2: support leaves in Microsoft; antichain in OSM.
    matching_F2, weight_F2 = solve_partition(
        F2,
        osm_tree,
        "osm_node",
    )

    if weight_F1 >= weight_F2:
        return matching_F1

    return matching_F2

def canzar_matching(
    osm_tree,
    microsoft_tree,
    candidates,
    tolerance=1e-8,
    *,
    local_ratio_threshold=LOCAL_RATIO_THRESHOLD,
    use_mwis_fallback=True,
    mwis_strategy="paper",
):
    """
    Approximate tree-constrained matching using Canzar et al.

    The default uses the paper-style MWIS reconstruction from
    Algorithm 1. Its feasibility and approximation guarantee are
    under investigation following a reproducible Lemma 4 discrepancy.

    The optional "support_partition" strategy uses a separately
    derived MWIS reconstruction. It is not the reconstruction printed
    in Algorithm 1, and its general guarantee is not yet established.

    A threshold of 3 with MWIS fallback disabled implements the
    local-ratio procedure intended for the 3-approximation.

    The fractional LP is solved once. Its basic feasible solution
    is maintained through the recursive procedure using the BFS
    update from Lemma 3.

    Returns stable candidate edge IDs.
    """
    if not math.isfinite(tolerance) or tolerance <= 0:
        raise ValueError("Tolerance must be finite and positive.")

    if (
        not math.isfinite(local_ratio_threshold)
        or local_ratio_threshold <= 0
    ):
        raise ValueError(
            "Local-ratio threshold must be finite and positive."
        )

    if not isinstance(use_mwis_fallback, bool):
        raise ValueError("use_mwis_fallback must be a boolean.")

    if mwis_strategy not in {"paper", "support_partition"}:
        raise ValueError(
            "mwis_strategy must be 'paper' or 'support_partition'."
        )

    if not candidates:
        return []

    edge_ids = [edge["edge_id"] for edge in candidates]

    if len(edge_ids) != len(set(edge_ids)):
        raise ValueError("Candidate edge IDs must be unique.")

    initial_candidates = sorted(
        candidates,
        key=lambda edge: str(edge["edge_id"]),
    )

    candidates_by_id = {
        edge["edge_id"]: edge
        for edge in initial_candidates
    }

    # Solve the fractional relaxation exactly once.
    constraints = build_path_constraints(
        osm_tree,
        microsoft_tree,
        initial_candidates,
    )

    lp_result = solve_fractional_lp(
        initial_candidates,
        constraints,
    )

    x_values = lp_result["x"]

    if len(x_values) != len(initial_candidates):
        raise RuntimeError(
            "LP solution length does not match the candidate count."
        )

    if any(not math.isfinite(float(value)) for value in x_values):
        raise RuntimeError("LP returned a non-finite variable value.")

    # Validate the LP variable bounds.
    for index, value in enumerate(x_values):
        value = float(value)

        if value < -tolerance or value > 1.0 + tolerance:
            raise RuntimeError(
                f"LP variable {index} violates its bounds: {value}"
            )

    # Validate every original leaf-path constraint.
    for constraint in constraints:
        total = sum(
            float(x_values[index])
            for index in constraint["candidate_indices"]
        )
        rhs = float(constraint.get("rhs", 1.0))

        if total > rhs + tolerance:
            raise RuntimeError(
                "LP solution violates a leaf-path constraint: "
                f"{constraint['dataset']} / {constraint['leaf']!r}; "
                f"sum={total}, rhs={rhs}"
            )

    x_by_id = {
        edge["edge_id"]: float(x_values[index])
        for index, edge in enumerate(initial_candidates)
    }

    weights = {
        edge["edge_id"]: float(edge["weight"])
        for edge in initial_candidates
    }

    if any(not math.isfinite(value) for value in weights.values()):
        raise ValueError("Candidate weights must be finite.")

    # Store the leaf-path capacities needed for the BFS updates.
    capacities = {
        (constraint["dataset"], constraint["leaf"]):
            float(constraint.get("rhs", 1.0))
        for constraint in constraints
    }

    path_nodes_by_leaf = {
        (constraint["dataset"], constraint["leaf"]):
            constraint["path_nodes"]
        for constraint in constraints
    }

    # Initially, F contains only positive-weight edges with x_e > 0.
    active_edge_ids = [
        edge["edge_id"]
        for edge in initial_candidates
        if (
            weights[edge["edge_id"]] > 0.0
            and x_by_id[edge["edge_id"]] > tolerance
        )
    ]

    def closed_neighborhood(edge_id, active_ids):
        edge = candidates_by_id[edge_id]

        active_candidates = [
            candidates_by_id[current_id]
            for current_id in active_ids
        ]

        index_by_id = {
            current_id: index
            for index, current_id in enumerate(active_ids)
        }

        edge_index = index_by_id[edge_id]

        open_indices = get_conflicting_edge_indices(
            osm_tree,
            microsoft_tree,
            active_candidates,
            edge_index,
        )

        neighborhood = {edge_id}

        for index in open_indices:
            neighborhood.add(active_ids[index])

        return neighborhood

    def update_bfs(edge_id, neighborhood):
        """
        Apply Lemma 3 after selecting edge e=(p,q):

        - Set x_e to zero.
        - Subtract x_e from every affected leaf-path capacity
          in the OSM tree containing p.
        - Do the symmetric update in the Microsoft tree.
        - Leave all other fractional variables unchanged.
        """
        selected_x = x_by_id[edge_id]
        selected_edge = candidates_by_id[edge_id]

        if selected_x <= tolerance:
            raise RuntimeError(
                "The selected edge does not have positive LP value."
            )

        osm_node = selected_edge["osm_node"]
        microsoft_node = selected_edge["microsoft_node"]

        for key, path_nodes in path_nodes_by_leaf.items():
            dataset, leaf = key

            if dataset == "OSM":
                endpoint = osm_node
            else:
                endpoint = microsoft_node

            if endpoint not in path_nodes:
                continue

            updated_capacity = capacities[key] - selected_x

            if updated_capacity < -tolerance:
                raise RuntimeError(
                    "BFS capacity update produced a negative "
                    f"capacity for {key!r}: {updated_capacity}"
                )

            capacities[key] = max(0.0, updated_capacity)

        x_by_id[edge_id] = 0.0

        # Verify feasibility of the updated fractional solution
        # under the updated leaf-path capacities.
        for constraint in constraints:
            key = (constraint["dataset"], constraint["leaf"])

            total = sum(
                x_by_id[initial_candidates[index]["edge_id"]]
                for index in constraint["candidate_indices"]
            )

            rhs = capacities[key]

            if total > rhs + tolerance:
                raise RuntimeError(
                    "Updated BFS solution violates a leaf-path "
                    f"constraint: {key!r}; sum={total}, rhs={rhs}"
                )

        # The neighborhood argument is retained here deliberately:
        # it identifies the local-ratio decomposition being applied.
        if edge_id not in neighborhood:
            raise RuntimeError(
                "Selected edge is missing from its closed neighborhood."
            )

    def recurse(active_ids, depth=0):
        if depth > len(initial_candidates) + 1:
            raise RuntimeError(
                "Canzar recursion did not make sufficient progress."
            )

        # Algorithm 1 removes all edges with non-positive residual weight.
        active_ids = [
            edge_id
            for edge_id in active_ids
            if weights[edge_id] > 0.0
        ]

        if not active_ids:
            return set()

        # Find an edge whose closed-neighborhood LP mass meets the configured threshold.
        selected_edge_id = None
        selected_neighborhood = None

        for edge_id in active_ids:
            neighborhood = closed_neighborhood(edge_id, active_ids)

            neighborhood_x = sum(
                x_by_id[neighbor_id]
                for neighbor_id in neighborhood
            )

            if neighborhood_x <= local_ratio_threshold + tolerance:
                selected_edge_id = edge_id
                selected_neighborhood = neighborhood
                break

        # If no qualifying edge exists, the 3-approximation
        # must not enter the MWIS fallback.
        if selected_edge_id is None:
            if not use_mwis_fallback:
                raise RuntimeError(
                    "No edge has closed-neighborhood LP mass "
                    f"at most {local_ratio_threshold}. "
                    "The expected BFS/local-ratio invariant may "
                    "have failed."
                )

            if mwis_strategy == "support_partition":
                return _support_partition_mwis_matching(
                    osm_tree,
                    microsoft_tree,
                    active_ids,
                    candidates_by_id,
                    weights,
                    x_by_id,
                    tolerance,
                )

            return _maximum_weight_independent_set_matching(
                osm_tree,
                microsoft_tree,
                active_ids,
                candidates_by_id,
                weights,
                tolerance,
            )

        # Local-ratio decomposition:
        # w1 is selected_edge_weight on N[e0], zero elsewhere.
        selected_weight = weights[selected_edge_id]

        if selected_weight <= 0.0:
            raise RuntimeError(
                "Selected edge has non-positive residual weight."
            )

        for neighbor_id in selected_neighborhood:
            weights[neighbor_id] -= selected_weight

        # Apply the BFS update from Lemma 3.
        update_bfs(
            selected_edge_id,
            selected_neighborhood,
        )

        # Recurse on the same edge set with updated residual weights.
        recursive_matching = recurse(
            active_ids,
            depth + 1,
        )

        # Add e0 only if the recursive solution contains no edge
        # from its closed conflict neighborhood.
        if not selected_neighborhood.intersection(recursive_matching):
            recursive_matching.add(selected_edge_id)

        return recursive_matching

    selected_ids = recurse(active_edge_ids)

    return sorted(selected_ids, key=str)


def canzar_matching_3_approx(
    osm_tree,
    microsoft_tree,
    candidates,
    tolerance=1e-8,
):
    """
    Run the Canzar et al. 3-approximation local-ratio algorithm.

    Uses the threshold 3 and does not use the MWIS fallback.
    The initial fractional solution is expected to be a BFS.
    """
    return canzar_matching(
        osm_tree,
        microsoft_tree,
        candidates,
        tolerance=tolerance,
        local_ratio_threshold=3.0,
        use_mwis_fallback=False,
    )

def canzar_matching_support_partition(
    osm_tree,
    microsoft_tree,
    candidates,
    tolerance=1e-8,
):
    """
    Run Canzar local-ratio recursion with the derived
    support-partition MWIS fallback.

    This is a separate strategy and is not the MWIS reconstruction
    printed in Canzar et al. Algorithm 1.
    """
    return canzar_matching(
        osm_tree,
        microsoft_tree,
        candidates,
        tolerance=tolerance,
        mwis_strategy="support_partition",
    )
