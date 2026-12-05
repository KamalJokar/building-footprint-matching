
def build_path_constraints(
    osm_tree,
    microsoft_tree,
    candidates,
    capacities=None,
):
    """
    Build one matching constraint for every original building leaf
    in both hierarchy trees.

    Candidate indices refer to positions in the supplied candidate list.
    Stable edge IDs remain stored separately in candidate dictionaries.

    capacities maps (dataset, leaf) to the corresponding RHS value.
    Missing capacities default to 1.0.
    """
    constraints = []
    capacities = capacities or {}

    for dataset, tree, endpoint_key in [
        ("OSM", osm_tree, "osm_node"),
        ("Microsoft", microsoft_tree, "microsoft_node"),
    ]:
        leaves = sorted(
            (node for node in tree if tree.out_degree(node) == 0),
            key=lambda node: (node[0], str(node[1])),
        )

        for leaf in leaves:
            path_nodes = {
                node for node, attrs in tree.nodes(data=True)
                if leaf in attrs["members"]
            }

            if leaf not in path_nodes:
                raise ValueError(
                    f"Leaf {leaf!r} is missing from its own path."
                )

            candidate_indices = [
                i for i, edge in enumerate(candidates)
                if edge[endpoint_key] in path_nodes
            ]

            if candidate_indices:
                constraints.append({
                    "dataset": dataset,
                    "leaf": leaf,
                    "path_nodes": path_nodes,
                    "candidate_indices": candidate_indices,
                    "rhs": float(capacities.get((dataset, leaf), 1.0)),
                })

    return constraints
