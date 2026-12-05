
import networkx as nx


def get_comparable_nodes(tree, node):
    """Return a node and all its ancestors and descendants."""
    ancestors = nx.ancestors(tree, node)
    descendants = nx.descendants(tree, node)
    return ancestors | descendants | {node}


def get_conflicting_edge_indices(
    osm_tree,
    microsoft_tree,
    candidates,
    edge_index,
):
    """
    Return all other candidate edges that conflict with the selected edge.

    Two edges conflict if their OSM endpoints or their Microsoft
    endpoints are equal or ancestor/descendant in the corresponding tree.

    The selected edge itself is excluded. The closed neighborhood
    must be constructed separately by the calling algorithm.
    """
    edge = candidates[edge_index]

    osm_vertices = get_comparable_nodes(
        osm_tree,
        edge["osm_node"],
    )
    ms_vertices = get_comparable_nodes(
        microsoft_tree,
        edge["microsoft_node"],
    )

    conflicts = []

    for i, candidate in enumerate(candidates):
        if i == edge_index:
            continue

        if (
            candidate["osm_node"] in osm_vertices
            or candidate["microsoft_node"] in ms_vertices
        ):
            conflicts.append(i)

    return sorted(conflicts)
