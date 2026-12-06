"""
Phase 2: Tree-constrained building footprint matching.
"""

from .candidate_graph import build_candidate_graph
from .canzar import canzar_matching_3_approx


def tree_constrained_matching(
    osm_tree,
    microsoft_tree,
    match_lambda,
    tolerance=1e-8,
):
    """
    Match OSM and Microsoft hierarchy trees.

    Candidate edges are generated using intersection over union (IoU).
    The Canzar algorithm then computes an approximate
    tree-constrained maximum-weight matching.
    """

    candidates = build_candidate_graph(
        osm_tree,
        microsoft_tree,
        match_lambda,
    )

    if not candidates:
        return []

    selected_edge_ids = canzar_matching_3_approx(
        osm_tree,
        microsoft_tree,
        candidates,
        tolerance=tolerance,
    )

    candidates_by_id = {
        edge["edge_id"]: edge
        for edge in candidates
    }

    return [
        candidates_by_id[edge_id]
        for edge_id in selected_edge_ids
    ]
