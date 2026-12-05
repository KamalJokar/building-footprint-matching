def calculate_iou(geometry_a, geometry_b):
    """Calculate intersection over union for two geometries."""
    intersection_area = float(geometry_a.intersection(geometry_b).area)
    union_area = float(geometry_a.union(geometry_b).area)

    if union_area <= 0:
        raise ValueError("Geometry union must have positive area.")

    return intersection_area / union_area


def build_candidate_graph(osm_tree, microsoft_tree, match_lambda):
    """
    Build candidate matching edges between two completed hierarchy trees.

    Each candidate edge connects one OSM hierarchy node to one Microsoft
    hierarchy node. Edges with IoU <= match_lambda are excluded.
    """
    if not 0 <= match_lambda < 1:
        raise ValueError("match_lambda must be between 0 and 1.")

    candidates = []
    edge_id = 0

    for osm_node, osm_attrs in osm_tree.nodes(data=True):
        osm_geometry = osm_attrs["geometry"]

        for ms_node, ms_attrs in microsoft_tree.nodes(data=True):
            ms_geometry = ms_attrs["geometry"]

            iou = calculate_iou(osm_geometry, ms_geometry)

            if iou > match_lambda:
                candidates.append({
                    "edge_id": edge_id,
                    "osm_node": osm_node,
                    "microsoft_node": ms_node,
                    "iou": iou,
                    "weight": iou - match_lambda,
                })
                edge_id += 1

    return candidates
