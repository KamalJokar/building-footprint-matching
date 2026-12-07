from dataclasses import dataclass, field
import networkx as nx
from shapely.ops import unary_union
from .inclusion_graph import update_all_scores

@dataclass
class HierarchyState:
    inclusion_graph: nx.DiGraph
    trees: dict = field(default_factory=dict)
    merge_counter: int = 0

    @classmethod
    def from_inclusion_graph(cls, graph):
        trees = {"OSM": nx.DiGraph(), "Microsoft": nx.DiGraph()}
        for node, attrs in graph.nodes(data=True):
            trees[attrs["dataset"]].add_node(node, **attrs)
        return cls(graph, trees)

def select_merge_candidate(graph):
    # Deterministic tie-break used in the working notebook; not specified by paper.
    if not graph:
        raise ValueError("Cannot select from an empty graph.")

    eligible = [node for node in graph if graph.in_degree(node) >= 2]
    if not eligible:
        raise ValueError(
            "No merge candidate has at least two predecessors."
        )

    return max(
        eligible,
        key=lambda n: (
            graph.nodes[n].get("score", 0.0),
            n[0],
            str(n[1]),
        ),
    )

def merge_predecessors(state, selected_vertex=None):
    graph = state.inclusion_graph
    if graph.number_of_nodes() <= 2:
        raise StopIteration("Only the two root nodes remain.")
    if selected_vertex is None:
        selected_vertex = select_merge_candidate(graph)
    incoming = sorted(graph.in_edges(selected_vertex, data=True),
                      key=lambda e: (-e[2]["weight"], e[0][0], str(e[0][1])))
    if len(incoming) < 2:
        raise ValueError(f"{selected_vertex!r} has fewer than two predecessors.")
    children = [incoming[0][0], incoming[1][0]]
    datasets = {n[0] for n in children}
    if len(datasets) != 1:
        raise ValueError("Predecessors must belong to the same dataset.")
    dataset = children[0][0]
    parent = (dataset, f"merge_{state.merge_counter}")
    state.merge_counter += 1

    parent_geometry = unary_union([graph.nodes[n]["geometry"] for n in children])
    parent_members = frozenset().union(*(graph.nodes[n]["members"] for n in children))
    tree = state.trees[dataset]
    tree.add_node(parent, dataset=dataset, geometry=parent_geometry,
                  members=parent_members, score=0.0)
    for child in children:
        if child not in tree:
            raise AssertionError(f"Tree missing child {child!r}.")
        tree.add_edge(parent, child)

    opposite = [n for n in graph if n not in children
                and n[0] != dataset]
    for child in children:
        graph.remove_node(child)
    graph.add_node(parent, dataset=dataset, geometry=parent_geometry,
                   members=parent_members, score=0.0)

    for other in opposite:
        other_geom = graph.nodes[other]["geometry"]
        if parent_geometry.intersects(other_geom):
            area = float(parent_geometry.intersection(other_geom).area)
            pa, oa = float(parent_geometry.area), float(other_geom.area)
            if pa <= 0 or oa <= 0:
                raise ValueError("Encountered non-positive geometry area.")
            graph.add_edge(parent, other, weight=area / pa, intersection_area=area)
            graph.add_edge(other, parent, weight=area / oa, intersection_area=area)

    update_all_scores(graph)
    return {"selected_vertex": selected_vertex, "children": tuple(children),
            "parent": parent, "members": parent_members,
            "geometry_area": float(parent_geometry.area),
            "active_nodes": graph.number_of_nodes(),
            "active_edges": graph.number_of_edges()}

def build_hierarchies(state, max_merges=None):
    history = []
    while state.inclusion_graph.number_of_nodes() > 2:
        if max_merges is not None and len(history) >= max_merges:
            break
        history.append(merge_predecessors(state))
    return history
