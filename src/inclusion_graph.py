import networkx as nx

def directed_inclusion_weight(source, target):
    area = float(source.area)
    if area <= 0:
        raise ValueError("Source geometry must have positive area.")
    return float(source.intersection(target).area) / area

def vertex_score(graph, vertex):
    weights = sorted((d["weight"] for _, _, d in graph.in_edges(vertex, data=True)),
                     reverse=True)
    return float(weights[0] + weights[1]) if len(weights) >= 2 else 0.0

def update_all_scores(graph):
    for node in graph:
        graph.nodes[node]["score"] = vertex_score(graph, node)

def build_inclusion_graph(osm, microsoft, component):
    graph = nx.DiGraph()
    frames = {"OSM": osm, "Microsoft": microsoft}
    for dataset, index in sorted(component, key=lambda node: (node[0], node[1])):
        geom = frames[dataset].geometry.iloc[index]
        graph.add_node((dataset, index), dataset=dataset, geometry=geom,
                       members=frozenset({(dataset, index)}), score=0.0)
    osm_nodes = [n for n in graph if n[0] == "OSM"]
    ms_nodes = [n for n in graph if n[0] == "Microsoft"]
    for a_node in osm_nodes:
        for b_node in ms_nodes:
            a = graph.nodes[a_node]["geometry"]
            b = graph.nodes[b_node]["geometry"]
            if a.intersects(b):
                area = float(a.intersection(b).area)
                graph.add_edge(a_node, b_node, weight=directed_inclusion_weight(a, b),
                               intersection_area=area)
                graph.add_edge(b_node, a_node, weight=directed_inclusion_weight(b, a),
                               intersection_area=area)
    update_all_scores(graph)
    return graph
