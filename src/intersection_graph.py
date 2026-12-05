import networkx as nx

def build_intersection_graph(osm, microsoft):
    if osm.crs != microsoft.crs:
        raise ValueError("Both layers must have the same CRS.")
    pairs = microsoft.sindex.query(osm.geometry, predicate="intersects")
    graph = nx.Graph()
    graph.add_nodes_from((("OSM", i) for i in range(len(osm))), dataset="OSM")
    graph.add_nodes_from((("Microsoft", j) for j in range(len(microsoft))),
                         dataset="Microsoft")
    graph.add_edges_from((("OSM", int(i)), ("Microsoft", int(j)))
                         for i, j in zip(pairs[0], pairs[1]))
    return graph

def get_component_summary(graph):
    components = list(nx.connected_components(graph))
    matched = [c for c in components
               if any(n[0] == "OSM" for n in c)
               and any(n[0] == "Microsoft" for n in c)]
    isolated = [c for c in components if len(c) == 1]
    return {"components": components, "matched_components": matched,
            "isolated_components": isolated,
            "total_components": len(components),
            "matched_component_count": len(matched),
            "isolated_node_count": sum(map(len, isolated))}
