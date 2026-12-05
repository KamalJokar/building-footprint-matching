import time
from contextlib import contextmanager
import networkx as nx

@contextmanager
def timed(label, sink=None):
    record = {"stage": label}
    start = time.perf_counter()
    try:
        yield record
    finally:
        record["seconds"] = time.perf_counter() - start
        if sink is not None:
            sink.append(record)

def graph_metrics(graph):
    return {"nodes": graph.number_of_nodes(), "edges": graph.number_of_edges(),
            "components": nx.number_connected_components(graph.to_undirected())}

def hierarchy_metrics(tree):
    return {"nodes": tree.number_of_nodes(), "edges": tree.number_of_edges(),
            "is_directed_acyclic": nx.is_directed_acyclic_graph(tree),
            "roots": [n for n in tree if tree.in_degree(n) == 0],
            "leaves": [n for n in tree if tree.out_degree(n) == 0]}
