# -*- coding: utf-8 -*-

import networkx as nx
import matplotlib.pyplot as plt
from collections import Counter

# ------- IMPLEMENT HERE ANY AUXILIARY FUNCTIONS NEEDED ------- #

def plot_distribution(dist, title, xlabel="Degree", ylabel="Frequency"):
    """Helper to plot degree distributions."""
    plt.figure(figsize=(10, 6))
    plt.bar(range(len(dist)), dist, color='skyblue', edgecolor='black')
    plt.title(title)
    plt.xlabel(xlabel)
    plt.ylabel(ylabel)
    plt.show()

# --------------- END OF AUXILIARY FUNCTIONS ------------------ #

def degree_distribution(G: nx.DiGraph, degree_type: str, \
                        node_type: str, bestN: int) -> tuple:
    '''Compute the in-, out- or general degree distribution.

    Parameters
    ----------
    - param: G : Networkx graph
    - param: degree_type : str ('in', 'out', 'general')
    - param: node_type : str ('TF', 'TG', 'all')
    - param: bestN : int (number of top nodes)

    - return: list (degree frequency distribution)
    - return: dict (top N nodes and their degrees)
    '''

    # Filter nodes based on node_type attribute
    if node_type == 'all':
        target_nodes = G.nodes()
    else:
        # Assuming nodes have a 'type' attribute (TF or TG)
        target_nodes = [n for n, attr in G.nodes(data=True) if attr.get('type') == node_type]

    # Calculate degrees based on degree_type
    if degree_type == 'in':
        degrees = dict(G.in_degree(target_nodes))
    elif degree_type == 'out':
        degrees = dict(G.out_degree(target_nodes))
    else:
        degrees = dict(G.degree(target_nodes))

    # 1. Compute frequency distribution list
    if not degrees:
        deg_freq = []
    else:
        max_deg = max(degrees.values())
        counts = Counter(degrees.values())
        deg_freq = [counts.get(i, 0) for i in range(max_deg + 1)]

    # 2. Get top N nodes
    sorted_nodes = sorted(degrees.items(), key=lambda x: x[1], reverse=True)
    bestN_degrees = dict(sorted_nodes[:bestN])

    return deg_freq, bestN_degrees


def largest_CC_graph(G: nx.Graph) -> nx.Graph: 
    '''Generate the largest connected component graph. 

    Parameters 
    ---------- 
    - param: G : Networkx graph
    - return: Networkx graph (largest connected component)
    ''' 
    # Convert to undirected if necessary to find components
    undirected_G = G.to_undirected() if G.is_directed() else G
    
    # Get connected components and find the largest
    components = sorted(nx.connected_components(undirected_G), key=len, reverse=True)
    if not components:
        return nx.Graph()
    
    largest_node = components[0]
    # Return the subgraph of the original graph containing these nodes
    return G.subgraph(largest_node).copy()


if __name__ == "__main__":
    import time
    start_time = time.time()

    # Load graphs
    try:
        G_no_operon = nx.read_graphml('Ecoli_TRN.graphml')
        G_operon = nx.read_graphml('Ecoli_operon_TRN.graphml')
    except FileNotFoundError:
        print("Graph files not found. Ensure .graphml files are in the directory.")
        exit()

    networks = {"No Operon": G_no_operon, "With Operon": G_operon}

    # a. Compare the two E. coli TRNs
    for name, G in networks.items():
        print(f"\n--- Analysis for {name} ---")
        print(f"Order (Nodes): {G.number_of_nodes()}")
        print(f"Size (Edges): {G.number_of_edges()}")
        
        # Largest CC size
        lcc = largest_CC_graph(G)
        print(f"LCC Size: {lcc.number_of_nodes()} nodes")

        # Plot Distributions [cite: 47]
        for d_type in ['in', 'out', 'general']:
            dist, _ = degree_distribution(G, d_type, 'all', 5)
            # plot_distribution(dist, f"{name}: {d_type}-degree distribution")

    # b. Study in-degree distribution differences
    in_dist_op, _ = degree_distribution(G_operon, 'in', 'all', 0)
    in_dist_no, _ = degree_distribution(G_no_operon, 'in', 'all', 0)
    
    # Pad shorter list with zeros to subtract [cite: 49]
    max_len = max(len(in_dist_op), len(in_dist_no))
    in_dist_op += [0] * (max_len - len(in_dist_op))
    in_dist_no += [0] * (max_len - len(in_dist_no))
    
    diff_dist = [op - no for op, no in zip(in_dist_op, in_dist_no)]
    # plot_distribution(diff_dist, "Difference in In-Degree Distribution (Op - NoOp)")

    # c. Highest connectivity nodes (No Operon)
    _, top_in = degree_distribution(G_no_operon, 'in', 'all', 10)
    _, top_out = degree_distribution(G_no_operon, 'out', 'all', 10)
    
    print("\nTop 10 In-degree nodes (Locus Tag : Degree):", top_in)
    print("Top 10 Out-degree nodes (Locus Tag : Degree):", top_out)

    print(f"\n--- Total execution: {time.time() - start_time:.4f} seconds ---")

    # d. Comparison of varying intergenic distances

    ## As the maximum intergenic distance increases, the order and size of the graph also increases. The average clustering coefficient also increases slightly in the same trend.

    # e. Create a graph file of the largest connected component
    GC = largest_CC_graph(G_no_operon).to_undirected()
    nx.write_graphml(GC,'Largest_CC_No_Operon.graphml')

    n_nodes = GC.number_of_nodes()
    m_edges = GC.number_of_edges()

    G_random = nx.gnm_random_graph(n_nodes, m_edges)
    
    m_per_node = max(1, round(m_edges / n_nodes)) 
    G_random_ba = nx.barabasi_albert_graph(n_nodes, m_per_node)

    def get_metrics(G, label):
        print(f"\nMetrics for {label}:")
        print(f"- Average Clustering: {nx.average_clustering(G):.4f}")
        try:
            print(f"- Avg Path Length: {nx.average_shortest_path_length(G):.4f}")
        except nx.NetworkXError:
            print("- Avg Path Length: Graph is not connected")

    get_metrics(GC, "Real E. coli LCC")
    get_metrics(G_random, "Random (Erdős-Rényi)")
    get_metrics(G_random_ba, "Random (Barabasi-Albert)")

    ##The Ecoli TRN is expected to have a significantly high clustering coefficient. This indicates a modular structure where regulators work in coordinated neighborhoods.