# -*- coding: utf-8 -*-

import networkx as nx
import random
import itertools



# ------- IMPLEMENT HERE ANY AUXILIARY FUNCTIONS NEEDED ------- #




# --------------- END OF AUXILIARY FUNCTIONS ------------------ #

def largest_CC_graph(G : nx.Graph) -> nx.Graph:
    '''Generate the largest connected component graph.

    Parameters
    ----------
    - param: G : Networkx graph
        Graph to analyze
    - return: Networkx graph
        The graph corresponding to the largest connected component in G
    '''
    # ------- IMPLEMENT HERE THE BODY OF THE FUNCTION ------- #
    pass
    # ----------------- END OF FUNCTION --------------------- #
    
    #we copy the graph, to generate the network
    H = G.copy()
    
    #we obtain the largest connected component
    largest_cc = max(nx.connected_components(G), key=len)
    
    #we iterate over G, removing from H the corresponding nodes that are
    #not in the largest connected component
    for node in G.nodes():
        if node not in largest_cc:
            H.remove_node(node)
            
    return H


def average_distance(G : nx.Graph, iterations: int) -> float:
    '''Estimate the average distance in the input graph.

    Parameters
    ----------
    - param: G : Networkx graph
        Graph to analyze
    - param: iterations : int
        Number of iterations to perform
    - return: float
        The estimated average distance in G
    '''

    # ------- IMPLEMENT HERE THE BODY OF THE FUNCTION ------- #

    total_distance = 0
    sampled_count = 0
    nodes = list(G.nodes())

    while sampled_count < iterations:
        # Select two random nodes
        u, v = random.sample(nodes, 2)
        
        # If connected, compute distance; if not, ignore and re-sample
        if nx.has_path(G, u, v):
            total_distance += nx.shortest_path_length(G, u, v)
            sampled_count += 1
            
    avg_distance = total_distance / iterations
    return avg_distance


    # ----------------- END OF FUNCTION --------------------- #

    return avg_distance

def deletion_impact(G : nx.Graph, node_list: list, \
                    grouping_size: int, iterations: int) -> dict:
    '''Assess the impact of node deletions on the graph average distance.

    Parameters
    ----------
    - param: G : Networkx graph
        Graph to analyze
    - param: node_list : list
        List of nodes to delete from the network
    - param: grouping_size : list
        The size of the groupings among nodes in the list
    - param: iterations : int
        Number of iterations to perform for average distance
    - return: dict
        Dictionary with grouping node names tuples as keys and differential
        average distance as values.
    '''

    
    # ------- IMPLEMENT HERE THE BODY OF THE FUNCTION ------- #
    del_impact = {}
    
    ref_avg_dist = nx.average_shortest_path_length(G)
    
    groupings = list(itertools.combinations(node_list, grouping_size))
    
    for group in groupings:
        H = G.copy()
        H.remove_nodes_from(group)
        
        new_dist = average_distance(H, iterations)

        del_impact[group] = new_dist - ref_avg_dist
        
    return del_impact





    # ----------------- END OF FUNCTION --------------------- #
    return del_impact

if __name__ == "__main__":

    # ------- IMPLEMENT HERE THE MAIN FOR THIS SESSION ------- #
    import time
    start_time = time.time()

    G1=nx.read_graphml('Ecoli_TRN.graphml')
    #a).
    G1_undir = G1.to_undirected()
    G1_cc = largest_CC_graph(G1_undir)
    
    iter = 10000
    print(f"Average Shortest Path Length Function with {iter} Iterations: {average_distance(G1_cc, iter)}")
    print(f"Average Shortest Path - Reference: {nx.average_shortest_path_length(G1_cc)}")

    #b). 
    
    #tf_nodes = [n for n, attr in G1_cc.nodes(data=True) if attr.get('type') == 'TF']
    tf_nodes = []
    for n, attr in G1_cc.nodes(data=True):
        if any(str(val).upper() == 'TF' for val in attr.values()):
            tf_nodes.append(n)

    print(f"Found {len(tf_nodes)} Transcription Factors in the LCC.")
    
    print(len(tf_nodes))
    impact_dict_single = deletion_impact(G1_cc, tf_nodes, 1, iterations=500)
    
    sorted_single = sorted(impact_dict_single.items(), key=lambda x: x[1], reverse=True)[:10]
    
    print("\nTop 10 Most Impactful TFs:")
    for node_tuple, impact in sorted_single:
        node = node_tuple[0]
        data = G1_cc.nodes[node]
        print(f"Locus: {data.get('locus_tag')}, Name: {data.get('name')}, Distance: {impact}")

    #c). 
    top_30_tfs = [item[0][0] for item in sorted(impact_dict_single.items(), key=lambda x: x[1], reverse=True)[:30]]
    impact_dict_pairs = deletion_impact(G1_cc, top_30_tfs, 2, iterations=500)
    
    sorted_pairs = sorted(impact_dict_pairs.items(), key=lambda x: x[1], reverse=True)[:5]
    
    print("\nTop 5 Most Impactful TF Pairs:")
    for pair, impact in sorted_pairs:
        names = [G1_cc.nodes[n].get('name') for n in pair]
        print(f"Pair: {names}, Distance: {impact}")

    print("--- %s seconds ---" % (time.time() - start_time))
    # ------------------- END OF MAIN ------------------------ #

