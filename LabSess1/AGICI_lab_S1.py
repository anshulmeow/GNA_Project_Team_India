# -*- coding: utf-8 -*-

from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
import csv
import networkx as nx


# ------- IMPLEMENT HERE ANY AUXILIARY FUNCTIONS NEEDED ------- #


# --------------- END OF AUXILIARY FUNCTIONS ------------------ #

def feature_list(genome: SeqRecord, query: str) -> list:
    '''
    Extract CDS features with specific feature description.
    - param genome : SeqRecord
        genome SeqRecord object to be analyzed.
    - param query : str
        feature descriptor.
    - return list
        list of tuples (locus_tag, protein_id) matching descriptor.
    '''

    ret_list = []
    for feat in genome.features:
        if feat.type == 'CDS':
            if query in feat.qualifiers['product'][0]:
                if 'protein_id' in feat.qualifiers.keys():
                    ret_list.append((feat.qualifiers['locus_tag'], feat.qualifiers['protein_id']))
    return ret_list


def gene_qualifier(query: str, query_field: str,
                   target_field: str, genome: SeqRecord) -> tuple:
    '''
    Obtain the specified qualifier identifier for a given gene qualifier
    - param: query: str
        gene name/locus_tag to map to corresponding locus_tag/name
    - param: query_field: str
        query type indicator (gene/locus_tag/protein_id/product)
    - param: target_field: str
        target type indicator (gene/locus_tag/protein_id/product)
    - param: genome : SeqRecord
        genome SeqRecord object containing features
    - return: tuple
        int : feature index
        str : specified qualifier for gene (empty string if no match)
    '''

    feat_num = 0
    ret_value = ''
    max_features = len(genome.features)
    while ret_value == '' and feat_num < max_features:
        if genome.features[feat_num].type == 'gene':
            if genome.features[feat_num].qualifiers[query_field][0] == query:
                ret_value = genome.features[feat_num].qualifiers[target_field][0]
            else:
                feat_num = feat_num + 1
        else:
            feat_num = feat_num + 1
    return feat_num, ret_value


def TF_RISet_parse(tf_riset_filename: str, tf_set_filename: str, \
                   detect_operons: bool, max_intergenic_dist: int, \
                   genome: SeqRecord) -> nx.DiGraph:
    """
    Parse TF-RISet file to obtain a TRN graph.
    The TFSet file will be used to extract information on the gene coding for
    each transcription factor [4)geneCodingForTF, 5)geneBnumberCodingForTF]
    The TF-RISet file will be used to extract genes regulated by each TF.
    We will create nodes using their locus_tag identifier, and save the gene
    name as a 'name' attribute.
    If selected, operons will be predicted for each of these genes to determine
    the entire set of genes regulated by the TF.

    - param: tf_riset_filename : str
        name/path of the TF_RISet file
    - param: tf_set_filename : str
        name/path of the TFSet file
    - param: detect_operons : bool
        whether we run operon detection
    - param: max_intergenic_dist : int
        maximum distance between consecutive, same strand genes
    - param: genome : SeqRecord
        genome SeqRecord object to extract information from
    - return: TF dictionary
    """

    # ------- IMPLEMENT HERE THE BODY OF THE FUNCTION ------- #

    G = nx.DiGraph()

    tf_info = {}
    with open(tf_set_filename, 'r') as f_set:
        for line in f_set:
            if line.startswith('#') or not line.strip():
                continue
            columns = line.strip().split('\t')
            tf_name = columns[1]
            gene_name = columns[3]
            locus_tag = columns[4]
            tf_info[tf_name] = {'name': gene_name, 'locus_tag': locus_tag}

    with open(tf_riset_filename, 'r') as f_riset:
        for line in f_riset:
            if line.startswith('#') or not line.strip():
                continue
            columns = line.strip().split('\t')
            
            tf_name_id = columns[3]
            target_gene_name = columns[16]

            if tf_name_id in tf_info:
                u_locus = tf_info[tf_name_id]['locus_tag']
                u_name = tf_info[tf_name_id]['name']
            else:
                continue

            _, v_locus = gene_qualifier(target_gene_name, 'gene', 'locus_tag', genome)
            
            if not v_locus:
                continue

            if u_locus not in G:
                G.add_node(u_locus, name=u_name, ntype='TF')
            else:
                # Ensure we don't overwrite 'TF' with 'TG'
                G.nodes[u_locus]['ntype'] = 'TF'

            if v_locus not in G:
                G.add_node(v_locus, name=target_gene_name, ntype='TG')
            # If v_locus is already a 'TF', we leave it as 'TF'

            G.add_edge(u_locus, v_locus)


    # ----------------- END OF FUNCTION --------------------- #

    return G


if __name__ == "__main__":

    # ------- IMPLEMENT HERE THE MAIN FOR THIS SESSION ------- #

    import time
    start_time = time.time()

    genome = SeqIO.read("U00096.3.gb", "genbank")
    G1 = TF_RISet_parse('TF-RISet.tsv', 'TFSet.tsv', False, 100, genome)

    print(f"Network reconstructed with {G1.number_of_nodes()} nodes and {G1.number_of_edges()} edges.")
    
    tf_count = sum(1 for n, data in G1.nodes(data=True) if data.get('ntype') == 'TF')
    print(f"Transcription Factor nodes (TF): {tf_count}")
    print(f"Target Gene nodes (TG): {G1.number_of_nodes() - tf_count}")

    nx.write_graphml(G1, 'Ecoli_TRN.graphml')

    print("--- %s seconds ---" % (time.time() - start_time))

    # ------------------- END OF MAIN ------------------------ #
