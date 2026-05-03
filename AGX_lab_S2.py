# -*- coding: utf-8 -*-

from Bio.SeqRecord import SeqRecord
from Bio.SeqFeature import SeqFeature
from Bio import SeqIO
import csv
import networkx as nx


# ------- IMPLEMENT HERE ANY AUXILIARY FUNCTIONS NEEDED ------- #
def intergenic_dist(gene: SeqFeature, feature: SeqFeature, strand: int) -> int:
    if strand == 1:
        return feature.location.start - gene.location.end
    else:
        return gene.location.start - feature.location.end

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


def operon(locus_tag: str, max_intergenic_dist: int, genome: SeqRecord) -> list:
    '''
    Obtain all genes (if any) that conform an operon with given gene locus tag as the lead gene    
    - param: locus_tag : str
        locus_tag of lead operon gene
    - param: max_intergenic_dist : int
        maximum distance between consecutive, same strand genes
    - param: genome : SeqRecord
        genome SeqRecord object for operon inference
    - return: list
        list of locus_tags conforming operon (including query)
    '''

    operon = []
    # ------- IMPLEMENT HERE THE BODY OF THE FUNCTION ------- #

    # find the first gene
    gene_idx = None
    for idx, feature in enumerate(genome.features):
        if feature.type == "gene":
            if feature.qualifiers.get("locus_tag", [""])[0] == locus_tag:
                gene_idx = idx
                break

    # if not leading operon gene we return nothing
    if gene_idx is None:
        return operon

    gene = genome.features[gene_idx]
    operon.append(locus_tag)

    strand = gene.location.strand
    step = 1 if strand == 1 else -1

    i = gene_idx

    while True:
        i += step

        feature = genome.features[i]

        if feature.type != "gene":
            continue

        if feature.location.strand != strand:
            break

        if intergenic_dist(gene, feature, strand) > max_intergenic_dist:
            break

        operon.append(feature.qualifiers.get("locus_tag", [""])[0])
        gene = feature
    
    # ----------------- END OF FUNCTION --------------------- #
    return operon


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

    # parse TFSet file to obtain TF gene information
    TF_dic = {}
    with open(tf_set_filename, 'r') as tf_set_file:
        csvreader = csv.reader(tf_set_file, delimiter='\t')
        next(csvreader, None)  # skip the headers
        for row in csvreader:
            tf_info = {}
            tf_info['gene'] = row[3]
            tf_info['locus_tag'] = row[4]
            TF_dic[row[1]] = tf_info

    G = nx.DiGraph()
    # parse the TF_RISet data
    with open(tf_riset_filename, 'r') as tf_riset_file:
        csvreader = csv.reader(tf_riset_file, delimiter='\t')
        next(csvreader, None)  # skip the headers
        # process each row
        for row in csvreader:
            # get target gene (TG) from file (17)firstGene)
            TG = row[16]
            # check that there is a target gene
            if TG != '':
                # get 4)regulatorName as TF, obtain its locus_tag from TF dict
                TF = row[3]
                TF_locus_tag = TF_dic[TF]['locus_tag']
                # obtain locus_tag for TG
                TG_locus_tag = gene_qualifier(TG, 'gene', 'locus_tag', genome)[1]
                # create TF node
                G.add_node(TF_locus_tag, ntype='TF', name=TF_dic[TF]['gene'])
                # create operon list
                if detect_operons == True:
                    # operon_genes = ...
                    operon_genes = operon(TG_locus_tag, max_intergenic_dist, genome)
                else:
                    operon_genes = [TG_locus_tag]
                # create TG node(s) and establish link
                for OG in operon_genes:
                    OG_gene = gene_qualifier(OG, 'locus_tag', 'gene', genome)[1]
                    # ...
                    G.add_node(OG, ntype="TG", name=OG_gene)
                    G.add_edge(TF_locus_tag, OG)

    return G


if __name__ == "__main__":

    # ------- IMPLEMENT HERE THE MAIN FOR THIS SESSION ------- #

    import time
    start_time = time.time()

    # read in genome file as SeqRecord object
    genome = SeqIO.read("./data/U00096.3.gb", "genbank")

    # parse TF_RISet file to obtain networks
    G1 = TF_RISet_parse("./data/TF-RISet.tsv", "./data/TFSet.tsv", False, 100, genome)
    G2 = TF_RISet_parse("./data/TF-RISet.tsv", "./data/TFSet.tsv", True, 100, genome)

    # report basic network stats
    # ...
    print("Without operons:")
    print("Nodes:", G1.number_of_nodes())
    print("Edges:", G1.number_of_edges())

    print("\nWith operons:")
    print("Nodes:", G2.number_of_nodes())
    print("Edges:", G2.number_of_edges())

    # export graph
    nx.write_graphml(G1, 'Ecoli_TRN.graphml')
    nx.write_graphml(G2, 'Ecoli_operon_TRN.graphml')
    print("--- %s seconds ---" % (time.time() - start_time))

    # ------------------- END OF MAIN ------------------------ #

