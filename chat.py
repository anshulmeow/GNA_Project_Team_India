# -*- coding: utf-8 -*-

from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
import csv
import networkx as nx


# ------- AUXILIARY FUNCTIONS ------- #

def gene_qualifier(query: str, query_field: str,
                   target_field: str, genome: SeqRecord) -> tuple:

    feat_num = 0
    ret_value = ''
    max_features = len(genome.features)

    while ret_value == '' and feat_num < max_features:
        feat = genome.features[feat_num]

        if feat.type == 'gene':
            if query_field in feat.qualifiers:
                if feat.qualifiers.get(query_field, [''])[0] == query:
                    ret_value = feat.qualifiers.get(target_field, [''])[0]
                else:
                    feat_num += 1
            else:
                feat_num += 1
        else:
            feat_num += 1

    return feat_num, ret_value


# --------------- OPERON FUNCTION ------------------ #

def operon(locus_tag: str, max_intergenic_dist: int, genome: SeqRecord) -> list:

    operon_list = []

    # find gene index
    gene_idx = None
    for i, feat in enumerate(genome.features):
        if feat.type == 'gene':
            if feat.qualifiers.get('locus_tag', [''])[0] == locus_tag:
                gene_idx = i
                break

    if gene_idx is None:
        return operon_list

    ref_feat = genome.features[gene_idx]
    strand = ref_feat.location.strand

    operon_list.append(locus_tag)

    # direction-aware traversal
    step = 1 if strand == 1 else -1
    i = gene_idx

    while True:
        i += step

        if i < 0 or i >= len(genome.features):
            break

        feat = genome.features[i]

        if feat.type != 'gene':
            print(feat.type)
            continue

        # check strand
        if feat.location.strand != strand:
            break

        # intergenic distance
        if strand == 1:
            dist = int(feat.location.start) - int(ref_feat.location.end)
        else:
            dist = int(ref_feat.location.start) - int(feat.location.end)

        if dist > max_intergenic_dist:
            break

        new_locus = feat.qualifiers.get('locus_tag', [''])[0]
        operon_list.append(new_locus)

        ref_feat = feat

    return operon_list


# --------------- TF_RISet PARSER ------------------ #

def TF_RISet_parse(tf_riset_filename: str, tf_set_filename: str,
                   detect_operons: bool, max_intergenic_dist: int,
                   genome: SeqRecord) -> nx.DiGraph:

    # parse TFSet file
    TF_dic = {}
    with open(tf_set_filename, 'r') as tf_set_file:
        csvreader = csv.reader(tf_set_file, delimiter='\t')
        next(csvreader, None)
        for row in csvreader:
            tf_info = {}
            tf_info['gene'] = row[3]
            tf_info['locus_tag'] = row[4]
            TF_dic[row[1]] = tf_info

    G = nx.DiGraph()

    # parse TF_RISet file
    with open(tf_riset_filename, 'r') as tf_riset_file:
        csvreader = csv.reader(tf_riset_file, delimiter='\t')
        next(csvreader, None)

        for row in csvreader:
            TG = row[16]

            if TG != '':
                TF = row[3]
                TF_locus_tag = TF_dic[TF]['locus_tag']

                TG_locus_tag = gene_qualifier(TG, 'gene', 'locus_tag', genome)[1]

                # add TF node
                G.add_node(TF_locus_tag, ntype='TF', name=TF_dic[TF]['gene'])

                # operon detection
                if detect_operons:
                    operon_genes = operon(TG_locus_tag, max_intergenic_dist, genome)
                else:
                    operon_genes = [TG_locus_tag]

                # add TG nodes + edges
                for OG in operon_genes:
                    OG_gene = gene_qualifier(OG, 'locus_tag', 'gene', genome)[1]

                    G.add_node(OG, ntype='TG', name=OG_gene)
                    G.add_edge(TF_locus_tag, OG)

    return G


# ---------------------- MAIN ---------------------- #

if __name__ == "__main__":

    import time
    start_time = time.time()

    # load genome
    genome = SeqIO.read("./data/U00096.3.gb", "genbank")

    # build networks
    G1 = TF_RISet_parse("./data/TF-RISet.tsv", "./data/TFSet.tsv", False, 100, genome)
    G2 = TF_RISet_parse("./data/TF-RISet.tsv", "./data/TFSet.tsv", True, 100, genome)

    # stats
    print("Without operons:")
    print("Nodes:", G1.number_of_nodes())
    print("Edges:", G1.number_of_edges())

    print("\nWith operons:")
    print("Nodes:", G2.number_of_nodes())
    print("Edges:", G2.number_of_edges())

    # export graphs
    nx.write_graphml(G1, 'Ecoli_TRN.graphml')
    nx.write_graphml(G2, 'Ecoli_operon_TRN.graphml')

    print("--- %s seconds ---" % (time.time() - start_time))