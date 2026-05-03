# -*- coding: utf-8 -*-

from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
import csv
import networkx as nx

# ------- IMPLEMENT HERE ANY AUXILIARY FUNCTIONS NEEDED ------- #

#given a network, compute the number of nodes with ntype 'TF' and 'TG'
#return them as a tuple
def TF_TG(NW : nx.DiGraph) -> tuple:
    TFs=0
    TGs=0
    for node, node_data in NW.nodes(data=True):
        if node_data['ntype']=='TF':
            TFs=TFs+1 
        if node_data['ntype']=='TG':
            TGs=TGs+1
    return (TFs,TGs)

#given a network, obtain the node with the maximum in-degree
def max_in_degree(G):
    maxd = 0
    maxn = ''
    for node, degree in G.in_degree():
        if degree>maxd:
            maxd=degree
            maxn=node
    return maxn, maxd

#given a network, obtain the node with the maximum out-degree
def max_out_degree(G):
    maxd = 0
    maxn = ''
    for node, degree in G.out_degree():
        if degree>maxd:
            maxd=degree
            maxn=node
    return maxn, maxd

# --------------- END OF AUXILIARY FUNCTIONS ------------------ #

def feature_list(genome : SeqRecord, query : str) -> list:
    '''
    Extract CDS features with specific feature description.
    - param genome : SeqRecord
        genome SeqRecord object to be analyzed.
    - param query : str
        feature descriptor.
    - return list
        list of tuples (locus_tag, protein_id) matching descriptor.
    '''
    # ------- IMPLEMENT HERE THE BODY OF THE FUNCTION ------- #

    ret_list = []
    for feat in genome.features:
        if feat.type == 'CDS':
            if query in feat.qualifiers['product'][0]:
                if 'protein_id' in feat.qualifiers.keys():
                    ret_list.append((feat.qualifiers['locus_tag'],feat.qualifiers['protein_id']))
    return ret_list   
    # ----------------- END OF FUNCTION --------------------- #    

def gene_qualifier(query : str, query_field : str,
                   target_field : str, genome : SeqRecord) -> tuple:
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
    # ------- IMPLEMENT HERE THE BODY OF THE FUNCTION ------- #
    
    feat_num = 0
    ret_value=''
    max_features = len(genome.features)
    while ret_value=='' and feat_num < max_features:
        if genome.features[feat_num].type == 'gene':
            if genome.features[feat_num].qualifiers[query_field][0] == query:
                ret_value = genome.features[feat_num].qualifiers[target_field][0]
            else:
                feat_num = feat_num + 1
        else:
            feat_num = feat_num + 1
    return feat_num, ret_value
    # ----------------- END OF FUNCTION --------------------- #    


def operon(locus_tag : str, max_intergenic_dist : int, genome : SeqRecord) -> list:
    '''
    Obtain the locus_tag identifier for a given gene name
    - param: locus_tag : str
        locus_tag of lead operon gene
    - param: max_intergenic_dist : int
        maximum distance between consecutive, same strand genes
    - param: genome : SeqRecord
        genome SeqRecord object for operon inference
    - return: list
        list of locus_tags conforming operon (including query)
    '''
    # ------- IMPLEMENT HERE THE BODY OF THE FUNCTION ------- #
    # ----------------- END OF FUNCTION --------------------- #    


def TF_RISet_parse(tf_riset_filename : str, tf_set_filename : str, \
                   detect_operons : bool, max_intergenic_dist : int, \
                   genome : SeqRecord) -> nx.DiGraph:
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
    
    #parse TFSet file to obtain TF gene information
    TF_dic = {}
    with open(tf_set_filename, 'r') as tf_set_file:
        csvreader = csv.reader(tf_set_file, delimiter='\t')
        next(csvreader, None)  # skip the headers
        for row in csvreader:
            tf_info = {}
            tf_info['gene'] = row[3]
            tf_info['locus_tag']  = row[4]
            TF_dic[row[1]] = tf_info

    G = nx.DiGraph()
    #parse the TF_RISet data
    with open(tf_riset_filename, 'r') as tf_riset_file:
        csvreader = csv.reader(tf_riset_file, delimiter='\t')
        next(csvreader, None)  # skip the headers
        #process each row
        for row in csvreader:
            #get target gene (TG) from file (17)firstGene)
            TG=row[16]
            #check that there is a target gene
            if TG!='':
                #get 4)regulatorName as TF, obtain its locus_tag from TF dict
                TF=row[3] 
                TF_locus_tag = TF_dic[TF]['locus_tag']
                #obtain locus_tag for TG
                TG_locus_tag = gene_qualifier(TG,'gene','locus_tag',genome)[1]
                #check that we can obtain a locus tag for target gene
                #create TF node
                G.add_node(TF_locus_tag, ntype='TF', name=TF_dic[TF]['gene'])
                #create TG node(s) and establish link
                target_gene = gene_qualifier(TG_locus_tag,'locus_tag','gene',genome)[1]
                #avoid overwriting TF attribute if TG is TF
                if target_gene not in G.nodes.keys():
                    G.add_node(TG_locus_tag,ntype='TG',name=target_gene)
                #add link (edge)
                G.add_edge(TF_locus_tag,TG_locus_tag)

    return G
    # ----------------- END OF FUNCTION --------------------- #


            
if __name__ == "__main__":
    # ------- IMPLEMENT HERE THE MAIN FOR THIS SESSION ------- #
    
    #read in genome file as SeqRecord object
    genome = SeqIO.read('U00096.3.gb', 'genbank')
    
    TFRISET_FILENAME = 'TF-RISet.tsv'
    TFSET_FILENAME = 'TFSet.tsv'
    
    #parse TF_RISet file to obtain networks (with and without operons)
    print('Parsing data')
    G1=TF_RISet_parse(TFRISET_FILENAME,TFSET_FILENAME,False,100,genome)
    
    #report order and size
    print('Order of network (without operons):', G1.order())
    print('Size of network (without operons):', G1.size())
    
    #compute number of TFs and TGs, and as fraction of all E. coli genes
    #for non-operon network
    gene_number = len([g for g in genome.features if g.type=='gene'])
    TFs, TGs = TF_TG(G1)
    print('Number of TFs (no op): ', TFs)
    print('Number of TGs (no op): ', TGs)
    print('Regulated genes (no op) are:', (TFs+TGs)/gene_number, 'of E. coli genes')
    
    nx.write_graphml(G1,'Ecoli_TRN.graphml')

    # ------------------- END OF MAIN ------------------------ #
