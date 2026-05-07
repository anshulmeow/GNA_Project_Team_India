# -*- coding: utf-8 -*-

from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
import csv
import networkx as nx

# ------- IMPLEMENT HERE ANY AUXILIARY FUNCTIONS NEEDED ------- #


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
    
    #find feature position
    feat_num = gene_qualifier(locus_tag,'locus_tag','locus_tag', genome)[0]
    #get maximum number of features
    max_feat = len(genome.features)
    #extend feature into operon, starting with current gene
    operon = [genome.features[feat_num].qualifiers['locus_tag'][0]]
    #determine current gene strand to extend operon
    if (genome.features[feat_num].location.strand ==1):
        is_operon = True
        curr_feat_num = feat_num
        new_feat_num = curr_feat_num + 1
        if not(new_feat_num < max_feat):
            is_operon = False
        #advance through features with look ahead
        while is_operon:
            #if next feature is a gene
            if genome.features[new_feat_num].type == 'gene':
                intergen_dist = genome.features[new_feat_num].location.start \
                                - genome.features[curr_feat_num].location.end
                strand_match = genome.features[curr_feat_num].location.strand \
                               == genome.features[new_feat_num].location.strand 
                #add to operon if it strand match and <max intergenic distance
                if intergen_dist < max_intergenic_dist and strand_match:
                    operon.append(genome.features[new_feat_num].qualifiers['locus_tag'][0])
                    #move to next feature, updating current
                    curr_feat_num = new_feat_num 
                    new_feat_num = new_feat_num + 1
                else:
                    is_operon = False
            #if current feature is not gene, move to next feature
            else:
                new_feat_num = new_feat_num + 1
                if not(new_feat_num < max_feat):
                    is_operon = False
    else:
        is_operon = True
        curr_feat_num = feat_num
        new_feat_num = curr_feat_num - 1
        while is_operon:
            if genome.features[new_feat_num].type == 'gene':
                intergen_dist = genome.features[curr_feat_num].location.start \
                                - genome.features[new_feat_num].location.end
                strand_match = genome.features[curr_feat_num].location.strand \
                               == genome.features[new_feat_num].location.strand 
                if intergen_dist < max_intergenic_dist and strand_match:
                    operon.append(genome.features[new_feat_num].qualifiers['locus_tag'][0])
                    curr_feat_num = new_feat_num 
                    new_feat_num = new_feat_num - 1
                else:
                    is_operon = False
            else:
                new_feat_num = new_feat_num - 1
    return operon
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
                if TG_locus_tag != '':
                    #create TF node
                    G.add_node(TF_locus_tag, ntype='TF', name=TF_dic[TF]['gene'])
                    #create operon list
                    if detect_operons == True:
                        operon_genes = operon(TG_locus_tag, max_intergenic_dist, genome)
                    else:
                        operon_genes = [TG_locus_tag]
                    #create TG node(s) and establish link
                    for OG in operon_genes:
                        OG_gene = gene_qualifier(OG,'locus_tag','gene',genome)[1]
                        #avoid overwriting TF attribute if TG is TF
                        if OG not in G.nodes.keys():
                            G.add_node(OG,ntype='TG',name=OG_gene)
                        #add link (edge)
                        G.add_edge(TF_locus_tag,OG)
                else:
                    print('No locus tag detected for ', TG, \
                          ' - Ignoring regulatory interaction with ', TF)

    return G
    # ----------------- END OF FUNCTION --------------------- #


            
if __name__ == "__main__":
    # ------- IMPLEMENT HERE THE MAIN FOR THIS SESSION ------- #
    
    #read in genome file as SeqRecord object
    genome = SeqIO.read('U00096.3.gb', 'genbank')
    
    TFRISET_FILENAME = 'TF-RISet.tsv'
    TFSET_FILENAME = 'TFSet.tsv'
    
    #parse TF_RISet file to obtain networks (with and without operons)
    print('Parsing without operons')
    G1=TF_RISet_parse(TFRISET_FILENAME,TFSET_FILENAME,False,50,genome)
    print('Parsing with operons')
    G2=TF_RISet_parse(TFRISET_FILENAME,TFSET_FILENAME,True,50,genome)
    
    #report order and size
    print('Order of network (without operons):', G1.order())
    print('Size of network (without operons):', G1.size())
    
    print('Order of network (with operons):', G2.order())
    print('Size of network (with operons):', G2.size())
    
    nx.write_graphml(G1,'Ecoli_TRN.graphml')
    nx.write_graphml(G2,'Ecoli_operon_TRN_50.graphml')

    # ------------------- END OF MAIN ------------------------ #
