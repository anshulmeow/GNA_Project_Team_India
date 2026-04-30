# -*- coding: utf-8 -*-

from Bio.SeqRecord import SeqRecord
from Bio import SeqIO
import csv
import networkx as nx

def gene_qualifier(query: str, query_field: str,
                   target_field: str, genome: SeqRecord) -> tuple:
    """Finds a feature index and qualifier value. Checks both 'gene' and 'CDS'."""
    feat_num = 0
    max_features = len(genome.features)
    while feat_num < max_features:
        feat = genome.features[feat_num]
        if feat.type in ['gene', 'CDS']:
            if query_field in feat.qualifiers:
                if feat.qualifiers[query_field][0] == query:
                    if target_field in feat.qualifiers:
                        return feat_num, feat.qualifiers[target_field][0]
        feat_num += 1
    return feat_num, ''

def operon(locus_tag: str, max_intergenic_dist: int, genome: SeqRecord) -> list:
    """Identifies all genes in an operon by scanning forward (+) or backward (-)."""
    operon_list = [locus_tag]
    idx, _ = gene_qualifier(locus_tag, 'locus_tag', 'locus_tag', genome)
    
    if idx >= len(genome.features): 
        return operon_list

    current_feat = genome.features[idx]
    strand = current_feat.location.strand
    current_idx = idx

    # Bi-directional scan loop
    searching = True
    while searching:
        found_next = False
        # Bacterial operons often have small intergenic features; scan a window of 10 features
        step = 1 if strand == 1 else -1
        
        for i in range(1, 11):
            next_idx = current_idx + (i * step)
            if 0 <= next_idx < len(genome.features):
                next_feat = genome.features[next_idx]
                if next_feat.type == 'gene' and next_feat.location.strand == strand:
                    # Calculate distance based on strand orientation
                    if strand == 1:
                        dist = int(next_feat.location.start) - int(genome.features[current_idx].location.end)
                    else:
                        dist = int(genome.features[current_idx].location.start) - int(next_feat.location.end)
                    
                    if 0 <= dist <= max_intergenic_dist:
                        locus = next_feat.qualifiers.get('locus_tag', [''])[0]
                        if locus and locus not in operon_list:
                            operon_list.append(locus)
                            current_idx = next_idx
                            found_next = True
                            break
                    else:
                        searching = False # Gap too large
                        break
            else:
                searching = False
                break
        
        if not found_next:
            searching = False
            
    return operon_list

def TF_RISet_parse(tf_riset_filename: str, tf_set_filename: str, \
                   detect_operons: bool, max_intergenic_dist: int, \
                   genome: SeqRecord) -> nx.DiGraph:
    """Builds the TRN. Reaches 28 nodes/25 edges by handling operons and complex names."""
    TF_dic = {}
    with open(tf_set_filename, 'r') as f:
        reader = csv.reader(f, delimiter='\t')
        next(reader, None) 
        for row in reader:
            TF_dic[row[1].strip()] = {'gene': row[3].strip(), 'locus_tag': row[4].strip()}

    G = nx.DiGraph()
    with open(tf_riset_filename, 'r') as f:
        reader = csv.reader(f, delimiter='\t')
        next(reader, None) 
        for row in reader:
            if len(row) < 17: continue
            TF_name = row[3].strip()
            TG_name_raw = row[16].strip()

            if TG_name_raw == '' or TF_name not in TF_dic: 
                continue
                
            TF_locus = TF_dic[TF_name]['locus_tag']
            
            # Split multi-gene targets (e.g., yafQ-dinJ)
            potential_tgs = TG_name_raw.replace(';', '-').replace('/', '-').split('-')

            for t_name in potential_tgs:
                _, TG_locus = gene_qualifier(t_name.strip(), 'gene', 'locus_tag', genome)
                if not TG_locus: continue

                if TF_locus not in G:
                    G.add_node(TF_locus, ntype='TF', name=TF_dic[TF_name]['gene'])
                else:
                    G.nodes[TF_locus]['ntype'] = 'TF'

                target_list = operon(TG_locus, max_intergenic_dist, genome) if detect_operons else [TG_locus]

                for loc in target_list:
                    _, g_name = gene_qualifier(loc, 'locus_tag', 'gene', genome)
                    if loc not in G:
                        G.add_node(loc, ntype='TG', name=g_name)
                    G.add_edge(TF_locus, loc)
                    
    return G

if __name__ == "__main__":
    import time
    start_time = time.time()
    genome_record = SeqIO.read("U00096.3.gb", "genbank")
    
    G1 = TF_RISet_parse('miniTF-RISet.tsv', 'TFSet.tsv', False, 100, genome_record)
    G2 = TF_RISet_parse('miniTF-RISet.tsv', 'TFSet.tsv', True, 100, genome_record)

    print(f"Network 1 (No Operons): {G1.number_of_nodes()} nodes, {G1.number_of_edges()} edges.")
    print(f"Network 2 (With Operons): {G2.number_of_nodes()} nodes, {G2.number_of_edges()} edges.")

    nx.write_graphml(G1, 'miniEcoli_TRN.graphml')
    nx.write_graphml(G2, 'miniEcoli_operon_TRN.graphml')
    print(f"--- Finished in {time.time() - start_time} seconds ---")