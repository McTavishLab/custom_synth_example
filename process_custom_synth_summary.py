#!/usr/bin/env python
import sys
import os
import json
import csv
import dendropy
import copy
import subprocess
from chronosynth import chronogram
import opentree
from opentree import OT, annotations, taxonomy_helpers


"""
Takes custom synth output, summarizes collections info,
estimates dates for internal nodes, 
and writes iTOL annotation files.


And the custom synth directory, untarred.
To perfom custom synth see:
https://opentreeoflife.github.io/CustomSynthesis/

Usage:
process_custom_synth_summary.py <custom synth dir> <output directory>

"""




custom_synth_dir = os.path.abspath(sys.argv[1])
mapped_names = os.path.abspath(sys.argv[2])

output_dir = os.path.abspath(sys.argv[3])

if not os.path.exists(output_dir):
    os.mkdir(output_dir)
#-----------------------Prune tree--------------------------------------------

sys.stdout.write("Reading synth tree\n")


## Read in the custom synth tree
custom_synth = dendropy.Tree.get_from_path("{}/labelled_supertree/labelled_supertree.tre".format(custom_synth_dir),
                                            schema = "newick")


## Count the leaves in the starting tree
leaves_start = [tip.taxon.label for tip in custom_synth.leaf_node_iter()]
sys.stdout.write("Total number of tips in synth tree is {}\n".format(len(leaves_start)))

with open(mapped_names) as fp:
    reader = csv.reader(fp, delimiter=",", quotechar='"')
    next(reader, None)  # skip the headers
    label_dict = {'ott'+row[2]:row[0] for row in reader}



#Sometimes there are subspecies, when your query is actually species.
collapsed_tax = []
for node in custom_synth:
    if not node.is_leaf():        
        if node.label in label_dict:
            print(node.label)
            print(label_dict[node.label])
            collapsed_tax.append(node.label)
            node.clear_child_nodes()
            node.taxon = custom_synth.taxon_namespace.new_taxon(label=node.label)


prune_list =[tip.taxon.label for tip in custom_synth.leaf_node_iter() if tip.taxon.label not in label_dict]

custom_synth.prune_taxa_with_labels(prune_list)

remain_list =[tip.taxon.label for tip in custom_synth.leaf_node_iter()]


for label in label_dict:
    if label not in remain_list:
        print(label)
leaves_B = leaves_start
#---------------------Prune to phylo only---------------------------------------------------------------------------
## 
annot = json.load(open("{}/annotated_supertree/annotations.json".format(custom_synth_dir)))



## Assess support for each tip. 
## ot_2019 is the ebird taxonomy which we use to enforce monophyly.
no_phylo_info = []
for tip in leaves_B:
    otip = tip
    if tip in annot['nodes'].keys():
        if 'terminal' in annot['nodes'][tip].keys():
            if set([source.split('@')[0] for source in annot['nodes'][tip]['terminal'].keys()]).issubset(['ot_2019', 'ot_2770']):
                no_phylo_info.append(otip)
        elif 'supported_by' in annot['nodes'][tip].keys():
            if set([source.split('@')[0] for source in annot['nodes'][tip]['supported_by'].keys()]).issubset(['ot_2019', 'ot_2770']):
                no_phylo_info.append(otip)
        else:
            #print(tip)
            #print(annot['nodes'][tip])
            pass
    else:
        no_phylo_info.append(otip)


no_phylo_fi = open("{}/tips_without_phylo.txt".format(output_dir), 'w')
for tip in no_phylo_info:
    no_phylo_fi.write(tip+','+'\n')

no_phylo_fi.close()

sys.stdout.write("{} tips have no phylogenetic information informing their placement.\n".format(len(no_phylo_info)))


phylo_tips_only = copy.deepcopy(custom_synth)

print("pruning to phylo only tree")

phylo_tips_only.prune_taxa_with_labels(no_phylo_info)

phylo_tips = [tip.taxon.label for tip in phylo_tips_only.leaf_node_iter()]
sys.stdout.write("Total number of tips in synth tree after pruning to taxa in phylogenies is {}\n".format(len(phylo_tips)))

phylo_tips_only.write_to_path(dest="{}/phylo_only.tre".format(output_dir), schema = "newick")


#--------------------------Write Annotations -------------------

# Walk through the nodes, and summaraize annotations
uncontested_taxa = []
node_support_annotation = {}
all_nodes = []

for node in custom_synth:
    label = None
    if not node.is_leaf():
        label = node.label
        all_nodes.append(label)
        assert label
        if label == 'ott81461':
            pass
        else:
            if label in annot['nodes'] and 'supported_by' in annot['nodes'][label].keys():
                    strict_support = annot['nodes'][label]['supported_by']
                    node_support_annotation[label] = strict_support
            else:
                assert label.startswith('ott')
                uncontested_taxa.append(label)

for leaf in custom_synth.leaf_node_iter():
    ott_id =  leaf.taxon.label
    if not node_support_annotation.get(ott_id):
        node_support_annotation[ott_id] = {'studies': []}
    if ott_id in no_phylo_info:
        node_support_annotation[ott_id] = {'studies': [], 'strict_support': 0, 'support': 0, 'conflict': 0}
    else:
        sources = [source for source in  annot['nodes'][ott_id].get('terminal',[])] + [source for source in  annot['nodes'][ott_id].get('supported_by',[])]
        node_support_annotation[ott_id]['studies']= [source.split('@')[0] for source in  sources]
        non_tax_studies = [source for source in sources if 'ot_2019' not in source]
        node_support_annotation[ott_id]['strict_support']=len(non_tax_studies)
        node_support_annotation[ott_id]['support']=len(non_tax_studies)



# Walk through the annotations, 
# and assess how many nodes each study or tree is contributing to
study_node_count = {}
tree_node_count = {}
for node in node_support_annotation:
    for source in node_support_annotation[node]:
        study_id = source.split('@')[0]
        if study_id not in study_node_count:
            study_node_count[study_id] = 1
        else:
            study_node_count[study_id] += 1
        if source not in tree_node_count:
            tree_node_count[source] = 1
        else:
            tree_node_count[source] += 1




study_cite_file = open("{}/citation_node_counts.tsv".format(output_dir), "w")

for study_id in study_node_count:
    cites = OT.get_citations([study_id]).replace('\n','\t')
    study_cite_file.write("{}\t{}\t{}\n".format(study_id, study_node_count[study_id], cites))

study_cite_file.close()


## Map how branches across the tree support or conlfict with specific input trees.


#clem_conf = 0
#clem_supp = 0

all_conf = 0
phylo_supp = 0
only_clem_supp = 0

tax_conf_nodes = []

node_annotations = annotations.generate_custom_synth_node_annotation(custom_synth, custom_synth_dir, exclude_sources = "ot_2019@tree7")



#    if clem_annotations[node].get('support') >= 1:
#        clem_supp += 1
 #   if clem_annotations[node].get('conflict') >= 1:
 #       clem_conf += 1
 #       tax_conf_nodes.append(node)


# Label the ott_id tips to clements labels


annotations.write_itol_conflict(node_annotations, title="Conflict12", filename="{}/conflict_12.txt".format(output_dir), max_conflict=12)
annotations.write_itol_support(node_annotations, title="Support25", filename="{}/support_20.txt".format(output_dir), param="support", max_support = 20)


annotations.write_itol_conflict(node_annotations, title="Conflict3", filename="{}/conflict_3.txt".format(output_dir), max_conflict=3)
annotations.write_itol_support(node_annotations, title="Support10", filename="{}/support_10.txt".format(output_dir), param="support", max_support = 10)





studies_per_tip = open("{}/studies_per_tip.txt".format(output_dir), 'w')
for tip in custom_synth.leaf_node_iter():
    studies_per_tip.write(tip.taxon.label + ":")
    studies_per_tip.write(", ".join(annot['nodes'].get(tip.taxon.label, {}).get('supported_by', ' ')))
    studies_per_tip.write(", ".join(annot['nodes'].get(tip.taxon.label, {}).get('terminal', ' ')))
    studies_per_tip.write('\n')

studies_per_tip.close()


##ToDo - phylo_supp is higehr than total node count... tips?
for node in node_support_annotation:
    supp = node_support_annotation.get(node, {})
    if len(set([source.split('@')[0] for source in node_support_annotation[node].keys()]).difference(set(['ot_2019']))) >=1:
        phylo_supp += 1
#    if set([source.split('@')[0] for source in node_support_annotation[node].keys()]) == set(['ot_2019']):
 #       only_clem_supp += 1


phylo_tips_only.prune_taxa_with_labels(no_phylo_info)


print("{lt} trees from {ls} published studies contributed information to this tree".format(lt=len(tree_node_count), ls=len(study_node_count)))

summary_statement = """This tree contains {l} leaves and {i} internal nodes.
                        Of those nodes, {asl} are strictly supported 
                        by at least 1 input phylogeny. The rest ({tsl}) 
                        are placed by taxonomy.""".format(l=len(leaves_B),
                                                                i=len(all_nodes),
                                                                asl=phylo_supp,
                                                                tsl=len(all_nodes)-phylo_supp)
print(summary_statement)

                                                                    






#---------------------------- Dating ---------------------------


## Rough estimate on dates

custom_str = chronogram.conflict_tree_str(phylo_tips_only)


dates_dir = "{}/dates".format(output_dir)
if not os.path.exists(dates_dir):
    os.mkdir(dates_dir)

select_dates_file = "{}/dates/custom_node_ages.json".format(output_dir)


selected_bat_chrono = ['ot_3304@tree2','ot_254@Tr87680']
## Morales 2026, Shi 2015
#if os.path.exists(select_dates_file):
#    select_dates = json.load(open(select_dates_file))
#else:
select_dates = chronogram.combine_ages_from_sources(selected_bat_chrono,#list(bird_chrono)
                                                        json_out = select_dates_file,
                                                        compare_to = custom_str)#


dates_cite_file = open("{}/dates/select_dates_citations.txt".format(output_dir), "w")
cites = OT.get_citations(selected_bat_chrono)
dates_cite_file.write(cites)
dates_cite_file.close()

print("checking mrca")
root_node = OT.synth_mrca(node_ids=leaves_B).response_dict['mrca']['node_id']

max_age_est = 70
#https://www.nature.com/articles/s41586-026-11007-3
print("dating phylo only tree, custom, mean")

treesfile, sources = chronogram.date_tree(phylo_tips_only,
                                          select_dates,
                                          root_node,
                                          max_age_est,
                                          method='bladj',
                                          output_dir="{}/dates/dates_select_phylo_only".format(output_dir),
                                          reps=1,
                                          select = "mean",
                                          resolve_polytomies=True)


dated_phylo= dendropy.Tree.get_from_path(treesfile, schema = "newick")

dated_phylo.write(path="{}/phylo_only_ott_labels_ultrametric.tre".format(output_dir), schema="newick")

#for tax in dated_phylo.taxon_namespace:
#    tax.label = tax.label]

dated_phylo.write(path="{}/phylo_only_clements_labels_ultrametric.tre".format(output_dir), schema="newick")

print("""date information for {ld} nodes in the tree
         was summarized from {lds} published studies""".format(ld=len(select_dates['node_ages']),
                                                                lds=len(selected_bat_chrono)))

#------------------------------------



## uses the csv to create a dictionary with OTTids as keys, and the label you input as values

with open(mapped_names) as fp:
    reader = csv.reader(fp, delimiter=",", quotechar='"')
    next(reader, None)  # skip the headers
    label_dict = {'ott'+row[2]:row[0] for row in reader}


label_dict.keys()

prune_list =[tip.taxon.label for tip in dated_phylo.leaf_node_iter() if tip.taxon.label not in label_dict]

phylo_tips_only.prune_taxa_with_labels(prune_list)


#Sometimes there are subspecies, when your query is actually species.
#collapsed_tax = []
#for node in custom_synth:
#    if not node.is_leaf():
#        if node.label in label_dict:
#            print(node.label)
#            print(label_dict[node.label])
#            collapsed_tax.append(node.label)
#            node.clear_child_nodes()
#            node.taxon = custom_synth.taxon_namespace.new_taxon(label=node.label)


leaves_A = [tip.taxon.label for tip in custom_synth.leaf_node_iter()]
print("Total number of tips in synth tree after collapsing queries with lower level taxa is {}\n".format(len(leaves_A)))
