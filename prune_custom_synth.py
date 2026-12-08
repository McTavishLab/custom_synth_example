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


sys.stdout.write("Reading synth tree\n")


## Read in the custom synth tree
custom_synth = dendropy.Tree.get_from_path("{}/labelled_supertree/labelled_supertree.tre".format(custom_synth_dir),
                                            schema = "newick")
## Count the leaves in the starting tree
leaves_start = [tip.taxon.label for tip in custom_synth.leaf_node_iter()]
sys.stdout.write("Total number of tips in synth tree is {}\n".format(len(leaves_start)))


##------------Handle subspecies -------------




with open(mapped_names) as fp:
    reader = csv.reader(fp, delimiter=",", quotechar='"')
    next(reader, None)  # skip the headers
    label_dict = {'ott'+row[2]:row[0] for row in reader}

with open(mapped_names) as fp:
    reader = csv.reader(fp, delimiter=",", quotechar='"')
    next(reader, None)  # skip the headers
    ott_label_dict = {'ott'+row[2]:row[1] for row in reader}



collapsed_spp_tree = copy.deepcopy(custom_synth)

#Sometimes there are subspecies, when your query is actually species.
#If the species is monophyletic, this collapses the tip to be the species.
collapsed_tax = []
for node in collapsed_spp_tree:
    if not node.is_leaf():        
        if node.label in label_dict:
            collapsed_tax.append(node.label)
            node.clear_child_nodes()
            node.taxon = collapsed_spp_tree.taxon_namespace.new_taxon(label=node.label)


collapsed_spp_tree_labels = [tip.taxon.label for tip in collapsed_spp_tree.leaf_node_iter()]


## ----------------- write annotation files --------------##
###########-------Annotations ----- ############

annot = json.load(open("{}/annotated_supertree/annotations.json".format(custom_synth_dir)))


annotations.write_itol_relabel(label_dict, "{}/id_to_name.txt".format(output_dir))

focal_tree = custom_synth



# Walk through the nodes, and summaraize annotations
uncontested_taxa = []
node_support_annotation = {}
all_nodes = []

no_phylo_info = []
for tip in leaves_start:
    otip = tip
    if tip in annot['nodes'].keys():
        if 'terminal' in annot['nodes'][tip].keys():
            if set([source.split('@')[0] for source in annot['nodes'][tip]['terminal'].keys()]).issubset(['ot_2019', 'ot_2770']):
                no_phylo_info.append(otip)
        elif 'supported_by' in annot['nodes'][tip].keys():
            if set([source.split('@')[0] for source in annot['nodes'][tip]['supported_by'].keys()]).issubset(['ot_2019', 'ot_2770']):
                no_phylo_info.append(otip)
        else:
            pass
    else:
        no_phylo_info.append(otip)

mapped_to_subspp = {}
##Some are type sub spp, where ther is phylo info for the spp.
for tip in ott_label_dict:
    if len(ott_label_dict[tip].split())==3:
        print(tip)
        parent = OT.taxon_info(tip, include_lineage=True).response_dict['lineage'][0]['ott_id']
        mapped_to_subspp[tip] = "ott" + str(parent)
        

phylo_par_subspp = set()
for tip in no_phylo_info:
    if tip in mapped_to_subspp:
        spp_tip = mapped_to_subspp[tip]
        if spp_tip in annot['nodes'].keys():
            if 'terminal' in annot['nodes'][spp_tip].keys():
                if not set([source.split('@')[0] for source in annot['nodes'][spp_tip]['terminal'].keys()]) == set(['ot_2019']):
                    no_phylo_info.remove(tip)
                #    print("{} parent spp in trees".format(tip))
            elif 'supported_by' in annot['nodes'][spp_tip].keys():
                if not set([source.split('@')[0] for source in annot['nodes'][spp_tip]['supported_by'].keys()]) == set(['ot_2019']):
                    no_phylo_info.remove(tip)
            phylo_par_subspp.add(tip)


for node in custom_synth:
    label = None
    if not node.is_leaf():
        label = node.label
        all_nodes.append(label)
        assert label
        if label == 'ott574724':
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
    if ott_id in phylo_par_subspp:
        spp_ott_id = mapped_to_subspp[ott_id]
        if spp_ott_id in annot['nodes']:
            ott_id = spp_ott_id
        else:
            print("{s} is a bad species!".format(s=spp_ott_id))
    if not node_support_annotation.get(ott_id):
        node_support_annotation[ott_id] = {'studies': []}
    if ott_id in annot['nodes']:
        sources = [source for source in  annot['nodes'][ott_id].get('terminal',[])] + [source for source in  annot['nodes'][ott_id].get('supported_by',[])]
        node_support_annotation[ott_id]['studies']= [source.split('@')[0] for source in  sources]
        node_support_annotation[ott_id]['strict_support']=len(sources)
        node_support_annotation[ott_id]['support']=len(sources)
    else:
         node_support_annotation[ott_id] = {'studies': [], 'strict_support': 0, 'support': 0, 'conflict': 0}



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



all_conf = 0
phylo_supp = 0

tax_conf_nodes = []

node_annotations = annotations.generate_custom_synth_node_annotation(custom_synth, custom_synth_dir, exclude_sources = "ot_2019@tree7")


annotations.write_itol_conflict(node_annotations, title="Conflict3", filename="{}/conflict_3.txt".format(output_dir), max_conflict=3)
annotations.write_itol_support(node_annotations, title="Support10", filename="{}/support_10.txt".format(output_dir), param="support", max_support = 10)



studies_per_tip = open("{}/studies_per_tip.txt".format(output_dir), 'w')
for tip in custom_synth.leaf_node_iter():
    studies_per_tip.write(tip.taxon.label + ":")
    studies_per_tip.write(", ".join(annot['nodes'].get(tip.taxon.label, {}).get('supported_by', ' ')))
    studies_per_tip.write(", ".join(annot['nodes'].get(tip.taxon.label, {}).get('terminal', ' ')))
    studies_per_tip.write('\n')

studies_per_tip.close()


#---------------------------- Quick Dating ---------------------------


print("Dating tree")
## Rough estimate on dates based on Morales 2026, Shi 2015

focal_tree = collapsed_spp_tree
custom_str = chronogram.conflict_tree_str(focal_tree)

dates_dir = "{}/dates".format(output_dir)
if not os.path.exists(dates_dir):
    os.mkdir(dates_dir)

select_dates_file = "{}/dates/custom_node_ages.json".format(output_dir)

## Reads in all of the dated trees, and finds the ones that have birds in them
#all_chronograms = chronogram.find_trees(search_property="ot:branchLengthMode", value="ot:time")
#all_bats = chronogram.find_trees(search_property="ot:ottId", value="574724")
#bat_chrono = set(all_chronograms).intersection(set(all_bats))

selected_bat_chrono = ['ot_3304@tree2']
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
root_node = OT.synth_mrca(node_ids=leaves_start).response_dict['mrca']['node_id']

## Get the max age for these taxa
max_age_est = max([source['age'] for source in select_dates['node_ages'][root_node]])

print("dating phylo only tree, custom, mean")

treesfile, sources = chronogram.date_tree(focal_tree,
                                          select_dates,
                                          root_node,
                                          max_age_est,
                                          method='bladj',
                                          output_dir="{}/dates/dates_select_phylo_only".format(output_dir),
                                          reps=1,
                                          select = "mean",
                                          resolve_polytomies=True)


dated_phylo = dendropy.Tree.get_from_path(treesfile, schema = "newick")

dated_phylo.write(path="{}/full_ott_labels_ultrametric.tre".format(output_dir), schema="newick")

#for tax in dated_phylo.taxon_namespace:
#    tax.label = tax.label

#dated_phylo.write(path="{}/full_input_labels_ultrametric.tre".format(output_dir), schema="newick")

print("""date information for {ld} nodes in the tree
         was summarized from {lds} published studies""".format(ld=len(select_dates['node_ages']),
                                                               lds=len(selected_bat_chrono)))


### Relabel internal nodes ##

labelled_tree = custom_synth


dated_phylo.is_rooted = True

label_map = {}
for node in labelled_tree:
    lab = None
    if node.label:
        lab = node.label
    if node.taxon:
        lab = node.taxon.label
    label_map[lab] = [leaf.taxon.label for leaf in node.leaf_iter() if leaf.taxon.label in collapsed_spp_tree_labels]


for lab in label_map:
    if label_map[lab]:
        node = dated_phylo.mrca(taxon_labels = label_map[lab])
        node.label = lab


dated_phylo.write(path="{}/labelled_dated_tree".format(output_dir), schema="newick")



#-----------------------Prune tree--------------------------------------------

requested_tips_tree = copy.deepcopy(dated_phylo)

prune_list =[tip.taxon.label for tip in custom_synth.leaf_node_iter() if tip.taxon.label not in label_dict]

requested_tips_tree.prune_taxa_with_labels(prune_list)

remain_list =[tip.taxon.label for tip in requested_tips_tree.leaf_node_iter()]

if set(remain_list) != set(label_dict.keys()):
    print("These taxa are not in the final tree:")
    print(set(label_dict.keys()).difference(set(remain_list)))


requested_tips_tree.write_to_path(dest="{}/pruned_ott_labels.tre".format(output_dir), schema = "newick")

relabel_tree = copy.deepcopy(requested_tips_tree)

for tip in relabel_tree.leaf_node_iter():
    tip.taxon.label= label_dict[tip.taxon.label]

relabel_tree.write_to_path(dest="{}/pruned_input_labels.tre".format(output_dir), schema = "newick")

print("pruned tree written to")
print("{}/pruned_input_labels.tre".format(output_dir))
       



#for node in focal_tree:
#    label = None
#    if not node.is_leaf():
#        label = node.label
#        all_nodes.append(label)
#        assert label
#        if label == 'ott574724':
#            pass
#        else:
#            if label in annot['nodes'] and 'supported_by' in annot['nodes'][label].keys():
#                    strict_support = annot['nodes'][label]['supported_by']
#                    node_support_annotation[label] = strict_support
#            else:
#                assert label.startswith('ott')
  #              uncontested_taxa.append(label)



print("{lt} trees from {ls} published studies contributed information to this tree".format(lt=len(tree_node_count), ls=len(study_node_count)))

