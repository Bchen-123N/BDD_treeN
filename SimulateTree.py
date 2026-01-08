#!/usr/bin/env python
# -*- coding: utf-8 -*-
#%%
##simulatie tree accoding to the priors
import dendropy
from dendropy.simulate import treesim
treesim.birth_death_tree(birth rate)
tree=treesim.birth_death_tree(birth_rate=0.4,death_rate=0.2,ntax=10)
tree.print_plot()

##tree.node_ages() is a vector which represent the node age of all leaf nodes and internal nodes

#add fossilization rate to the tree later
for node in tree.postorder_node_iter():
    print(node.child_edges())

## in the R pacakge, sim.fbd.taxa can be used to simulate the FBD tree
## Here in the treesim, only BD tree are simulated
tree.prune_subtree()
tree.node_ages()
tree.nodes()[0]._set_annotations({"height":5})


##contain extinct nodes:
tree = treesim.birth_death_tree(birth_rate=0.8, death_rate=0.2, gsa_ntax=9,num_extant_tips=5,is_add_extinct_attr=True,is_retain_extinct_tips=True,extinct_attr_name="is_extinct")
tree.print_plot()
[i.edge.length for i in tree.age_order_node_iter()]
[print(i,i.is_extinct) for i in tree.nodes()]