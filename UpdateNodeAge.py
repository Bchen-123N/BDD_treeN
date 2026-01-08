#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Description:
Time  : 29/07/2020 16:02
Author: BINGJIE CHEN bchen
Name  : UpdateNodeAge
Tools : PyCharm
"""
import BDTreesimu as bdsim

def get_nodeages_fromSim(b=0.4,d=0.3,num=10):
    """
    :param b: new propsal b
    :param d: new propsal d
    :return: A vector of ordered node age
    """

    ##1.proposal a new vector of node age with new b and d parameter
    proposaltree=bdsim.BDTree(birth_rate=b, death_rate=d, num_extant_tips=num)
    # extract the node age vector form the new simulated tree
    x = [i.age for i in proposaltree.age_order_node_iter()]
    del proposaltree
    return x

def get_nodeages_fromDistributin():
    pass
    return x

def UpdateTree_nodeage(new_nodeage,tree):
    """
    :param new_nodeage: propolsed new node ages
    :param tree: the former tree
    :return: new tree after updating of nodes and edge length
    """
    nd=[y for y in tree.age_order_node_iter()]
    for i in range(len(tree.nodes())):
        nd[i].age = new_nodeage[i]
    ## reset the tree based on the new node ages
    tree.set_edge_lengths_from_node_ages()
    print("Updating NodeAge")
    return tree