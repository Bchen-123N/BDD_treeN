#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Description:
Time  : 27/07/2020 15:33
Author: BINGJIE CHEN bchen
Name  : TreeUpdate
Tools : PyCharm
"""
import random

##deep copy a tree
def nni(tree, nodeIndex):
    """
    Simple nearest-neighbor interchange.
    """

    gm = ["Tree.nni()"]
    if nodeIndex:
        # This makes sure that upperNode is part of self.
        node = tree.nodes()[nodeIndex]
    else:
        candidates = [n for n in tree.iterInternalsNoRoot()]
        if not candidates:
            gm.append("No internal nodes?")
            raise NameError(gm)
        node = random.choice(candidates)

    # Want the upperNode to have at least 1 children and 1 parent
    nodeChildren = [n for n in node.child_nodes()]
    if len(nodeChildren) < 1:
        gm.append("node needs to have at least 1 children.")
        raise NameError(gm)
    if node.parent_node:
        nodeParent =  node.parent_node
    else:
        gm.append("node needs to have a parent node.")
        raise NameError(gm)
    NodechildSubtree=random.choice(node.child_nodes())
    NodesiblingSubtree=[n for n in nodeParent.child_nodes() if n != node][0]
    if node.age > NodesiblingSubtree.age:
        #detach the selected branches /or the subtree
        node.remove_child(NodechildSubtree)
        node.parent_node.remove_child(NodesiblingSubtree)

        #attached the pruned subtree
        node.add_child(NodesiblingSubtree)
        node.parent_node.add_child(NodechildSubtree)

        #This step is important change the length of the node according to the node age
        tree.set_edge_lengths_from_node_ages()
    else:
        gm.append("sibling age should small than node age")
        raise NameError(gm)
    #tree.print_plot()
    return tree

def SPR(tree):
    pass


def UpdateTopology(tree,method='nni'):
    """
    :param tree:
    :param method: nni or spr
    :return: updated tree
    """
    nni(tree, nodeIndex)
    print("Updating Tree topology by NNI")
    return tree