#pruning algorithm for likelihood calculation
#!/usr/bin/env python
# -*- coding: utf-8 -*-
from math import e
import numpy as np
from Methylation_substitution_model import get_transition_prob
"""
This function computes the likelihood of a tree
Ns:number of samples
Nchar: number of characters for each sample,##here Nchar equals how many CpG sites 
vobs: the observed data matrix, column is sample, row should be the state of the sample
(0 represent nomethylation, 1 represten methyation)
     m1     m2   m3
s1   0      1     0
s2   0      1     0
s3   0      1     0
s4   1      0     0

rtree: the given tree, rtree is a class, with a lot of attributes
"""

def get_likelihood(tree,df):
    ntotn=len(tree.nodes())
    Ns=len(df)
    Nchar=len(df.columns)
    vobs=df
    #print("get_likelihood")
    nstate = 2  # number of state in the model 0-1 methylation-demethylation
    logL = 0  ## log likelihood (since the likelihood can be very long float number, we use log)
    for nc in range(Nchar):
        obs = vobs[nc] # obs is the methylation pattern of all samples in the nc sites
        ##generate a matrix of the number of total nodes and the number of of state
        L_sk_k = [[0 for x in range(nstate)] for y in range(ntotn)]
        for i in range(Ns):
            for j in range(nstate):
                if j == obs[i]:
                    L_sk_k[i][j] = 1.0
        """
        # index of the normal sample is Ns, and the state of the normal sample is 0
        #L_sk_k[Ns][0] = 1.0
        #L_sk_k[ntotn-1][0] = 1.0
        # create a list of nodes to loop over, making sure the root is last
        ##  Ns+1 is the add outgroup node(normal sample), so the inner node start from Ns+2
        #knodes is the innner nodes list
        """

        knodes=[]
        for i in tree.internal_nodes():
            knodes.append(i)
        knodes.reverse()

        lnodes = tree.leaf_nodes()
        lnodes.reverse()
        lnodes.extend(knodes)

        for kn in range(len(knodes)):
            k = knodes[kn]
            #ni = rtree.edges[rtree.nodes[k].e_ot[0]].end
            ni = lnodes.index(k.child_nodes()[0])
            bli = k.child_edges()[0].length
            nj = lnodes.index(k.child_nodes()[1])
            blj = k.child_edges()[1].length

            # loop over possible values of sk
            for sk in range(nstate):
                Li = 0
            # loop over possible si
                for si in range(nstate):
                    Li += get_transition_prob(bli, sk, si) * L_sk_k[ni][si];
                    #print("\tscoring: Li\t",Li,get_transition_prob(bli, sk, si),"\t",L_sk_k[ni][si])

                Lj = 0
                # loop over possible sj
                for sj in range(nstate):
                    Lj += get_transition_prob(blj, sk, sj) * L_sk_k[nj][sj]
                    #print("scoring: sk",sk,"\t" ,Li ,"\t",Lj)

                L_sk_k[kn+Ns][sk] = Li * Lj
        #print(L_sk_k)
    logL += np.log(L_sk_k[Ns+1][0])
    return logL


