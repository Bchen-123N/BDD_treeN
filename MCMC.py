#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Description:
Time  : 27/07/2020 15:38
Author: BINGJIE CHEN bchen
Name  : MCMC
Tools : PyCharm
"""
#MH-sampler function
import numpy as np
import random
from logLikelihood import my_loglike
from ProposalDistribution import proposal_ratio_cal,gaussian_proposal
from TreeUpdate import nni
from SimulateArtificalData import generate_data
import BDTreesimu as bdsim
import UpdateNodeAge


def mh_sampler(x0, lnprob_fn=my_loglike, prop_fn=gaussian_proposal, prior_ratio_cal=proposal_ratio_cal, proposal_ratio_cal,iterations=100000,nodeagemethod = 'sim'):

    """Simple metropolis hastings sampler.

    :param x0: Initial array of parameters.(b,d,p,q)
    :param lnprob_fn: Function to compute log-posterior. (log likelihood function)
    :param prop_fn: Function to perform jumps. (proposal function)
    :param prior_probability: Function to perform jumps. (proposal function)
    :param proposal_ratio_cals:  Calculation of proposal function
    :param iterations: Number of iterations to run sampler. Default=100000
    :returns:
        (chain, acceptance, lnprob) tuple of parameter chain , acceptance rate
        and log-posterior chain.
    """


    ##simulate a intial tree if there is no intial tree given
    num = 10
    tree = bdsim.BDTree(birth_rate=0.4, death_rate=0.2, num_extant_tips=num)

    # generate artificial data if no data given
    realb = 0.3
    reald = 0.2
    data = generate_data(realb,reald,num)


    # number of dimensions
    ndim = len(x0)

    # initialize chain, acceptance rate and lnprob
    chain = np.zeros((iterations, ndim))  ## record the parameters of all iterations
    chain_tree = np.zeros(iterations)
    lnprob = np.zeros(iterations)  ## record the log likelihood of all iterations
    accept_rate = np.zeros(iterations)  ## accepted rate of all iterations

    # first samples
    chain[0] = x0  ## the inital array
    chain_tree[0] = tree
    lnprob0 = lnprob_fn(x0)  # calculate the intial log likelihood
    lnprob[0] = lnprob0 # put it in the record

    # start loop
    naccept = 0

    #### let the iteration stay in different parameter for different time
    goto_a = 1
    goto_b = 0

    for ii in range(1, iterations):
        """
        for iteration steps:
        we have:
        a. tree topology proposal
        b. node ages proposal
        c. theta proposal
        
        we goto these 3 sequentially and stay the same iteration time in each step
        """

        if goto_a:
            """
            ------propose a change to tree topology------

            -Tree rearrangement algorithms:
            --NNI, SPR, TBR
            --We use NNI first
            ---This step may branch length t sometime, but in the NNI we used, 
                we let no change of node age

            -Acceptance ratio
            --propose ratio: for the tree topology, every move has equal possibility, 
                              so we randomly choose a inner node 
                              and propose a change
            --likelihood ratio:  likelihhod funcion
            --prior ratio: *********** 
            ----So the acceptance ratio is only the likelihood ratio
            """


            # randomly choose a inner node index
            #for a tree with N leaf nodes, there are n-2 inner nodes
            Allnodes=tree.nodes()
            CandidateNodeIdx=[Allnodes.index(x) for x in tree.internal_nodes()[1:]]
            NodeIdx = random.choice(CandidateNodeIdx)

            #update tree topology
            treecopy = tree.__deepcopy__()
            tree_star = nni(treecopy, NodeIdx)

            ##calculate likelihood ratio
            lnprob_star = lnprob_fn(x0, data, tree_star)
            likelihood_ratio = lnprob_star/lnprob0
            prior_ratio = 1
            proposal_ratio = 1

            # compute Metropolis-Hastings acceptance ratio = min(1,prior_ratio * likelihood_ratio * proposal_ratio)
            H = prior_ratio * proposal_ratio * likelihood_ratio

            # sample random uniform number form uniform distribution: u~U(0,1) u=np.random.rand()
            accept = np.random.rand() < H
            # accept/reject step (update acceptance counter)
            if accept:
                x0 = x0
                tree = tree_star    # update the tree if accepted
                lnprob0 = lnprob_star
                naccept += 1
            else:
                del tree_star
                del treecopy

            # update chain
            chain[ii] = x0
            chain_tree[ii] = tree
            lnprob[ii] = lnprob0
            accept_rate[ii] = naccept / ii

            #go to nodeage iteration
            goto_a = 0
            goto_b = 1

        elif goto_b:

            """
            ------propose a change to node age based on birth death rate------
            -simulate method
            ---propose new b,d,p,q based on prior propose function
            ---Simulate a new tree with new parameters
            ---update the old tree with the new node age vector of the new tree
            -Acceptance ratio = prior ratio * likelihood ratio 
            
            
            -analytical method
            ---sample the node age vector base on the equations
            ---sampling method: inverse transform sampling
            -Acceptance ratio
            --equations 
            ----So the acceptance ratio is only the likelihood ratio
            """

            # generate proposed parameters according x_star ~ q(x_star | xi)
            x_star, factor = prop_fn(x0, **prop_fn_kwargs)

            ##update tree according to the new vectors
            new_nodeage = UpdateNodeAge.get_nodeages_fromSim(b=0.4, d=0.3, num=10)
            treecopy = tree.__deepcopy__()
            tree_star = UpdateNodeAge.UpdateNodeAgeUpdateTree_nodeage(new_nodeage, treecopy)

            ##calculate likelihood ratio

            lnprob_star = lnprob_fn(x_star, data, tree_star)
            likelihood_ratio = lnprob_star/lnprob0

            ##calculate prior ratio
            if nodeagemethod!="sim":
                prior_ratio = prior_ratio_cal(x_star, x0)
            else:
                prior_ratio = 1

            ##if the proposal is asymmetrical, we should also calculate the proposal ratio
            if nodeagemethod!="sim":
                proposal_ratio = proposal_ratio_cal(x_star, x0)
            else:
                proposal_ratio = 1

            # compute Metropolis-Hastings acceptance ratio = min(1,prior_ratio * likelihood_ratio * proposal_ratio)
            H = prior_ratio * proposal_ratio * likelihood_ratio

            # sample random uniform number form uniform distribution: u~U(0,1) u=np.random.rand()
            accept = np.random.rand() < H

            # accept/reject step (update acceptance counter)
            if accept:
                x0 = x_star
                tree = tree_star
                lnprob0 = lnprob_star
                naccept += 1
            else:
                del x_star
                del tree_star
                del treecopy

            # update chain
            chain[ii] = x0
            chain_tree[ii] = tree
            lnprob[ii] = lnprob0
            accept_rate[ii] = naccept / ii

            goto_a = 0
            goto_b = 0

            # go to theta iteration
        else:
            """
            ------propose a change to theta------
            -simulate method
            ---propose new methylation rate and demethylation rate 
               based on prior propose function

            -Acceptance ratio = likelihood ratio 
            """
            ## proose u and v
            # get_transition_probUV(bli, sk, si, u, v)
            #TODO:add u v space

            # generate proposed parameters according x_star ~ q(x_star | xi)
            x_star, factor = prop_fn(x0, **prop_fn_kwargs)

            ##do not need to update the tree

            ##calculate likelihood ratio
            lnprob_star = lnprob_fn(x_star, data, tree)
            likelihood_ratio = lnprob_star/lnprob0

            # compute Metropolis-Hastings acceptance ratio = min(1,prior_ratio * likelihood_ratio * proposal_ratio)
            H = likelihood_ratio

            # sample random uniform number form uniform distribution: u~U(0,1) u=np.random.rand()
            accept = np.random.rand() < H

            # accept/reject step (update acceptance counter)
            if accept:
                x0 = x_star
                tree = tree
                lnprob0 = lnprob_star
                naccept += 1
            else:
                del x_star

            # update chain
            chain[ii] = x0
            chain_tree[ii] = tree
            lnprob[ii] = lnprob0
            accept_rate[ii] = naccept / ii

            goto_a = 1
            goto_b = 0

    return chain, chain_tree, accept_rate, lnprob


def prior_probability(distibution,parameter):
    """
    :param distibution: the distribution of the prior
    :param parameter: parameter array
    :return: prior_probability
    """

x0=np.array([0.5,0.3])
lnprob_fn=my_loglike
prop_fn=gaussian_proposal
a=mh_sampler(x0, lnprob_fn, prop_fn, prop_fn_kwargs={}, iterations=1000)
