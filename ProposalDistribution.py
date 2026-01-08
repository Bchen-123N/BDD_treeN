#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Description:
Time  : 29/07/2020 12:05
Author: BINGJIE CHEN bchen
Name  : ProposalDistribution
Tools : PyCharm
"""
import numpy as np

#proposal distribution， q(x_star|xi)= Normal(xi,sigma**2)
def gaussian_proposal(x, sigma=0.1):
    """
    Gaussian proposal distribution.

    Draw new parameters from Gaussian distribution with
    mean at current position and standard deviation sigma.

    Since the mean is the current position and the standard
    deviation is fixed. This proposal is symmetric so the ratio
    of proposal densities is 1.

    :param x: Parameter array
    :param sigma:
        Standard deviation of Gaussian distribution. Can be scalar
        or vector of length(x)

    :returns: (new parameters, ratio of proposal densities)
    """

    # Draw x_star
    x_star = x + np.random.randn(len(x)) * sigma

    # proposal ratio factor is 1 since jump is symmetric
    qxx = 1

    return (x_star, qxx)

def proposal_ratio_cal(x_star,x):
    pass