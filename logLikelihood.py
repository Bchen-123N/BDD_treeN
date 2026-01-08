#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Description:
Time  : 29/07/2020 11:59
Author: BINGJIE CHEN bchen
Name  : logLikelihhod
Tools : PyCharm
"""
#%%

#!/usr/bin/env python
# -*- coding: utf-8 -*-
import BDTreesimu as bdsim
import Felsteinlikelihood as L1
import BDloglikelihood as L2

## the likelihood function
def my_loglike(bd,data,tree):
    b,d=bd
    tree = bdsim.BDTree(birth_rate=b, death_rate=d, num_extant_tips=10)
    lh1 = L1.get_likelihood(tree, data)
    lh2 = L2.BDTree_likelihood(tree=tree, birth_rate=b, death_rate=d)
    lh=lh1+lh2
    return lh
