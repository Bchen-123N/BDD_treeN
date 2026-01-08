from math import e

#Mehtylation #transition matrix

"""
the Mehtylation transition probability matrix Pt

u methylation
v de-methylation

                [-u u]
rate matrix   Q=
                [v -v]
                
Spectral decomposition of Q is given as:

        [1 -u] [0    0] [-v/(u+v) u/(u+v)]
Q=UAU-1=
        [1  v] [0 -u-v] [-1/(u+v) 1/(u+v)]


the stationary distibution of the chain is given by the first row of U-1
as (u/(u+v),u(u+v)), which can be obtained from P(t) by letting t ~ inf


                    {(v+u𝑒^(−(u+v)𝑡),u−u𝑒^(−(u+v)𝑡))
P(t)= eQt = 1/(u+v)
                    (v−v𝑒^(−(u+v)𝑡),u+v𝑒^(−(u+v)𝑡) )}
                    
                    
if the methylation rate = demethylation rate
we will have have 
P(0-0)=1/2 + 1/2 *e**(-2t)
P(0-1)=1/2 - 1/2 *e**(-2t)
P(1-0)=1/2 - 1/2 *e**(-2t)
P(1-1)=1/2 + 1/2 *e**(-2t)
"""

##data=dfreads

##methylation euqal to demethylation
def get_transition_prob(bli, sk, si):
    pt=0
    t=bli
    if sk==si:
        pt = 1/2 + 1/2 *e**(-2*t)
    else:
        pt = 1/2 - 1/2 *e**(-2*t)
    return pt


def get_transition_probUV(bli, sk, si,u,v):
    pt=0
    t=bli
    if sk==0 and si==0:
        pt = 1/(u+v) * (v + u*e**(-1*(u +v)*t))
    elif sk ==0 and si==1:
        pt = 1/(u+v) * (u - u*e**(-1*(u+v)*t))
    elif sk ==1 and si==0:
        pt = 1/(u+v) * (v - v*e**(-1*(u+v)*t))
    else:
        pt = 1/(u+v) * (u + v*e**(-1*(u+v)*t))
    return pt