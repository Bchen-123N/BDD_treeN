# BDDtree
this project is for developing phylogenetic inference method for cancer evolution considering cell dormant when cell is growing.

---Input Data: methylation molecular clock

---Output Data: phylogenetic tree and posterior of 4 parameters: 1) b 2) d 3) p 4)q


1) why use birth-death model instead of exponential coalescent model?

birth-death model consider the stocahastic population size changes, more appropraite to cell population evolution 

the coalescent does not well approximate stochastic exponential population growth, which is typically modelled by a birth–death process
 
2) why add dormant parameter?

When the tumor is growing, there are some limitation of spaital constrains, 
so we are developing a method for cancer sample tree construction and infer whether there are some spatial limitations.

For the evolution of cell population, we apply birth-death stochastic process models to the growth of phylogenetic trees.
while for solid tumors growth, there is a spatial limitation. When there is no space for a cell to divide, the cell will neither divide nor die, but stay dormant. <boundary effect>

When we get muti-region samples, we might sample these dormant cells, so when we construct the phylogenetic tree, we need to take these dormant cell into consideration. 

so our new method is birth-death-dormant cancer evolution tree inference.

3) Haplotype tree and Sample tree of methylation molecular clocks.
