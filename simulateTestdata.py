
"""
simulation for a 'real' data
"""
##step 1: simulate a birth deat tree
realb=0.3
reald=0.2
tree = bdsim.BDTree(birth_rate=realb, death_rate=realb, num_extant_tips=5)
tree.print_plot()
f=open("./file_with_tree.tre",'w')
f.write(tree._as_newick_string())
f.write(";")
f.close()


##step 2: simulate the sequence  given a tree and evolve model
import pyvolve
my_tree = pyvolve.read_tree(file = "file_with_tree.tre")

# Define a nucleotide model with custom parameters!
mutation = {"AC": 0, "AG": 0, "AT": 0, "CG": 0, "CT": 1, "GT": 0}
frequencies = [0, 0.5, 0, 0.5] # f(A) = 0.25, f(C) = 0.3, etc.
my_model = pyvolve.Model("nucleotide", {"mu": mutation, "state_freqs": frequencies} )

# Assign the model to a Partition.
my_partition = pyvolve.Partition(models = my_model, size = 15)

# Evolve!
my_evolver = pyvolve.Evolver(partitions = my_partition, tree = my_tree)
my_evolver()
a=my_evolver.get_sequences()
df=pd.DataFrame.from_dict(a,orient='index')
data=pd.DataFrame([[0 if y=="C" else 1 for y in x] for x in df[0]])
