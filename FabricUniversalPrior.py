import sys
import math
import sciphy 
import sciphy.models
import scipy.stats as stats
import pandas as pd
import importlib.resources
import numpy as np

# pyinstaller --onefile --hidden-import pandas._libs FabricPostProcessor.py

# OS X 
# pyinstaller --onefile --hidden-import pandas._libs --target-architecture x86_64 FabricPostProcessor.py


def calc_pred_beta(tree, sig2):
	branch_lengths = [node.branch_length for node in tree][1:]
	pred_beta = [2 * math.sqrt(3 * sig2 * bl) for bl in branch_lengths]
	return branch_lengths, pred_beta

def test_zero_branch_length(tree):

	for node in tree:
		if node != tree.root and node.branch_length == 0:
			print("tree has a zero length branch for node ", *node.partition)
			sys.exit(1)

def get_sig2(trees, argv2):

	try:
		return float(argv2)
	except:
		data = sciphy.load_data(sys.argv[2])
		sciphy.bind_data(trees, data)

		model = sciphy.models.Contrasts(trees)
		ML = model.fit_all_maximum_likelihood()

		return ML["Sigma2-0"][0]


if len(sys.argv) != 3:
	print(f"{sys.argv[0]} takes a tree file and a data file.")
	sys.exit(1)

trees = sciphy.load_nexus(sys.argv[1])
test_zero_branch_length(trees[0])

sig2 = get_sig2(trees, sys.argv[2])

branch_lengths, pred_beta = calc_pred_beta(trees[0], sig2)


df = pd.DataFrame({"branch_length": branch_lengths, "pred beta":pred_beta})
df.to_csv(f"{sys.argv[1]}.csv", index=False)

print("sigma2:", sig2)

header = ["distribution", "lh", "parameter 1", "parameter 2"]
print(*header, sep="\t")

# parameter order is not consistent. They are the order BayesTraits prior settings expect them. 

shape, _, scale = stats.gamma.fit(pred_beta, floc=0)
lh = stats.gamma.logpdf(pred_beta, shape, loc=0, scale=scale)
print("gamma", sum(lh) , shape, scale, sep='\t')

shape, _, scale =stats.weibull_min.fit(pred_beta, floc=0)
lh = stats.weibull_min.logpdf(pred_beta, shape, loc=0, scale=scale)
print("weibull", sum(lh), scale, shape, sep='\t')

shape, _, scale =stats.lognorm.fit(pred_beta, floc=0)
lh = stats.lognorm.logpdf(pred_beta, shape, loc=0, scale=scale)
print("lognorm", sum(lh), np.log(scale), shape, sep='\t')
