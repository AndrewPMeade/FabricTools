import sys
import sciphy
import importlib.resources

# pyinstaller --onefile --hidden-import pandas._libs FabricPostProcessor.py

# OS X 
# pyinstaller --onefile --hidden-import pandas._libs --target-architecture x86_64 FabricPostProcessor.py


def find_unique_traits(node):
	for n in node:
		find_unique_traits(n)
		
	if node.tip == True:
		node.utraits = {node.data[0]}
		return
		
	node.utraits = set()
	
	for n in node:
		node.utraits.update(n.utraits)
		
def prune_unique_taxa(tree, node):
	
	branch_length = node.branch_length
	
	taxa_list = list(node.partition)
	taxa_list.sort()
	
	keep = taxa_list[0]
	remove = taxa_list[1:]

	tree.delete_taxa(remove)
	
	node = tree.get_mrca([keep])
#	prune the bl back to the origincal node	
#	node.branch_length = branch_length
		
	
def output_locked_brnaches(node, node_list):

	if node.tip == False:
		if len(node.utraits) == 1:
			print("Only one unique value found in", *node.partition)
			node_list.append(node)
			return 
		
	for n in node:
		output_locked_brnaches(n, node_list)
	
if len(sys.argv) != 3:
	print(f"{sys.argv[0]} takes a tree file and a data file")
	sys.exit(1)

trees = sciphy.load_nexus(sys.argv[1])
data = sciphy.load_data(sys.argv[2])

if len(data.columns) != 1:
	print(f"{sys.argv[2]} must only have one trait.")
	sys.exit(1)

sciphy.bind_data(trees, data)
tree = trees[0]
		
find_unique_traits(tree.root)

output_locked_brnaches(tree.root, node_list := [])

for node in node_list:
	prune_unique_taxa(tree, node)

sciphy.save_nexus(sys.argv[1] + ".prue.trees", tree)