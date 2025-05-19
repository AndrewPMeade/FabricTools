import sys
import sciphy
import numpy as np
import math

from .node import Node
from .tree import Tree

def _add_new_node(node_list, node, step_size):
	node.branch_length -= step_size
	node_1 = Node()
	node_2 = Node()

	node.add_node(node_1)
	node.add_node(node_2)

	node_1.branch_length = step_size
	node_2.branch_length = step_size

	node_list.append(node_1)
	node_list.append(node_2)

def _run_step(nodes, speciation_rate, step_size):

	rng = np.random.random(size=len(nodes))

	for node in nodes:
		node.branch_length += step_size

	new_nodes = []
	End = False
	for node, r in zip(nodes, rng):

		if r < speciation_rate and End == False:
			_add_new_node(new_nodes, node, step_size)
			End = True
		else:
			new_nodes.append(node)

	return new_nodes

def _set_taxa_names(tips, no_taxa):

	no_dig = int(math.log10(no_taxa))+2
	
	for index, tip in enumerate(tips):
		tip.tip = True
		fill = '%0*d' % (no_dig, index)
		tip.taxa = f"taxa-{fill}"

def _simulate_birth_tree(no_taxa, speciation_rate, step_size):

	root = Node()

	root.add_node(Node())
	root.add_node(Node())

	tips = [*root.node_list]

	while len(tips) < no_taxa:
		tips = _run_step(tips, speciation_rate, step_size)

	_set_taxa_names(tips, no_taxa)

	return root


def simulate_birth(no_trees, no_taxa, speciation_rate=0.01, step_size=0.01, seed=None, tree_type=Tree):
	"""Simulate a tree according to a pure birth process, using discrete steps. 

	Args:
		no_trees (int): _description_
		no_taxa (int): _description_
		speciation_rate (float, optional): The speciation rate. Defaults to 0.01.
		step_size (float, optional): the branch length of each discrete step . Defaults to 0.01.
		seed (int, optional): the seed to the random number generator, if None the default and current state is used. Defaults to None.
		tree_type (Tree, optional): the type of the tree to use. . Defaults to Tree.

	Returns:
		[tree_type]: a list of trees simulated. 
	"""	
	assert(speciation_rate>0.0 and speciation_rate<1.0)

	if seed != None:
		np.random.seed(seed)		

	trees = []
	for i in range(no_trees):
		root = _simulate_birth_tree(no_taxa, speciation_rate, step_size)
		tree = tree_type(root)
		trees.append(tree)

	return trees


def _add_con_node_dec(node, speciation_rate):
	bl = np.random.exponential(speciation_rate, size=2)
	node_1 = Node()
	node_2 = Node()

	node_1.branch_length = bl[0]
	node_2.branch_length = bl[1]
	node_1.dist_to_root = node.dist_to_root + node_1.branch_length
	node_2.dist_to_root = node.dist_to_root + node_2.branch_length

	node.add_node(node_1)
	node.add_node(node_2)

def _add_con_node(tips, speciation_rate):

	node = tips[0]

	_add_con_node_dec(node, speciation_rate)

	tips.remove(node)

	tips.append(node.node_list[0])
	tips.append(node.node_list[1])

	return tips

def _get_linages_at_height(node, height):

	anc_height = 0
	if node.anc != None:
		anc_height = node.anc.dist_to_root

	if height <= node.dist_to_root and height > anc_height:
		return 1

	ret = 0
	for n in node:
		ret += _get_linages_at_height(n, height)

	return ret


def _prune_back(node, height, tips):
	anc_height = 0
	if node.anc != None:
		anc_height = node.anc.dist_to_root

	if height <= node.dist_to_root and height > anc_height:
		node.node_list = []
		node.tip = True
		node.taxa = f"taxa-{tips[0]}"
		node.branch_length = height - anc_height
		tips[0] += 1
		return 

	for n in node:
		_prune_back(n, height, tips)


def _simulate_birth_con_tree(no_taxa, speciation_rate):
	root = Node()

	_add_con_node_dec(root, speciation_rate)

	tips = [*root.node_list]
	tips =  sorted(root, key=lambda x: x.dist_to_root)

	while _get_linages_at_height(root, tips[0].dist_to_root)  < no_taxa:
		tips = _add_con_node(tips, speciation_rate)
		tips =  sorted(tips, key=lambda x: x.dist_to_root)

	_prune_back(root, tips[0].dist_to_root, [0])

	return root

def simulate_birth_con(no_trees, no_taxa, speciation_rate=0.01, seed=None, tree_type=Tree):
	"""Simulate trees according to a pure birth process
	
	New branches are added to the node with the shortest root to tip path, 
	Until there are enough lineages to meet the requirements. 
	Terminal branches are then pruned back half way. 
	Internal branch will be exponentially distributed, with a mean equal to the supplied speciation rate, tips will not be. 

	Args:
		no_trees (int): number of trees
		no_taxa (int): number of taxa
		speciation_rate (float, optional): speciation rate. Defaults to 0.01.
		seed (int, optional): the seed to the random number generator, if None the default and current state is used. Defaults to None.
		tree_type (Tree, optional): The type of tree to create. Defaults to Tree.

	Returns:
		[tree_type]: a list of trees simulated. 
	"""

	if seed != None:
		np.random.seed(seed)		

	trees = []
	for i in range(no_trees):
		root = _simulate_birth_con_tree(no_taxa, speciation_rate)
		tree = tree_type(root)
		trees.append(tree)

	return trees
