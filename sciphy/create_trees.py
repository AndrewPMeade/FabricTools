

import sys

import numpy as np
import math

from .node import Node
from .partition import Partition
from .trees import build_partitions
from .tree import Tree

import random

def _power_of_two(num):

	if num & (num - 1) == 0 and num != 0:
		return True
	return False

def _add_level(node, branch_length, node_type):

	if node.tip == True:
		node.add_node(node_type())
		node.add_node(node_type())
		node.tip = False
		for n in node:
			n.tip = True
			n.branch_length = branch_length
		return

	for n in node:
		_add_level(n, branch_length, node_type)

def _rec_set_taxa_names(node, index_list):

	if node.tip == True:
		node.taxa = f"Taxa-{index_list[0]:05}"
		index_list[0] += 1

	for n in node:
		_rec_set_taxa_names(n, index_list)


def create_bifurcating(no_taxa, branch_length=1.0, node_type=Node, tree_type=Tree):
	""" Crate a bifurcating tree, the number of taxa must be a power of 2, e.g 2, 4, 8, 16, 32 ..
 	Only one tree is created, as multiple trees would be identical. 

	Args:
		no_taxa (int): Number of taxa per tree
		branch_length (float, optional): The branch length for each node. . Defaults to 1.0.
		node_type (Node, optional): The type of the node to create. Defaults to Node.
		tree_type (Tree, optional): The type of the tree to create . Defaults to Tree.

	Raises:
		Exception: If the number of taxa is not a power of two

	Returns:
		tree_type: The bifurcating tree. 
	"""
	if no_taxa < 2 or _power_of_two(no_taxa) == False:
		raise Exception(f"create_bifurcating number of taxa ({no_taxa}) must be a power of two (2, 4, 8, 16, 32 ..) and > 1.") 
	
	root = node_type()
	root.tip = True

	itters = int(math.log2(no_taxa))

	for i in range(itters):
		_add_level(root, branch_length, node_type)

	_rec_set_taxa_names(root, [0])
		
	return tree_type(root)

def _add_pecternating(root, taxa_no, node_type):

	nroot = node_type()

	
	taxa = node_type()
	taxa.tip = True
	taxa.taxa = f"Taxa-{taxa_no:07}"

	nroot.add_node(root)
	nroot.add_node(taxa)

	return nroot

def _rec_set_pecternating_bl(node, level):

	node.branch_length = 1.0

	if node.tip == True:
		node.branch_length = level

	

	for n in node:
		_rec_set_pecternating_bl(n, level-1)

def create_pecternating(no_taxa, root_to_tip=1.0, node_type=Node, tree_type=Tree):
	""" Create a pecternating tree with a specified number of taxa and root to tip length (optional) 
 	Only one tree is created, as multiple trees would be identical. 

	Args:
		no_taxa (int): Number of taxa per tree
		root_to_tip (float, optional): root to tip length. Defaults to 1.0.
		node_type (Node, optional): The type of the node to create. Defaults to Node.
		tree_type (Tree, optional): The type of the tree to create . Defaults to Tree.

	Raises:
		Exception: If less than two taxa have been specified

	Returns:
		tree_type: The pecternating tree. 
	"""
	if no_taxa < 2:
		raise Exception(f"create_pecternating number of taxa ({no_taxa}) must be > 1.") 

	root = Node()

	root.add_node(node_type())
	root.add_node(node_type())

	root.node_list[0].tip = True
	root.node_list[0].taxa = f"Taxa-{1:07}"

	root.node_list[1].tip = True
	root.node_list[1].taxa = f"Taxa-{0:07}"
		
	for i in range(no_taxa-2):
		root = _add_pecternating(root, i+2, node_type)

	_rec_set_pecternating_bl(root, no_taxa)

	root.scale(root_to_tip/(no_taxa-1))

	return tree_type(root)

def create_star(no_taxa, branch_length=1.0, node_type=Node, tree_type=Tree):
	"""Crate a star phylogeny of a specified number of taxa
 	Only one tree is created, as multiple trees would be identical. 

	Args:
		no_taxa (int): Number of taxa per tree
		branch_length (float, optional): The branch length to use per node. Defaults to 1.0.
		node_type (Node, optional): The type of the node to create. Defaults to Node.
		tree_type (Tree, optional): The type of the tree to create . Defaults to Tree.

	Returns:
		tree_type: The star phylogeny
	"""
	root = node_type()

	for i in range(no_taxa):
		node = node_type()
		node.tip = True
		node.taxa =  f"Taxa-{i:07}"
		node.branch_length = branch_length
		root.add_node(node)

	return tree_type(root)

def _rec_create_tree(no_taxa, node_type):

	if no_taxa == 0:
		return node_type()

	node = node_type()

	size_1 = random.randint(0, no_taxa-1)
	size_2 = no_taxa - 1 - size_1
	
	node.add_node(_rec_create_tree(size_1, node_type))
	node.add_node(_rec_create_tree(size_2, node_type))

	return node

def _set_taxa(node, no_dig, taxa_no):

	if node.anc != None:
		node.branch_length = 0.1

	if len(node) == 0:
		node.tip = True
		fill = '%0*d' % (no_dig, taxa_no[0])
		node.taxa = f"taxa-{fill}"
		taxa_no[0] += 1

	for n in node:
		_set_taxa(n, no_dig, taxa_no)


def create_random_trees(no_trees, no_taxa, seed=None, node_type=Node, tree_type=Tree):
	"""  Creates a random tree, the tree is not processes based. 
	
		All branch lengths are set to 0.1, 
		this can be changed with the code below. 

	Args:
		no_trees (int): Number of trees to create
		no_taxa (int): Number of taxa per tree
		seed (int, optional): The random seed
		node_type (Node, optional): The type of the node to create. Defaults to Node.
		tree_type (Tree, optional): The type of the tree to create . Defaults to Tree.

	Returns:
		[tree_type]: A list of random trees

	Examples:
		Crate 100 random trees of 10 taxa each. 

		>>> sciphy.random_trees(100, 10)

	See Also:
		simulate_birth : Simulate a tree according to a pure birth process, using discrete steps. 
		simulate_birth_con : Simulate a tree according to a pure birth process, using branches drawn from a distribution  
		
	"""

	assert(no_taxa > 1)
	assert(no_trees > 0)
	
	if(seed != None):
		random.seed(seed)

	trees = []
	for i in range(no_trees):
		root = _rec_create_tree(no_taxa-1, node_type)
		_set_taxa(root, int(math.log10(no_taxa))+2, [0])
		trees.append(tree_type(root))
	return trees
