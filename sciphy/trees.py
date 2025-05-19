import copy
import re
import sys
import statistics

import numpy as np
import pandas as pd

from .node import Node
from .partition import Partition
from .pass_nexus import PassNexus
from .pass_phy_string import parse_tree_str
from .tree import Tree
from .utils import get_check_sum, get_HPD_interval
from .tree_from_sets import tree_from_sets

def tree_to_trees(trees):
	if type(trees) != list:
		return [trees]
	return trees

def tree_like_str(like_str):
	"""Test if a string looks like a tree string, same number of opening and closing brackets, ends with a ;.

	Args:
		like_str (str): a string to test

	Returns:
		bool: True, if it looks like a tree, False otherwise 
	"""
	like_str = re.sub(r"\s+", "", like_str)

	opening_bracket = like_str.count("(")
	closing_bracket = like_str.count(")")

	if opening_bracket != closing_bracket:
		return False

	if opening_bracket < 2 or closing_bracket < 2:
		return False

	if like_str[-1] != ';':
		return False
		
	return True

def check_trees(tree_list):
	"""	Test if the list of trees form a cohesive sample. 
	The root of each tree must have the same number of taxa. 


	Args:
		tree_list ([Tree]): a list of trees

	Raises:
		Exception: if the trees do not have the same taxa
	"""
	if len(tree_list) == 0:	
		raise Exception(f"could not find any valid trees.")

	taxa_set = tree_list[0].root.partition

	for i, tree in enumerate(tree_list):
		if taxa_set != tree.root.partition:
			raise Exception(f"Tree {i + 1} has a different set of taxa than other trees in the tree set.")

def _set_tree_taxa_names(node, num_name_dict):

	if node.tip:
		t_id = int(node.taxa)
		node.taxa = num_name_dict[t_id]

	for n in node:
		_set_tree_taxa_names(n, num_name_dict)

def load_nexus(tree_file, tree_type=Tree, node_type=Node):
	"""Load a sample (or just one) tree in nexus format

	Args:
		tree_file (str): File name of trees to load 
		tree_type (Tree, optional): the type of tree to create, this class must inherit from Tree. Defaults to Tree.
		node_type (Node, optional): the type of node to use, this class must inherit from Node

	Returns:
		[Tree]: a list of tree

	See Also:
		load_phylip : Loads a sample (or just one) tree in phylip format
		load_str : Loads a sample (or just one) tree from a string or list of strings. 

	Examples:
		>>> sciphy.load_nexus("mytrees.tree")
	"""
	tree_list = []
	
	nexus = PassNexus(tree_file, node_type=node_type)

	for root in nexus.root_list:
		_set_tree_taxa_names(root, nexus.taxa_loop_up)
		
	for root in nexus.root_list: 
		tree_list.append(tree_type(root))

	check_trees(tree_list)

	return tree_list

def load_phylip(tree_file, tree_type=Tree, node_type=Node):
	"""Load a sample (or just one) tree in phylip format.

	Args:
		tree_file (str): File name of trees to load 
		tree_type (Tree, optional): the type of tree to create, this class must inherit from Tree. Defaults to Tree.
		node_type (Node, optional): the type of node to use, this class must inherit from Node

	Returns:
		[Tree]: a list of tree

	See Also:
		load_nexus : Loads a sample (or just one) tree in nexus format
		load_str : Loads a sample (or just one) tree from a string or list of strings. 
	Examples:
		>>> sciphy.load_phylip("mytrees.phy")
	"""
	tree_list = []

	with open(tree_file, "r") as file_in:
		for Line in file_in:
			Line = Line.rstrip().lstrip()

			if tree_like_str(Line):
				root = parse_tree_str(Line, node_type)
				tree = tree_type(root)
				tree_list.append(tree)
	
	check_trees(tree_list)
	return tree_list

def load_str(tree_str, tree_type=Tree, node_type=Node):
	"""Load a sample (or just one) tree from a string or list of strings. 

	Args:
		tree_str (str or [str]): a tree string or list of tree string
		tree_type (Tree, optional): the type of tree to create, this class must inherit from Tree. Defaults to Tree.
		node_type (Node, optional): the type of node to use, this class must inherit from Node

	Returns:
		[Tree]: A list of loaded trees

	See Also:
		load_nexus : Loads a sample (or just one) tree in nexus format
		load_phylip : Loads a sample (or just one) tree in phylip format

	Examples:
		>>> sciphy.load_str("((A,B),C);")
		>>> sciphy.load_str("((Taxa-1,Taxa-2),(Taxa-3,Taxa-4));")
		>>> sciphy.load_str("((A:1,B:1):1,C:2);")
		>>> trees = sciphy.load_str(["((A:1,B:1):1,C:2);", "((A:1,C:1):1,B:2);" "((C:1,B:1):1,A:2);"])
	"""
	tree_list = []

	if type(tree_str) == str:
		tree_str = [tree_str]
		
	for tstr in tree_str:
		root = parse_tree_str(tstr, node_type)
		tree_list.append(tree_type(root))

	check_trees(tree_list)
	return tree_list

def load_sets(sets, tree_type=Tree, node_type=Node):
	"""	Load a tree from a list of sets, or for multiple trees a list of list of sets

	The sets contain taxa names, which define the node. Single taxa sets are not 
	require as they are automatically broken out of larger sets, 
	e.g [{"A","B"}] does not require [{"A","B"}, {"A"}, {"B"}]


	Args:
		sets ([sets]): a list of sets, the sets that define the tree
		tree_type (Tree, optional): the type of tree to create, this class must inherit from Tree. Defaults to Tree.
		node_type (Node, optional): the type of node to use, this class must inherit from Node

	Returns:
		[Tree]: A list of loaded trees
	"""
	tree_list = []

	if type(sets[0]) != list:
		sets = [sets]

	for set_list in sets:
		root = tree_from_sets(set_list, node_type)
		tree_list.append(tree_type(root))

	check_trees(tree_list)
	return tree_list

def trees_itter_nodes(*treess):
	"""Iterate over all nodes in a sample of trees, a shot hand for.
	>>>	for tree in trees:
	>>>		for node in tree:

	Yields:
		node: yields all the nodes in all the tree
	"""

	for trees in treess:
		for tree in trees:
			for node in tree:
				yield node

def get_mrca(trees, taxa_list):
	"""	Crate a list of most recent common ancestor nodes (MRCA), for a list of 
	tree and a list of taxa which define the MRCA  

	Args:
		trees ([Tree]): the list of tree which you require the MRCA
		taxa_list ([str]): list of taxa names which define the MRCA

	Returns:
		[Node]: a list of nodes
	"""
	mrca_set = frozenset(taxa_list)
	return [tree.get_mrca(mrca_set) for tree in trees]

def delete_trees_by_node(trees, taxa_list):
	"""Delete trees which have a specific node, from a list of trees

	Args:
		trees ([Trees]): a list of tree
		taxa_list ([str]): list of taxa names whcih define the node

	Returns:
		[Tree]: a list of trees
	"""

	tree_list = []
		
	for tree, mrca in zip(trees, get_mrca(trees, taxa_list)):
		if len(mrca.partition) == len(taxa_list):
			tree_list.append(tree)

	return tree_list

def root_trees(trees, taxa_list):
	"""Root a list of trees, using a specified list of taxa

	Args:
		trees ([Tree]): a list of trees
		taxa_list ([str]): list of taxa names whcih define the node

	Returns:
		[Tree]: a list of trees
	"""

	tree_list = []
	
	for tree, mrca in zip(trees, get_mrca(trees, taxa_list)):
		if len(mrca.partition) == len(taxa_list):
			tree_list.append(tree.root_tree(mrca))

	return tree_list


def _add_node_to_partitions(node, partition_dict):

	if node.partition in partition_dict.keys():
		partition_dict[node.partition].add_node(node)
		return

	partition_dict[node.partition] = Partition(node)

def _calc_post_process_partition(partition_list, no_trees):

		for partition in partition_list:
			partition.post_process(no_trees)

def _cacl_extend_stats(partition_list):

	for partition in partition_list:
		partition.get_extended_stats()


def build_partitions(trees, reattach=True):
	"""Create a list of partitions and optionally bind the partitions to each node

		Note: This is needed to prevent recursive deep copy issues with some versions of python. 
		It seems to be a problem with 3.6.9, I am  not sure what others

	Args:
		trees ([Tree]): a list of trees
		reattach (bool, optional): boolean, defalt True whether to reattached the partition to each node in the tree.  

	Returns:
		[Partition]: a list of partitions found in the trees
	"""

	partition_dict = {}

	for node in trees_itter_nodes(trees):
		_add_node_to_partitions(node, partition_dict)

	partition_list = list(partition_dict.values())

	_calc_post_process_partition(partition_list, len(trees))

	_cacl_extend_stats(partition_list)
		
	if reattach == True:

		for part in partition_list:
			part.clear_nodes()

		for node in trees_itter_nodes(trees):
			node.partition_freqs = partition_dict[node.partition]
	
	return partition_list

def get_partition(partition_list, taxa):
	"""Get a partition for a list of taxa names

	Args:
		partition_list ([Partition]): _description_
		taxa ([str]): _description_

	Returns:
		Partition: a partition  
	"""
	if type(taxa) == list:
		taxa = frozenset(taxa)

	for partition in partition_list:
		if partition.taxa == taxa:
			return partition
	
	return None

def bind_data(trees, df):
	'''
	Bind_data_tips attaches data to the tips in the tree(s) by creating a data attribute for external nodes (tips). 
	Internal nodes and taxa with no matching taxon index in the data frame are filled with numpy.NaNs for each column(variable).

	Args:
		df (pandas data frame): trait data to be bound to tree
	'''
	
	for node in trees_itter_nodes(trees):

			# Bind data array to tips
			if node.tip == True:
				
				# Bind empty data array if taxon can't be found in the data frame.
				if node.taxa in df.index:
					# This is faster than slicing using df.loc and allows mixed data types				
					d = []
					for col in df.columns:
						d.append(df[col][node.taxa])
					node.data = d

				else:
					node.data = [np.nan] * df.shape[1]

			# Bind empty data array to internal nodes
			else:
				node.data = [np.nan] * df.shape[1]


def delete_taxa(trees, taxa_list):
	"""For a list of trees delete the specified taxa

	Args:
		trees ([Tree]): a list of trees
		taxa_list ([str]): a list of taxa names
	"""
	trees = tree_to_trees(trees)

	for tree in trees:
		tree.delete_taxa(taxa_list)

def get_taxa(trees):
	"""Get a list of taxa for all trees

	Args:
		trees ([Tree]): list of tree

	Returns:
		[str]: list of taxa
	"""
	trees = tree_to_trees(trees)

	taxa = set()
	for tree in trees:
		taxa = taxa.union(tree.get_taxa())

	return list(taxa)

def _get_taxa_id_hash(trees):

	trees = tree_to_trees(trees)

	taxa_names = set()

	for tree in trees:
		taxa_names.update(tree.root.partition)

	taxa_names = list(taxa_names)
	taxa_names.sort()

	taxa_id = {}
	for name, id_no in zip(taxa_names, range(len(taxa_names))):
		taxa_id[name] = id_no + 1

	return taxa_id

def save_nexus(file_name, trees):
	"""Save a tree or list of trees in nexus format. 

	Args:
		file_name (str): file name
		trees (Tree or [Tree]): a tree or list of trees to save
	"""	
	trees = tree_to_trees(trees)
	
	id_hash = _get_taxa_id_hash(trees)

	with open(file_name, "w") as FOut:
		print("#NEXUS", file=FOut)
		print("begin trees;", file=FOut)
		print("\ttranslate", file=FOut)

		keys = list(id_hash.keys())
		keys.sort()

		for key in keys[:-1]:
			print(f"\t\t{id_hash[key]} {key},", file=FOut)

		key = keys[-1]
		print(f"\t\t{id_hash[key]} {key};", file=FOut)

		for no, tree in enumerate(trees):
			tree_str = tree.to_str(taxa_id_hash=id_hash)
			print(f"\t\ttree tree.{no:08d} = {tree_str}", file=FOut)

		print("end;", file=FOut)


def save_phylip(file_name, trees):
	"""Save a tree or list of trees in phylip format. 

	Args:
		file_name (str): file name
		trees (Tree or [Tree]): a tree or list of trees to save
	"""
	if type(trees) != list:
		trees = [trees]

	with open(file_name, "w") as FOut:
		for tree in trees:
			print(tree, file=FOut)


# Test trees consistency
# test if a set of tree are consisten, in terms of taxa and number of nodes per tree. 
# ture, all all tree have the same taxa and same number of nodes. 

def test_trees_consistency(trees):
	"""Test if a list of trees is consistent, they are consistent if the root node
	  has the same taxa and they have the same number of nodes.

	Args:
		trees ([Tree]): a list of trees

	Returns:
		Boolean: Ture if the sample is consistent 
	"""

	tree0 = trees[0]

	for tree in trees:
		if tree.root.partition != tree0.root.partition:
			return False

		if len(tree) != len(tree0):
			return False

	return True


def _get_checksum_list(node, checksum_list):
	
	checksum_list.append(node.get_check_sum())
	for n in node:
		_get_checksum_list(n, checksum_list)

def get_overlapping_checksums(*args):
	"""For a sample of tree, return the list of checksums which are present in all trees
	
	Args:
		*args (tree or list of trees): a list of trees
		
	Returns:
		[str]: a list of checksums present in all trees
	"""	
	
	checksums = None

	for node in args:
		if isinstance(node, Tree) == True:
			node = node.root

		checksum_node = []
		_get_checksum_list(node, checksum_node)
		
		if checksums == None:
			checksums = set(checksum_node)
		else:
			checksums = checksums.intersection(set(checksum_node))
			if not checksums:
				return []
	return list(checksums)	


def rename_taxa(trees, name_mapping):
	"""Rename taxa in the tree / list of trees, take a dictionary which maps the current names to the new names. Taxa names which are in the dictionary but not in the tree are ignored. 
	
	Args:
		trees ([Tree]): a tree or list of trees. 
		name_mapping (dic of str: str): mapping between old and new taxa names. 
		
	Returns:
		None
	"""		
	
	trees = tree_to_trees(trees)

	for tree in trees:
		tree.rename_taxa(name_mapping)

