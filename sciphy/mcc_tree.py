import copy
import itertools
import sys

import numpy as np

from .node import Node
from .partition import Partition
from .trees import build_partitions
from .tree import Tree


class MCCTree(Tree):
	""" Construct a maximum clade credibility (MCC) tree from a sample 

	If multiple topologies have the same maximum probability, the tree with the smallest sum of square distance to the median heigh is returned. 

	A deep copy of the MCC tree is retained. 

	If a different type of tree is required, it should inherit from this class. 	
	"""	

	def __init__(self, trees):
		""" Create a maximum clade credibility (MCC) tree from a sample 

		Args:
			trees ([tree]): a list of trees
		"""

		for tree in trees:
			assert(isinstance(tree, Tree) == True)

		self.partition_list = build_partitions(trees)

		mcc_tree = self._get_mcc_tree(trees)			

		mcc_tree  = copy.deepcopy(mcc_tree)

		super().__init__(mcc_tree.root)

	def _calc_tree_prob(self, tree):
		return sum([node.partition_freqs.log_prob for node in tree])		

	def _filter_by_fun(self, tree_list, fun, minmax):

		tree_tup = [(fun(tree), tree) for tree in tree_list]
		val = minmax([tup[0] for tup in tree_tup])

		ret_trees = []
		for tree_val, tree in tree_tup:
			if tree_val == val:
				ret_trees.append(tree)

		return ret_trees 


	def _get_ssd_height(self, tree):
		return sum([(node.height - node.partitionFreq.height_median)**2 for node in tree])

	def _get_ssd_length(self, tree):
		return sum([(node.branch_length - node.partitionFreq.length_median)**2 for node in tree])

	
	def _get_mcc_tree(self, tree_list):

		tree_list = self._filter_by_fun(tree_list, self._calc_tree_prob, max)

		if len(tree_list) == 1:
			return tree_list[0]

		tree_list = self._filter_by_fun(tree_list, self._get_ssd_height, min)

		return tree_list[0]

		


