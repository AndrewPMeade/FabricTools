import itertools
import copy

import numpy as np

from .node import Node
from .partition import Partition
from .trees import build_partitions
from .tree import Tree

class ConsensusTree(Tree):
	"""Build a consensus tree with an optional level of strictness (cut_point). 

	A deep copy of the trees is taken.

 	Main body of the class. 
			1)	Remove the partitions which fall below the cut point
			2)	Build the consensuses tree
			3)	Set the branch lengths, based on the mean branch length 
			4)	Build the tree	

	The type of the node and tree which the consensus is constructed is the same as the input trees. 

	Args:
		trees ([Tree]): a sample of trees

	Returns:
		Tree: a consensus tree
	"""

	def __init__(self, trees, cut_point=0.0):
		"""	Crate a consensus tree, with an option probability cut point, default cut point level is 0

		Args:
			trees ([Trees]): A list of tree objects, all trees must have the same number of taxa. 
			cut_point (float, optional): minimum support for each node. Defaults to 0.0. A cut_point of 0.5 specifies a majority
				rule consensus tree and a cut_point of 1.0 specifies a strict consensus tree.
		"""

		self.trees = copy.deepcopy(trees)

		self.tree_type = type(trees[0])
		self.node_type = type(trees[0][0])

		self.partition_list = build_partitions(self.trees)
		self.cut_point = cut_point

		self._make_consensuses_tree()

		

	def _make_consensuses_tree(self):
		self.partition_list = self._filter_partitions(self.partition_list, self.cut_point)

		self.root = self._build_con_tree(self.partition_list)

		self._rec_set_branch_lengths(self.root)

		self._rebuild_tree()



	def _rec_set_branch_lengths(self, node):
	
		node.branch_length = np.mean(node.partition_freq.branch_lengths)

		for n in node:
			self._rec_set_branch_lengths(n)

	def _filter_partitions(self, part_list, cut_point):
		return [part for part in part_list if part.probability > cut_point]

	def _create_node_from_part(self, part):


		node = self.node_type()

		node.partition = frozenset(part.taxa)
		node.partition_freq = part

		if len(part.taxa) == 1:
			node.tip = True
			node.taxa = list(part.taxa)[0]

		return node

	def _rec_place_node(self, node, p_node):
		for dec in node:
			if p_node.partition.issubset(dec.partition):
				self._rec_place_node(dec, p_node)
				return

		node.add_node(p_node)

	def _build_core_tree(self, core_part_list):

		core_part_list = sorted(core_part_list, key=lambda x: len(x.taxa), reverse=True)

		root_part = core_part_list.pop(0)

		root = self._create_node_from_part(root_part)

		for part in core_part_list:
			node = self._create_node_from_part(part)
			self._rec_place_node(root, node)

		return root

	def _node_complete(self, node):

		if node.tip:
			return True

		# two tips that equal our partition
		if len(node.node_list) == 2:
			if len(node.node_list[0].partition) + len(node.node_list[1].partition) == len(node.partition):
				return True

		return False

	def _all_in_same_part(self, node, new_part):
		un = node.partition.intersection(new_part.taxa)

		if len(un) == 0:
			return True

		return node.partition.issubset(new_part.taxa)

	def _breakup_node(self, node, part):
		return any(self._all_in_same_part(n, part) == False for n in node)

	def _get_part_to_add(self, node, opt_part_list):
		ret = None

		for part in opt_part_list:
			if part.taxa.issubset(node.partition):
				if not self._breakup_node(node, part):
					if ret is None:
						ret = part
					else:
						if part.probability > ret.probability:
							ret = part

		return ret

	def _get_part(self, part, part_list):
		for p in part_list:
			if p.taxa == part:
				return p
		
			return None

	def _get_parts_to_merge(self, node, opt_part_list):
		ret = None
		ret_pairs = None
		
		for pairs in itertools.combinations(node,2): 
			comb_taxa = frozenset().union(pairs[0].partition, pairs[1].partition)
			part = self._get_part(comb_taxa, opt_part_list)

		if part != None and (ret is None or part.probability > ret.probability):
			ret = part
			ret_pairs = pairs

		return ret, ret_pairs
			
	def _add_opt_node(self, node, add_part):

		del_node_list = []

		new_node = self._create_node_from_part(add_part)

		for n in node:
			if n.partition.issubset(add_part.taxa):
				new_node.add_node(n)
				del_node_list.append(n)

		for n in del_node_list:
			node.node_list.remove(n)

		node.add_node(new_node)

	def _merge_opt_node(self, node, merge_part, merge_nodes):
		new_node = self._create_node_from_part(merge_part)
		node.add_node(new_node)

		new_node.add_node(merge_nodes[0])
		new_node.add_node(merge_nodes[1])


		node.node_list.remove(merge_nodes[0])
		node.node_list.remove(merge_nodes[1])

	def _insert_opt_node(self, node, add_part, merge_part, merge_nodes, opt_part_list):
		select_part = None

		if merge_part is None or add_part.probability > merge_part.probability:
			self._add_opt_node(node, add_part)
			select_part  = add_part
		else:
			self._merge_opt_node(node, merge_part, merge_nodes)
			select_part  = merge_part

		opt_part_list.remove(select_part)


	def _add_opt_part(self, node, opt_part_list):
		exit = self._node_complete(node)

		while not exit:
			add_part = self._get_part_to_add(node, opt_part_list)
			merge_part, merge_nodes = self._get_parts_to_merge(node, opt_part_list)

			if add_part is None and merge_part is None:
				exit = True
			else:
				self._insert_opt_node(node, add_part, merge_part, merge_nodes, opt_part_list)
				exit = self._node_complete(node)

		for n in node:
			self._add_opt_part(n, opt_part_list)

	def _print_node_info(self, node):
		print(len(node), *node.partition)
		for n in node:
			print('\t', len(n), *n.partition)

		for n in node:
			self._print_node_info(n)

	def _print_nodes(self, node):
		print(node.partition_freq.probability, end='\t')
		node.rec_print_taxa(sep='\t')
		print()

		for n in node:
			self._print_nodes(n)

	def _build_con_tree(self, part_list):
		core_part_list = [part for part in part_list if part.probability > 0.5]
		opt_part_list = [part for part in part_list if part.probability <= 0.5]

		root = self._build_core_tree(core_part_list)
		self._add_opt_part(root, opt_part_list)

		return root
