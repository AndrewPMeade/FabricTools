import copy
import itertools
import math
import re
from selectors import SelectSelector
import sys
from typing import FrozenSet
from itertools import combinations

import numpy as np
import pandas as pd
from collections.abc import Iterable

 # return isinstance(obj, Iterable)

from .utils import get_check_sum, test_list_of_type

class Tree():
	"""Basic Tree class, takes a root node
	   Generally should not be called directly. Use load, create or simulate functions to build a tree

	"""

	def __init__(self, root):
		"""Construct a tree object from a given root node. 

		Args:
			root (Node): A node which represent the root of the tree. 
		"""

		self.root = root
		self._check_input(root)
		self.update_tree_info()

	def __iter__(self):
		"""Iterate over all nodes in the tree, in pre order

		Returns:
			Node: a node in the tree
		"""
		return iter(self.node_list_preorder)

	def	__getitem__(self, key):
		"""Return the most recent common ancestor (MRCA) node in the tree, defined by a given set of taxa

		Args:
			key (string, list of strings, tuple, Integer): Taxa which define the number of interest 

		Returns:
			Node: most recent common ancestor (MRCA)
		"""
		
		if isinstance(key, str) == True:
			return self.get_mrca(frozenset([key]))
		
		if isinstance(key, Iterable) == True:
			return self.get_mrca(frozenset(key))
		
		if test_list_of_type(key, str) == True:
			return self.get_mrca(key)

		return self.node_list_preorder[key]

	def __getslice__(self, i, j): 
		"""Return a slice of nodes in pre order 

		Args:
			i (integer): start position 
			j (integer): end position

		Returns:
			[Node]: list of nodes
		"""		
		return self.node_list_preorder[max(0, i):max(0, j)] 

	def __len__(self):
		"""Returns the number of nodes in the tree 

		Returns:
			integer: nodes in the tree
		"""
		return len(self.node_list_preorder)

	def __eq__(self, value):
		"""Test for equality between two tree instances.
		Trees are equal if all nodes are equal, branch lengths are not used.  

		Args:
			value (Tree): tree to test for equality

		Raises:
			Exception: If value is not of tree type 

		Returns:
			Boolean: True if equal, False otherwise 
		"""
		if isinstance(value, Tree) == False:
			raise Exception("Tree comparisons must be between two tree objects.")

		return self.root.subtree_equal(value.root)


	def __str__(self):
		"""Return a string, the tree in phylip format

		Returns:
			str: phylip representation of the tree
		"""
		return self.to_str()

	def get_check_sum(self):
		"""The checksum of the tree

		Returns:
			str: The checksum of the tree
		"""
		return self.root.subtree_checksum()

	def next(self):
		"""Return the next node in pre order

		Returns:
			Node: the next node in pre order
		"""
		
		next(self.node_list_preorder)

	def post_order(self):
		"""Iterate over the tree in post order

		Returns:
			Node: the next node in post order
		"""
		return iter(self.node_list_postorder)

	def _update_bl_info(self):
		self.set_dist_to_root()
		self.set_height()

	def update_tree_info(self):
		"""Update the tree, including partition information, node height and distance to root
		"""

		# toplogy information 

		# root to Tips
		self.node_list_preorder = []

		# Tips to root
		self.node_list_postorder = []
	
		self._rec_make_node_list_preorder(self.root)
		self._rec_make_node_list_postorder(self.root)

		self._rec_set_partitions(self.root)

		# branch length information
		self._update_bl_info()

	def _rec_make_node_list_preorder(self, node):
		'''
		Update the tree, including partition information, node height, distance to root, pre and post order list nodes. This should be called then the topologies changes.  [summary]

		Args:
			node ([type]): [description]
		'''

		self.node_list_preorder.append(node)

		for n in node.node_list:
			self._rec_make_node_list_preorder(n)

	def _rec_make_node_list_postorder(self, node):
		'''
		rec_make_node_list_postorder [summary]

		Args:
			node ([type]): [description]
		'''

		for n in node.node_list:
			self._rec_make_node_list_postorder(n)

		self.node_list_postorder.append(node)

	def _rec_set_partitions(self, node):
		'''
		rec_set_partitions [summary]

		Args:
			node ([type]): [description]
		'''

		for n in node:
			self._rec_set_partitions(n)

		if node.tip:
			node.partition = frozenset([node.taxa])
			return

		t_id = set()
		for n in node:
			t_id.update(n.partition)

		node.partition = frozenset(t_id)

	def set_partitions(self):
		"""Set the node partitions
		"""
		self._rec_set_partitions(self.root)

	def _get_one_tip_from_set(self, taxa_set):

		for N in self:
			if N.taxa in taxa_set:
				return N
		return None

	def get_mrca(self, taxa_set):
		""" The MRCA function returns all the descendant terminal taxa for the MRCA of the taxa specified.

		Args:
			taxa_set ([str]): A list of taxa which define the MRCA

		Returns:
			Node: the MRCA
		"""
		if type(taxa_set) == list:
			taxa_set = frozenset(taxa_set)
		
		node = self._get_one_tip_from_set(taxa_set)
		while node != None:

			if len(node.partition & taxa_set) == len(taxa_set):
				return node

			node = node.anc

		return None

	def get_node_hash(self):
		"""get a hash of check sum linked to nodes

		Returns:
			{str:Node}: a hash of check sum and nodes
		"""
		ret = {}

		for node in self:
			ret[get_check_sum(node.partition)] = node

		return ret

	def _rec_set_dist_to_root(self, node):
		'''
		rec_set_dist_to_root [summary]

		Args:
			node ([type]): [description]
		'''

		node.dist_to_root = node.anc.dist_to_root + node.branch_length
		for n in node:
			self._rec_set_dist_to_root(n)
			
	def set_dist_to_root(self):
		"""Sets the distance to root for all nodes. 
		"""

		for node in self.root:
			self._rec_set_dist_to_root(node)

	def get_max_dist_to_root(self):
		"""Gets the maximum path length (sum of branches from tip to root) in the tree. Also called tree height.

		Returns:
			float: maximum distenace to root / tree height
		"""
		ret = 0

		for node in self:
			if node.dist_to_root > ret:
				ret = node.dist_to_root
		
		return ret

	def set_height(self):
		"""Set the height for each node
		"""
		max_dist_to_root = self.get_max_dist_to_root()

		for node in self:
			node.height = max_dist_to_root - node.dist_to_root
	
	def get_tree_length(self):
		"""Calculates tree length (sum of branch lengths).

		Returns:
			floast: sum of all branches
		"""
		tree_length = 0.0
		
		for node in self:
			if node != self.root:
				tree_length += node.branch_length
		
		return tree_length

	def get_num_taxa(self):
		"""return the number of taxa in the tree

		Returns:
			int: number of taxa
		"""
		return len(self.get_taxa())

	def _find_valid_root(self):
		node = self.root
		while len(node) == 1:
			node = node.node_list[0]

		self.root = node
		self.root.branch_length = 0
		self.root.rate = 1.0
		
	def _rec_rebuild_tree(self, node):

		if node.tip == True:
			return

		if len(node) == 0:
			anc = node.anc
			anc.remove_decedent(node)
			self._rec_rebuild_tree(anc)
			return

		if len(node) == 1:
			anc = node.anc
			if anc == None:
				return

			dec = list(node)[0]

			dec.branch_length += node.branch_length

			anc.remove_decedent(node)

			anc.add_node(dec)
			
			self._rec_rebuild_tree(anc)
			return

		for n in node:
			self._rec_rebuild_tree(n)


	def _rebuild_tree(self):

		self._rec_rebuild_tree(self.root)

		self._find_valid_root()

		self.update_tree_info()

#		self.node_list = list()
#		self.rec_make_node_list_preorder(self.root)

	
	def delete_taxa(self, taxa_list):
		"""Remove a list of taxa from the tree

		Args:
			taxa_list ([str]): a list of taxa names to remove
		"""

		for n in self:
			if n.taxa in taxa_list:
				n.anc.remove_decedent(n)

		self._rebuild_tree()
		self.update_tree_info()


	def clone(self):
		"""Create a deep copy of the tree

		Returns:
			Tree: a deepcopy of the tree
		"""

		return copy.deepcopy(self)

	def get_taxa(self):
		"""Return a list of all taxa

		Returns:
			[str]: list of all taxa
		"""

		return list(self.root.partition)


	def lineages_at_height(self, height):
		"""return the number of lineages at specified height (distance from the root)

		Args:
			height (float): heigh of interest

		Returns:
			int: number of lineages 
		"""
		ret = 0
		for node in self:
			if height >= node.height and height < node.height + node.branch_length:
				ret += 1

		return ret

	#def lineages_ttime(self, step_size):
	def lineages_threw_time(self, step_size):
		"""Calculates the number of lineages (branches), by the increments provided, starting at the tips and descending to the root.

		Args:
			step_size (int or floast): step_size (int or float): increments at which the tree is sliced, from the tips to the root (height).

		Returns:
			[(height, number of taxa)]: A list of tuples (tree height, number of taxa)
		"""

		ret = []
		height = 0
		while height <= self.root.height:
			lineages = self.lineages_at_height(height)

			ret.append((height, lineages))

			height += step_size

		return ret

	def _rec_set_para_node_list_groups(self, node):
		'''
		rec_set_para_node_list_groups [summary]

		Args:
			node ([type]): [description]
		'''

		for n in node:
			self._rec_set_para_node_list_groups(n)

		if node.tip:
			node.group_id = 0
			return

		node.group_id = max([n.group_id for n in node]) + 1
		
#	def make_para_node_list(self):
#		self._rec_set_para_node_list_groups(self.root)
#		self.para_node_list = [ [] for _ in range(self.root.group_id + 1)] 

#		for node in self:
#			self.para_node_list[node.group_id].append(node)
#			del(node.group_id)

	def vcv_slow(self, format="pandas"):
		'''
		VCV creates a phylogenetic variance-covariance matrix from an input tree

		Args:
			tree (Tree): the tree

		Returns:
			[type]: [description]
		'''
		# Create an empty dataframe
		taxa = list(self.get_taxa())
		taxa.sort()
		
		VCV_df = pd.DataFrame(columns=taxa, index=taxa, data=0)

		for node in self:
			node_taxa = list(node.partition)
			VCV_df.loc[node_taxa, node_taxa] += node.branch_length

		if format == "numpy":
			return VCV_df.columns, np.vstack(VCV_df.to_numpy())

		return VCV_df

	def _rec_sim_BM_data(self, Anc, Sig2, Node):

		sim_data = np.random.normal(scale=Sig2 * math.sqrt(Node.branch_length))
		Node.Change = sim_data
				
		sim_data += Anc

		Node.sim_data = sim_data

		for N in Node:
			self._rec_sim_BM_data(sim_data, Sig2, N)

	def sim_BM_data(self, Sig2, Alpha=0.0):

		Sig2 = math.sqrt(Sig2)

		for N in self.root:
			self._rec_sim_BM_data(Alpha, Sig2, N)

	
	def _turn_node_inside_out(self, node):
		
		anc = node.anc
		
		anc.remove_decedent(node)

		node_list = list(anc)
		for n in node_list:
			node.add_node(n)
			anc.remove_decedent(n)
		
		ret = anc.anc
		node.add_node(anc)
		anc.anc = ret

		return anc

	def root_tree(self, out_group):
		"""Root a tree based on a specified outgroup. 

		Args:
			out_group ([str]): list of taxa which define the outgroup 
		"""
		anc = out_group.anc

		if anc == self.root:
			return

		node_type = type(out_group)

		new_root = node_type()
		in_group = node_type()

		new_root.add_node(out_group)
		new_root.add_node(in_group)

		anc.remove_decedent(out_group)

		node_list = list(anc)
		
		for n in node_list:
			in_group.add_node(n)
			anc.remove_decedent(n)
		
		keep = anc
		while anc != self.root:
			anc = self._turn_node_inside_out(anc)

		in_group.add_node(keep)

		new_root.set_anc()
			
		in_group.branch_length = out_group.branch_length * 0.5
		out_group.branch_length = in_group.branch_length

		self._rec_rebuild_tree(new_root)

		self.root = new_root

		self.update_tree_info()

	def order_nodes(self):
		"""Return a list of nodes sorted into checksum order

		Returns:
			[node]: list of sorted nodes
		"""
		nlist = []
		for node in self:
			nlist.append((node.__hash__(), node))

		nlist = sorted(nlist, key=lambda tup: tup[0])

		return [tup[1] for tup in nlist]

	def save_branch_lengths(self):
		"""save the branches lengths
		"""		
		self.input_bl = [node.branch_length for node in self]

	def set_branch_lengths(self):
		"""set the branch lengths to there saved values
		"""		
		for index, node in enumerate(self):
			node.branch_length = self.input_bl[index]

	def to_str(self, taxa_id_hash=None):
		"""Convert the tree to a strings

		Args:
			taxa_id_hash ({str:int}, optional): taxa names can be mapped to number for nexus format. 

		Returns:
			str: tree in phylip format
		"""		
		return ''.join(self.root.to_tokes_list(taxa_id_hash))

	def scale_node(self, node, scale, scale_self=True):
		"""Scale a node in the tree

		Args:
			node (Node): Node to scale 
			scale (float): Value to scale node by
			scale_self (bool, optional): True to scale specified nodes branch length, False otherwise. Defaults to True.
		"""		
		if scale_self == True:
			node.scale(scale)
		else:
			for n in node:
				n.scale(scale)

		self._update_bl_info()

	def _rec_transform_lambda(self, lam, node, path_len):
		if node.tip == True:
			node.branch_length = node.dist_to_root - path_len
			return

		node.branch_length = node.branch_length * lam
		path_len = node.branch_length  + path_len

		for n in node:
			self._rec_transform_lambda(lam, n, path_len)

	# lambda is a procted word
	def transform_lambda(self, lam, node=None):
		"""Change the branch lengths to by the given lambda value
		By default, lambda is applied to the root, or optional specified node

		Args:
			lam (float): lambda value
			node (Node, optional): Node to apply lambda to. root by default.
		"""
		self.set_dist_to_root()

		if node == None:
			node = self.root

		for n in node:
			self._rec_transform_lambda(lam, n, node.dist_to_root)

		self._update_bl_info()
	
	def _rec_transform_delta(self, delta, node, path_len):

		tlen = node.branch_length + path_len
		
		node.branch_length = math.pow(path_len+node.branch_length, delta) - math.pow(path_len, delta)
				
		for n in node:
			self._rec_transform_delta(delta, n, tlen)

	def transform_delta(self, delta, node=None):
		"""Change the branch lengths to by the given delta value
		By default, delta is applied to the root, or optional specified node

		Args:
			delta (float): delta value
			node (Node, optional): Node to apply delta to. root by default.
		"""
		if node == None:
			node = self.root

		for n in node:
			self._rec_transform_delta(delta, n, 0.0)

		self._update_bl_info()


	def _rec_transform_kappa(self, kappa, node, path_len):

		tlen = math.pow(node.branch_length, kappa) + path_len

		node.branch_length = tlen - path_len
				
		for n in node:
			self._rec_transform_kappa(kappa, n, tlen)

	def transform_kappa(self, kappa, node=None):
		"""Change the branch lengths to by the given kappa value
		By default, kappa is applied to the root, or optional specified node

		Args:
			kappa (float): kappa value
			node (Node, optional): Node to apply kappa to. root by default.
		"""
		if node == None:
			node = self.root

		for n in node:
			self._rec_transform_kappa(kappa, n, 0.0)

		self._update_bl_info()


	def _calc_ou(self, path_len, ou, t):
		
		ret = math.exp(-2.0 * ou * (t - path_len))
		ret *= 1.0 - math.exp(-2.0 * ou * path_len)
		return ret * (1.0 / (2.0 * ou))
	
	def _rec_transform_ou(self, ou, node, max_dist, path_len):

		tlen = node.branch_length + path_len

		node.branch_length = self._calc_ou(path_len + node.branch_length, ou, max_dist) - self._calc_ou(path_len, ou, max_dist)

		for n in node:
			self._rec_transform_ou(ou, n, max_dist, tlen)


	def transform_ou(self, ou, node=None):
		"""Change the branch lengths to by the given OU value
		By default, OU is applied to the root, or optional specified node

		Args:
			OU (float): OU value
			node (Node, optional): Node to apply kappa to. root by default.
		"""
		if ou == 0.0:
			return

		self.set_dist_to_root()
		
		if node == None:
			node = self.root

		max_dist = self.get_max_dist_to_root()

		for n in node:
			self._rec_transform_ou(ou, n, max_dist, 0.0)

		self._update_bl_info()


	def _graft_node_root(self, target, graft, target_attachment_length):

		target.branch_length = target_attachment_length

		new_root = type(target)()
		
		new_root.add_node(target)
		new_root.add_node(graft)
		
		self.root = new_root
	
	def graft_node(self, target, graft, target_attachment_length, graft_attachment_length=None):
		"""Graph a subtree onto the tree

		Args:
			target (Node): the target node in the tree
			graft (Node): the root of the node to graft in 
			target_attachment_length (float): the branch length along the target to graft the node into
			graft_attachment_length (float, optional): the branch length of the graphed in node. Defaults to None.

		Raises:
			Exception: the attachment point cannot be greater then the branch length
		"""
		
		if graft_attachment_length != None:
			graft.branch_length = graft_attachment_length

		if target != self.root:
				
			if target_attachment_length > target.branch_length:
				raise Exception("target attachment length is grater than the target branch length")
		
			anc_node = target.anc

			new_node = type(target)()

			new_node.branch_length = target_attachment_length
			target.branch_length = target.branch_length - target_attachment_length 

			new_node.add_node(target)
			new_node.add_node(graft)

			anc_node.del_node(target)
			anc_node.add_node(new_node)

			target.anc = new_node
		else:
			self._graft_node_root(target, graft, target_attachment_length)

		self.update_tree_info()


	def _rec_test_multiple_same_taxa(self, node, taxa_list):

		if node.tip == True:

			if node.taxa in taxa_list:
				raise TypeError(f"Tree has multiple taxa with the same name, taxa - {node.taxa}.") 

			taxa_list.append(node.taxa)

		for n in node:
			self._rec_test_multiple_same_taxa(n, taxa_list)

	def _test_multiple_same_taxa(self, node):

		taxa_list = []
		self._rec_test_multiple_same_taxa(node, taxa_list)

	
	def _test_unary_node(self, node):

		if node.tip == False and len(node) == 1:
			raise TypeError(f"Tree has and internal node with a single decedent.")

		for n in node:
			self._test_unary_node(n)

	def _check_input(self, root_node):
		self._test_multiple_same_taxa(root_node)
		self._test_unary_node(root_node)

	def rename_taxa(self, name_mapping):
		"""Rename taxa in the tree / list of trees, take a dictionary which maps the current names to the new names. Taxa names which are in the dictionary but not in the tree are ignored. 
	
		Args:
			name_mapping (dic of str: str): mapping between old and new taxa names. 
		
		Returns:
			None
		"""		

		for node in self:
			if node.tip == True and node.taxa in name_mapping.keys():
				node.taxa = name_mapping[node.taxa]

		# a bit of overkill, but cleaner / safer
		self.update_tree_info()