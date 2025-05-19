import copy
import sys
import re
from .utils import get_check_sum

class Node:
	"""The basal class for tree nodes.

	Note:
		__itter__, index, __len__ and next : Relate to the decedent nodes

		__eq__ : Test if two nodes are equal, equality is based on a checksum. Only the partition (set of taxa) which define the current node are considered, the decedent nodes may not be equal. 

    Attributes:
		node_list ([Node]): A list of descendant (tipward) nodes
		branch_length (float): The branch length of the node
		anc (Node): The ancestor (rootward) of the node
		tip (boolean): Ture if the node is a tip, False otherwise
		taxa (str): The name of the taxa, if a tip, None otherwise
		partition (frozenset): A frozen set of the taxa which comprise the node
		dist_to_root (float): The distance to the root to of the tree, in branch length units. 
		height (float): The height of the node, in branch length units. 
		comment (str): The comment attached to the node, None otherwise
		label (str): The label attached to the node, None otherwise
	"""	

	def __init__(self):	
		""" crate a blank node
		"""

		self.node_list = list()
		self.branch_length = 0
		self.anc = None
		self.tip = False
		self.taxa = None
		self.partition = None 
		self.dist_to_root = 0
		self.height = -1
		self.comment = None
		self.label = None

	def __iter__(self):
		""" Iterate over all descendant nodes, order is unspecified
		"""

		return iter(self.node_list)

	def	__getitem__(self, key):
		""" Return a descendant node

		Args:
			key (int): The number of the decedent node  

		Returns:
			node: the specified node
		"""		
		return self.node_list[key]

	def __len__(self):
		""" the number of descendant nodes

		Returns:
			int: the number of descendant nodes
		"""		
		return len(self.node_list)

	def next(self):
		""" the next descendant node
		"""		
		next(self.node_list)

#	def __hash__(self):
		""" a checksum of the taxa which define the node

		Returns:
			str: a checksum of the taxa which define the node
		"""		

#		return get_check_sum(self.partition)

	def __eq__(self, Other):
		""" Test if two nodes are equal, equality is based on a checksum. Only the partition (set of taxa) which define the current node are considered, the decedent nodes may not be equal. 

		Args:
			Other (node): Node for comparison

		Returns:
			boolean: Ture if the nodes are equal, False otherwise
		"""		

		if isinstance(Other, Node):
			return Other.get_check_sum() == self.get_check_sum()
		return False

	def __ne__(self, other):
		""" Test if two nodes are not equal, the inverse of __eq__

		Args:
			other (node): Node to test for inequality

		Returns:
			boolean: True if not equal, False otherwise
		"""		
		return not self.__eq__(other)

	def __str__(self):
		""" Convert the node to a string, in phylip format. 

		Returns:
			str: Node printed in phylip format
		"""
		return self._to_str()

	def _append_branch_length(self, node, list):

		list.append(f":{node.branch_length:8.8f}")

		if node.comment != None:
			list.append(f"{node.comment}")

	def _rec_to_list_of_tokes(self, node, token_list, taxa_id_hash=None):
		if node.tip == True:
			if taxa_id_hash == None:
				token_list.append(node.taxa)
			else:
				token_list.append(str(taxa_id_hash[node.taxa]))
			self._append_branch_length(node, token_list)
			return

		token_list.append("(")
		for n in node:
			self._rec_to_list_of_tokes(n, token_list, taxa_id_hash=taxa_id_hash)
			if n != node[-1]:
				token_list.append(",")
		token_list.append(")")

		if node.anc != None:
			self._append_branch_length(node, token_list)

	def to_tokes_list(self, taxa_id_hash=None):
		token_list = []

		anc = self.anc
		self.anc = None

		self._rec_to_list_of_tokes(self, token_list, taxa_id_hash)

		self.anc = anc

		token_list.append(";")

		return token_list

	def _to_str(self):
		return ''.join(self.to_tokes_list())

	def add_node(self, dec):
		""" Add a decedent node. 

		Args:
			dec (Node): Node to add as decedent 
		"""		

		dec.anc = self
		self.node_list.append(dec)

	def del_node(self, node):
		""" Remove a descendant node

		Args:
			node (Node): node to remove. 
		"""
		node.anc = None
		self.node_list.remove(node)

	def _rec_node_to_tip_list(self, nt_list):
		'''
		rec_node_to_tip_list [summary]

		Args:
			nt_list ([type]): [description]
		'''

		if self.tip:
			nt_list.append(self)

		for n in self:

			n.rec_node_to_tip_list(nt_list)

	def node_to_tip_list(self):
		"""Return a list of the terminal (taxa) nodes which define the node. 

		Returns:
			[Node]: a list of all tip nodes. 
		"""		
		ret = []

		self._rec_node_to_tip_list(ret)

		return ret

	def remove_decedent(self, decedent):
		"""Remove a decedent node from the taxa 

		Args:
			decedent (Node): decedent node to remove. 
		"""		
		self.node_list.remove(decedent)

	def rec_print_taxa(self, sep='\t'):
		"""Print a list of taxa which define the node, recursively. Used for debugging. 

		Args:
			sep (str, optional): A string to separate the taxa, tab by default. 
		"""
		if self.tip:
			print(self.taxa, end=sep)
			return

		for n in self:
			n.rec_print_taxa(sep)

	def net_nodes(self):
		"""Counts net number of nodes (root-to-tip) for a given taxon. Exclude the node it self and the tip

		Returns:
			int: net number of nodes
		"""		
		node_count = -2 # -2 to adjust for tip and root
		while self != None:
			node_count += 1
			self = self.anc

		return node_count


	def get_check_sum(self):
		""" Convert the frozen set of taxa to a checksum using the function get_check_sum, __hash__ require an int, get_check_sum uses a string. 

		The checksum is based on sorting the list of taxa

		Returns:
			str: Implemented by get_check_sum
		"""			
		return get_check_sum(self.partition)


	def set_anc(self):
		""" Recursively set the ancestral node 
		"""
		for n in self:
			n.anc = self
			n.set_anc()


	def set_comment_info(self, part):
		"""Parse node commands for different programs. 

		Args:
			part (Partition): a Partition instance 
		"""
		if self.anc is None:
			self.comment = "[&height_95%%_HPD={%f,%f},rate=1.0,length=0.0,posterior=1.0,height_median={%f},height_range={%f,%f},height=%f]" % \
			(part.length_range_HPD[0],part.length_range_HPD[1], part.height_median, part.height_range[0], part.height_range[1], self.height)
			return

		if self.tip == True:
			self.comment = "[&length_range={%f,%f},height_95%%_HPD={%f,%f},rate_95%%_HPD={%f,%f},length_95%%_HPD={%f,%f},rate=%f,length=%f,rate_median=%f,length_median=%f,height_median=%f,rate_range={%f,%f},height_range={%f,%f},height=%f]" % \
			(
			part.length_range[0], part.length_range[1],
			part.height_range[0], part.height_range[1],
			part.rate_range_HPD[0], part.rate_range_HPD[1],
			part.length_range_HPD[0], part.length_range_HPD[1],
			self.rate, self.branch_length, part.rate_median, part.length_median, part.height_median,
			part.rate_range[0], part.rate_range[1],
			part.height_range[0], part.height_range[1],
			self.height
			)
			return

		if self.tip == False:
			self.comment = "[&length_range={%f,%f},rate_95%%_HPD={%f,%f},length_95%%_HPD={%f,%f},length=%f,posterior=%f,height_median=%f,rate_range={%f,%f},height_range={%f,%f},height_95%%_HPD={%f,%f},rate=%f,rate_median=%f,length_median=%f,height=%f]" % \
			(
			part.length_range[0], part.length_range[1],
			part.rate_range_HPD[0], part.rate_range_HPD[1], 
			part.length_range_HPD[0], part.length_range_HPD[1],
			self.branch_length, part.probability, part.height_median, 
			part.rate_range[0], part.rate_range[1], 
			part.height_range[0], part.height_range[1],
			part.height_range_HPD[0], part.height_range_HPD[1],
			self.rate, 
			part.rate_median, 
			part.length_median, 
			self.height
			)

	def _pass_rate_comment(self):
		if self.comment is None:
			return

		match = re.match(r".+&rate=(\d+(\.\d*)?|\.\d+)([eE][-+]?\d+)?", self.comment)

		if match:
			self.rate = float(match[1])

	def _pass_rbar_comment(self):
		if self.comment is None:
			return

		match = re.match(r".+&rbar=(\d+(\.\d*)?|\.\d+)([eE][-+]?\d+)?", self.comment)

		if match:
			self.rbar = float(match[1])

	def pass_bayesphy_comments(self):
		"""Pass BayesPhylognies comment 
		"""		
		self._pass_rate_comment()
		self._pass_rbar_comment()

	def _add_taxa(self, taxa_name, position_along_branch, branch_length):
		anc = self.anc
		node_type = type(self)

		join_node = node_type()
		taxa = node_type()

		taxa.branch_length = branch_length
		taxa.tip = True
		taxa.taxa = taxa_name

		join_node.add_node(taxa)
		join_node.branch_length = position_along_branch

		self.anc.del_node(self)
		self.branch_length = self.branch_length - position_along_branch
		join_node.add_node(self)

		anc.add_node(join_node)

		return join_node
		

	def _rec_subtree_checksum(self, list):
		list.append(get_check_sum(self.partition))
				
		for n in self:
			n._rec_subtree_checksum(list)

	def subtree_checksum(self):
		"""Calculate a checksum based on the subtree, not just the node
			Can be used to test if two subtrees are equal


		Returns:
			str: checksum
		"""

		list = []

		self._rec_subtree_checksum(list)
				
		return get_check_sum(list)
		
	def subtree_equal(self, node):
		"""Test if two sub trees are equal

		Args:
			node (Node): Node defining the subtree

		Returns:
			boolean: True if two subtrees are equal, False otherwise
		"""		
		if len(self.partition) != len(node.partition):
			return False

		if self.partition != node.partition:
			return False

		return self.subtree_checksum() == node.subtree_checksum()


	def get_no_sub_nodes(self):
		"""Count the number of sub nodes

		Returns:
			int: number of sub nodes
		"""	
		ret = 1

		for n in self:
			ret += n.get_no_sub_nodes()
 
		return ret
		
	def scale(self, scalar):
		"""Scale the branch lengths of the node and all subnodes

		Args:
			scalar (float): scalar value
		"""
		self.branch_length *= scalar

		for n in self:
			n.scale(scalar)

	def _rec_set_taxa_id(self, node, taxa_dic):
		if node.tip == True:
			node.taxa_id = frozenset([taxa_dic[node.taxa]])
			return

		taxa_id = []
		for n in node:
			self._rec_set_taxa_id(n, taxa_dic)
			taxa_id.extend(n.taxa_id)
		
		node.taxa_id = frozenset(taxa_id)


	def set_taxa_id(self):
		"""For each node, set a list of integers (taxa_id) where each integer relates to a taxa ID, ID are assigned in alphabetical order
		"""		

		taxa = list(self.partition)
		taxa.sort()
		taxa_dic = {}

		for index, taxa in enumerate(taxa):
			taxa_dic[taxa] = index

		self._rec_set_taxa_id(self, taxa_dic)
