import math

import numpy as np

from .utils import get_HPD_interval, get_check_sum


class Partition:
	"""Class to collect information about a partition, a partition is an identical set of taxa. 

		Attributes:
			node_list ([Node]): list of nodes with the same set of taxa
			probability (float): Probability of the partition, length of node_list / number of trees
			log_prob (float): natural log of probability
			branch_lengths ([float]): List of branch lengths
			height ([float]): List of node heights
			rates ([float]): List of node rates
			rbar ([float]): List of node rbar
			taxa ({str}): frozenset for taxa names

		Todo:
			the class is a bit of a mess. 
			it needs recoding, a lot of the float lists should be removed. 

		
	"""

	def __init__(self, node):
		"""Crate a new partition, based on the supplied node

		Args:
			node (Node): The node to base the partition on
		"""		
		self.node_list = []
		self.probability = 0
		self.log_prob = 0
		self.branch_lengths = []
		self.heights = []
		self.rates = []
		self.rbar = []
		self.taxa = frozenset(node.partition)
		self.add_node(node)

	def __str__(self):

		f_taxa = "\t".join(self.taxa)
		check_sum = get_check_sum(self.taxa)
		mean = np.mean(self.branch_lengths)
		sd = np.std(self.branch_lengths)


		return f"{self.probability}\t{mean}\t{sd}\t{check_sum}\t{f_taxa}"

	def add_node(self, node):
		"""Add a node to the partition 

		Args:
			node (Node): Node to add
		"""		

		assert self.taxa == node.partition

		self.node_list.append(node)

	def clear_nodes(self):
		""" Reset the node. 

		This is needed to prevent recursive deep copy issues with some versions of python. 
		It seems to be a problem with 3.6.9, I am  not sure what others. 

		"""		
		self.node_list.clear()

	def _sort_convert(self, arr):
		arr.sort()

		return np.array(arr)

	def _get_node_data(self):
 
		self.branch_lengths = self._sort_convert([node.branch_length for node in self.node_list])
		self.heights = self._sort_convert([node.height for node in self.node_list])
#		self.rates = self._sort_convert([node.rate for node in self.node_list])
#		self.rbar = self._sort_convert([node.rbar for node in self.node_list])

	def post_process(self, no_trees):
		"""Post process the partition once all the nodes are added. 

		Args:
			no_trees (int): Number of trees, used as the node probability denominator 
		"""
		self._get_node_data()

		self.probability = len(self.branch_lengths) / no_trees
		self.log_prob = math.log(self.probability)

	def _get_min_max(self, arr):
		return (arr[0], arr[-1])

	def get_extended_stats(self):

		self.length_range = self._get_min_max(self.branch_lengths)
		self.length_range_HPD = get_HPD_interval(self.branch_lengths, 0.9499)
		self.length_median = np.median(self.branch_lengths)

		self.height_range = self._get_min_max(self.heights)
		self.height_range_HPD = get_HPD_interval(self.heights, 0.9499)
		self.height_median = np.median(self.heights)

#		self.rate_range = self._get_min_max(self.rates)
#		self.rate_range_HPD = get_HPD_interval(self.rates, 0.9499)
#		self.rate_median = np.median(self.rates)
