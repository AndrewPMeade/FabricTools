import re
import sys
import warnings
from .node import Node

from .pass_phy_string import parse_tree_str


class PassNexus:
	"""A basic passer for nexus files
	It should not be called directly, see load_nexus

	Attributes:
		taxa_look_up (doc of int : str) : a dictionary which links taxa numbers to taxa names
		root_list [Node]: a list of root nodes

	Raises:
		Exception: _description_
	"""	


	def __init__(self, tree_file, node_type=Node):
		"""A basic passer for nexus files

		Args:
			tree_file (str): _description_
			node_type (Node_type optional): The type of node to construct the tree from. Defaults to Node.
		"""		
		self.taxa_loop_up = {}
		self.root_list = []
		self._pass_file(tree_file, node_type)

	def _add_taxa(self, taxa_match):
		num = int(taxa_match.group(1))
		taxa = taxa_match.group(2)

		taxa = taxa.replace(",", "")
		taxa = taxa.replace(";", "")

		if '(' in taxa or ')' in taxa:
			warnings.warn(f"Taxa {taxa} has round brackets, they are replaced with _")

		taxa = taxa.replace("(", "_")
		taxa = taxa.replace(")", "_")

		self.taxa_loop_up[num] = taxa

	def _add_tree(self, trees_str, n_type):
		root = parse_tree_str(trees_str, n_type)
		self.root_list.append(root)

	def _get_nexus_tree_str(self, tree_str):
		tree_re = re.compile(r"(\(.+;)")

		tree_match = re.search(tree_re , tree_str)

		if not tree_match:
			raise Exception("cannot find valid tree in %s" % tree_str) 

		return tree_match[0]

	def _pass_taxa_line(self, line):

		line = line.rstrip()
		line = re.sub(r"\[.+?\]", '', line)

		taxa_re = re.compile(r"\s*(-?[0-9]+)\s+(.+)")

		return taxa_re.match(line)
		
	def _pass_file(self, tree_file, n_type):

		start = False

		begin_trees_re = re.compile(r"\s*begin\s+trees", re.IGNORECASE)
		end_trees_re = re.compile(r"\s*(end|endblock)", re.IGNORECASE)
#		taxa_re = re.compile(r"\s*(-?[0-9]+)\s+(.+)")
#		taxa_re = re.compile(r"\s*(\[.+\])*\s*(-?[0-9]+)\s+(.+)")
		tree_re = re.compile(r"^\s*((u|r)*(tree))\s+", re.IGNORECASE)

		with open(tree_file, "r") as file_in:

			for line in file_in:

				line = line.rstrip()

				begin_match = begin_trees_re.match(line)
				if begin_match:
					start = True

				end_match = end_trees_re.match(line)
				if end_match:
					start = False

				if start:
					taxa_match = self._pass_taxa_line(line); 
					if taxa_match:
						self._add_taxa(taxa_match)

					tree_match = tree_re.match(line)

					if tree_match:
						tree_str = self._get_nexus_tree_str(line)
						self._add_tree(tree_str, n_type)
