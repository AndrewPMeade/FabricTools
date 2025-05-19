from .node import Node
from .tree import Tree
from .utils import taxa_id_dic
import numpy as np
import itertools

def rec_vcv(node, vcv, taxa_id):

	taxa_id_list = [taxa_id[taxa] for taxa in node.partition]

	for x, y in itertools.product(taxa_id_list, taxa_id_list):
		vcv[x, y] += node.branch_length

	for n in node:
		rec_vcv(n, vcv, taxa_id)


def vcv(tree_node):
	"""Give a tree or node and return variance covariance matrix 

	Args:
		tree_node (Tree or Node): a tree or node

	Returns:
		A 2-dimensional numpy array: variance covariance matrix
	"""
	node = tree_node
	if isinstance(tree_node, Tree) == True:
		node = tree_node.root
	
	taxa_id = taxa_id_dic(node.partition)

	no_taxa = len(node.partition)
	vcv = np.zeros((no_taxa,no_taxa))

	for n in node:
		rec_vcv(n, vcv, taxa_id)

	return vcv
