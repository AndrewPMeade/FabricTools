import sys
import math

def _mean_int_nodes(tree):

	total = 0
	for node in tree:
		if node.tip == True:
			total += node.net_nodes() + 1

	return total / len(tree.root.partition)

def var_int_nodes(tree):

	mean = _mean_int_nodes(tree)
	var = 0
	for node in tree:
		if node.tip == True:
			inodes = node.net_nodes() + 1
			var += (inodes - mean)**2

	return var / len(tree.root.partition)

def ic(tree):

	total = 0
	for node in tree:
		if node.tip == False:
			assert(len(node) == 2)
			total += math.fabs(len(node[0].partition) - len(node[1].partition))

	no_taxa = len(tree.root.partition)
	temp = 2.0 / ((no_taxa - 1) * (no_taxa - 2))

	return temp * total

def _tip_to_dic(tree):
	node_dic = {}
	for node in tree:
		if node.tip == True:
			node_dic[node.taxa] = node

	return node_dic

def _get_node_diff(node, taxa):

	no_nodes = 0
	while taxa != node:
		no_nodes += 1
		taxa = taxa.anc

	return no_nodes

def _find_max_tip_to_node(node, node_dic):
	 return max([_get_node_diff(node, node_dic[taxa]) for taxa in node.partition])

def b1(tree):

	node_dic = _tip_to_dic(tree)
	total = 0
	for node in tree:
		if node.anc != None and node.tip == False:
			total += 1.0 / _find_max_tip_to_node(node, node_dic)

	return total

def b2(tree):

	total = 0
	for node in tree:
		if node.tip == True:
			temp = node.net_nodes() + 1
			total += temp / 2**temp

	return total