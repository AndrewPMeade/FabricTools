import math


def _calc_equal_splits(bl, no):
	return bl * (1.0 / math.pow(2, no-1))


def _equal_splits_node(node):

	no = 1
	es = 0

	while node != None:
		es += _calc_equal_splits(node.branch_length, no)

		no += 1
		node = node.anc

	return es


# not checked
def equal_splits(tree):

	taxa_es = {}

	for node in tree:
		if node.tip == True:
			taxa_es[node.taxa] = _equal_splits_node(node)
	
	return taxa_es


def  inverse_terminal_branch(tree):

	taxe_inv_tb = {}

	for node in tree:
		if node.tip == True:
			taxe_inv_tb[node.taxa] = 1.0 / node.branch_length

	return taxe_inv_tb

def _cacl_nd(node):
	no = -1
	path_len = 0

	while node != None:
		path_len += node.branch_length
		no += 1
		node = node.anc

	return no / path_len

def node_density(tree):

	nd = {}

	for node in tree:
		if node.tip == True:
			nd[node.taxa] = _cacl_nd(node)

	return nd