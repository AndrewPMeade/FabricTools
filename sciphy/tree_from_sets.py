import sys
#from .node import Node

def _convert_to_sets(input):
	return [frozenset(s) for s in input]

def _check_sets(root_set, sets):
	for set in sets:
		if root_set & set != set:
			raise Exception("taxa in ", set, " is not present in the root")

def _set_taxa(root_set, sets):
	
	for taxa in root_set:
		tip_set = frozenset([taxa])
		if tip_set not in sets:
			sets.append(tip_set)

def _new_node(set, node_type):

	ret = node_type()
	ret.tip = False
	ret.set = set
	ret.branch_length = 1.0

	if len(set) == 1:
		ret.tip = True
		ret.taxa = next(iter(set))

	return ret

def _place_set(node, set, node_type):

	for n in node:
		intersection = n.set & set

		if intersection == set:
			_place_set(n, set, node_type)
			return

		if len(intersection) != 0:
			raise Exception( set, " is invalid as it contains a partial overlap with another set")
			
	
	n = _new_node(set, node_type)
	node.add_node(n)


def _place_sets(root_set, sets, node_type):

	root = _new_node(root_set, node_type)

	for set in sets:
		_place_set(root, set, node_type)
	
	return root


def tree_from_sets(sets_list, node_type):
	"""Create a root node from a list of sets

	Args:
		sets ([sets]): list of sets
		node_type (Node): Type of node to crate

	Returns:
		node_type: root node

	Example:
	>>> trees = sciphy.load_sets([{"A","B"}, {"C","D"}, {"A","B","C","D"}])

	"""
	sets_list = _convert_to_sets(sets_list)
	
	sets_list = sorted(sets_list, key=lambda s:len(s), reverse=True)
	
	root_set = sets_list.pop(0)

	_check_sets(root_set, sets_list)

	_set_taxa(root_set, sets_list)
	
	root = _place_sets(root_set, sets_list, node_type)

	return root 