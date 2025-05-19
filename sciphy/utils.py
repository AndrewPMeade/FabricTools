import hashlib
import sys
import numpy as np

def get_size(obj, seen=None):
	"""Get the memory size of an object, in bytes

	Taken from: https://goshippo.com/blog/measure-real-size-any-python-object/


	Args:
		obj (any): object to find the size of
		seen (None): internal used for storage. Defaults to None.
	"""

	size = sys.getsizeof(obj)
	if seen is None:
		seen = set()
	obj_id = id(obj)
	if obj_id in seen:
		return 0
	# Important mark as seen *before* entering recursion to gracefully handle
	# self-referential objects
	seen.add(obj_id)
	if isinstance(obj, dict):
		size += sum([get_size(v, seen) for v in obj.values()])
		size += sum([get_size(k, seen) for k in obj.keys()])
	elif hasattr(obj, '__dict__'):
		size += get_size(obj.__dict__, seen)
	elif hasattr(obj, '__iter__') and not isinstance(obj, (str, bytes, bytearray)):
		size += sum([get_size(i, seen) for i in obj])

def get_HPD_interval(x, cred_mass):
	"""Calculate the Higher Probability Density (HPD) 

		taken from Doing_bayesian_data_analysis
		https://github.com/aloctavodia/Doing_bayesian_data_analysis/blob/master/hpd.py

	Args:
		x ([float]]): List of data
		cred_mass (float): Credible mass between 0 - 1 

	Returns:
		(float, float): HPD Minimum, HPD Maximum
	"""

	x.sort()
	n = len(x)

	if n == 0:
		return 0,0
		
	interval_idx_inc = int(np.floor(cred_mass*n))
	n_intervals = n - interval_idx_inc

	interval_width = x[interval_idx_inc:] - x[:n_intervals]

	if len(interval_width) == 0:
		return x[0], x[-1]

	min_idx = np.argmin(interval_width)
	hdi_min = x[min_idx]
	hdi_max = x[min_idx+interval_idx_inc]
	return hdi_min, hdi_max

def chunk(data_list, size):
	"""take successive chunks from an iterable object

	Args:
		data_list (iterable object): data to take chunks of
		size (int): chunk size

	Yields:
		list: chunk of the object
	"""	

	while data_list:
		yield data_list[:size]
		data_list = data_list[size:]


def get_check_sum(Partition):
	"""Get the chuck sum form a list of taxa

	Args:
		Partition ([str]): a list of taxa

	Returns:
		str: checksum of the partition
	"""

	TaxaList = list(Partition)
	TaxaList.sort()
				
	node_hash = hashlib.md5()
#	node_hash = hashlib.blake2b()

	for Taxa in TaxaList:
		node_hash.update(Taxa.encode('utf-8'))
	
	return node_hash.hexdigest()

# takes a number of tree and turns nodes which are the same. 
def get_nodes_in_order(*tlist):
	"""Takes a number of trees and yields a list of all nodes in common 

	Yields:
		[Node]: a list of nodes, where all trees have the same node
	"""

	
	hash_list = [tree.get_node_hash() for tree in tlist]
	key_set = [frozenset(hash.keys()) for hash in hash_list]

	
	intersection = key_set[0].intersection(*key_set[1:])

	for check_sum in intersection:
		yield [node_hash[check_sum] for node_hash in hash_list]


def test_list_of_type(llist, ttype):
	"""Take a list and returns True if all items are of the specified type. 

	Args:
		llist ([obj]): list of objects
		ttype (type): type to test for

	Returns:
		Boolean: True if all objects are the same type, False otherwise
	"""	

	if isinstance(llist, list) == True:
		return all(isinstance(item, ttype) for item in llist)

	return False

def checksum_node_dic(tree):
	"""From a tree create a dictionary of nodes : checksum

	Args:
		tree (Tree): a tree

	Returns:
		{Node : str}: a dictionary of nodes : checksum
	"""	

	checksum_node = {}

	for node in tree:
		checksum_node[node.get_check_sum()] = node
	
	return checksum_node

# create a list of valid taxa, from an itterative object. 
def valid_taxa(tree, taxa):
	"""given a tree and list of taxa, return a list of taxa which are present in the tree

	Args:
		tree (Tree): A tree
		taxa ([str]): A list of taxa names

	Returns:
		[str]: a list of taxa which are found in the tree
	"""	
	return list(tree.root.partition & set(taxa))


def taxa_id_dic(taxa_list):
	"""Take a list of taxa names and return a dictionary of taxa name : index in the list

	Args:
		taxa_list ([str]): a list of taxa names

	Returns:
		{str : int}: A dictionary of taxa names : index in the list
	"""
	taxa = list(taxa_list)
	taxa.sort()

	taxa_id = {}
	for index, t in enumerate(taxa):
		taxa_id[t] = index

	return taxa_id