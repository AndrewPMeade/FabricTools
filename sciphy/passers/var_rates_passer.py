#import chunk
import sys
import pandas as pd
import numpy as np

from collections import namedtuple
from ..utils import chunk

def load_taxa_no(file):
	num_taxa_dic = {}

	no_lines = int(file.readline())

	for line in range(no_lines):
		line = file.readline()
		line = line.split()

		num_taxa_dic[int(line[0])] = line[1]

	return num_taxa_dic

def load_taxa_node(file, num_taxa_dic):
	id_node_taxa = {}

	no_lines = int(file.readline())
	for line in range(no_lines):
		line = file.readline()
		line = line.split()
		
		id_node_taxa[int(line[0])] = frozenset([num_taxa_dic[int(no)] for no in line[3:]])

	return id_node_taxa

def init_line(tree):
	for node in tree:
		node.vr_node_val = 1
		node.vr_branch_val = 1
		node.vr_fabric_beta_val = 0

def add_tranform(node, trans_value, trans_type):
	
	if trans_type == 'Node':
		node.vr_node_val = trans_value
		return

	if trans_type == 'Branch':
		node.vr_branch_val = trans_value
		return

	if trans_type == 'LS_Beta':
		node.vr_fabric_beta_val = trans_value
		return

	print(f"unkown transform {trans_type}")
	sys.exit(1)

def post_proc_line(tree):

	for node in tree:
		node.vr_node.append(node.vr_node_val)
		node.vr_branch.append(node.vr_branch_val)
		node.vr_fabric_beta.append(node.vr_fabric_beta_val)
		

def proc_line(tree, line, num_node):

	init_line(tree)

	for p in chunk(line, 4):

		trans_node_id = int(p[0])
		trans_value = float(p[1])
		trans_it = int(p[2])
		trans_type = p[3]
		
		node = num_node[trans_node_id]
		
		add_tranform(node, trans_value, trans_type)
	
	post_proc_line(tree)

def get_num_for_part(part, num_taxa_dic):

	for key, val in num_taxa_dic.items():
		if val == part:
			return key

	meesage = f"Cannot find a matching node in var rates file for {*part, }"

	raise Exception(meesage)

def create_node_num_dic(tree, num_taxa_dic):
	node_num = {}

	for node in tree:
		node_id = get_num_for_part(node.partition, num_taxa_dic)
		node_num[node_id] = node


	return node_num

def init_tree(tree):
	
	for node in tree:
		node.vr_node = []
		node.vr_branch = []
		node.vr_fabric_beta = []

def clean_up_tree(tree):

	for node in tree:
		delattr(node, "vr_node_val")
		delattr(node, "vr_branch_val")
		delattr(node, "vr_fabric_beta_val")


def var_rates_passer(tree, file_name, start_it=-1):

	init_tree(tree)

	data = []
	with open(file_name, "r") as file:
		num_taxa_dic = load_taxa_no(file)
		num_taxa_dic = load_taxa_node(file, num_taxa_dic)

		num_node_dic = create_node_num_dic(tree, num_taxa_dic)

		file.readline()
		for line in file:
			line = line.split()
			data_line = line[:6]
			if int(data_line[0]) > start_it:
				data.append(data_line)
				line = line[7:]
				proc_line(tree, line, num_node_dic)

	clean_up_tree(tree)
	df = pd.DataFrame(data, columns=["itteration", "Lh", "Lh + Prior", "No Parameters", "Alpha", "Sigma^2"])

	df = df.astype({'itteration': np.int64, 'Lh': float, 'Lh + Prior': float, 'No Parameters': int, 'Alpha' : float, "Sigma^2" : float})

	return df

