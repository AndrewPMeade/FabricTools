"""Code to take a tree string, nexus of phylip and convert it to an interconnected root node. 
	The format is a bit amorphous as nexus / phylip are not well defined. 
	ply.lex performs the lexical analysis. 

Todo:
	A proper gramma should be used, when there is time
	Should probably be converted to a class

	Raises:
		Exception:  if there is a problem with the tree string
"""

import re
import sys
import ply.lex as lex
from .node import Node

# Define the tokens used to construct a tree
tokens = ('comment', 'l_paren', 'r_paren', 'comma', 'semicolon', 'rate', 'length', 'aposname', 'name')
t_comment = r'(\[.+?\])'
t_l_paren = r'\('
t_r_paren = r'\)'
t_comma = ','
t_semicolon = ';'


def t_length(t):
	r':[-+]?(\d+(\.\d*)?|\.\d+)([eE][-+]?\d+)?'

	length_str = t.value.replace(":", "")
	t.value = float(length_str)

	return t


def t_aposname(t):
	r'(\'(\&|\#|\w|\_|\ |\/|\'|-|:|[0-9]|[.])+\')[:,@\[)]'
	
	t.value = t.value[:-1]
	t.type = "name"
	
	return t

def t_name(t):
	r'(\&|\#|\w|\_|\ |\/|-|[0-9]|[.])+[:,@\[)]'

	t.value = t.value[:-1]

	return t


def t_error(t):
	error_str = f'Illegal character {t.value[0]} at pos {t.lexpos}'
	raise Exception(error_str)

def t_rate(t):
	r'@(\d+(\.\d*)?|\.\d+)([eE][-+]?\d+)?'

	rate_str = str(t.value)
	t.value = float(rate_str.replace('@', ''))
	return t




def get_comment_label(node, token_list):
	# If the list of tokens is empty, exit returning None
	if len(token_list) == 0:
		return

	if token_list[0].type == "label":
		token = token_list.pop(0)
		node.label = token.value
		get_comment_label(node, token_list)
		return
		
	if token_list[0].type == "comment":
		token = token_list.pop(0)
		node.comment = token.value
		get_comment_label(node, token_list)
		return


def get_bl(n, token_list):

	# Processes comments
	get_comment_label(n, token_list)

	# Captures & pops off  colon & branch length, making sure that the number follows a colon
	if token_list[0].type == 'length':
		Len = token_list.pop(0)
		n.branch_length = float(Len.value)

	# Processes comments
	get_comment_label(n, token_list)

	# If additional rate information exists, pop it off and capture it
	if token_list[0].type == 'rate':
		rate = token_list.pop(0)
		n.rate = float(rate.value)

	# Processes comments
	get_comment_label(n, token_list)

def get_tip(n, token_list):

	# Processes comments
	get_comment_label(n, token_list)

	# Pops off the first token (taxon name)
	toke = token_list.pop(0)

	# Processes comments
	get_comment_label(n, token_list)

	# Taxon name or number
	n.taxa = toke.value.strip()

	# Process branch length
	if toke.type == 'length':
		n.taxa = int(n.taxa)

	# Establishes that the node is external (a tip)
	n.tip = True

	# Process terminal branch lengths
	get_bl(n, token_list)

def rec_build_tree(node, token_list, n_type):
	# Processes comments
	get_comment_label(node, token_list)

	while True:

		# Pops off the first token
		token_list.pop(0)

		# Creates a new node object
		n_node = n_type()

		# Add to list of descendant nodes
		node.add_node(n_node)

		# Processes comments
		get_comment_label(n_node, token_list)

		# Take first item in list
		toke = token_list[0]

		# Recursively process tokens for each left parenthesis (descendant node) until a tip
		if toke.type == 'l_paren':
			rec_build_tree(n_node, token_list, n_type)
		else:
			get_tip(n_node, token_list)

		if token_list[0].type != 'comma': # A comma indicates another article to process
			break

	get_comment_label(node, token_list)
			
	# Pops off the first token
	token_list.pop(0)

	get_comment_label(node, token_list)

	# Captures internal branch length  (if a number follows a colon)
	get_bl(node, token_list)

	# Processes comments
	get_comment_label(node, token_list)

	return

def build_tree(token_list, n_type):

	root = n_type()
	rec_build_tree(root, token_list, n_type)

	return root

def print_taxa(node):
	'''
	print_taxa prints all nodes within a clade: recursively calls itself until it reaches a tip (an external node).

	Args:
		node ([type]): [description]
	'''

	if node.tip:
		print(node.taxa)
		return

	for n in node.node_list:
		print_taxa(n)

def get_num_tokes(token_list, toke_type):
	return len([toke for toke in token_list if toke.type == toke_type])
	
def check_tree_format(token_list):
	num_l_paren = get_num_tokes(token_list, "l_paren")
	num_r_paren = get_num_tokes(token_list, "r_paren")

	if num_l_paren != num_r_paren:
		error_str = f'Tree format error – tree has {num_l_paren} opening bracket and {num_r_paren} closing bracket'
		raise Exception(error_str)

def convert_node_labels(tree_str):

	'''
	Converts node lables to comments enclosed by brackets

	'''
	
	# Match between the end of a node and a colon
	end_node = r'(?<=\))([^:].*?)(?=:)'
	en_matches = re.findall(end_node, tree_str)

	# If any matches have more than 0 characters, a node label is used
	if len(en_matches) > 0:

		# If the label starts with '[' it is formatted using BEAST comments style
		if not en_matches[0].startswith('['):
			tree_str = re.sub(end_node, r"[\1]", tree_str)

	return tree_str

def set_labels(token_list):

	new_token_list = [token_list[0]]
	for i in range(1,len(token_list)):

		if token_list[i].type == "name" and token_list[i-1].type == "r_paren":
			token_list[i].type = "label"
	
		new_token_list.append(token_list[i])

	return new_token_list

def parse_tree_str(tree_str, n_type):
	"""Takes a tree string and returns a root nodes. 

	Args:
		tree_str (string): string encoding tree in newick / phylip format
		n_type (node type): node type

	Returns:
		root (n_type)	
	"""

	# Convert node labels to comments []
#	tree_str = convert_node_labels(tree_str)

	lexer = lex.lex()
	
	lexer.input(tree_str)

	# Make a list of tokens
	token_list = []
	for token in lexer:
		token_list.append(token)

		if token.type == "name":
			lexer.lexpos = lexer.lexpos - 1

	check_tree_format(token_list)

	token_list = set_labels(token_list)
	
	root = build_tree(token_list, n_type)
	
	return root