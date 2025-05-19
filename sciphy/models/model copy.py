import copy
import scipy
import scipy.optimize
import pandas as pd
import sys
import warnings
import sciphy



def lh_fun(param, model, states):

	states.from_est_array(param)
	return -model.likelihood(states)

class Model:
	def __init__(self, trees):
		self.trees = copy.deepcopy(trees)
		
		self.__save_bl()

		warnings.filterwarnings('error')

	def __save_bl(self):
		for tree in self.trees:
			tree.save_branch_lengths()

	def __missing_data(self, node):
		if node.tip == False:
			return False

		for data in node.data:
			if str(data) == "nan":
				return True

		return False

	def get_no_sites(self):
		tree = self.trees[0]
		tip = tree.node_list_preorder[0]
		return len(tip.data)
	
	def likelihood(self, state):
		self.transform_tree(state)
	
	# assuming all trees have the same taxa.
	def delete_missing_taxa(self):
		del_taxa_list = [node.taxa for node in self.trees[0] if self.__missing_data(node) == True]
		sciphy.delete_taxa(self.trees, del_taxa_list)

	def maximum_likelihood(self, state):
		vect = state.to_est_array()
		bounds = state.get_bounds()		


		opt_res = None
		if len(vect) > 0:
			
			opt_res = scipy.optimize.minimize(lh_fun, vect, args=(self, state), bounds=bounds)
						
			state.from_est_array(opt_res.x)

		state.Lh = self.likelihood(state)

		return opt_res 

	def fit_all_maximum_likelihood(self, state):

		header = ["TreeNo", "Lh", *state.get_all_paramters_names()]

		data = []
		for tree_no, tree in enumerate(self.trees):
			state.TreeNo = tree_no

			opt_param = self.maximum_likelihood(state)
			data.append([tree_no, state.Lh, *state.get_all_paramters_values()])

		df = pd.DataFrame(data, columns=header)
		df.set_index("TreeNo",  inplace=True)
		return df 

	def fit_maximum_likelihood(self, state):

		header = ["TreeNo", "Lh", *state.get_all_paramters_names()]
		opt_param = self.maximum_likelihood(state)


		df = pd.DataFrame([[state.TreeNo, state.Lh, *state.get_all_paramters_values()]], columns=header)
		df.set_index("TreeNo",  inplace=True)
		return df 
		
	
	def transform_tree(self, state):

		tree = self.trees[state.TreeNo]
		tree.set_branch_lengths()

		param = state["kappa"]
		if param != None:
			tree.transform_kappa(param.get_value())

		param = state["ou"]
		if param != None:
			tree.transform_ou(param.get_value())

		param = state["delta"]
		if param != None:
			tree.transform_delta(param.get_value())

		param = state["lambda"]
		if param != None:
			tree.transform_lambda(param.get_value())


		# kappa
		# ou
		# delta
		# lambda

