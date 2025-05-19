import sys
import math
import pandas 

from collections import namedtuple
from .contrasts_states import ContrastState

from ..tree import Tree
from .model import Model

class Contrasts(Model):
	def __init__(self, trees):

		super().__init__(trees);

		self.contrast = namedtuple('contrast', ['data', 'con', 'error', 'var'])

		self.delete_missing_taxa()
		self.NoSites = self.get_no_sites()
		self.__set_tip_data()
		
		self.state = ContrastState(self.NoSites)



	def __set_node_data(self, node):
		node.contrast = self.contrast(data=[float(site) for site in node.data], con=[0]*len(node.data), error=0, var=0)
		
	def __set_tree_tip_data(self, tree):
		[self.__set_node_data(node) for node in tree if node.tip == True]

	def __set_tip_data(self):
		[self.__set_tree_tip_data(tree) for tree in self.trees]

	def fit_all_maximum_likelihood(self):

		self.state["Alpha"].set_fixed(True)
		self.state["Sigma2"].set_fixed(True)

		return super().fit_all_maximum_likelihood()

	def likelihood(self, state):
		super().likelihood(state)

		tree = self.trees[state.TreeNo]
		self.con_list = self.__calculate_contrasts(tree)
		Lh = self.__calculate_contrasts_lh(tree, state, self.con_list)

		state.Lh = Lh
		return Lh
	
	def __calc_contrasts(self, contrasts0, contrasts1, length0, length1):
		
		error = (length0 * length1) / (length0 + length1)
		var = length0 + length1

		data = [0] * self.NoSites
		cont = [0] * self.NoSites

		for index in range(self.NoSites):
			data[index] = ((length0 * contrasts1.data[index]) + (length1 * contrasts0.data[index])) / (length0 + length1)
			cont[index] = contrasts0.data[index] - contrasts1.data[index]

		return self.contrast(data=data, con=cont, error=error, var=var)

	def __calculate_node_contrasts(self, node):
		node0, node1 = node.node_list[:2]
				
		contrast_list = [self.__calc_contrasts(node0.contrast, node1.contrast, node0.branch_length + node0.contrast.error, node1.branch_length + node1.contrast.error)]
		for pnode in node.node_list[2:]:
			contrast_list.append(self.__calc_contrasts(contrast_list[-1], pnode.contrast, contrast_list[-1].error, pnode.branch_length + pnode.contrast.error))

		node.contrast = contrast_list[-1]
		return contrast_list

	def __calculate_contrasts_site_lh(self, tree, contrasts_list, site_no):
		GlobalVar = sum([(con.con[site_no]*con.con[site_no]) / con.var for con in contrasts_list])
		SumLogVar = sum([math.log(con.var) for con in contrasts_list]) +  math.log(tree.root.contrast.error)

		GlobalVarNorm = GlobalVar / (len(contrasts_list) + 1)
		Lh = (len(contrasts_list) + 1) * math.log(math.tau * GlobalVarNorm)
	
		Lh += (SumLogVar + (GlobalVar / GlobalVarNorm)) 
		Lh = Lh * -0.5

		return Lh, tree.root.contrast.data[site_no], GlobalVarNorm


	def __calculate_contrasts_lh(self, tree, state, contrasts_list):

		Lh = []
		Alpha = []
		Sig2 = []

		
		for site_no in range(self.NoSites):
			SiteLh, SiteAlpha, SiteSig2 = self.__calculate_contrasts_site_lh(tree, contrasts_list, site_no)
			
			Lh.append(SiteLh)
			Alpha.append(SiteAlpha)
			Sig2.append(SiteSig2)

		state["Alpha"].set_values(Alpha)
		state["Sigma2"].set_values(Sig2)

		return sum(Lh)
					

	def __calculate_contrasts(self, tree):

		con_list = []
		for node in tree.post_order():
			if node.tip == False:
				con_list.extend(self.__calculate_node_contrasts(node))

		return con_list

	def get_contrasts(self):

		self.likelihood(self.state)
		header = ["error", "var"]
		header.extend([f"contrast-{x:03}" for x in range(self.NoSites)])
		header.extend([f"data-{x:03}" for x in range(self.NoSites)])

		data = []

		tree = self.trees[self.state.TreeNo]

		for con in self.con_list:
			row = [con.error, con.var, *con.con, *con.data]
			data.append(row)
			

		return pandas.DataFrame(data, columns=header)