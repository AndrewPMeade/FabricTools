import copy
import numpy
import math
import numpy as np
import sys
import warnings

from .model import Model

# -200, it seems to work ok. 
LH_UNDER_FLOW = 1.3839E-87
#LH_UNDER_FLOW = 1.92875E-22

#PRE_TYPE = numpy.longdouble
PRE_TYPE = numpy.double

ERR_LH = -99999999.99

class MarkovModel(Model):
	def __init__(self, Trees):

		super().__init__(Trees)

		self.Symbols = []
		self.NoSites = -1
		self.NoStates = -1
		self.tree = None


	def __set_q_matrix(self, state):
		pass

	def __GetNoSites(self):
		pass

	def set_tip_states(self, Tip):
		pass

	def SetStates(self):
		for Tree in self.trees:
			for Node in Tree:
				if Node.tip == True:
					self.set_tip_states(Node)
	
	def GetNoStates(self):
		pass

	def GetStates(self):
		pass

	def GetNoSites(self):
		pass


	def calc_node_lh(self, node):
		node.part_lh = DataList = [[1] * self.NoStates] * self.NoSites
		node.part_lh = np.array(DataList, dtype=PRE_TYPE)
	
		for n in node:
			v = n.part_lh

			prod = n.p_matrix.dot(numpy.transpose(v))

			node.part_lh = node.part_lh * numpy.transpose(prod)
		
	
	def rescale_node(self, node):

		if numpy.amin(node.part_lh) < LH_UNDER_FLOW:
			self.no_rescale += 1
			node.part_lh = numpy.array(node.part_lh, dtype=PRE_TYPE) / LH_UNDER_FLOW

	def prop_lh(self):

		for node in self.tree.post_order():
			if not node.tip:
				self.calc_node_lh(node)
				self.rescale_node(node)

	def calc_root_lh(self, State):

		Ret = 0

		pi_array = State["StateFrequencies"].to_np()
#		pi_array = np.array([1] * len(State["StateFrequencies"]))

		for i in range(self.NoSites):
			SiteLh = np.sum(self.tree.root.part_lh[i].dot(pi_array)) 
			Ret += math.log(np.real(SiteLh))

		Ret += math.log(LH_UNDER_FLOW) * self.no_rescale
		return Ret

	def likelihood(self, State):

		self.tree = self.trees[State.TreeNo]

		self.set_q_matrix(State)

		self.set_p_matrix(State)
		self.no_rescale = 0

		
		try:
			self.prop_lh()
			lh = self.calc_root_lh(State)
		except Warning as e:
			lh = ERR_LH

#		pi_array = State["StateFrequencies"].to_np()
#		root_lh = 	self.tree.root.part_lh.dot(pi_array)

#		root_lh = 	self.tree.root.part_lh


#		part_lh_sum = np.sum(root_lh) 
#		lh = math.log(part_lh_sum)

		
#		anc_state = self.root.part_lh / part_lh_sum

		return lh

	def set_q_diag(self):
		# assuming the diagonal are all zero
		DiagList = [-np.sum(row) for row in self.q_mat]
		np.fill_diagonal(self.q_mat, DiagList)

	def __set_p_node_matrix(self, branch_length, eigen_vals, eigen_vectors, inv_eigen_vectors):
		eigen_vals =np.exp((eigen_vals) * branch_length)

		p = (eigen_vals * eigen_vectors)
		p = p.dot(inv_eigen_vectors)

		return p
	
	def set_p_matrix(self, MSState):
				
		eigen_vals, eigen_vectors = np.linalg.eig(self.q_mat)
		inv_eigen_vectors = np.linalg.inv(eigen_vectors)

		for node in self.tree:
			node.p_matrix = self.__set_p_node_matrix(node.branch_length, eigen_vals, eigen_vectors, inv_eigen_vectors)

			
