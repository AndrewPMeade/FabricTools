import sys
import numpy as np

from .markov import MarkovModel
from .markov_state import DependentState
from .markov_state import IndependentState

class BinaryCorrelation(MarkovModel):

	def __init__(self, Trees):
		super().__init__(Trees)

		self.NoSites = 1
		self.NoStates = 4

		self.__check_data()
		self.SetStates()

	def __get_tip_vect(self, s1, s2):
		
		if s1 == '-' and s2 == '-':
			return [1,1,1,1]
						
		if s1 == '0' and s2 == '0':
			return [1,0,0,0]
		
		if s1 == '0' and s2 == '1':
			return [0,1,0,0]

		if s1 == '1' and s2 == '0':
			return [0,0,1,0]

		if s1 == '1' and s2 == '1':
			return [0,0,0,1]

		if s1 == '0' and s2 == '-':
			return [1,1,0,0]

		if s1 == '1' and s2 == '-':
			return [0,0,1,1]

		if s1 == '-' and s2 == '0':
			return [1,0,1,0]

		if s1 == '-' and s2 == '1':
			return [0,1,0,1]


		raise TypeError(f"unkown tip values {d1} {d2}")

	def set_tip_states(self, Tip):

		tip_data = self.__get_tip_vect(Tip.data[0], Tip.data[1])

		Tip.part_lh = np.array([tip_data])


	def __check_tip_data(self, Node):
		if len(Node.data) != 2:
			raise Exception(f"taxa {Node.taxa} has {len(Node.data)} sites, expecting 2")

		Node.data = [str(int(x)) if str(x) != "nan" else '-' for x in Node.data]
		
		for sym in Node.data:
			if sym not in ["0", "1", "-"]:
				raise Exception(f"taxa {Node.taxa} symbol {sym} is not valid, valid symbols are 0, 1, -")

	def __check_tree_data(self, Tree):
		for Node in Tree:
			if Node.tip == True:
				self.__check_tip_data(Node)
	
	def __check_data(self):
		for tree in self.trees:
			self.__check_tree_data(tree)

	def __set_site_freq(self, site_no):
		ret = [0] * 2
		tree = self.trees[0]
		tips = [node.data for node in tree if node.tip == True]

		for tip in tips:
			if tip[site_no] == '0':
				ret[0] += 1

			if tip[site_no] == '1':
				ret[1] += 1

		sum = ret[0] + ret[1]
		ret[0] = ret[0] / sum
		ret[1] = ret[1] / sum

		return ret



	def __get_state_frequencies_per_site(self):
		freq = [0] * self.NoStates

		s1_freq = self.__set_site_freq(0)
		s2_freq = self.__set_site_freq(1)

		# assuming the staes are in 
		# ["0,0", "0,1", "1,0", "1,1"]
				
		return [s1_freq[0] * s2_freq[0], s1_freq[0] * s2_freq[1], s1_freq[1] * s2_freq[0], s1_freq[1] * s2_freq[1]]


	# ["0,0", "0,1", "1,0", "1,1"]
	def __update_state_freq(self, tip_data, freq):

		if tip_data[0] == '-' or tip_data[1] == '-':
			return

		if tip_data[0] == '0' and tip_data[1] == '0':
			freq[0] += 1.0

		if tip_data[0] == '0' and tip_data[1] == '1':
			freq[1] += 1.0

		if tip_data[0] == '1' and tip_data[1] == '0':
			freq[2] += 1.0

		if tip_data[0] == '1' and tip_data[1] == '1':
			freq[3] += 1.0

	def __get_state_frequencies_joint(self):
		freq = [0] * 4
		tree = self.trees[0]
		tips = [node.data for node in tree if node.tip == True]

		for tip in tips:
			self.__update_state_freq(tip, freq)
		
		total = sum(freq)
		
		return [count / total for count in freq]

	def get_state_frequencies(self):
#		return self.__get_state_frequencies_per_site()
		return self.__get_state_frequencies_joint()

class BinaryIndependent(BinaryCorrelation):
	def __init__(self, Trees):
		super().__init__(Trees)
		self.state = IndependentState()
		

	def set_q_matrix(self, state):
		
		parray = state["TransitionRates"].to_np()

		alpha1 = parray[0]
		beta1 = parray[1]
		alpha2 = parray[2]
		beta2 = parray[3]

		Q = [[0, alpha2, alpha1, 0],
			 [beta2, 0, 0, alpha1],
			 [beta1, 0, 0, alpha2],
			 [0, beta1, beta2, 0]]
			 
		self.q_mat = np.array(Q)

		pi_array = state["StateFrequencies"].to_np()
		self.q_mat = self.q_mat * pi_array

		self.set_q_diag()

class BinaryDependent(BinaryCorrelation):
	def __init__(self, Trees):
		super().__init__(Trees)
		self.state = DependentState()

	def set_q_matrix(self, state):
		
		parray = state["TransitionRates"].to_np()

		q12 = parray[0]
		q13 = parray[1]
		q21 = parray[2]
		q24 = parray[3]
		q31 = parray[4]
		q34 = parray[5]
		q42 = parray[6]
		q43 = parray[7]

		Q = [[0, q12, q13, 0],
			 [q21, 0, 0, q24],
			 [q31, 0, 0, q34],
			 [0, q42, q43, 0]]
			 
		self.q_mat = np.array(Q)

		pi_array = state["StateFrequencies"].to_np()
		self.q_mat = self.q_mat * pi_array

		self.set_q_diag()

