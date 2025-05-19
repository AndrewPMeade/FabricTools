import copy
import sys
import math

import pandas as pandas
import numpy as numpy

from .multistate import MultiState
from .binary_correlation import BinaryIndependent, BinaryDependent



class Sim:
	def __init__(self, trees):
		self.trees = copy.deepcopy(trees)

		self.__init_def()
	
	def __init_def(self):
		self.no_sites = 10
		self.output_ancestral_states = False
	
	def __pass_options(self, **kwargs):

		if "no_sites" in kwargs:
			self.no_sites = int(kwargs["no_sites"])

		if "ancestral_states" in kwargs:
			self.output_ancestral_states = bool(kwargs["ancestral_states"])

	def simulate(self, states, **kwargs):
		self.__pass_options(**kwargs)
		self.tree = self.trees[states.TreeNo]

	def anc_states_to_pd(self, tree, states):
		
		data = []
		for node in tree:
			if self.output_ancestral_states == True or node.tip == True:
				taxa = ' '.join(node.partition)
				data.append([taxa, *node.ancestral_states])

		header = ["Taxa"]
		for site in range(self.no_sites):
			 header.append(f"Site-{site:05}")

		return pandas.DataFrame(data=data, columns=header)
		

class MarkovSim(Sim):
	def __init__(self, trees):
		super().__init__(trees)

	def simulate(self, states, **kwargs):
		super().simulate(states, **kwargs)

		self.NoStates = len(states.StateList)

		self.set_q_matrix(states)
		self.set_p_matrix(states)

		self.__set_anc_states(states, **kwargs)

		self.__prop_up_tree()
			
		self.__states_to_sym(states)

		return self.anc_states_to_pd(self.tree, states)

	def __set_anc_states(self, states, **kwargs):
		state_no_list = list(range(self.NoStates))

		states["StateFrequencies"].normalise()
		state_freq = states["StateFrequencies"].to_list()

		self.ancestral_states = numpy.random.choice(state_no_list, size=self.no_sites, p=state_freq)

	def __rec_prop_up_tree(self, node):
		dec_states = node.anc.ancestral_states
		ancestral_states = []
		
		for i in range(len(dec_states)):
			anc = dec_states[i]
			pvect = node.p_matrix[anc]

			new_state = numpy.random.choice(self.NoStates, size=1, p=pvect)
			ancestral_states.append(new_state[0])

		node.ancestral_states = ancestral_states
		
		for n in node:
			self.__rec_prop_up_tree(n)

	def __prop_up_tree(self):

		root = self.tree.root

		root.ancestral_states = self.ancestral_states
		
		for node in root:
			self.__rec_prop_up_tree(node)

	def __states_to_sym(self, states):

		for node in self.tree:
			node.ancestral_states = [states.StateList[state] for state in node.ancestral_states]

class ContrastSim(Sim):
	def __init__(self, trees):
		super().__init__(trees)

	def simulate(self, states, **kwargs):
		super().simulate(states, **kwargs)
		alpha, sig2 = self.__get_root(states)

		self.tree.root.ancestral_states = alpha

		for node in self.tree.root:
			self.__rec_prop_up_tree(node, sig2)

		return self.anc_states_to_pd(self.tree, states)

	def __get_root(self, states):

		a = states["Alpha"].get_list()
		s = states["Sigma2"].get_list()

		alpha = []
		sigma = []
		while len(alpha) < self.no_sites:
			alpha.extend(a)
			sigma.extend(s)

		sigma = [math.sqrt(s) for s in sigma]

		return alpha[:self.no_sites], sigma[:self.no_sites]
		
	def __rec_prop_up_tree(self, node, sig2):
		
		anc_state = []

		bl = math.sqrt(node.branch_length)

		for alpha, s2 in zip(node.anc.ancestral_states, sig2):
			a = numpy.random.normal(alpha, s2 * bl)

			anc_state.append(a)

		node.ancestral_states = anc_state

		for n in node:
			self.__rec_prop_up_tree(n, sig2)


class MultistateSim(MarkovSim, MultiState):
	pass

class BinaryIndependentSim(MarkovSim, BinaryIndependent):
	pass

class BinaryDependentSim(MarkovSim, BinaryDependent):
	pass


