import math
import numpy as np 
import sys
import itertools

from .markov import MarkovModel
from .multistate_state import MSState


class MultiState(MarkovModel):

	def __init__(self, Trees):
		super().__init__(Trees)
		self.__StateList = set()

		self.__FindStates()

		self.__StateList = list(self.__StateList)
		self.__StateList.sort()
		self.NoStates = len(self.__StateList)
		self.SetStates()
		self.__GetNoSites()
		

		self.state = MSState(self.__StateList)


	def __GetNoSites(self):
		SiteList = [len(N.data) for N in self.trees[0] if N.tip == True]
		SiteList = list(set(SiteList))

		assert(len(SiteList) == 1)

		self.NoSites = SiteList[0]

	def GetNoStates(self):
		return len(self.__StateList)

	def GetStates(self):
		return self.__StateList

	def GetNoSites(self):
		return self.NoSites

	def __SetTipState(self, Tip):
		pass
	
	def __GetTipState(self, Node):

		for Site in Node.data:
			if str(Site) != "nan":
				for State in str(Site):
					self.__StateList.add(State)			

	def __FindStates(self):
		for Tree in self.trees:
			for Node in Tree:
				if Node.tip == True:
					self.__GetTipState(Node)



	def set_tip_states(self, Tip):
		FullList = []
		for Site in Tip.data:
			if type(Site) == float:
				DataList = [1] * self.NoStates
			else:
				DataList = [0] * self.NoStates

				for Sym in Site:
					Index = self.__StateList.index(Sym)
					DataList[Index] = 1
			FullList.append(DataList)

		Tip.part_lh = np.array(FullList)


	def set_q_matrix(self, state):
	
		parray = state["TransitionRates"].to_np()

		# this is horible, there must be a nice numpy way
		for rindex in range(self.NoStates):
			parray = np.insert(parray,(rindex*self.NoStates)+rindex, 0)
			

		self.q_mat = parray.reshape(self.NoStates, self.NoStates)
	
		pi_array = state["StateFrequencies"].to_np()

		self.q_mat = self.q_mat * pi_array

		self.set_q_diag()


	def get_state_frequencies(self):

		freq = [0] * self.NoStates
		
		tip_data = [tip.data for tip in self.trees[0] if tip.tip == True]
		tip_data = [data for data in itertools.chain.from_iterable(tip_data) if str(data) != "nan"]
		
		for data in tip_data :
			for sym in data:
				index = self.__StateList.index(sym)
				weight = 1.0 / len(data)
				freq[index] += weight

		total = sum(freq)
		return [f / total for f in freq]