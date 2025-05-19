from .markov_state import MarkovState
from .parameter import ParameterArray

class MSState(MarkovState):
	def __init__(self, StateList):
		super().__init__()
		self.StateList = StateList

		self.init_trates()

	def init_trates(self):
		qlist = [f"q{x}{y}" for x in self.StateList for y in self.StateList if x != y]
		states = [f"{x}" for x in self.StateList]

		self["TransitionRates"] = ParameterArray(qlist)
		self["StateFrequencies"] = ParameterArray(states, InitValue=1.0)
