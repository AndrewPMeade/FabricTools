from .state import State
from .parameter import ParameterArray

class MarkovState(State):
	def __init__(self):
		super().__init__()
	
		
class BinaryCorrelationState(MarkovState):
	def __init__(self):
		super().__init__()

		self.StateList = ["0,0", "0,1", "1,0", "1,1"]

		self["StateFrequencies"] = ParameterArray(self.StateList, InitValue=0.25, bounds=(0.001,1.0))
				 


class IndependentState(BinaryCorrelationState):
	def __init__(self):
		super().__init__()

		self.__init_trates()

	def __init_trates(self):
		self["TransitionRates"] = ParameterArray(["alpha1", "beta1", "alpha2", "beta2"])


class DependentState(BinaryCorrelationState):
	def __init__(self):
		super().__init__()

		self.__init_trates()

	def __init_trates(self):
		self["TransitionRates"] = ParameterArray(["q12", "q13", "q21", "q24", "q31", "q34", "q42", "q43"])
