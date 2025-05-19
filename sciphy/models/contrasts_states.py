from .state import State
from .parameter import ParameterArray

class ContrastState(State):
	def __init__(self, no_sites):
		super().__init__()

		self.set_paramters(no_sites)

	def set_paramters(self, no_sites):
		alpha_names = [f"Alpha-{no}" for no in range(no_sites)]
		sigma2_names = [f"Sigma2-{no}" for no in range(no_sites)]

		self["Alpha"] = ParameterArray(alpha_names, bounds=(float('-inf'), float('inf')))
		self["Sigma2"] = ParameterArray(sigma2_names, bounds=(0.0, float('inf')))
