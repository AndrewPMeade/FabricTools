import collections
from .parameter import *

# TransitionRates
class State():
	def __init__(self):
		self.TreeNo = 0
		self.Lh = 0
		self.parameters  = collections.OrderedDict()

	def __setitem__(self, key, value):
		self.add_parameter(key, value)

	def __getitem__(self, key):
		if key in self.parameters:
			return self.parameters[key]

		return None

#	def add_parameters(self, name, parameter):
#		parameter.name = name
#		self.parameters[name] = parameter

	def add_parameter(self, name, parameter):
		
		if parameter == None:
			self.parameters.pop(name, None)
			return

		if type(parameter) == float or type(parameter) == int:
			fparameter = Parameter()
			fparameter.set_value(parameter)
			fparameter.fixed = True
			parameter = fparameter			

	
		parameter.name = name
		self.parameters[name] = parameter


	def get_all_paramters_names(self):
		paramters_names = []

		for key, parameter in self.parameters.items():

			if type(parameter) == Parameter:
				paramters_names.append(parameter.name)

			if type(parameter) == ParameterArray:
				paramters_names.extend(parameter.get_names())

		return paramters_names

	def get_all_paramters_values(self):
		paramters_names = []

		for key, parameter in self.parameters.items():

			if type(parameter) == Parameter:
				paramters_names.append(parameter.get_value())

			if type(parameter) == ParameterArray:
				paramters_names.extend(parameter.get_list())

		return paramters_names

	def __normalise_state_freq(self):
		if "StateFrequencies" in self.parameters.keys():
			if self["StateFrequencies"].no_est() > 0:
				self["StateFrequencies"].normalise()

	def to_est_array(self):
		
		parameters = []

		for key, parameter in self.parameters.items():

			if type(parameter) == Parameter and parameter.estimated() == True:
				parameters.append(parameter.get_value())

			if type(parameter) == ParameterArray:
				parameters.extend(parameter.get_est_list())


		return parameters

	def from_est_array(self, array):

		for key, parameter in self.parameters.items():
			
			if type(parameter) == Parameter and parameter.estimated() == True:
				parameter.set_value(array[0])
				array = array[1:]

			if type(parameter) == ParameterArray and parameter.estimated() == True:
				parameter.set_est_list(array)
				array = array[parameter.no_est():]

		self.__normalise_state_freq()


	def get_bounds(self):
		bounds = []

		for key, parameter in self.parameters.items():
			if type(parameter) == Parameter and parameter.estimated() == True:
				bounds.append(parameter.get_bounds())

			if type(parameter) == ParameterArray:
				bounds.extend(parameter.get_bounds())

		return bounds


