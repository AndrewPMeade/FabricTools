import numpy as np
import sys

class Parameter():

	def __init__(self, Name=None, InitValue=1.0, bounds=(1e-05,100)):
		self.name = Name
		self.__value = InitValue
		self.bounds = bounds
		self.fixed = False
		self.linked = None

	def valid(self):
		if self.Value >= self.Range[0] and self.Value < self.Range[1]:
			return False

	def perturb(self):
		pass

	def get_value(self):
		if self.linked == None:
			return self.__value

		return self.__get_linked_paramter(self.linked).__value

	def estimated(self):
		if self.fixed == False and self.linked == None:
			return True
		return False

	def set_value(self, value):
		if self.linked == None:
			self.__value = value
			return
		
		self.linked.__value = value

	def get_bounds(self):
		return self.bounds

	def __get_linked_paramter(self, param):

		if param.linked == None:
			return param

		return self.__get_linked_paramter(param.linked)
	
	def get_linked_paramter(self):
		return self.__get_linked_paramter(self)

	def __get_recursive_chain(self, param, list):

		list.append(param)
		if param.linked == None:
			return

		self.__get_recursive_chain(param.linked, list)

	def __recursive_restrict(self, param):
				
		linked_list = []
		self.__get_recursive_chain(param, linked_list)
		linked_list = [param.name for param in linked_list]

		if self.name not in linked_list:
			return

		linked_list.insert(0, self.name)

		link_str = " -> ".join(linked_list)
				
		raise Exception(f"The restriction creates as circular chain {link_str}")


	def restrict(self, value):
#		if type(value) == float or type(value) == int:
		if isinstance(value, (int, float)) == True:
			self.__value = float(value)
			self.fixed = True
			return

		self.__recursive_restrict(value)

		self.linked = value

	def unrestrict(self):
		value = self.get_value()
		
		self.fixed = False
		self.linked = None

		self.set_value(value)

	def __str__(self):
		if self.linked == None:
			return f"{self.name}={self.get_value()}"
		else:
			param = self.get_linked_paramter()
			return f"{self.name}={param.name}"



class ParameterArray():
	def __init__(self, NameList, name=None, InitValue=1.0, bounds=(1e-05,100)):
		self.name = name
		self.Parameters = [Parameter(Name=Name, InitValue=InitValue, bounds=bounds) for Name in NameList]
	
	def __iter__(self):
		return iter(self.Parameters)

	def __len__(self):
		return len(self.Parameters)

	def __str__(self):
		return ' '.join([str(p) for p in self.Parameters])

	def	__getitem__(self, key):
		if key == float:
			return self.Parameters[key]

		if type(key) == str:
			for paramter in self:
				if paramter.name == key:
					return paramter

		raise Exception(f"cannot find key {key} in ParameterArray")

	def get_names(self):
		return [param.name for param in self.Parameters]

	def to_np(self):
		return np.array(self.to_list())

	def to_list(self):
		return [p.get_value() for p in self]



	def __restrict_paramter(self, paramter_name, value):

		param = self[paramter_name]

		if type(value) == str:
			value = self[value]
		param.restrict(value)


	def restrict(self, paramter_names, value):

		if type(paramter_names) == str:
			paramter_names = [paramter_names]

		if type(value) == str:
			value = self[value]

		for paramter_name in paramter_names:
			self.__restrict_paramter(paramter_name, value)

	def restrict_all(self, value):

		if type(value) == list:
			for paramter_name, val in zip(self.get_names(), value):
				self.__restrict_paramter(paramter_name, val)
			return

		for paramter_name in self.get_names():
			if value != paramter_name:
				self.__restrict_paramter(paramter_name, value)

	def unrestrict(self, paramter_names):
		if type(paramter_names) == str:
			paramter_names = [paramter_names]

		for paramter_name in paramter_names:
			param = self[paramter_name]
			param.unrestrict()	

	def unrestrict_all(self):
		self.unrestrict([param.name for param in self])

	def get_list(self):
		return [param.get_value() for param in self]

	def no_est(self):
		return len(self.get_est_list())

	def get_est_list(self):
		return [param.get_value() for param in self if param.estimated() == True]

	def set_fixed(self, value):
		for param in self:
			param.fixed = value

	def set_values(self, list):
		assert(len(list) == len(self)) 

		for p, value in zip(self, list):
			p.set_value(value)

	def set_est_list(self, list):

		param_list = [param for param in self if param.estimated() == True]
		for param, value in zip(param_list, list):
			param.set_value(value)

	def get_bounds(self):
		return [param.get_bounds() for param in self if param.estimated() == True]

	def __set_param_val(self, plist, set_val):

		if type(set_val) == list:
			for param, val in zip(plist, set_val):
				param.set_value(val)
		else:
			for param in plist:
				param.set_value(set_val)


	def set_est_values(self, set_val):
		
		param_list = [param for param in self if param.estimated() == True]
		self.__set_param_val(param_list, set_val)

		
	# all paramters are unrestricted 
	def normalise(self, total=1.0):

		self.unrestrict_all()
		
		norm_c = sum([P.get_value() for P in self.Parameters]) / total

		for P in self.Parameters:
			P.set_value(P.get_value() / norm_c)


	def estimated(self):
		for P in self.Parameters:
			if P.estimated() == True:
				return True

		return False

