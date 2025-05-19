import re
import pandas
import numpy 

class GeoNode():
	def __init__(self, line):
		tokes = line.split("\t")
		
		self.name = tokes[0]
		self.length = float(tokes[1])
		self.height = float(tokes[2])
		self.maps = tokes[3]
		self.taxa = frozenset(tokes[4::])

	def __str__(self):
		st = ','.join(map(str, self.taxa))
		return f"{self.name}\t{self.length}\t{self.height}\t{self.maps}\t{st}"

class GeoPasser():

	def __init__(self, file_name):
		self.file_name = file_name

		self.nodes = []

		self.__pass_geo()

		self.__set_nodes()		

	def __pass_geo(self):

		data = []
		with open(self.file_name, "r") as FIn:
			for Line in FIn:
				Line = Line.rstrip()

				if re.match("^Node-[0-9]+\t", Line):
					self.nodes.append(GeoNode(Line))
				
				if re.match("^Itter\t", Line):
					header = Line.split('\t')

				if re.match("^[0-9]+\t", Line):
					data.append(Line.split('\t'))

		self.df = pandas.DataFrame(data=data, columns=header)

		self.df.set_index('Itter', inplace=True)

	def __set_nodes(self):
		for node in self.nodes:
			name = node.name
						
			node.long = self.df[f"{name} - Long"].astype('float').tolist()
			node.lat = self.df[f"{name} - Lat"].astype('float').tolist()
			node.scaled_length = self.df[f"{name} - Branch Length"].astype('float').tolist()

	def get_geo_node(self, taxa_set):
		for node in self.nodes:
			if node.taxa == taxa_set:
				return node
		
		return None
	
	def link_trees(self, trees):

		if type(trees) is not list:
			trees = [trees]

		for tree in trees:
			for node in tree:
				node.geo_node = self.get_geo_node(node.partition)
			