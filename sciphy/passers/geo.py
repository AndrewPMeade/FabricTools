import re

import numpy as np
import pandas as pd
import simplekml

from ..utils import get_check_sum

NODE_PATTERN = r"^Node-[0-9]+\s.+"
HEADER_PATTERN = r"^Itter"

class GeoKMLOptions():

	def __init__(self):
		self.tree_line_colour = "80808080"
		self.line_width = 1

		self.mean_line_colour = "FF000000"
		self.mean_line_width = 5

#		self.node_icon = "http://maps.google.com/mapfiles/kml/shapes/info-i.png" # http://earth.google.com/images/kml-icons/track-directional/track-none.png
		self.node_icon = "http://maps.google.com/mapfiles/kml/shapes/placemark_circle.png" # 
		self.node_scale = 1
		self.node_colour = "FFFF0000"

class GeoNode():

	def __init__(self, line):
		self.pass_line(line)

	def __str__(self):
		out = [self.name, str(self.branch_length)]
		out.extend(sorted(list(self.taxa)))
		return ' '.join(out)

	def __repr__(self):
		return str(self)


	def pass_line(self, line):
		line = line.rstrip().split("\t")

		assert(len(line) > 2)

		self.name = line[0]
		self.branch_length = float(line[1])
		self.taxa = sorted(line[2:])

class GeoPasser():

	def __init__(self, file_name):

		self.file_name = file_name

		self.geo_nodes = []

		self.load_data()
		self.make_node_dic()

	def make_node_dic(self):
		self.node_dic = {}

		for gnode in self.geo_nodes:
			hash = GetCheckSum(gnode.taxa)
			self.node_dic[hash] = gnode

	def load_data_table(self, header, file):

		header = header.rstrip().split("\t")

		data = []
		for line in file:
			line = line.rstrip().split()
			data.append([float(x) for x in line])


		self.data_frame = pd.DataFrame(data, columns=header)
		

	def load_data(self):
		with open(self.file_name, "r") as file:
			for line in file:
				if re.match(NODE_PATTERN, line):
					self.geo_nodes.append(GeoNode(line))

				if re.match(HEADER_PATTERN, line):
					self.load_data_table(line, file)
					return

	def map_to_node(self, node):

		
		gnode = self.node_dic[node.GetCheckSum()]
		name = gnode.name
		node.scaled_branch_length = list(self.data_frame[f"{name} - Branch Length"])

		long = list(self.data_frame[f"{name} - Long"])
		lat = list(self.data_frame[f"{name} - Lat"])

		node.coordinates = list(zip(long, lat))


	def map_to_tree(self, trees):
		assert(len(trees) == 1)

		tree = trees[0]

		tree.itter = list(self.data_frame["Itter"])
		tree.lh = list(self.data_frame["Lh"])
		tree.scale = list(self.data_frame["Scale"])
		
		for node in tree:
			self.map_to_node(node)


	def set_tree_cords(self, tree, no):

		for node in tree:
			node.plot_coordinates = node.coordinates[no]

	def get_node_ave(self, node):
		[long_list, lat_list] = zip(*node.coordinates)

		return (np.average(long_list), np.average(lat_list))

	def set_tree_cords_ave(self, tree):
		for node in tree:
			node.plot_coordinates = self.get_node_ave(node)

	def plot_tree(self, tree, kml, kml_options, line_colour, line_width):

		for node in tree:
			if node != tree.root:
				line = kml.newlinestring(name="", description="", coords=[(node.plot_coordinates[0],node.plot_coordinates[1]), (node.anc.plot_coordinates[0],node.anc.plot_coordinates[1])])
				line.style.linestyle.color = line_colour
				line.style.linestyle.width= line_width 


	def plot_nodes(self, tree, kml, kml_options):
		for node in tree:
			if node.tip == True:

				pnt = kml.newpoint(name=node.taxa, description=node.taxa, coords=[(node.plot_coordinates[0],node.plot_coordinates[1])])  # lon, lat optional height

#				pnt.style.iconstyle.icon.href = kml_options.node_icon
#				pnt.style.iconstyle.scale = kml_options.node_scale
#				pnt.style.iconstyle.color = kml_options.node_colour


	def to_kml(self, kml_file, trees, kml_options):

		self.map_to_tree(trees)

		

		tree = trees[0]

		sample_size = len(tree.root.coordinates)

		kml = simplekml.Kml()

		self.set_tree_cords_ave(tree)
		self.plot_tree(tree, kml, kml_options, kml_options.mean_line_width, kml_options.mean_line_width)

#		for index in range(200):
#			self.set_tree_cords(tree, index)
#			self.plot_tree(tree, kml, kml_options, kml_options.tree_line_colour, kml_options.line_width)

		self.plot_nodes(tree, kml, kml_options)


		#lin = kml.newlinestring(name="Pathway", description="A pathway in Kirstenbosch", coords=[(18.43312,-33.98924), (18.43224,-33.98914), (18.43144,-33.98911), (18.43095,-33.98904)])

		kml.save(kml_file)
