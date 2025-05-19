class geo_style:
	def __init__(self, name, colour, taxa=None):
		self.name = name
		self.colour = colour
		self.taxa = None

		if taxa != None:
			self.taxa = frozenset(taxa)

class geo_to_kml_options:
	def __init__(self, option_file=None):	
		self.draw_distribution = False
		self.draw_tips = True
		self.draw_tree = True

		self.style_list = [geo_style("default", "FFFFFF")]

		if option_file != None:
			self.option_file = option_file
			self.pass_option_file(option_file)
	
	def pass_option_file(self, file_name):
		
		with open(file_name, "r") as file_in:
			for line in file_in:
				line = line.rstrip().split()
				if len(line) > 1:
					
					No = len(self.style_list)
					style = geo_style(f"style-{No}", line[0].upper(), line[1:])
					self.style_list.append(style)

	def get_style(self, taxa_list):
		pass

class geo_line:
	def __init__(self, lat_start, long_start, lat_end, long_end, style_name):
		self.points = [lat_start, long_start, lat_end, long_end]
		self.style_name = style_name

class geo_point:
	def __init__(self, text, lat, long, style_name):
		self.taxa = text
		self.lat = lat
		self.long = long
		self.style_name = style_name

class geo_to_kml:
	def __init__(self, trees, geo_data, geo_opt, out_file):
		pass




