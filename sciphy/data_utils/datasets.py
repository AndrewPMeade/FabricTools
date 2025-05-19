from pathlib import Path
import sciphy

#from .data import Data

class DataSets:
	'''
	 Data class for loading, editing, and testing comparative data.
	'''

	data_folder = Path(__file__).parent.absolute()

	def __init__(self):
		'''
		Initializes the DataSet class.
		'''

		
	@staticmethod
	def load_arthropod_vision():
		'''
		Loads arthropod visual acuity tree and data:
			Tree: Nexus format, 420 arthropod taxa, branch lengths in sub/site
			Data: 282 x 7, comma separated with header
				Columns:
				Species (species; index)
				BL_cm (body length in cm; numeric data)
				VisualAcuity_CPD (visual acuity: how directional information is resolved by an eye in cycles per degree; numeric data)
				Media (environmental media; categorical data)
				Light (light conditions; categorical data)
				Foraging (foraging strategy; categorical data)
				Horizon (presence of a horizon in the environmental light field; categorical data)
			Reference: Feller, Kathryn et al. (2020), Data from: Surf and Turf Vision: Patterns and predictors of visual acuity in 
				compound eye evolution, v2, Dryad, Dataset, https://doi.org/10.5061/dryad.3n5tb2rdr.
			
		Returns:
			tree object: a single tree.
			pandas data frame: 420 rows x 6 columns, indexed by species labels.
		'''

		# Load tree file
		trees = sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'Arthropod_consensus_v3.CompoundEyes.tre')

		# Load data file
		data_file = DataSets.data_folder / 'datasets' / 'Arthropod.CompoundEyes.csv'
		df = sciphy.load_data(data_file, delim=',', head=0, missing=['?', '-', 'NA'])
		
		return trees, df

	@staticmethod
	def load_Aves():
		'''
		Loads the bird tree:
			Tree: Nexus format, 9993 bird species, branch lengths in time
			Reference: W. Jetz, G. H. Thomas, J. B. Joy, K. Hartmann, A. O. Mooers Nature, 491: 444-448. doi:10.1038/nature11631
		
		Returns:
			tree object: a single tree.
		'''
		
		return sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'Birds.tree')

	@staticmethod
	def load_covid_loc():
		'''
		Loads SARS-CoV-2 tree and data.
			Tree: Nexus/BEAST format tree, 282 sampled strains, with comments & a FigTree block, branch lengths in time
			Data: 283 x 3, comma seperated with header
				Columns:
				taxon (strains; index)
				sampleLoc (geographical location where the strain was sampled; categorical data)
				oriLoc (geographical location where the strain originated using host travel information; categorical data)
			Reference: Lemey, Philippe, Samuel L. Hong, Verity Hill, Guy Baele, Chiara Poletto, Vittoria Colizza, Áine O’Toole, et al. 
				“Accommodating Individual Travel History and Unsampled Diversity in Bayesian Phylogeographic Inference of SARS-CoV-2.”
				Nature Communications 11, no. 1 (October 9, 2020): 5110. https://doi.org/10.1038/s41467-020-18877-9.
			
		Returns:
			tree object: a single tree.
			pandas data frame: 282 rows x 2 columns, indexed by taxon labels.
		'''

		# Load tree file
		trees = sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'SC2_282_TravelHistory.MCC.tre')

		# Load data file
		data_file = DataSets.data_folder / 'datasets' / 'SC2_282_TravelHistory.csv'
		df = sciphy.load_data(data_file, delim=',', head=0, missing=['?', '-', 'NA'])

		return trees, df

	@staticmethod
	def load_mammal_mass():
		'''
		Loads Mammalia trees and data.
			Tree: Nexus format tree with polytomies, 5911 mammal species, branch lengths in time
			Data: 2859 x 2, tab delimited without header
				Columns:
				Species (index)
				Body Weight (log kg; numeric data)
			Reference: Upham, Nathan S., Jacob A. Esselstyn, and Walter Jetz. “Inferring the Mammal Tree: Species-Level Sets of 
				Phylogenies for Questions in Ecology, Evolution, and Conservation.” PLOS Biology 17, no. 12 (December 4, 2019): 
				e3000494. https://doi.org/10.1371/journal.pbio.3000494.
		Returns:
			tree object: a single tree.
			pandas data frame: 2859 rows x 1 column, indexed by species labels.
		'''

		# Load tree file
		
		trees = sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'Mammal.nex')

		# Load data file
		data_file = DataSets.data_folder / 'datasets' / 'MammalBM_log10KG_n2859.txt'

		return trees, df

	@staticmethod
	def get_plant_phylip_file():
		return DataSets.data_folder / 'datasets' / 'Plant_GenomeDownSizing_tree.nwk'
	
	@staticmethod
	def load_plant_genome_phys():
		'''
		Loads plant trees and data.
			Tree: Newick format tree with polytomies, 325 flower plant species, branch lengths in time
			Data: 306 x 6, comma seperated with header
				Columns:
					Species (index)
					Family (object/string data)
					Genome (genome size, 1C; numeric data)
					Dv (vein density mm^-1; numeric data)
					lg (guard cell length in um; numeric data)
					Ds (stomatal density in mm^-2; numeric data)
			Reference: Kevin A. Simonin and Adam B. Roddy (2018) Genome downsizing, physiological novelty, and the global dominance of flowering plants. PLOS Biology.
				https://doi.org/10.1371/journal.pbio.2003706.s003

		Returns:
			tree object: a single tree.
			pandas data frame: 305 rows x 5 columns, indexed by taxon labels.
		'''

		# Load tree file
		trees = sciphy.load_phylip(DataSets.data_folder / 'datasets' / 'Plant_GenomeDownSizing_tree.nwk')

		# Load data file
		data_file = DataSets.data_folder / 'datasets' / 'Plant_GenomeDownSizing.Data.csv'
		df = sciphy.load_data(data_file, delim=',', head=0, missing=['?', '-', 'NA'])
		
		return trees, df

	@staticmethod
	def load_primates_eat():
		'''
		Loads primate trees and data.
			Tree: Nexus format tree set (100 posterior trees), 79 primate species (including 8 extinct hominins), branch lengths in time
			Data: 81 x 8, tab delimited with header
				Columns:
				Taxon (index)
				Diet (carnivorous, herbivorous, omnivorous; categorical data)
				Time Feeding (%) (percent of time spent feeding per day; numeric data)
				Feeding (hrs/dy) (numeric data)
				Body Weight (kg) (numeric data)
				EndoCran Vol (cm3) (brain volume in cubic cm; numeric data)
				lm2 length(MD) (mm) (mesiodistal length of second lower molar (averaged among sexes); numeric data)
				lm2 width(BL) (mm) (buccolingual width of second lower molar (averaged among sexes); numeric data)
			Reference: Organ, C. L., Z. Machanda, R. Wrangham, and C. Nunn. (2011). Phylogenetic rate shifts in chewing 
				time during the evolution of Homo. Proceedings of the National Academy of Sciences, USA. 108 (35): 14555-14559.
			
		Returns:
			tree object: a set of 100 trees.
			pandas data frame: 79 rows x 7 columns, indexed by taxon labels.
		'''

		# Load tree file
		trees =  sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'HomininTime.trees')

		# Load data file
		data_file = DataSets.data_folder / 'datasets' / 'HomininFeedingData.txt'
		df = sciphy.load_data(data_file, delim='\t', head=0, missing=['?', '-', 'NA'])

		return trees, df

	@staticmethod
	def load_tetrapod_geo():
		'''
		Loads Paleozoic stem tetrapod tree and data.
			Tree: Newick format (super) tree with polytomies resolved as 0 branch lengths, 70 fossil tetrapod taxa, with node labels, branch lengths in time
			Data: 70 x 3, comma separated without header
				Columns:
				fossil taxon (index)
				paleo-longitude (numeric data)
				paleo-latitude (numeric data)	
			Reference: Gardner, J., K. Surya, and C. L. Organ (2019). Early Tetrapodomorph biogeography: controlling for 
				fossil record bias in macroevolutionary analyses. Comptes Rendus Palevol. 18 (7): 693-908. 
				doi.org/10.1016/j.crpv.2019.10.008.
			
		Returns:
			tree object: a single tree.
			pandas data frame: 70 rows x 2 columns, indexed by taxon labels.
		'''

		# Load tree file
		
		trees =  sciphy.load_phylip(DataSets.data_folder / 'datasets' / 'FossilTetropod_SupertreeLabeledNodes.phy')

		# Load data file
		data_file = DataSets.data_folder / 'datasets' / 'FossilTetropod_longitude.latitude.csv'
		df = sciphy.load_data(data_file, delim=',', head=None, missing=['?', '-', 'NA'])

		return trees, df
	
	@staticmethod
	def load_toy():
		'''
		Loads toy trees and data.
			Tree: Newick format tree, 325 flower plant species, branch lengths in time
			Data: 5 x 4, tab separated without header
				Columns:
					dummy taxa (index)
					toy data1 (numeric data)
					toy data2 (numeric data)
					toy data3 (Categorical data)
			Reference: None

		Returns:
			tree object: a single tree.
			pandas data frame: 5 rows x 3 columns, indexed by taxon labels.
		'''

		# Load tree file
		trees = sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'ToyTree.tre')

		# Load data file
		data_file = DataSets.data_folder / 'datasets' / 'ToyTreeData.tsv'
		df = sciphy.load_data(data_file, delim='\t', head=None, missing=['?', '-', 'NA'])
			
		# columns set to cat because the small size of the data set (less than 10), so convert them back
		df['Char1'] = df['Char1'].astype(float)
		df['Char2'] = df['Char2'].astype(float)

		return trees, df

	@staticmethod
	def load_whale_sonar():
		'''
		Loads whale sonar trees and data.
			Tree: Nexus format tree, 69 extant and extinct whales species, branch lengths in time
			Data: 70 x 7, comma separated with header
				Columns (character numbers refer to column id in matrix):
					Species (index)
					Echolocation, presence/absence
					RostralBasin_65: rostral basin, char 65 (categorical/ordinal data)
					PremaxSacFossa_68, premaxillary sac fossa, char 68 (categorical/ordinal data)
					MaxOverFrontal_76, maxilla over frontal, char 76 (categorical/ordinal data)
					PostMigMax_77, posterior migration of maxilla, char 77 (categorical/ordinal data)
					PostnarialFossa_305, postnarial fossa, char 305 (categorical/ordinal data)
			Reference: Geisler, Jonathan H., Matthew W. Colbert, and James L. Carew. “A New Fossil Species Supports an Early Origin 
				for Toothed Whale Echolocation.” Nature 508, no. 7496 (April 17, 2014): 383–86. https://doi.org/10.1038/nature13086.

		Returns:
			tree object: a set of 100 trees.
			pandas data frame: 69 rows x 6 columns, indexed by taxon labels.
		'''

		# Load tree file
		trees = sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'whales.trees')

		# Load data file
		data_file = DataSets.data_folder / 'datasets' / 'whale_data.txt'
		df = sciphy.load_data(data_file, delim='\t', head=0, missing=['?', '-', 'NA'])

		return trees, df

	@staticmethod
	def load_primates_sample():
		tree_file = DataSets.data_folder / 'datasets' / 'Primates.trees'
		return sciphy.load_nexus(tree_file)

	@staticmethod
	def load_priamtes_meade(self):

		trees = sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'Primates-Meade.trees')
		df = sciphy.load_data(DataSets.data_folder / 'datasets' / 'Primates-Meade1.txt', delim='\t', missing=['?', '-', 'NA'])

		return trees, df

	@staticmethod
	def load_whales_meade():
		trees = sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'whales-Meade.trees')
		df = sciphy.load_data(DataSets.data_folder / 'datasets' / 'whale-Meade.txt', delim='\t', missing=['?', '-', 'NA'])

		return trees, df
	
	@staticmethod
	def load_carnivores_meade():

		trees = sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'Carnivores.trees')
		df = sciphy.load_data(DataSets.data_folder / 'datasets' / 'Carnivores.txt', delim='\t', missing=['?', '-', 'NA'])

		return trees, df

	@staticmethod
	def load_primates():
		trees = sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'Primates.trees')
		df = sciphy.load_data(DataSets.data_folder / 'datasets' / 'Primates.txt', delim='\t', missing=['?', '-', 'NA'])

		return trees, df	
	
	@staticmethod
	def load_whales_rostral_basin():
		trees = sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'whales.trees')
		df = sciphy.load_data(DataSets.data_folder / 'datasets' / 'whale-data-RostralBasin.txt', delim='\t', missing=['?', '-', 'NA'])
		
		return trees, df	

	@staticmethod
	def load_birds():
		trees = sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'BirdLarge.trees')
		df = sciphy.load_data(DataSets.data_folder / 'datasets' / 'BirdLarge.txt', delim='\t', missing=['?', '-', 'NA'])

		return trees, df	

	@staticmethod
	def get_geo_file():
		
		return DataSets.data_folder / 'datasets' / 'Hominins.AncStates.txt'
	#	return DataSets.data_folder / 'datasets' / 'LongLat.txt.AncStates.txt'

	@staticmethod
	def load_artiodactyl_trees():
		return sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'Artiodactyl.trees')


	@staticmethod
	def get_artiodactyl_log_file():
		return DataSets.data_folder / 'datasets' / 'Artiodactyl.txt.Log.txt'

	@staticmethod
	def get_carnivores_fabric_post_processor():
		return DataSets.data_folder / 'datasets' / 'Carnivores-Meade-00.txt.VarRates.txt.csv'
 
	@staticmethod
	def get_carnivores_fabric_post_processor_master():
		return DataSets.data_folder / 'datasets' / 'Carnivores-Meade-master.csv'

	@staticmethod
	def get_geo_anc_states():
		return DataSets.data_folder / 'datasets' / 'Hominins.AncStates.txt'

	@staticmethod
	def load_hominins():
		return sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'Hominins.trees')

	@staticmethod
	def get_marsupials_var_rates_file():
		return DataSets.data_folder / 'datasets' / 'Marsupials-001.txt.VarRates.txt'
		
	@staticmethod
	def get_marsupials_trees():
		return sciphy.load_nexus(DataSets.data_folder / 'datasets' / 'Marsupials.trees')
