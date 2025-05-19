import pandas as pd
import numpy as np
from scipy import stats
import copy

from ..consensus_tree import ConsensusTree
from ..trees import bind_data, delete_taxa

def load_data(data_file, delim='\t', head=None, missing=['?', '-', 'NA', 'NAN']):
	'''
	Loads the data file into a pandas data frame. Data is expected to be tidy: https://vita.had.co.nz/papers/tidy-data.pdf.

	Args:
		data_file (string): The name of the file containing the character data to be analyzed.
		delim (str, optional): Delimiter between columns of data. Defaults to '\t'.
		head (int, optional): Specifies the number of rows in the header. Defaults to None.
		missing (list, optional): List of symbols that represent missing data values. Defaults to ['?', '-', 'NA', 'NAN'].

	Returns:
		pandas data frame: a pandas data frame containing a comparative data set.
	'''
	
	# Read data file
	df = pd.read_csv(data_file, sep=delim, index_col=0, header=head, na_values=missing)

	# Strips leading and trailing white spaces
	df.index = df.index.str.strip()

	# Set column names & index
	if head == None:
		cols = ['Char' + str(i) for i in list(df.columns)]
		df.columns = cols

	df.index.name='Taxa'

	# Change columns that have fewer than 10 states to categorical
	df.head()
	df = process_types(df)

	return df

def process_types(df):
	'''
	Converts object dtypes and columns with fewer than 10 unique values (states) to categorical data.
	'''
	
	# Select objects to categorical data
	cols_to_proc = list(df.loc[:, df.dtypes == object].columns)
	
	# Select columns with fewer than 10 unique values to cat
	cols_to_proc.extend(list(df.loc[:, df.nunique() < 10].columns))

	# Remove duplicates
	cols_to_proc = list(set(cols_to_proc))

	# Update data frame
	df[cols_to_proc] = df[cols_to_proc].astype('category')

	return df
	
def extract_tree_data(tree):
	'''
	extract data extracted from the tree (e.g. branch lengths and node counts) to a data frame.
	'''

	extracted_data = pd.DataFrame(columns=['Path_len', 'Term_branch_len', 'Net_nodes'])

	for node in tree.node_list_preorder:

		if node.tip:

			#append row to the data frame
			extracted_data.loc[node.taxa] = [node.dist_to_root, node.branch_length, node.net_nodes()]
			
	# Set index name & change data type for nodes
	extracted_data.index.name = 'Taxa'
	extracted_data.Net_nodes = extracted_data.Net_nodes.astype('int')

	return extracted_data

def diagnostics(trees, df):
	'''
	Runs diagnostic routines.

	Returns:
		library of diagnostic results
	'''

	# Get taxon set whether a list or single tree is passed.
	if type(trees) is list:
		taxon_set = trees[0].root.partition
	else:
		taxon_set = trees.root.partition

	# Initialize dictionary
	diag_results = {}

	diag_results = diagnostic_taxa_match(df, taxon_set, diag_results)
	diag_results = diagnostic_duplicates(df, diag_results)

	return diag_results

def diagnostic_taxa_match(df, taxon_set, diag_results):
	'''
	Checks that each taxon occurs in both the tree and the dataframe.
	'''

	# Check for taxon match between dataframe and tree
	df_but_not_tree = set(df.index).difference(taxon_set)
	tree_but_not_df = taxon_set.difference(set(df.index))

	if df_but_not_tree and tree_but_not_df:

		diag_results['Taxa in data frame but not in tree'] = [*df_but_not_tree]
		diag_results['Taxa in tree but not in data frame'] = [*tree_but_not_df]

	elif df_but_not_tree:

		diag_results['Taxa in data frame but not in tree'] = [*df_but_not_tree]
	
	elif tree_but_not_df:

		diag_results['Taxa in tree but not in data frame'] = [*tree_but_not_df]

	return diag_results

def diagnostic_duplicates(df, diag_results):
	'''
	Checks to make sure that taxa do not have duplicate rows of data.
	'''
	duplicate_taxa = df[df.index.duplicated(keep=False)].index

	if not duplicate_taxa.empty:
		diag_results['Duplicate taxa'] = [duplicate_taxa]

	return diag_results

def reconcile(trees, df):
	'''
	Adds and removes taxa from the dataframe so that the taxa in the tree match taxa.
	'''

	diagnostic_dict = diagnostics(trees, df)

	for k, v in diagnostic_dict.items():
		if k == 'Taxa in data frame but not in tree':
			# taxa are removed data frame
			df = df[~df.index.isin(v)]

		elif k == 'Taxa in tree but not in data frame':
			# Taxa are added to data frame
			df = pd.concat([df, pd.DataFrame(index=v)])

		elif k == 'Duplicate taxa':
			# Drop rows with duplicate index, keeping the first entry
			df = df[~df.index.duplicated(keep='first')]
	
	return df

def drop_missing_data(trees, df):
	'''
	Drops taxa that have missing data from tree and data frame.
	'''
	
	# Finds rows with missing data
	taxa_missing_data = list(df[df.isnull()].index.values)

	# Drop rows from data frame
	df = df[df.notna()]

	# Drop taxa from tree with missing data
	delete_taxa(trees, taxa_missing_data)

	return trees, df

def EDA(trees, df):
	'''
	Creates separate EDA reports for numeric (int, float) and categorical data. A consensus tree is used for the EDA if a set of trees is loaded.
	'''

	# If tree set has more than one tree, make a consensus and bind data to it
	if len(trees) > 1:
		con_tree = ConsensusTree(trees, cut_point=0.5)
	else:
		con_tree = trees[0]
	
	# Bind data 
	bind_data(con_tree, df)
	
	EDA_dict = {}

	# Categorical data
	df_cat = df.select_dtypes(include=['category', 'object'])
	if not df_cat.empty:
		EDA_dict = EDA_cat(con_tree, df_cat, EDA_dict)

	# Continuous (numeric) data
	df_con = df.select_dtypes(include=['int64', 'float64'])
	if not df_con.empty:
		EDA_dict = EDA_con(df_con, con_tree, EDA_dict)

	return EDA_dict

def EDA_cat(con_tree, df_cat, EDA_dict):
	'''
	Creates an EDA dictionary for categorical data (on the consensus tree if more than one tree is provided).
	Consistency index (CI)
	Normalized imbalance ratio (freq_max - freq_min) / n
	Phylogenetic imbalance ratio (PIR = CI * NIR; Gardner & Organ, 2021)
	'''

	for col_name, col_data in df_cat.items():
		# Consistency index
		CI = consistency_index(con_tree, df_cat, col_name)
		
		# Normalized imbalance ratio: NIR = (T_max - T_min) / n
		imbalance_ratio = NIR(col_data)

		# Calculate the phylogenetic imbalance ratio (PIR): CI * NIR
		PIR = CI * imbalance_ratio
		
		# Build EDA categorical dictionary
		EDA_dict[col_name] = {'Consistency index':CI, 'normalized imbalance ratio':imbalance_ratio, 'phylogenetic imbalance ratio': PIR}

	return EDA_dict

def consistency_index(tree, df_cat, character):
	'''
	Calculates the consistency index (CI), the minimum number of discrete changes possible regardless of topology, divided by the number required for the tree.
	A CI of 1 indicates that no homoplasy is present. Assumes no missing data.

	Returns:
		int: The consistency index.
	'''

	tree_copy = copy.deepcopy(tree)	
	steps = Fitch_algorithm(tree_copy, df_cat, character)
	min_steps = len(df_cat[character].unique()) - 1
	CI = min_steps / steps

	return CI

def Fitch_algorithm(tree, df_cat, character):
	'''
	The Fitch algorithm descends the tree by postorder tree traversal. It constructs the intersection of the two 
		descendant sets of character states. If this set is empty, it creates the union instead incrementing the step count.
		This algorithm assumes that characters are unordered.

	Returns:
		int: The number of steps (changes) needed to explain the data at the tips using the Fitch algorithm.
	'''

	# returns column index number for character
	char_col = df_cat.columns.get_loc(character)

	# Initialize the number of steps to 0
	steps = 0
	for node in tree.node_list_postorder:
		if not node.tip:

			# Initialize list of descendant character sets
			subnode_sets = []
			for subnode in node:
				if not hasattr(subnode, 'char_set'):

					subnode.char_set = set([subnode.data[char_col]])

				# Creates of list of descendant charater sets
				subnode_sets.append(subnode.char_set)
				
			# The Fitch algorithm
			inter = subnode_sets[0].intersection(subnode_sets[1])
			if inter:
				node.char_set = inter

			else:
				node.char_set = subnode_sets[0].union(subnode_sets[1])
				steps += 1

	return steps

def NIR(col_data):
	'''
	Calculates the normalized imbalance ratio: NIR = (freq_max - freq_min) / n	

	Args:
		col_data (pandas data frame): pandas series.
	
	Returns:
		float: The normalized imbalance ratio.
	
	'''

	freq_max = col_data.value_counts(normalize=True).max()
	freq_min = col_data.value_counts(normalize=True).min()

	NIR = (freq_max - freq_min) / col_data.count()

	return NIR

def EDA_con(df_con, con_tree, EDA_dict):
	'''
	Creates an EDA report for continuous (int, float) data including,
	Summary statistics (non-phylogenetic)
	SW-test (Shapiro-Wilk test) tests the null hypothesis that the data are normally distributed
	Lambda is a the measure of phylogenetic signal in the data (Pagel 1999)
	'''

	# Create summary stats dictionary
	EDA_df = df_con.agg(['mean', 'median', np.std, 'min', 'max', ])

	# Add normality test stats to summary stats data frame
	shapiro = df_con.select_dtypes(
		exclude=['category', 'object']).apply(lambda x: stats.shapiro(x))[1:]
	EDA_df.loc['Shapiro-Wilk test'] = shapiro.values[0]

	# Add outlier test stats to summary stats data frame
	out = df_con.select_dtypes(
		exclude=['category', 'object']).apply(lambda x: outliers(x))
	EDA_df.loc['No outliers(3 std)'] = out

	# Add lambda (phylogenetic signal) stats to summary stats data frame
	lambdas = [np.nan] * df_con.shape[1]
	EDA_df.loc['lambda'] = lambdas

	EDA_dict.update(EDA_df.to_dict())

	return EDA_dict

def outliers(col):
	'''
	Detects potential outliers outside three standard deviations.

	Args:
		col (Pandas column (series): Column of continuous data to bes evaluated.

	Returns:
		int: The number of potential outliers in the column
	'''	

	# Set upper and lower outlier threshold to 3 standard deviations from mean
	data_std = np.std(col)
	data_mean = np.mean(col)
	outlier_threshold = data_std * 3
	outlier_threshold_low  = data_mean - outlier_threshold 
	outlier_threshold_high = data_mean + outlier_threshold

	# Detect number of possible outliers
	ol_l = col[col <= outlier_threshold_low].count()
	ol_h = col[col >= outlier_threshold_high].count()
	ol = ol_l + ol_h

	return int(ol)
