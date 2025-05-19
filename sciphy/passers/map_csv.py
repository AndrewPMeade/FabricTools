import pandas as pd
from ..utils import checksum_node_dic

checksum_header = "Md5 Sum"

def MapFabricMerge(tree, merge_file_name):

	checksum_node = checksum_node_dic(tree)

	merge_file = pd.read_csv(merge_file_name, low_memory=False)
	
	no_runs = int((len(merge_file.columns) - 3 ) / 2)


	for index, row in merge_file.iterrows():
		checksum = row["Md5 Sum"]
		no_beta = row["No Sig Beta"]
		no_sigma = row["No Sig Nodes"]
		
		node = checksum_node[checksum]

		node.prop_sig_beta = no_beta / no_runs
		node.prop_sig_node = no_sigma / no_runs


def map_csv(tree, csv_file_name):

	checksum_node = checksum_node_dic(tree)

	csv_df = pd.read_csv(csv_file_name, low_memory=False)

	if checksum_header not in csv_df.columns:
		raise Exception(f"column {checksum_header} is not in file {csv_file_name}")

	for index, row in csv_df.iterrows():
		node = checksum_node[row[checksum_header]]
		node.csv = row