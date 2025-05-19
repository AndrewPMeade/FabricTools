import pandas as pd
from ..utils import checksum_node_dic


def map_fabric_master(tree, merge_file_name):

	checksum_node = checksum_node_dic(tree)

	merge_file = pd.read_csv(merge_file_name, low_memory=False)
	

	for index, row in merge_file.iterrows():
		checksum = row["Md5 Sum"]
		
		node = checksum_node[checksum]

		node.master = row