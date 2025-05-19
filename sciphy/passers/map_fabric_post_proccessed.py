import pandas as pd
from ..utils import checksum_node_dic


def map_fabric_post_proccessed(tree, pp_file_name):

	checksum_node = checksum_node_dic(tree)

	pp = pd.read_csv(pp_file_name, low_memory=False, index_col='ID')

	for index, row in pp.iterrows():
		node = checksum_node[row["Md5 Sum"]]
		node.fabric_pp = row