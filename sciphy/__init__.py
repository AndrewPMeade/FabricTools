'''
sciphy
=====
sciphy is a general purpose library for the statistical analysis and modelling of 
evolved data using phylogenetic trees (phylogenetic comparative methods).

Getting Started: Loading phylogenetic trees & associated data
--------------------------------------------------------------
The following code will load in a tree (or set of trees) and associated data.
Data are load into a Pandas data frame (note that data can be loaded from a variety of formats). 
See usage examples and tutorials in the Jupyter notebooks in /examples.

import sciphy

tree_file = './tree.nex'

data_file = './data.txt'

trees = sciphy.Trees(tree_file, format='nexus')

data = sciphy.Data(trees, data_file).load(delim='\t', head=0, missing=['?', '-', 'NA'], report=True, EDA_report=True)


From the command line, trees and data can be loaded with the following code:

import sciphy

import sys

trees = sciphy.Trees(sys.argv[1], format='nexus')

data = sciphy.Data(trees, sys.argv[2]).load(delim='\t', head=0, missing=['?', '-', 'NA'], report=True, EDA_report=True)


Available subpackages
---------------------
docs: Documentation on the API, usage, etc.

examples: Jupyter notebooks for tutorials.

tests: sciphy testing tools.

'''
import sys

MAX_REC_LIMIT = 5000

from .consensus_tree import ConsensusTree
from .mcc_tree import MCCTree
from .geo_to_kml import geo_to_kml_options
from .geo_to_kml import geo_to_kml
from .mcc_tree import MCCTree
from .data_utils.data import diagnostics, load_data, EDA, extract_tree_data, reconcile, drop_missing_data
from .data_utils.datasets import DataSets
from .utils import get_nodes_in_order, checksum_node_dic, valid_taxa, get_check_sum, get_HPD_interval, get_size
from .simulate_tree import simulate_birth, simulate_birth_con
from .create_trees import create_bifurcating, create_pecternating, create_star, create_random_trees
from .vcv import vcv
from .trees import load_nexus, load_phylip, load_str, load_sets, trees_itter_nodes, get_mrca, root_trees, build_partitions, bind_data, delete_taxa, get_taxa, get_partition, save_nexus, test_trees_consistency, save_phylip, get_overlapping_checksums, rename_taxa
from .node import Node
from .tree import Tree

__all__ = ['Node', 'Tree', 'drop_missing_data', 'reconcile', 'diagnostics', 'EDA', 'extract_tree_data', 'ConsensusTree', 'MCCTree', 'geo_data', 'geo_to_kml_options', 'geo_to_kml', 'DataSets', 'get_nodes_in_order', 'simulate_birth', 'checksum_node_dic', 'get_check_sum', 'get_overlapping_checksums', 'get_HPD_interval', 'get_size', 'rename_taxa']
__all__.extend(['load_data', 'load_nexus', 'load_phylip', 'load_str', 'load_sets', 'trees_itter_nodes', 'get_mrca', 'root_trees', 'build_partitions', 'bind_data', 'delete_taxa', 'get_taxa', 'get_partition', 'save_nexus', 'test_trees_consistency', 'save_phylip', 'valid_taxa'])
__all__.extend(['create_bifurcating', 'create_pecternating', 'create_star', 'create_random_trees'])
__all__.extend(['vcv'])

sys.setrecursionlimit(MAX_REC_LIMIT)
# may need to set resource.setrlimit()