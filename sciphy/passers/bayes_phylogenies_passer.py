import sys
import pandas as pd

from .bayes_passer import load_bayesfile 

def bayes_phylogenies_passer(FName, SampleSize=-1):

	df = load_bayesfile(FName, SampleSize)
	
	return df