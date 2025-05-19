import sys
from .bayes_passer import load_bayesfile 
from .pass_bayestraits_model import pass_bayestraits_model

def bayestaits_passer(FName,  SampleSize=-1):

	table = load_bayesfile(FName, SampleSize)
	model_info = pass_bayestraits_model(FName)

	return table, model_info