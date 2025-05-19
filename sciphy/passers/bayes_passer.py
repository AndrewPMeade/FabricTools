import pandas as pd
import sys
import re
import math
import numpy as np

HEADER_LINE = "^Iteration\t|^Tree No|^Iterations\t"

def _thin_sample(Data, SampleSize):
	SampleF = int(math.floor(len(Data) / SampleSize))

	Pos = 0

	ReSample = []

	while Pos < len(Data):

		if Pos % SampleF == 0:
			ReSample.append(Data[Pos])

		Pos += 1

	return ReSample[:SampleSize]

def load_bayesfile(FName, SampleSize=-1):

	Data = []
	Started = False
	with open(FName, "r") as FIn:
		for Line in FIn:
			Line = Line.rstrip()
			Line = Line.lstrip()
			Match = re.match(HEADER_LINE, Line)
			
			if Started == True:
				Line = Line.split("\t")
				Data.append(Line)

			if Match:
				Header = np.array(Line.split("\t"))
				Started = True

	if SampleSize != -1:
		Data = _thin_sample(Data, SampleSize)

	#return pd.DataFrame(Data, columns=Header, dtype='float')

	df = pd.DataFrame(Data, columns=Header)
	cols = df.columns

	df.update(df.apply(pd.to_numeric, errors='coerce'))

	return df
