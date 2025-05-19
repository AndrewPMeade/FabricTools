import re
import sys


def ValidBool(StrBool):
	return StrBool.lower() in ("yes", "true", "t", "1", "no", "false", "f", "0")

def StrToBool(StrBool):
	if StrBool.lower() in ("yes", "true", "t", "1"):
		return True

	if StrBool.lower() in ("no", "false", "f", "0"):
		return False

	raise ValueError(f'Not a valid bool string {StrBool}')


def PassModelLine(Data, PassTokes):
	
	for Toke in PassTokes:
		Match = re.match(Toke[0], Data)
		if Match: 
			return Toke[1], Toke[2](Match[1])

	return None, None

def PassPriors(Data):

	Ret = None
	InPrior = False
	for Line in Data:

		if not re.match(r"^\s+", Line):
			InPrior = False

		if InPrior == True:
			Match = re.match(r"^\s+(.+) - (.+)$", Line)

			if Ret == None:
				Ret = {}
			Ret[Match[1]] = Match[2]

		if re.match(r"^\s+Priors$", Line):
			InPrior = True

	return Ret


def PassTags(Data):

	Ret = None
	InTags = False
	for Line in Data:

		if not re.match(r"^\s+", Line):
			InTags = False

		if InTags == True:

			if Ret == None:
				Ret = {}

			Tokes = Line.split()
			Tag = Tokes[0]
			Taxa = Tokes[2:]

			Ret[Tag] = Taxa

		if re.match(r"^Tags:\s[0-9]+$", Line):
			InTags = True

	return Ret


def PassNodes(Data):

	Ret = None
	InNodes = False
	for Line in Data:

		if not re.match(r"^\s+", Line):
			InNodes = False

		if InNodes == True:

			if Ret == None:
				Ret = []

			Tokes = Line.split()
			Ret.append(Tokes)
			

		if re.match("^Node reconstruction / fossilisation:$", Line):
			InNodes = True

	return Ret


def PassLocalRates(Data):

	Ret = None
	InLocalRate = False
	for Line in Data:

		if not re.match(r"^\s+", Line):
			InLocalRate = False

		if InLocalRate == True:

			if Ret == None:
				Ret = []

			Tokes = Line.split()

			Name = Tokes[0]
			Type = Tokes[1]
			Value = Tokes[2]

			Tags = Tokes[3].split(",")

			Transform = {}
			Transform["Name"] = Name
			Transform["Type"] = Type
			Transform["Value"] = Value
			Transform["Tags"] = Tags

			Ret.append(Transform)
				

		if re.match("^Local Rates:$", Line):
			InLocalRate = True

	return Ret


def PassModels(Data):

	PassTokes = [
	[r"^Model:\s+(.+)", "Model", str],
	[r"^Tree File Name:\s+(.+)", "TreeFN", str],
	[r"^Data File Name:\s+(.+)", "DataFN", str],
	[r"^Log File Name:\s+(.+)", "LogFN", str],
	[r"^Schedule File:\s+(.+)", "ScheduleFN", str],
	[r"^Analsis Type:\s+(.+)", "LogFN", str],
	[r"^Cores:\s+([0-9]+)", "Cores", int],
	[r"^Seed:\s+([0-9]+)", "Seed", int],
	[r"^Character Symbols:\s+(.+)", "Symbols", str],
	[r"^Using a covarion model:\s+(.+)", "Covarion", StrToBool],
	[r"^Normalise Q Matrix:\s+(.+)", "NormaliseQ", StrToBool],
	[r"\s+Trees:\s+([0-9]+)", "NoTrees", int],
	[r"\s+Taxa:\s+([0-9]+)", "NoTaxa", int],
	[r"\s+Sites:\s+([0-9]+)", "NoSites", int],
	[r"\s+States:\s+([0-9]+)", "NoStates", int],
	[r"Iterations:\s+([0-9]+)", "Iterations", int],
	[r"Burn in:\s+([0-9]+)", "Burnin", int],
	[r"Sample Period:\s+([0-9]+)", "Sample", int],
	[r"^Kappa:\s+(.+)", "Kappa", str],
	[r"^Delta:\s+(.+)", "Delta", str],
	[r"^Lambda:\s+(.+)", "Lambda", str],
	[r"^OU:\s+(.+)", "OU", str],
	[r"^Min Trans Taxa No:\s+([0-9]+)", "MinTransTaxaNo", int],
	[r"^RJ Threshold:\s+([-+]?\d*\.?\d+|[-+]?\d+)", "RJThreshold", float],
	[r"^RJ Local Branch:\s+(.+)", "RJLocalBranch", StrToBool],
	[r"^RJ Local Node:\s+(.+)", "RJLocalNode", StrToBool],
	[r"^RJ Local Kappa:\s+(.+)", "RJLocalKappa", StrToBool],
	[r"^RJ Local Lambda:\s+(.+)", "RJLocalLambda", StrToBool],
	[r"^RJ Local Delta:\s+(.+)", "RJLocalDelta", StrToBool],
	[r"^RJ Local OU:\s+(.+)", "RJLocalOU", StrToBool],
	[r"^RJ Local Landscape BL:\s+(.+)", "RJLocalLandscapeBL", StrToBool],
	]

	PassTokes2 = [
	[r"Sample Period:\s+([0-9]+)", "Sample", int],
	]
	
	Ret = {}

	for Line in Data:
		Key, Val = PassModelLine(Line, PassTokes)

		if Key != None:
			Ret[Key] = Val

	Ret["Priors"] = PassPriors(Data)
	Ret["Tags"] = PassTags(Data)
	Ret["Nodes"] = PassNodes(Data)
	Ret["LocalRates"] = PassLocalRates(Data)

	return Ret

def ReadBayesTraitModel(FName):
	
	Data = []
	with open(FName, "r") as FIn:
		for Line in FIn:
			Line = Line.rstrip()

			if re.match(r"^Tree No\s|^Iteration\s", Line) != None:
				return Data

			Data.append(Line)

	return Data


def pass_bayestraits_model(FName):
	
	Data = ReadBayesTraitModel(FName)
	Ret = PassModels(Data)
	return Ret