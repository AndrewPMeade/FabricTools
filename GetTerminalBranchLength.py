import sys
import sciphy
import pandas
import importlib.resources

# pyinstaller --onefile --hidden-import pandas._libs FabricPostProcessor.py

# OS X 
# pyinstaller --onefile --hidden-import pandas._libs --target-architecture x86_64 FabricPostProcessor.py

if len(sys.argv) != 2:
	print(f"{sys.argv[0]} takes a nexus tree file.")
	sys.exit(1)

trees = sciphy.load_nexus(sys.argv[1])

if len(trees) != 1:
	print(f"{sys.argv[0]} should only contain a single tree, {len(trees)} found. ")
	sys.exit(1)

data = []
for node in trees[0]:
	if node.tip == True:
		data.append([node.taxa, node.branch_length])

df = pandas.DataFrame(data, columns=["taxa name", "terminal branch length"])
df.set_index("taxa name", inplace=True)
df.sort_values(by="terminal branch length", inplace=True)
df.to_csv(f"{sys.argv[1]}.csv")