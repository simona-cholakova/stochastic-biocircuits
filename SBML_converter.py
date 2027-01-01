import tellurium as te

# Convert SBML to Antimony and saves it under antimonyFileName  

path = "bio-models/SBML/"
modelId = "BIOMD0000000012"
antimonyFileName = "REPRESSILATOR.ant"

antimony = te.sbmlToAntimony(path + modelId + "_url.xml")

with open("bio-models/gates/baseline/" + antimonyFileName, "w", encoding="utf-8") as f:
    f.write(antimony) # type: ignore

print("Conversion successful!")