import numpy as np

coords = []

with open("validation/suramin_crystal.pdb") as f:
    for line in f:
        if line.startswith("HETATM"):
            coords.append([
                float(line[30:38]),
                float(line[38:46]),
                float(line[46:54])
            ])

coords = np.array(coords)

minimum = coords.min(axis=0)
maximum = coords.max(axis=0)

center = (minimum + maximum) / 2
size = maximum - minimum + 10

with open("config.txt", "w") as f:
    for i, axis in enumerate("xyz"):
        f.write(f"center_{axis} = {center[i]:.3f}\n")

    for i, axis in enumerate("xyz"):
        f.write(f"size_{axis} = {size[i]:.3f}\n")
