"""Map initial Li IDs in a restricted triclinic LAMMPS cell to fixed groups."""
import sys
import numpy as np
import pandas as pd
from ase.io import read

atoms = read(sys.argv[1], format="lammps-data", atom_style="atomic",
             Z_of_type={1: 3, 2: 27, 3: 8})
a, b, z = atoms.get_scaled_positions().T
li = atoms.numbers == 3
centers = np.arange(3)/3
dz = (z[:, None]-centers+.5) % 1 - .5
layer = np.abs(dz).argmin(axis=1)
if np.any(np.abs(dz).min(axis=1)[li] > .08):
    raise ValueError("Check the origin and layer centers")
# Each plane has six b rows. Pair rows after subtracting the stacking offset.
row_coordinate = (b - layer/18) * 6
nearest = np.rint(row_coordinate)
if np.max(np.abs(row_coordinate[li]-nearest[li])) >= .45:
    raise ValueError("Ambiguous initial row assignment")
region = (nearest.astype(int) % 6) // 2 + 1
out = pd.DataFrame(dict(id=atoms.arrays["id"], layer=layer+1, region=region, b=b, z=z))
out[li].sort_values("id").to_csv("groups.csv", index=False)
print(out[li].groupby("layer").size())
