"""Calculate forward, reverse, and KRA barriers from image energies. Edit the parameters below before running."""

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

INPUT_CSV = "neb_energies.csv"
OUTPUT_TXT = "barriers.txt"
OUTPUT_FIGURE = "neb_profile.png"
# =======================================================

table = pd.read_csv(INPUT_CSV).sort_values("image")
images = table["image"].to_numpy()
energies = table["energy_eV"].to_numpy()

if len(energies) < 3 or not np.isfinite(energies).all():
    raise ValueError("Need three or more finite energies")
if not np.array_equal(images, np.arange(len(images))):
    raise ValueError("Image indices must be contiguous from zero")
if "energy_kind" in table and table["energy_kind"].nunique() != 1:
    raise ValueError("Inconsistent energy definitions")

E_initial = energies[0]
E_final = energies[-1]
E_TS = np.max(energies)
peak_image = np.argmax(energies)

E_forward = E_TS - E_initial
E_backward = E_TS - E_final
E_KRA = E_TS - (E_initial + E_final) / 2

with open(OUTPUT_TXT, "w") as result:
    result.write(f"Highest-energy image: {peak_image:02d}\n")
    result.write(f"Forward barrier: {E_forward:.6f} eV\n")
    result.write(f"Backward barrier: {E_backward:.6f} eV\n")
    result.write(f"KRA barrier: {E_KRA:.6f} eV\n")
    result.write(f"Final - initial energy: {E_final - E_initial:.6f} eV\n")

print(f"Forward barrier = {E_forward * 1000:.2f} meV")
print(f"Backward barrier = {E_backward * 1000:.2f} meV")
print(f"KRA barrier = {E_KRA * 1000:.2f} meV")
if peak_image == 0 or peak_image == len(energies) - 1:
    print("Peak at endpoint: check the path.")

relative_energy_meV = (energies - E_initial) * 1000
plt.plot(images / images[-1], relative_energy_meV, "o-")
plt.xlabel("Normalized migration path")
plt.ylabel("Energy relative to initial state (meV)")
plt.tight_layout()
plt.savefig(OUTPUT_FIGURE, dpi=300)
plt.close()
