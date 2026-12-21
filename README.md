# Lithium heterogeneity and migration in layered LiCoO₂

![Schematic charging of LiCoO₂ particles with weak and strong interlayer Li gradients. Blue rows compare the same initial Li content in both models.](assets/li-transport.gif)

**When fast charging leaves lithium unevenly distributed across a cathode, how does that affect the way Li ions move within a single layer?**

Look at the two blue rows above. In both LiCoO₂ models, Li ions initially occupy 89% of the sites in the highlighted layer. What changes is how much lithium sits in the neighboring layers. Under the steeper concentration gradient, the highlighted layer expands. You might expect that extra space to make hopping easier. **Instead, more Li ions stay close to where they started.**

To understand why, we combined first-principles calculations of individual Li hops with molecular dynamics simulations using a machine-learned interatomic potential. At the atomic scale, our results point to strong Li–Li repulsion in a crowded layer. Even as the layer expands, these interactions can hinder hopping. The activation energy for in-plane Li diffusion rises from **477 ± 23 meV** in Neq1 to **639 ± 81 meV** in Neq3.

*The animation illustrates the charging process schematically. Layer labels show initial compositions. Activation energies are reported with one bootstrap standard deviation (Table 1).*

## Explore the simulations

These templates illustrate the workflows behind Figures 1–6 and Table 1. Use the supplied structures or substitute your own. The Python scripts take user-provided calculations and trajectories as inputs.

Start with [the structure registry](systems.csv), [MD settings](02_MLIP_MD/LAMMPS_Template/protocol.csv) and [the file inventory](FILES.csv). Third-party potential files, training data, PAW datasets and raw simulation outputs are excluded.

## Setup

Use a Python 3.12 environment.

```sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
```

For individual steps, run commands from the folder containing the script. Edit parameters near the top or supply the documented arguments. Use separate working copies for different runs because analysis outputs reuse names. For large jobs, read raw files on the compute system and retain compact tables. Keep simulation outputs and private dependencies outside this directory.

## Attribution and scope

The prototype is based on Materials Project mp-22526. The manuscript cites K. Kim et al., *Energy Storage Materials* **73** (2024), 103842 for the potential. Obtain any required access directly from the rights holders. The interface example grants no rights to third-party materials.
