# Transport analysis · Figures 4–6

Use a fixed periodic cell and a production dump with stable atom IDs and columns `id type xu yu zu`. The element order is Li, Co, O. The first production frame defines time zero after 10 ps of equilibration.

1. Use [the protocol](../02_MLIP_MD/LAMMPS_Template/protocol.csv) to choose a temperature and fitting interval. Retain ten independent trajectories with fewer than 200 warning steps each.
2. Select a layer, an in-plane region or all bulk Li. Run [MSD](MSD/README.md) for each trajectory using the same interval across regions at a given condition. Store each trajectory_D.csv in a separate run folder.
3. Fit [activation energies](Arrhenius/README.md) for one population at a time. Compare each layer or region with a bulk control at the corresponding Li content.
4. Compute [relative layer spacing](Interlayer_Spacing/README.md) and [Li displacement distributions](Li_Displacement/README.md).
