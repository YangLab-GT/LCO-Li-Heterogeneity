# Initial groups and mean squared displacement

```sh
python groups.py ../../02_MLIP_MD/Interlayer/x1_x0_916_x0_833_C2/initial.data
python msd.py
```

The first command creates groups.csv. Interlayer membership uses the closest periodic fractional z center at 0, 1/3 or 2/3. Intralayer membership uses pairs of initial b rows after correcting the stacking offset. Keep the selected IDs fixed throughout the run.

For the second command supply dump.lammpstrj. Edit LI_IDS to select all Li in a bulk run, one layer, or one region across layers. IDs 37–69 are the middle layer of the supplied interlayer C2 only. Keep membership fixed. Set T_K and REPLICATE for each run. The script references the first production frame and fits 50–200 ps by default. It writes trajectory_D.csv, msd.csv, diffusivity.txt and msd.png. The 2D Einstein relation gives D = slope/4. Multiply Å²/ps by 1e-4 to obtain cm²/s.
