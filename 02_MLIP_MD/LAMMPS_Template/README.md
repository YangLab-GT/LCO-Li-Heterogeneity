# NVT example · interlayer C2

Use LAMMPS with the n2p2 HDNNP interface and a separately authorized, compatible potential. Check element order (Li, Co, O), cutoff, units and extrapolation behavior with the provider. Supply the external directory through a shell variable. Run in a scratch copy preserving the relative structure path.

```sh
lmp -var potential_dir "${POTENTIAL_DIR:?Set the external potential directory}" -in md.in.template
```

## Simulation protocol · Tables S5–S7

The default input illustrates interlayer Neq2 at 800 K. Use a periodic fixed cell, NVT with a Nosé–Hoover damping time of 0.1 ps, a 1 fs timestep and Gaussian velocities with linear and angular momentum removed. Equilibrate for 10 ps before recording unwrapped coordinates every 0.1 ps. The default production run spans 200 ps. In this template, time zero for transport is the first production frame.

Use separate working directories and ten different seeds per system and temperature. Override the example seed with `-var seed 24680` for another run. Set datafile, Tstart, Tend and nsteps for each row of [protocol.csv](protocol.csv). Both temperatures must equal the target. The table gives per-run settings. Production steps exclude the 10,000 equilibration steps.

For Arrhenius analysis, count distinct production timesteps with one or more extrapolation warnings. Retain only runs with fewer than 200 such steps (SI §2.3). Check each run log before pooling data. The simulation warning limit alone does not perform this screening.

The interlayer fitting windows follow Table S7. Bulk runs use the Neq1 durations at shared temperatures. For intralayer runs use 800, 900 and 1000 K and select the diffusive window for each condition. Empty fields indicate values to choose for that analysis.
