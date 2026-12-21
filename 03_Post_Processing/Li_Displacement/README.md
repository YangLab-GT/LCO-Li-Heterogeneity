# In-plane motion

Run `python displacement.py` with the same unwrapped dump and fixed selection convention used for MSD. Section 4.3.4 compares displacement magnitudes at 800 K over 150 ps. Figure 6a compares the x = 0.889 layers in Neq1 and Neq3 with the matching uniform bulk reference. Figure 6b compares the x = 0.778 layer in Neq3 with its bulk reference.

| Structure | Li IDs in the supplied input | Window (ps) |
|---|---|---|
| Neq1, x = 0.889 | 71–102 | 1000–1150 |
| Neq3, x = 0.889 (default) | 37–68 | 50–200 |
| Neq3, x = 0.778 | 69–96 | 50–200 |

Use the first frame of each interval as the reference. For bulk, select all Li over 150 ps in the corresponding linear diffusive regime. The example computes the in-plane projection and normalizes the sampled bin counts to unity. displacement.csv contains raw and smoothed bin frequencies. The default plot uses Gaussian smoothing with a width of three bins. Increase the range if any samples fall outside it. vectors.png shows the final displacement vectors at their initial xy positions.
