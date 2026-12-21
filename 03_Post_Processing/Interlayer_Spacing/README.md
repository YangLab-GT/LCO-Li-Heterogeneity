# Local oxygen-plane separation

Set DUMP_FILE and run `python spacing.py`. Frames are sampled every 100 saved frames starting at production time zero. The script projects six nearby oxygen neighbors onto the normal to a and b. It requires three neighbors on each side of Li and retains separations between 2 and 4.5 Å. Layer averages use instantaneous fractional heights.

Inspect n_valid_sites in spacing.csv alongside spacing.png. CrystalNN may fall back to elemental radii when oxidation states are absent. Check neighbor assignments and rejection rates. For Figure 5, set MODEL to Neq1, Neq2 or Neq3. The template uses composition-matched bulk reference means in Å from Table S9. Neq2 is the default. The occupied-site spacing difference Δd = d_hetero − d_bulk is positive for expansion and negative for contraction.
