# Li vacancy structures · Figure 1

The parent contains Li12Co12O24. Table_S1 contains five unrelaxed examples. Removed sites are cumulative and one-based within the pristine Li list.

| x | Li remaining | Removed parent sites |
|---|---:|---|
| 0.833 | 10 | 1, 4 |
| 0.750 | 9 | 1, 4, 7 |
| 0.667 | 8 | 1, 4, 7, 10 |
| 0.583 | 7 | 1, 4, 6, 7, 10 |
| 0.500 | 6 | 1, 4, 6, 7, 10, 11 |

For a fresh search, provide a relaxed parent at ../Relaxation/CONTCAR. Edit TARGET_LI_COUNT and OUTPUT_FOLDER, then run `python generate_li_contents.py`. It ranks candidate orderings by Ewald energy after each single Li removal and records removed sites. Degenerate orderings and changes in site order can change the selected configuration. Check against the table before assigning a path.
