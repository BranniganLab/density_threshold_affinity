# Assign beads to a polar grid

Start with prepared Cartesian coordinates in an array shaped
`(frames, atoms, 3)`. Center and orient the system before binning. The
grid uses the xy plane, measures angles from +x toward +y, and uses the
same length units as the coordinates. The examples below use Å.

```python
import numpy as np
from dta.bin_logic import BinAddress, BinAssignments, PolarBinGrid
from dta.density import calculate_density

grid = PolarBinGrid(r_min=0, r_max=60, n_r=30, n_theta=72)
assigned = BinAssignments(grid, xyz)
counts = assigned.calculate_binned_counts()
density = calculate_density(counts.mean(axis=0), grid)
```

Each assigned column has a source row in `assigned.atom_indices`. The
optional `atom_indices` constructor argument selects rows of the coordinate
array. VMD atom numbers may differ from those positions after export.
Pass all reduction inputs in assigned column order.

## Change the selection without reassigning bins

Suppose `names` and `lipid_ids` give a bead name and stable parent molecule
ID for each exported atom. Supply `outer` as a boolean array per frame and
atom, derived from the leaflet membership of each parent lipid. Molecule
identification and leaflet sorting are separate steps.

```python
rows = assigned.atom_indices
po4 = names[rows] == "PO4"
selected = outer[:, rows] & po4
counts = assigned.calculate_binned_counts(selected)
height = assigned.calculate_binned_mean(xyz[:, rows, 2], selected)
visitors = assigned.count_unique_molecules(lipid_ids[rows], selected)

site_bins = {BinAddress(2, 0), BinAddress(2, 71)}
site_visitors = assigned.count_unique_molecules(
    lipid_ids[rows], selected, bins=site_bins
)
```

- Counts have shape `(frames, radial bins, angular bins)` and can be passed
  to `Site.update_site_counts_histogram` for the same grid and leaflet.
- Height is a two-dimensional map. Each selected bead observation has
  equal weight across the trajectory. Empty bins contain NaN. With all
  atoms assigned in order, use `xyz[:, :, 2]` directly to avoid a copy.
- Visitors count a molecule once per bin across all frames. Supplying
  `bins=site.bin_coords` counts it once across the whole site. Only selected
  beads establish visits. Use a molecule identifier that is unique across
  the simulation, even if residue numbers repeat.

## Refine the grid

Each entry in `assigned.bin_ids` is a signed 32-bit integer. A value of
`-1` excludes that observation from every reduction. For valid IDs,
`grid.bin_address(i)` recovers a radial and angular index pair and
`grid.bin_id(address)` reverses that operation. Bins include the lower
edge and exclude the upper edge. Angles wrap at 2π.

Create new assignments from the original coordinates after changing the
grid. Reuse the same selection masks when the atom and frame order is unchanged.

```python
fine = PolarBinGrid(0, 60, 60, 144)
refined = BinAssignments(fine, xyz, assigned.atom_indices)
fine_counts = refined.calculate_binned_counts(selected)
```
