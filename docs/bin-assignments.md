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

With a loaded simulation, pass a `BeadSelection` directly. DTA resolves
the criteria against the simulation's atom table in exported row order.
Anywhere a `BeadSelection` is accepted, you can also pass a list or tuple
of selections. A bead matching multiple criteria is included only once.

```python
from dta import BeadSelection, DensityResult

marker = BeadSelection(resname="CDL1", name="GL0")
assigned = BinAssignments(grid, data, marker)
result = DensityResult(data, assigned, marker, leaflet_id=2, leaflets=labels)
```

Here `labels` contains the leaflet assignments for the selected lipids.
Omit the marker from `BinAssignments(grid, data)` to bin every exported atom.

## Change the selection without reassigning bins

For a loaded simulation `data`, each distinct `(resname, resid)` pair gets
one integer index in order of first appearance. For example, POPC 12 and
CHOL 12 are different molecules. All beads of POPC 12 share one index. Only use this grouping
when each pair identifies a single molecule across all exported segments.

The first lookup builds the mapping for the entire export. Selecting beads
later preserves their parent indices. The numbers are local to this export.
To look up the parent of the first exported bead:

```python
lipid_ids = data.molecule_indices
resname, resid = data.molecule_keys[lipid_ids[0]]
```

For assignments made from `xyz = data.coordinates`, supply `outer` as a
boolean array per frame and exported atom for outer-leaflet membership.

```python
names = data.atom_properties["name"]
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
  to `SiteOccupancy(site, counts)` for the same grid and leaflet.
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

## Sort leaflets in Python

Start with a loaded simulation and select the lipids to sort. Sorting
uses every exported frame and is independent of the analysis grid. One
assignment applies to all beads of a molecule, even if only its headgroup
was used to determine the leaflet. Export the beads needed to calculate
the assignment as well as the beads you intend to count.

```python
from dta import DensityResult, LeafletAssignments

atoms = data.atom_properties
names = atoms["name"]
popc = atoms["resname"] == "POPC"
leaflets = LeafletAssignments.from_head_tail_heights(
    data, popc, head=names == "PO4", tail=np.isin(names, ["C4A", "C4B"])
)
assigned = BinAssignments(grid, data.coordinates)
po4 = popc & (names == "PO4")
result = DensityResult(data, assigned, po4, leaflet_id=1, leaflets=leaflets)
```

For a mixed membrane, give each species its own criteria. The sorter
infers the molecules from the union of the head and tail matches. Each
matched `(resname, resid)` must have at least one head and one tail.
Molecules matching neither are ignored. Pass an explicit `selection`
to require coverage of a specific set of molecules.

```python
from dta import BeadSelection

heads = [BeadSelection(resname="POPC", name="PO4"),
         BeadSelection(resname="CDL1", name="GL0")]
tails = [BeadSelection(resname="POPC", name=("C4A", "C4B")),
         BeadSelection(resname="CDL1", name=("C5A1", "C5B1", "C5A2", "C5B2"))]
leaflets = LeafletAssignments.from_head_tail_heights(data, heads=heads, tails=tails)
```

Choose bead names present in your model. The explicit rule compares mean
head z to mean tail z for each molecule (Tcl 0). To use Tcl 1, supply only the
molecule selection. That rule uses the second bead in export order, or the first for
resnames ending in PA, and compares it to the last bead. Use complete
lipids with the original bead order for this rule.

For Tcl 2, compare the center of mass of the selected lipid beads with
a reference center of mass recalculated each frame. Omit `reference`
to use z = 0. For example, sort cholesterol relative to phosphate beads:

```python
chol = atoms["resname"] == "CHOL"
leaflets = LeafletAssignments.from_reference_height(data, chol, reference=names == "PO4")
```

For a local midplane (Tcl 3), specify a positive radius in Å.
The default reference is the exported PO4, GL1, GL2, AM1 and AM2 beads
from both leaflets. Override it with a boolean `reference` mask. Include
the surrounding membrane in the export, even when analyzing only one species.

```python
cdl = atoms["resname"] == "CDL1"
leaflets = LeafletAssignments.from_local_midplane(data, cdl, radius=200)
```

- The default `geometry="3d"` matches Tcl's periodic search from any
  selected target bead. The example uses the 200 Å cutoff in Tcl.
  Each nearby reference bead contributes once to the local center of mass.
- `geometry="xy"` searches a periodic circle around the lipid center of
  mass, ignoring z during neighbor selection. Choose a radius that samples
  both leaflets. The code raises an error for an empty neighborhood.
- Both modes compare the selected lipid center of mass with the local
  reference along z. Supply whole lipids and a centered membrane. Periodic
  distances apply to neighbor selection only.

`leaflets.labels` has one row per exported frame and one column per sorted
molecule. `leaflets.molecule_indices` maps each column to `data.molecule_keys`.
A sign of +1 indicates outer (including ties) and -1 indicates inner.
The selection passed to density can differ from the sorting selection,
provided all molecules being counted have labels. Density uses the same
assignments for normalization and visitor tracking. No VMD user fields
are required when passing `leaflets=`.

## Estimate expected bead density from VMD leaflet assignments

Omit `leaflets` to read `user2` from a `polarDensityBin` export. Use
the same bead selection for the map and the whole-leaflet estimate.
Here `data` is a loaded simulation with all POPC beads of interest.

```python
from dta import DensityResult

atoms = data.atom_properties
po4 = (atoms["resname"] == "POPC") & (atoms["name"] == "PO4")
assigned = BinAssignments(grid, data.coordinates)
result = DensityResult(data, assigned, selection=po4, leaflet_id=1)
counts = result.counts
density = result.density
enrichment = result.enrichment
```

Supply the mask in exported atom order, even for reordered assignments.
Pass `selection=None` to include all assigned atoms. The result keeps the
record, selection, leaflet ID and any Python leaflet assignments. It does
not retain coordinates or spatial bin assignments.

For existing Tcl output, use `DensityResult.from_dat_file("rep1.upp.dat")`.
An averaged file provides one map and cannot recover per-frame counts.
The record, selection and leaflet ID are unavailable for this input.
Zero expected density permits density maps but makes enrichment undefined.

Leaflet ID 1 selects outer beads (+1 in `user2`), and ID 2 selects inner
beads (-1). Include all relevant beads across the membrane in the export.
The estimate uses the last exported frame's leaflet population and the
product of the mean box lengths a and b across exported frames. It uses
the full box area, including the protein footprint.

Tcl assigns the whole selection at its final analysis frame and averages
box lengths over all loaded frames. For matching results, use that frame
as the last exported frame and include the same frames for the box averages.
Earlier frames may have unassigned beads outside the analysis grid.

## Average maps across replicas

Choose one result per replica for the same bead selection and leaflet.
All results must use the same grid. For example, given two replicas:

```python
from dta.density import aggregate_density_maps

results = [rep1_result, rep2_result]
enrichment, grid = aggregate_density_maps(results)
density, grid = aggregate_density_maps(results, quantity="density")
```

Each replica contributes one time-averaged map, even when trajectory
lengths differ. Enrichment uses each replica's own expected density before
averaging. You can also supply Tcl count file paths directly.

## Measure occupancy for multiple selections

Define the site once. Use one frame-resolved density result per selection
and supply the corresponding bulk counts separately.

```python
from dta import Site, SiteOccupancy

site = Site("M1-M4", grid, leaflet_id=1)
site.bin_coords = [(5, 13), (5, 14), (6, 14)]

chol = SiteOccupancy(site, chol_density, temperature=320)
cdl = SiteOccupancy(site, cdl_density, temperature=320)
chol.update_bulk_counts_histogram(chol_bulk_counts)
cdl.update_bulk_counts_histogram(cdl_bulk_counts)
print(chol.dG, cdl.dG)
```

Each occupancy keeps the site bins as they were when measured. Editing
`site.bin_coords` affects subsequent measurements only. Use
`site_counts_over_time` for the bead count on each frame. Counts and
histograms need no temperature. Calculating ΔG in kcal/mol requires a
temperature in kelvin and a matching bulk count distribution.

For Tcl input, supply the frame-resolved file for the site's leaflet.
Averaged files lose the count distribution, and the reader cannot check
leaflet identity for Tcl files.

## Count beads in a bulk membrane

Load the protein-free simulation as its own `SimulationData`. Choose the
same species and bead names used for the site, building a new mask in the
bulk export's atom order. Choose the patch area in Å² for one site.
The accessible area may differ from the geometric area of its bins.

```python
from dta import BulkOccupancy, LeafletAssignments

atoms = bulk_data.atom_properties
popc = atoms["resname"] == "POPC"
phosphates = popc & (atoms["name"] == "PO4")
labels = LeafletAssignments.from_head_tail_heights(bulk_data, popc)
patches = BulkOccupancy.grid_for_area(bulk_data, area=96)
bulk = BulkOccupancy(bulk_data, patches, phosphates, leaflets=labels, stride=10)

occupancy = SiteOccupancy(site, result, temperature=320)
occupancy.update_bulk_counts_histogram(bulk)
print(bulk.n_peak, occupancy.dG)
```

The square grid stays fixed across frames. By default the PO4 positions
on the first exported frame set its extent. Override `reference` and
`frame` on `grid_for_area` to change the mask or frame position. As in
the Tcl workflow, patch origins start one width inside the minimum and
stop short of the maximum minus one width. Python keeps x and y in order.
The legacy Tcl helper swaps the two origins, so asymmetric bounds can
sample different regions. For explicit bounds, pass a grid directly.

```python
from dta.bin_logic import CartesianBinGrid

patches = CartesianBinGrid(x_min=-48, x_max=48, y_min=-40, y_max=40, n_x=8, n_y=10)
```

Use a membrane that covers the patches throughout the trajectory.
Coordinates are not wrapped. Bulk counting excludes beads on patch
edges as Tcl does. General Cartesian mapping includes lower edges by
default. Patch IDs vary fastest along y.

`bulk.counts` has axes (sampled frame, leaflet, patch). Leaflet columns
are outer then inner. `bulk.frame_indices` gives the original frame numbers.
The histogram pools both leaflets, including every zero count. Omit
`leaflets` to read user2 on the sampled frames. Only pool leaflets when
they represent the same bulk reference.

Single sites, symmetric sites and replica groups accept the same
`BulkOccupancy` or a one-dimensional array of raw counts. They share the
bulk histogram without pooling extra copies. The caller chooses a matching
reference. For legacy files, `BulkOccupancy.from_dat_file("CL_counts_96.out")`
loads flat samples without inferring grid geometry or frame identities.

Use `bulk.to_dat_file("CL_counts_96.out")` to write the raw counts in Tcl
format. This replaces the destination file. Each row contains one patch's
counts across sampled frames, outer leaflet first and x varying fastest.
Imported files retain their original row layout. The file contains no grid,
selection or frame metadata.

Use `occupancy.to_dat_file("site_counts.dat")` for a headerless table of
site bead counts. Each column is a frame. A single site produces one row,
and a symmetric site produces one row per subunit in rotation order.
This replaces the destination file. It contains no grid or bulk reference.

## Identify the molecules that visited a site

Keep the simulation and bin assignments used to build the density result.
Call `identify_visitors` only when you need molecular identities. For
example, using the POPC phosphate selection above:

```python
occupancy = SiteOccupancy(site, result)
occupancy.identify_visitors(data, assigned)
print(occupancy.unique_visitors)  # (resname, resid) pairs

for frame, index in occupancy.visitor_pairs:
    print(frame, data.molecule_keys[index])
```

A lipid is present if at least one selected bead is inside the site on
the specified leaflet. Several qualifying beads on one frame produce one
row. A return on a later frame adds a row for that frame, while the lipid
still appears only once in `unique_visitors`. The first column holds original
VMD frame numbers from `data.frame_indices`, which can differ from array
positions. The second holds molecule indices local to this export.

Before tracking, both attributes are `None`. An empty site produces a
zero-row array and an empty tuple. For a symmetric site, read each
subunit's results from `occupancy.occupancies`. A lipid may visit multiple
subunits on the same frame. For replicas, call the method on each replica
with its own data and assignments.

Use the same simulation and assignments as for density. Tracking checks
the site bead counts on every frame, but matching counts alone cannot
prove molecule identity. Tcl count files and raw counts lack the original
selection, so they cannot be used to identify visitors.

## Extract and align poses for clustering

After `identify_visitors`, collect the coordinates of every exported bead
in each visiting molecule. A visit established by a PO4 bead can therefore
supply a whole-lipid pose. The export must include the beads you want to
retrieve. A molecule contributes one pose per observed frame per site,
including successive frames during a single visit.

```python
groups = occupancy.get_visitor_coordinates(data)
for species, poses in groups.items():
    xyz = poses.coordinates                 # (poses, beads, 3) in Å
    aligned = poses.aligned_coordinates()   # a separate array
    features = aligned.reshape(len(aligned), -1)
```

Each species has its own array. For pose row `i`, `poses.visitor_pairs[i]`
gives the VMD frame number and molecule index. Use `data.molecule_keys[index]`
to recover the lipid identity. The source subunit is
`poses.subunit_indices[i]`. Rows follow subunit order, then visitor order.
An empty site returns an empty dictionary.

To extract fewer beads, supply a boolean mask in exported atom order.
This changes only the coordinates retrieved. Visitors with no matching
beads are omitted. Check `poses.bead_names` for the column order. All
included molecules of a species must have matching bead names in the same
order. For example, to retrieve only POPC tail beads:

```python
atoms = data.atom_properties
tails = (atoms["resname"] == "POPC") & np.isin(atoms["name"], ["C1A", "C1B"])
tail_groups = occupancy.get_visitor_coordinates(data, selection=tails)
```

For a symmetric measurement, call the method on the parent occupancy to
include all rotations. `poses.aligned_coordinates(reference=0)` rotates
each pose around the grid z axis into the first subunit's orientation.
Use another zero-based index to change the reference. This preserves
height and position within the site. Prepare whole molecules and center
and align the protein before export. The rotation assumes ideal symmetry
and does not fit individual protein structures or repair periodic splits.

## Migrating existing site analyses

`Site` and `SymmetricSite` now describe geometry only. Move the temperature
from the site constructor to the measurement. Replace calls to
`site.update_site_counts_histogram(counts)` with
`occupancy = SiteOccupancy(site, counts, temperature=320)`. Read histograms,
`n_peak` and `dG` from the occupancy and pass bulk counts to that object.
A raw count array uses (frame, radial bin, angular bin) order. Prefer
`DensityResult` when available so the grid and known leaflet can be checked.

```python
from dta import SymmetricSite, SiteAcrossReplicas

rotations = SymmetricSite(symmetry=4, base_site=site)
one_replica = SiteOccupancy(rotations, chol_density, temperature=320)
all_replicas = SiteAcrossReplicas(chol_results, rotations, temperature=320)
all_replicas.update_bulk_counts_histogram(chol_bulk_counts)
```

Use `rotations.sites` for the regions and `one_replica.occupancies` for
their measurements. Each subunit retains its own frame counts. The pooled
histogram combines their observations. For `all_replicas`, each entry in
`occupancies` represents one replica and can have a different number of
frames. The standard deviation uses one affinity per replica.
