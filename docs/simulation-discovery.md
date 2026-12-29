# Discover coordinate exports

Give the manifest a directory containing a bundle or a directory tree with many
bundles. Each search returns the number of new simulations added.

```python
from dta import SimulationManifest

inventory = SimulationManifest()
added = inventory.discover("data/ELIC")
added += inventory.discover(["data/additional_runs", "data/bulk"])
for record in inventory:
    print(record)

inventory.save("data/inventory.json")
inventory = SimulationManifest.load("data/inventory.json")
```

Use `recursive=False` to inspect only the directories supplied. The exporter’s
temporary directories ending in `.partial.<pid>` are skipped. A directory name
is a display label, so two different runs can both be called `rep1`.

Discovery reads version 2 `coordinate_export.json` descriptors with the
`coordinate_export` format identifier and a relative `files` mapping.
The frame table requires `frame,a,b,c` (loaded frame index and box lengths
in Å). Box lengths must be finite numbers. Assign times in Python.
Discovery checks the declared table columns, row counts, frame order and binary
sizes. Array dimensions must be integers. It reads neither binary array.
The descriptor and all declared data
files belong to the record. Original trajectory filenames are provenance
and need not exist on this machine.

Invalid bundles and unreadable directories produce warnings with paths.
A folder with both standard atom and coordinate files but no descriptor
also produces a warning. Other unrelated files are ignored.

## Inspect and label a simulation

Use the original directory and export details to identify a run, then give
it a label that will be meaningful when comparing simulations.

```python
record = inventory.records[0]
print(record)
record.name = "3:1 PC:CL Open — Rep 1"
print(record.directory_name)  # Original directory name, e.g. rep1
inventory.save("data/inventory.json")
```

Changing a label leaves the files and replica membership untouched. Labels
survive a manifest round trip and repeated searches. A project can separately
group runs in a `ReplicaSet` named `3:1 PC:CL Open`.

The summary uses only stored properties. `User fields: None exported` means
that user field export was disabled or all selected values were zero.

`record.contents["residue_counts"]["CL"]` counts distinct VMD `residue`
indices represented by CL atoms, even if their `resid` values repeat.
`record.contents["atom_names"]["CL"]` lists the unique exported atom or bead
names across those residues. Partial selections can omit residues or beads.
One molecule can also contain multiple residues, so these counts alone do
not establish molecular composition.

## Inspect a selection before adding it

```python
from dta import discover_simulations, read_coordinate_export

# Inspect one export directly. Invalid input raises an exception.
record = read_coordinate_export("data/ELIC/A/rep1/coordinate_export.json")

# Preview candidates, then annotate the records added to the inventory.
runs = list(discover_simulations("data/ELIC/A"))
study = SimulationManifest(runs)
study.update_metadata(study, protein="ELIC", structure="A")
selected = study.select(structure="A")
```

Export details live in `record.contents`. User annotations live in
`record.metadata` and are searchable with `select()`. Repeated searches keep
the first record and its annotations for each complete set of file paths.
Rediscovery does not refresh the properties of a previously registered run.
Filtering does not assign replica membership.

## Load coordinates for analysis

Choose a record from the inventory, including one restored from a saved
manifest. The loader reads the atom and frame tables and maps the binary
files read-only. Keep the bundle on disk while using the arrays.

```python
from dta import load_simulation
from dta.bin_logic import BinAssignments, PolarBinGrid

data = load_simulation(inventory.records[0])
atoms = data.atom_properties
headgroups = (atoms["resname"] == "POPC") & (atoms["name"] == "PO4")

grid = PolarBinGrid(r_min=0, r_max=50, n_r=10, n_theta=90)
assigned = BinAssignments(grid, data.coordinates)
counts = assigned.calculate_binned_counts(headgroups)
heights = assigned.calculate_binned_mean(data.coordinates[:, :, 2], headgroups)
```

- Coordinates have shape `(frames, atoms, 3)` in Å. Atom properties use the
  same row order. Use row positions for indexing. The `index` column stores
  original VMD atom numbers, which can have gaps after an export selection.
- `data.frame_indices` holds loaded VMD frame numbers. Each corresponding
  row of `data.box_lengths` contains a, b and c in Å.
- `data.user_fields` maps each exported name to a `(frames, atoms)` array.
  It is empty when no fields were exported. If VMD assigned leaflet signs
  to `user2`, use `headgroups & (data.user_fields["user2"] == -1)` to select
  inner-leaflet headgroups. The loader assigns no meaning to these values.
- `data.record` retains the original label and annotations. The loader
  checks the current files and layout again. If a bundle was replaced,
  inspect it with `read_coordinate_export()` before updating your inventory.
