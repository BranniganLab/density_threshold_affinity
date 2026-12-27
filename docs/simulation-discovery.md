# Discover coordinate exports

Give the manifest a directory containing a bundle or a directory tree with many
bundles. Each search returns the number of new simulations added.

```python
from dta import SimulationManifest

inventory = SimulationManifest()
added = inventory.discover("data/ELIC")
added += inventory.discover(["data/additional_runs", "data/bulk"])
for record in inventory:
    print(record.name, record.contents["n_frames"], record.contents["resnames"])

inventory.save("data/inventory.json")
inventory = SimulationManifest.load("data/inventory.json")
```

Use `recursive=False` to inspect only the directories supplied. The exporter’s
temporary directories ending in `.partial.<pid>` are skipped. A directory name
is a display label, so two different runs can both be called `rep1`.

Discovery reads version 2 `coordinate_export.json` descriptors with the
`coordinate_export` format identifier and a relative `files` mapping.
It checks the declared table columns, row counts, frame order and binary
sizes. It reads neither binary array. The descriptor and all declared data
files belong to the record. Original trajectory filenames are provenance
and need not exist on this machine.

Invalid bundles and unreadable directories produce warnings with paths.
A folder with both standard atom and coordinate files but no descriptor
also produces a warning. Other unrelated files are ignored.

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
