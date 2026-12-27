# Export prepared coordinates from VMD

Export coordinates and metadata for one replica from VMD for analysis in Python.
This exporter requires Tcl 8.6 or later. Run `info patchlevel` in the VMD
Tk Console to check your version. The existing polarDensityBin workflow
continues to use its own files.

Load the molecule and trajectory in VMD, prepare coordinates and assign any
landmarks first. In the Tk Console, with the repository as the working directory:

```tcl
source TCL/export_coordinates.tcl
exportCoordinates [molinfo top] {protein or resname DPPC CHOL} replica_01 \
    -first 0 -stride 10 \
    -preparation {Wrapped whole lipids and aligned protein backbone to frame 0}
```

Use a new destination directory and adjust the frame range and preparation note
to match your trajectory. The exporter writes coordinates as loaded, one frame
at a time. Prepare any alignment and wrapping in VMD before exporting.

The exporter reserves the destination with a sibling lock file (for example,
`replica_01.lock`). A second export to the same destination fails immediately.
The lock is removed on success or error. If VMD terminates unexpectedly,
remove a leftover lock only after confirming that no export is still running
for that destination.

## Choose what to export

For most DTA analyses, include the full protein and every bead of every
membrane lipid. Leave out water and ions to reduce file size unless you need
them for later analyses. The exporter accepts any VMD selection and makes no
automatic exclusions.

The example assumes a DPPC/CHOL membrane. Replace those residue names with
all lipid species in your system. Check the selection in VMD before exporting,
especially for coarse-grained proteins. If `protein` misses beads, use your
protein segment names, for example `{segname PROA PROB or resname DPPC CHOL}`.

The export selection determines which atoms are available later. Keeping
whole lipids lets you choose a headgroup subset in Python while retaining
the beads needed for leaflet assignment and pose analysis.

**Membership is fixed at the first exported frame.** A selection such as
`{within 50 of protein}` omits lipids that diffuse into the region later
and keeps those that move away. For density or occupancy measurements,
apply `Rmax` separately to each frame during analysis.

## Choose frames

By default all loaded frames are used. The optional bounds `-first` and `-last`
are inclusive VMD indices, and `-stride` defaults to 1. These indices refer to
the loaded molecule, which may already have been subsampled. Use these frame
indices in Python to assign simulation times if needed.

Before writing any files, the exporter checks that alpha, beta and gamma
are each exactly 90° for every selected frame. It stops at the first
invalid frame and reports its index and angles. Skipped frames are ignored.

## Optional user fields

User fields are off by default. With `-user_fields on`, the exporter first
checks the selected atoms at the requested frame indices, respecting stride.
It keeps a field if any exported value is nonzero. Once detected, a field
needs no further checks. Assign values in VMD before exporting.

Each retained field is written for every selected atom and exported frame,
including zeros. If only `user2` contains data, the last dimension has size
one and `user_fields` is `["user2"]`. If all values are zero, the exporter
warns and omits the file and its metadata, just as when export is disabled.

## Check the export

Before writing, the console reports selected atoms, frame count, stride,
user-field status and estimated binary storage in decimal GB. The estimate
excludes CSV and JSON. Before publishing the directory, the exporter checks
the atom and frame row counts, exact binary sizes and nonempty metadata.
On success it reports the frame count and destination.

## Read the export

Open `coordinate_export.json` first. The `format` identifier is
`coordinate_export`. The `files` object maps each data role to a path
relative to the bundle directory. It includes `user_fields` only when populated fields are saved.

`csv.DictReader` returns strings. Convert numeric fields as needed.

```python
import csv
import json
from pathlib import Path

import numpy as np

root = Path("replica_01")
meta = json.loads((root / "coordinate_export.json").read_text(encoding="utf-8"))
files = meta["files"]

with (root / files["atom_properties"]).open(encoding="utf-8", newline="") as stream:
    atoms = list(csv.DictReader(stream))
with (root / files["frame_properties"]).open(encoding="utf-8", newline="") as stream:
    frames = list(csv.DictReader(stream))

xyz = np.memmap(root / files["coordinates"], mode="r", dtype=meta["dtype"],
                shape=tuple(meta["shape"]))
if "user_fields" in files:
    user = np.memmap(root / files["user_fields"], mode="r", dtype=meta["dtype"],
                     shape=tuple(meta["user_shape"]))
    print(dict(zip(meta["user_fields"], user[0, 0])))
print(int(frames[0]["frame"]), int(atoms[0]["index"]), xyz[0, 0])
```

- `atom_properties.csv` records VMD index, resid, residue, fragment, resname, name,
  chain, segname, mass and occupancy. Use residue for a single-residue lipid
  when resid repeats. Fragment groups depend on the bonds known to VMD.
- `frame_properties.csv` contains `frame,a,b,c` — the loaded VMD frame index
  and the three box lengths in Å.
- `coordinates.bin` stores headerless little-endian float32 values in Å.
  Each XYZ triplet corresponds to one atom row, with all atoms of each
  frame contiguous. Array indices are CSV row positions, starting at zero.
- `user_fields.bin` (optional) stores the selected atoms' VMD user values for every exported
  frame in the same little-endian float32 format and row order as XYZ.
  The shape is (frames, atoms, retained fields). Read the last axis in the
  order given by `user_fields` in `coordinate_export.json`. Each retained
  field adds four bytes per atom per frame. Units are user-defined.
- `coordinate_export.json` records format version, DTA version, source filenames
  reported by VMD, selection, preparation note, frame bounds, units and layout.
