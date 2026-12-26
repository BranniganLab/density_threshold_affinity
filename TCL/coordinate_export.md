# Export prepared coordinates from VMD

Export coordinates and metadata for one replica from VMD for analysis in Python.
The existing polarDensityBin workflow continues to use its own files.

Load the molecule and trajectory in VMD, prepare coordinates and assign any
landmarks first. In the Tk Console, with the repository as the working directory:

```tcl
source TCL/export_coordinates.tcl
::dta::exportCoordinates [molinfo top] {resname DPPC CHOL or name BB} replica_01 \
    -first 0 -stride 10 -dt 20 -time0 0 \
    -preparation {Wrapped whole lipids and aligned protein backbone to frame 0}
```

Replace the selection, timing and preparation note with your own. The destination
must be new. Membership is fixed at the first exported frame even for spatial
selections. Include every bead needed for later leaflet and conformation analysis.
Coordinates are written as loaded, one frame at a time. The command neither
performs alignment nor reconstructs prior transformations.

By default all loaded frames are used. The optional bounds `-first` and `-last`
are inclusive VMD indices, and `-stride` defaults to 1. These indices refer to
the loaded molecule, which may already have been subsampled. Omit `-dt` to
leave time blank. For equally spaced frames, time in ps is
`time0 + frame * dt`, with dt measured between consecutive loaded frames
before export striding. The default time0 is zero.

## Read the four files

```python
import json
from pathlib import Path
import numpy as np
import pandas as pd

root = Path("replica_01")
meta = json.loads((root / "metadata.json").read_text(encoding="utf-8"))
atoms = pd.read_csv(root / "atoms.csv", keep_default_na=False)
frames = pd.read_csv(root / "frames.csv")
xyz = np.memmap(root / "coordinates.bin", mode="r", dtype=meta["dtype"],
                shape=tuple(meta["shape"]))
print(frames.iloc[0].frame, atoms.iloc[0]["index"], xyz[0, 0])
```

- `atoms.csv` records VMD index, resid, residue, fragment, resname, name,
  chain, segname, mass and occupancy. Use residue for a single-residue lipid
  when resid repeats. Fragment groups depend on the bonds known to VMD.
- `frames.csv` records frame, time_ps, lengths a/b/c in Å and angles
  alpha/beta/gamma in degrees exactly as supplied by VMD.
- `coordinates.bin` stores headerless little-endian float32 values in Å.
  Each XYZ triplet corresponds to one atom row, with all atoms of each
  frame contiguous. Array indices are CSV row positions, starting at zero.
- `metadata.json` records format version, DTA version, source filenames
  reported by VMD, selection, preparation note, frame bounds, units and layout.
