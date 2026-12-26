"""Exercise the real Tcl writer with deterministic VMD command substitutes."""

import csv
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import numpy as np


EXPORTER = Path(__file__).resolve().parents[2] / "TCL" / "export_coordinates.tcl"
STUB = r"""
source [lindex $argv 0]
proc molinfo {id op key args} {
    if {$id != 7} {error "Wrong molecule"}
    switch $key {
        numframes {return 4}
        filename {return [list [list {a b.psf} data.dcd]]}
        default {return [list [lindex $args 1] 20 30 90 90 120]}
    }
}
proc atomselect {id text flag start} {
    set ::selection $text
    set ::frame $start
    return mock
}
proc mock {op args} {
    switch $op {
        num {return [expr {$::selection eq "none" ? 0 : 2}]}
        frame {set ::frame [lindex $args 0]}
        get {
            if {[lindex $args 0] eq "x y z"} {
                if {$::selection eq "fail" && $::frame == 2} {error "Missing frame"}
                return [list [list $::frame -2.5 3] {4 5 6}]
            }
            if {[lindex $args 0] eq "user user2 user3 user4"} {
                if {$::selection eq "short" && $::frame == 2} {return {{1 2 3 4}}}
                return [list [list $::frame -2.5 0 4] [list 5 6 7 [expr {10 + $::frame}]]]
            }
            return {{2 9 11 8 PC PO4 {} MEM 72 0} {7 9 12 9 PC BB B {A,"B} 72 1}}
        }
        delete {unset ::selection}
    }
}
exportCoordinates 7 [lindex $argv 1] replica {*}[lrange $argv 2 end]
"""


@unittest.skipUnless(shutil.which("tclsh"), "Requires Tcl")
class TestCoordinateExport(unittest.TestCase):
    def setUp(self):
        """Use an isolated staging location for each test."""
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.script = self.root / "test.tcl"
        self.script.write_text(STUB)
        self.out = self.root / "replica"

    def export(self, *args):
        return subprocess.run(
            ["tclsh", self.script, EXPORTER, *args], cwd=self.root,
            capture_output=True, text=True, check=True,
        )

    def test_readback(self):
        """Check original frame indices, atom ordering, quoting and XYZ layout."""
        note = 'aligned "A"\nwrapped'
        self.export("all", "-first", "1", "-stride", "2", "-dt", "5",
                    "-time0", "100", "-preparation", note)
        meta = json.loads((self.out / "coordinate_export.json").read_text())
        self.assertEqual(meta["preparation"], note)
        self.assertEqual(meta["source_files"], ["a b.psf", "data.dcd"])
        self.assertEqual(meta["dtype"], "<f4")
        self.assertEqual(meta["shape"], [2, 2, 3])
        with (self.out / "atom_properties.csv").open() as stream:
            atoms = list(csv.DictReader(stream))
        self.assertEqual([a["index"] for a in atoms], ["2", "7"])
        self.assertEqual([a["residue"] for a in atoms], ["11", "12"])
        self.assertEqual(atoms[1]["segname"], 'A,"B')
        with (self.out / "frame_properties.csv").open() as stream:
            frames = list(csv.DictReader(stream))
        self.assertEqual([f["frame"] for f in frames], ["1", "3"])
        self.assertEqual([float(f["time_ps"]) for f in frames], [105, 115])
        self.assertEqual([f["a"] for f in frames], ["1", "3"])
        data = np.memmap(self.out / "coordinates.bin", mode="r",
                         dtype=meta["dtype"], shape=tuple(meta["shape"]))
        np.testing.assert_array_equal(data, [[[1, -2.5, 3], [4, 5, 6]],
                                             [[3, -2.5, 3], [4, 5, 6]]])

    def test_skip_user_fields(self):
        """Skip even incomplete user data by default and when explicitly off."""
        for args in [(), ("-user_fields", "off")]:
            with self.subTest(args=args):
                self.export("short", *args)
                self.assertFalse((self.out / "user_fields.bin").exists())
                meta = json.loads((self.out / "coordinate_export.json").read_text())
                self.assertNotIn("user_fields", meta)
                self.assertNotIn("user_shape", meta)
                shutil.rmtree(self.out)

    def test_user_fields(self):
        """Keep all four values aligned with atom rows across strided frames."""
        self.export("all", "-first", "1", "-stride", "2", "-user_fields", "on")
        meta = json.loads((self.out / "coordinate_export.json").read_text())
        self.assertEqual(meta["format_version"], 2)
        self.assertEqual(meta["user_fields"], ["user", "user2", "user3", "user4"])
        self.assertEqual(meta["user_shape"], [2, 2, 4])
        values = np.fromfile(self.out / "user_fields.bin", dtype=meta["dtype"])
        np.testing.assert_array_equal(
            values.reshape(meta["user_shape"]),
            [[[1, -2.5, 0, 4], [5, 6, 7, 11]], [[3, -2.5, 0, 4], [5, 6, 7, 13]]],
        )

    def test_failures(self):
        """Reject invalid inputs and clean up a failure midway through writing."""
        for args in [("none",), ("all", "-stride", "0"), ("all", "-last", "4"),
                     ("fail",), ("short", "-user_fields", "on"),
                     ("all", "-user_fields", "invalid")]:
            with self.subTest(args=args):
                with self.assertRaises(subprocess.CalledProcessError):
                    self.export(*args)
                self.assertFalse(list(self.root.glob("replica*")))

    def test_existing_export(self):
        """Leave unknown times blank and protect existing output."""
        self.export("all")
        with self.assertRaises(subprocess.CalledProcessError):
            self.export("all", "-dt", "4")
        with (self.out / "frame_properties.csv").open() as stream:
            self.assertEqual([r["time_ps"] for r in csv.DictReader(stream)], [""] * 4)
