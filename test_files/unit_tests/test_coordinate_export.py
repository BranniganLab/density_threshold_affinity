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
        {a b c} {return [list [lindex $args 1] 20 30]}
        {alpha beta gamma} {
            set angles {90 90.0 90}
            if {[lindex $args 1] == 2 && $::selection in $key} {
                lset angles [lsearch -exact $key $::selection] 89.999
            }
            return $angles
        }
        default {error "Unexpected molinfo key: $key"}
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
            set fields [lindex $args 0]
            if {[lindex $fields 0] in {user user2 user3 user4}} {
                set rows [list [list $::frame -2.5 0 4] [list 5 6 7 [expr {10 + $::frame}]]]
                if {$::selection eq "zero" || ($::selection eq "late" && $::frame < 3)} {
                    set rows {{0 -0.0 0.0 0} {0 0 0 0}}
                } elseif {$::selection eq "subset"} {
                    set rows [list {0 0 0 0} [list 0 [expr {$::frame == 3 ? -2.5 : 0}] 0 [expr {$::frame == 0}]]]
                }
                if {$::selection eq "short" && $::frame == 2} {return {{1 2 3 4}}}
                set result {}
                foreach row $rows {
                    set selected {}
                    foreach field $fields {
                        lappend selected [lindex $row [lsearch -exact {user user2 user3 user4} $field]]
                    }
                    lappend result $selected
                }
                return $result
            }
            if {$::selection eq "shortAtoms"} {return {}}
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
        result = self.export("all", "-first", "1", "-stride", "2", "-preparation", note)
        meta = json.loads((self.out / "coordinate_export.json").read_text())
        self.assertEqual(meta["format"], "coordinate_export")
        self.assertEqual(meta["files"], {
            "atom_properties": "atom_properties.csv",
            "frame_properties": "frame_properties.csv",
            "coordinates": "coordinates.bin",
        })
        self.assertIn("Selected frames: 2", result.stdout)
        self.assertIn("User fields: disabled", result.stdout)
        self.assertIn("(48 bytes)", result.stdout)
        self.assertIn(str(self.out.resolve()), result.stdout)
        self.assertNotIn("WARNING", result.stderr)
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
        self.assertEqual(list(frames[0]), ["frame", "a", "b", "c"])
        self.assertEqual([list(row.values()) for row in frames],
                         [["1", "1", "20", "30"], ["3", "3", "20", "30"]])
        self.assertNotIn("time_unit", meta)
        self.assertNotIn("angle_unit", meta)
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

    def test_zero_user_fields(self):
        """Warn and omit the binary and its metadata when no field has data."""
        result = self.export("zero", "-user_fields", "on")
        meta = json.loads((self.out / "coordinate_export.json").read_text())
        self.assertNotIn("user_fields", meta["files"])
        self.assertNotIn("user_fields", meta)
        self.assertNotIn("user_shape", meta)
        self.assertFalse((self.out / "user_fields.bin").exists())
        self.assertEqual(result.stderr.count("WARNING"), 1)
        self.assertIn("zero", result.stderr)
        self.assertRegex(result.stdout, r"Total: .*\(96 bytes\)")

    def test_only_user2(self):
        """Keep a late nonzero value but ignore user4 on an excluded frame."""
        result = self.export("subset", "-user_fields", "on", "-first", "1", "-stride", "2")
        meta = json.loads((self.out / "coordinate_export.json").read_text())
        self.assertEqual(meta["user_fields"], ["user2"])
        self.assertEqual(meta["user_shape"], [2, 2, 1])
        values = np.fromfile(self.out / "user_fields.bin", dtype="<f4")
        np.testing.assert_array_equal(values, [0, 0, 0, -2.5])
        self.assertIn("User fields: user2", result.stdout)
        self.assertIn("(16 bytes)", result.stdout)

    def test_nonadjacent_fields(self):
        """Write fields in VMD order even if user4 is detected before user2."""
        self.export("subset", "-user_fields", "on")
        meta = json.loads((self.out / "coordinate_export.json").read_text())
        self.assertEqual(meta["user_fields"], ["user2", "user4"])
        self.assertEqual(meta["user_shape"], [4, 2, 2])
        values = np.fromfile(self.out / "user_fields.bin", dtype="<f4")
        expected = np.zeros((4, 2, 2))
        expected[0, 1, 1] = 1
        expected[3, 1, 0] = -2.5
        np.testing.assert_array_equal(values.reshape(meta["user_shape"]), expected)

    def test_late_user_values(self):
        """A nonzero value on the last exported frame suppresses the warning."""
        result = self.export("late", "-user_fields", "on")
        self.assertNotIn("WARNING", result.stderr)

    def test_channel_cleanup(self):
        """Release channels and the selection after partial setup or writing."""
        hook = r"""
set initial [lsort [chan names]]
rename fconfigure configureChannel
proc fconfigure {channel args} {
    if {$::selection eq "setup" && [lindex $args 1] eq "binary"} {
        error "setup failure"
    }
    configureChannel $channel {*}$args
}
set result [catch {exportCoordinates 7 [lindex $argv 1] replica} message]
if {!$result} {error "Expected export failure"}
if {[lsort [chan names]] ne $initial} {error "Leaked channel"}
if {[info exists ::selection]} {error "Leaked selection"}
puts $message
"""
        self.script.write_text(STUB.split("exportCoordinates 7")[0] + hook)
        for selection, reason in [("setup", "setup failure"), ("fail", "Missing frame")]:
            with self.subTest(selection=selection):
                result = self.export(selection)
                self.assertIn(reason, result.stdout)
                self.assertFalse(list(self.root.glob("replica*")))

    def test_staged_validation(self):
        """Simulate truncated output just before validation and verify cleanup."""
        for name in ("coordinates.bin", "user_fields.bin", "coordinate_export.json",
                     "frame_count"):
            with self.subTest(name=name):
                hook = r"""
rename validateCoordinateExport checkOriginal
proc validateCoordinateExport {directory expectedOutput atoms frames} {
    set name [lindex $::argv 1]
    if {$name eq "frame_count"} {
        incr frames -1
    } else {
        close [open [file join $directory $name] w]
    }
    checkOriginal $directory $expectedOutput $atoms $frames
}
"""
                self.script.write_text(STUB.replace("exportCoordinates 7", hook + "exportCoordinates 7"))
                with self.assertRaises(subprocess.CalledProcessError) as error:
                    self.export(name, "-user_fields", "on")
                expected = "frame row count" if name == "frame_count" else name
                self.assertIn(expected, error.exception.stderr)
                self.assertFalse(list(self.root.glob("replica*")))

    def test_failures(self):
        """Reject invalid inputs and clean up a failure midway through writing."""
        for args in [("none",), ("shortAtoms",), ("all", "-stride", "0"), ("all", "-last", "4"),
                     ("all", "-dt", "4"), ("all", "-time0", "0"),
                     ("fail",), ("short", "-user_fields", "on"),
                     ("all", "-user_fields", "invalid")]:
            with self.subTest(args=args):
                with self.assertRaises(subprocess.CalledProcessError):
                    self.export(*args)
                self.assertFalse(list(self.root.glob("replica*")))

    def test_cell_angles(self):
        """Reject each tilted angle before opening files, ignoring skipped frames."""
        hook = 'proc openExportFiles {directory expectedOutput} {error "Opened too soon"}\n'
        self.script.write_text(STUB.replace("exportCoordinates 7", hook + "exportCoordinates 7"))
        for angle in ("alpha", "beta", "gamma"):
            with self.subTest(angle=angle):
                with self.assertRaises(subprocess.CalledProcessError) as error:
                    self.export(angle)
                self.assertIn("Frame 2:", error.exception.stderr)
                self.assertIn("89.999", error.exception.stderr)
                self.assertFalse(list(self.root.glob("replica*")))
        self.script.write_text(STUB)
        self.export("gamma", "-first", "1", "-stride", "2")

    def test_concurrent_export(self):
        """A competing process cannot publish or remove the first writer's lock."""
        competitor = self.root / "competitor.tcl"
        competitor.write_text(STUB)
        hook = r"""
rename validateCoordinateExport checkOriginal
proc validateCoordinateExport {args} {
    checkOriginal {*}$args
    if {![catch {exec [info nameofexecutable] competitor.tcl [lindex $::argv 0] all} message]} {
        error "Competing export succeeded"
    }
    if {![string match *replica.lock* $message]} {error $message}
    if {![file exists replica.lock]} {error "Competing export removed the lock"}
}
"""
        self.script.write_text(STUB.replace("exportCoordinates 7", hook + "exportCoordinates 7"))
        self.export("all", "-preparation", "first writer")
        self.assertFalse((self.root / "replica.lock").exists())
        self.assertFalse(list(self.out.glob("replica.partial.*")))
        meta = json.loads((self.out / "coordinate_export.json").read_text())
        self.assertEqual(meta["preparation"], "first writer")

    def test_existing_export(self):
        """Protect existing output from replacement."""
        self.export("all")
        with self.assertRaises(subprocess.CalledProcessError) as error:
            self.export("all", "-stride", "2")
        self.assertIn("Output already exists", error.exception.stderr)
        self.assertFalse((self.root / "replica.lock").exists())
        with (self.out / "frame_properties.csv").open() as stream:
            self.assertEqual(len(list(csv.DictReader(stream))), 4)
