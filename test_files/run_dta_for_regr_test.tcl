set regressionDir [file normalize [file dirname [info script]]]
set DTA_path [file normalize [file join $regressionDir "../TCL/polarDensity_for_DTA.tcl"]]
source $DTA_path
if {[info exists ::env(DTA_TEST_BUNDLE)]} {
    source [file join $regressionDir ../TCL/export_coordinates.tcl]
    source [file join $regressionDir ../accessible_area/utilities/TCL/get_counts.tcl]
}


# Save full-selection VMD results separately from the restricted binning test.
# Arguments:
#   target   Lipids to sort, including their head and tail beads.
#   output   Directory for the regression-only export.
# Results:
#   One user channel per sorter, plus the reference beads needed by Python.
proc export_leaflet_reference {target output} {
    global params
    set params(leaflet_sorter_2_reference_sel) "name PO4"
    set lipids [atomselect top $target]
    for {set frame 0} {$frame <= $params(end_frame)} {incr frame} {
        $lipids frame $frame
        foreach algorithm {0 1 2 3} field {user user3 user4 user2} {
            set params(leaflet_sorting_algorithm) $algorithm
            frame_leaflet_assignment $target "name GL0" "name GL11" $frame $frame
            if {$field ne "user2"} {
                $lipids set $field [$lipids get user2]
            }
        }
    }
    $lipids delete
    exportCoordinates [molinfo top] "($target) or name PO4 GL1 GL2 AM1 AM2" $output \
        -first 0 -last $params(end_frame) -user_fields on
}

# Count patches with VMD on a separate protein-free PC/CL trajectory.
# Arguments:
#   target   Sorted lipid selection with full user2 labels.
#   output   Path for the per-patch count traces.
# Results:
#   Rows in outer then inner order, with y varying fastest within each x.
proc write_bulk_reference {target output} {
    global params
    set markers [atomselect top "name PO4" frame $params(end_frame)]
    lassign [measure minmax $markers] lower upper
    $markers delete
    lassign $lower xmin ymin
    lassign $upper xmax ymax
    set area 96
    set width [expr {sqrt($area)}]
    set stop [expr {$params(end_frame) + 1}]
    set out [open $output w]
    foreach leaflet {"user2 > 0" "user2 < 0"} {
        for {set x [expr {$xmin + $width}]} {$x < $xmax - $width} {set x [expr {$x + $width}]} {
            for {set y [expr {$ymin + $width}]} {$y < $ymax - $width} {set y [expr {$y + $width}]} {
                # The helper declares ymin before xmin. Keep each origin on its intended axis.
                puts $out [get_count_with_area $area $y $x "($target) and ($leaflet)" top 0 $stop 1]
            }
        }
    }
    close $out
}

# Arguments:
#   directory   Protein-free PC/CL example.gro and example.xtc directory.
#   output      Bundle prefix for coordinates and Tcl reference counts.
# Results:
#   Independent bulk export and reference traces for the first 11 frames.
proc run_bulk_test {directory output} {
    global params
    mol new [file join $directory example.gro] waitfor all
    mol addfile [file join $directory example.xtc] first 0 last 10 waitfor all
    animate delete beg 0 end 0 skip 0 top
    set protein [atomselect top "protein or name BB"]
    if {[$protein num]} {error "Bulk fixture contains protein"}
    $protein delete
    set target "resname CDL1"
    set params(end_frame) 10
    set params(leaflet_sorting_algorithm) 0
    for {set f 0} {$f <= $params(end_frame)} {incr f} {
        frame_leaflet_assignment $target "name GL0" "name C5A1 C5B1 C5A2 C5B2" $f $f
    }
    exportCoordinates [molinfo top] "($target) or name PO4" $output -first 0 -last 10
    write_bulk_reference "($target) and name GL0" "$output.out"
    mol delete top
}

proc load_and_run_test {trajpath groname xtcname config home} {
	cd $trajpath
	mol new $groname
	if {$xtcname != 0} {
		mol addfile $xtcname waitfor all
		animate delete beg 0 end 0 skip 0 top
	}
	polarDensityBin $config
	if {[info exists ::env(DTA_TEST_BUNDLE)]} {
		# Export before deleting the molecule so user2 retains the leaflet assignments.
		global params
		exportCoordinates [molinfo top] [lindex $params(atomsels) 0] $::env(DTA_TEST_BUNDLE) \
			-first $params(start_frame) -last $params(end_frame) -stride $params(dt) \
			-user_fields on
		export_leaflet_reference [lindex $params(atomsels) 0] "$::env(DTA_TEST_BUNDLE)-leaflets"
	}
	mol delete top
	cd $home
}

;# Put your tests below
if {[catch {
	;# ELIC in 95% POPC 5% Cardiolipin membrane
	set path [file normalize [file join $regressionDir "MD_files/rep1/test_vals"]]
	load_and_run_test $path ../example.gro ../example.xtc ${path}/../config_for_regr_test.tcl $regressionDir
    set bulkDir [file join $regressionDir MD_files PC_CL_bulk]
    if {[info exists ::env(DTA_TEST_BUNDLE)]} {
        run_bulk_test $bulkDir "$::env(DTA_TEST_BUNDLE)-bulk"
        puts "Coordinate export succeeded"
    }
} err opts]} {
	puts stderr "Tcl script failed inside VMD:"
    puts stderr $err
    puts stderr [dict get $opts -errorinfo]
}

exit
