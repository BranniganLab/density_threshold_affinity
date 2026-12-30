set scriptDir [file dirname [file normalize [info script]]]
set DTA_path [file normalize [file join $scriptDir "../TCL/polarDensity_for_DTA.tcl"]]
source $DTA_path
if {[info exists ::env(DTA_TEST_BUNDLE)]} {
    source [file join $scriptDir ../TCL/export_coordinates.tcl]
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
		puts "Coordinate export succeeded"
	}
	mol delete top
	cd $home
}

;# Put your tests below
if {[catch {
	;# ELIC in 95% POPC 5% Cardiolipin membrane
	set path [file normalize [file join $scriptDir "MD_files/rep1/test_vals"]]
	load_and_run_test $path ../example.gro ../example.xtc ${path}/../config_for_regr_test.tcl $scriptDir
} err opts]} {
	puts stderr "Tcl script failed inside VMD:"
    puts stderr $err
    puts stderr [dict get $opts -errorinfo]
}

exit
