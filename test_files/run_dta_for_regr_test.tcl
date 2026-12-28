set scriptDir [file dirname [file normalize [info script]]]
set DTA_path [file normalize [file join $scriptDir "../TCL/polarDensity_for_DTA.tcl"]]
source $DTA_path
if {[info exists ::env(DTA_TEST_BUNDLE)]} {
    source [file join $scriptDir ../TCL/export_coordinates.tcl]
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
