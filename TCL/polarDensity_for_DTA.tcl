
package require pbctools

# Utilities shipped with DTA. This is resolved from the location of this
# script, so the command may be run from any working directory. Change this
# line only if using a different installation of the utility files.
set dta_script_dir [file dirname [file normalize [info script]]]
set utils [file normalize [file join $dta_script_dir "utilities"]]


# get_avg_area
#
# Calculates the average area of a molecule in a simulation box.
# Results:
#     float: The average area of the molecule in the simulation box.
proc get_avg_area {} {
    set box [pbc get -all]
    set xbox [list]
    set ybox [list]
    foreach r $box {
        lappend xbox [lindex $r 0]
        lappend ybox [lindex $r 1]
    }
    set x [expr 1.0 * [vecsum $xbox] / [llength $xbox]]
    set y [expr 1.0 * [vecsum $ybox] / [llength $ybox]]
    set avg [expr 1.0 * $x * $y]
    return $avg
}

# RtoD
#
# Converts an angle from radians to degrees
# Arguments:
#   float: an angle in radians
# Outputs:
#   float: the same angle in degrees
proc RtoD {r} {
    global M_PI
    return [expr $r*180.0/$M_PI]
}

# get_theta
#
# Gets the angle from the (x,y) coordinates
# Arguments:
#   float: x position
#   float: y position
# Outputs:
#   float: the angle of the point in degrees relative to the origin
proc get_theta {x y} {
    global M_PI
    set tmp  [expr {atan2($y,$x)}]
    if {$tmp < 0} {
        set theta [expr 2*$M_PI + $tmp]    
    } else {
        set theta $tmp
    }
    return [RtoD $theta]
}

# getAvgHeight
#
# Finds the z coordinate of the center of mass of a selection, averaged over time.
# Arguments:
#   atomselection: The selection you want to measure the z-COM of.
#   int: starting frame.
#   int: ending frame (inclusive).
#   int: time step in frames. default is 1 frame.
# Outputs:
#   float: The average z-value of all the atoms in the selection, weighted by mass.
proc getAvgHeight {sel startFrm endFrm {step 1}} {
    global params
    set z_list {}
    for {set frm $startFrm} {$frm <= $endFrm} {incr frm $step} {
        $sel frame $frm
        $sel update
        lappend z_list [lindex [measure center $sel weight mass] 2]
    }
    return [vecmean $z_list]
}



;#Outputs radial position of TMD centers to file for each leaflet
;#Calculated using the midplane_selstr specified in the config to determine leaflet.
proc output_inclusion_centers {stem} {
    global params
    ;# list for the chain names
    ;# finds the center of the membranes
    set inclusionSel [atomselect top $params(midplane_selstr)]
    set midplane_height [getAvgHeight $inclusionSel $params(start_frame) $params(end_frame)]
    $inclusionSel delete
    ;# calculates the center of mass for subunit alpha helices in both leaflets
    puts "Writing coordinates for [llength $params(chainlist)] chains and [llength $params(helixlist)] helices per chain"
    foreach eq {"<" ">"} eqtxt {"lwr" "upr"} {
        set fout [open [file join $params(output_dir) "${stem}.Protein_coords_${eqtxt}.dat"] w]
        puts $fout  "# chain/occupancy: r_val theta_val ... "
        set warning_text ""
        foreach chnm $params(chainlist) {
            foreach occ $params(helixlist) {
                set sel [atomselect top "(chain ${chnm}) and (occupancy $occ and $params(backbone_selstr)) and (z ${eq} $midplane_height)" frame 0]
                if {[$sel num] != 0} {
                    set com [measure center $sel weight mass]
                    $sel delete
                    set x [lindex $com 0]
                    set y [lindex $com 1]
                    set r [expr sqrt($x*$x+$y*$y)]
                    set theta [get_theta $x $y]
                    puts -nonewline $fout "${chnm}/${occ}: $r $theta "
                } else {
                    set warning_text "${warning_text} ${chnm}/${occ}"
                }
            }
            puts $fout ""
        }
        close $fout
        if {$warning_text ne ""} {
            puts "NOTE: the following chain/occupancy pairs were not found in the ${eqtxt} leaflet:"
            puts $warning_text
        }
    }
}

;# will perform qwrap or pbc wrap, depending on settings and box angles
proc center_and_wrap_system {inpt} {
    global params
    set counter_i 0

    # determine if cell is orthorhombic (requirement of qwrap)
    set pbc_angles [molinfo top get {alpha beta gamma}]
    if {(([lindex $pbc_angles 0]==90.0) && ([lindex $pbc_angles 1]==90.0) && ([lindex $pbc_angles 2]==90.0))} {
        set orthorhombic 1
    } else {
        set orthorhombic 0
    }
    
    set sel [atomselect top "$inpt" frame 0]
    set com [measure center $sel weight mass]

    # tries to recenter box until COM is 0'ed out or proc times out (5 tries)
    while {[expr abs([lindex $com 0])] > 1.0 ||  [expr abs([lindex $com 1])] > 1.0} {
        
        ;# time-out trigger
        if {$counter_i > 5} {
            puts "Script was unable to converge system to (0,0,0)"
            puts "Please check your system visually, there may be"
            puts "unintended artifacts"
            $sel delete
            return
        }
        
        if {($params(use_qwrap)==0) || ($orthorhombic!=1) } {
            ;# use pbc wrap and center at origin
            if {$params(use_qwrap)!=0} {
                puts "qwrap requires orthorhombic cells.\n"
                puts "Running pbc wrap instead and centering system at origin."
            } else {
                puts "Running pbc wrap and centering system at origin."
            }
            pbc wrap -center com -centersel ${inpt} -all
            center_at_origin
        } else {
            ;# use qwrap (automatically centers at origin)
            qwrap centersel "$inpt"
        }

        ;# update the COM and counter
        $sel update
        set com [measure center $sel weight mass]
        incr counter_i
    }

    $sel delete
}

;#determines leaflet based on relative height of specified head and tail beads
proc leaflet_sorter_0 {atsel_in head tail frame_i} {
    #puts "Sorting into leaflets using leaflet_sorter_0"
    set sel_resid [atomselect top "$atsel_in" frame $frame_i]
    set resnames [$sel_resid get resname]
    set resid [$sel_resid get resid]
    if {[llength [lsort -unique $resid]] != 1} {
        error "More than one resid returned from atomselection [$sel_resid text]"
    }

    ;# necessary in case user has selected only part of a lipid with $atsel_in
    set sel_head [atomselect top "resname $resnames and resid $resid and $head" frame $frame_i]
    set sel_tail [atomselect top "resname $resnames and resid $resid and $tail" frame $frame_i]
    
    set head_Z [vecmean [${sel_head} get z]]
    set tail_Z [vecmean [${sel_tail} get z]]
    $sel_head delete
    $sel_tail delete
    
    if {$head_Z < $tail_Z } { 
        $sel_resid set user2 -1
        $sel_resid delete
        return -1 
    } else { 
        $sel_resid set user2 1
        $sel_resid delete
        return 1 
    }
}

;#originally by Liam Sharp; procedure that was used in JCP 2021 for nAChR
;#similar to leaflet_sorter_0 but autoselects head and tail beads 
proc leaflet_sorter_1 {atsel_in frame_i} {
    #puts "Sorting into leaflets using leaflet_sorter_1"
    set sel_resid [atomselect top "$atsel_in" frame $frame_i]

    set resnames [$sel_resid get resname]
    set resid [$sel_resid get resid]
    if {[llength [lsort -unique $resid]] != 1} {
        error "More than one resid returned from atomselection [$sel_resid text]"
    }

    ;# necessary in case user has selected only part of a lipid with $atsel_in
    set sel [atomselect top "resname $resnames and resid $resid" frame $frame_i]
    
    ;# if the lipid has a PA headgroup, its 0th (rather than 1st) bead is PO4
    if { [string range [lsort -unique [$sel get resname]] end-1 end] == "PA" } {
        set ind 0
    } else {
        set ind 1
    }

    set sel_Z [$sel get z]
    $sel delete

    if {[lindex $sel_Z $ind] < [lindex $sel_Z end] } { 
        $sel_resid set user2 -1
        $sel_resid delete
        return -1 
    } else { 
        $sel_resid set user2 1
        $sel_resid delete
        return 1 
    }
    
}

;#originally by Jahmal Ennis, designed for cholesterol 
proc leaflet_sorter_2 {atsel_in refsel_in frame_i} { 
    if {$refsel_in eq "none"} {
        set refsel_com_z 0
    } else {
        set refsel [atomselect top "$refsel_in" frame $frame_i]
        set refsel_com_z [lindex [measure center $refsel weight mass] 2]
        $refsel delete
    }
    set lipidsel [atomselect top "$atsel_in" frame $frame_i]
    set lipid_com_z [lindex [measure center $lipidsel weight mass] 2]

    if {$lipid_com_z < $refsel_com_z} {
        $lipidsel set user2 -1
        $lipidsel delete
        return -1
    } else {
        $lipidsel set user2 1
        $lipidsel delete
        return 1
    }
}

;# originally by Grace Brannigan, named local_midplane2
;# Selects all PO4/GL1/GL2/AM1/AM2 within ~1.4 nm of lipid's COM x,y coordinate.
;# Interprets COM of PO4/GL1/GL2/AM1/AM2 selection z component to be the "local midplane."
;# Compares lipid's COM z component to local midplane and sorts accordingly.
proc leaflet_sorter_3 {atsel_in frame_i} {
    set lipidsel [atomselect top $atsel_in frame $frame_i]
    set local_surfaces [atomselect top "name PO4 GL1 GL2 AM1 AM2 and pbwithin 200 of $atsel_in" frame $frame_i]

    if {[$local_surfaces num] == 0} {
        error "[$local_surfaces text] did not return any atoms on frame ${frame_i}"
    }
    if {[$lipidsel num] == 0} {
        error "[$lipidsel text] did not return any atoms on frame ${frame_i}"
    }

    set lipid_z [lindex [measure center $lipidsel weight mass] 2]
    set local_midplane [lindex [measure center $local_surfaces weight mass] 2]

    $local_surfaces delete

    if {$lipid_z < $local_midplane} {
        $lipidsel set user2 -1
        $lipidsel delete
        return -1
    } else {
        $lipidsel set user2 1
        $lipidsel delete
        return 1
    }
}

;# Determines if the lipid is in the outer or inner leaflet and sets the user2 value accordingly
;# Algorithm is selected by user specifying one of the following options: 
;# 0: determines leaflet based on relative height of specified head and tail beads
;# 1: originally by Liam Sharp; procedure that was used in JCP 2021 for nAChR; similar to leaflet_sorter_0 but autoselects head and tail beads; more appropriate for situations with many species
;# 2: originally by Jahmal Ennis; determines whether the auto-determined headbead is above or below the center of mass of some reference selection; more appropriate for rigid lipids like cholesterol that frequently invert or lie at parallel to the membrane
;# 3: originally by Grace Brannigan and called local_midplane2; selects all PO4/GL1/GL2 beads within a circular region around the lipid, measures the COM, assumes that COM to be the midplane, and sorts lipids based on whether their COM is above or below the midplane.
;# 4: assigns all molecules to the outer leaflet
proc leaflet_detector {atsel_in head tail frame_i leaflet_sorting_algorithm} {
    global params
    if {$leaflet_sorting_algorithm == 0} {
        leaflet_sorter_0 $atsel_in $head $tail $frame_i
    } elseif { $leaflet_sorting_algorithm == 1 } {
        leaflet_sorter_1 $atsel_in $frame_i
    } elseif { $leaflet_sorting_algorithm == 2 } {
        leaflet_sorter_2 $atsel_in $params(leaflet_sorter_2_reference_sel) $frame_i
    } elseif { $leaflet_sorting_algorithm == 3 } {
        leaflet_sorter_3 $atsel_in $frame_i
    } elseif { $leaflet_sorting_algorithm == 4} {
        set sel [atomselect top $atsel_in frame $frame_i]
        $sel set user2 1
        $sel delete
    } else { 
        #default
        leaflet_sorter_1 $atsel_in $frame_i
    }
}


;# Validates that multiple lists are same length. For use before a foreach,
;# which will silently fail if lists are not the same length.
proc validate_equal_length_lists {lists} {
    set expected_len ""
    foreach item $lists {
        set this_len [llength $item]
        if {$expected_len eq ""} {
            set expected_len $this_len
        } elseif {$this_len != $expected_len} {
            error "List length mismatch: $item has length $this_len, expected $expected_len"
        }
    }
}

;# Calculates the total number of lipids and beads of the given selection in each leaflet 
;# Assigns the leaflet to user2 
;# Returns the following list : [["lower" lower_leaflet_beads lower_leaflet_lipids] ["upper" upper_leaflet_beads upper_leaflet_lipids]] 
;# Assumes that lipids are separable by resid.
proc frame_leaflet_assignment {atseltext headname tailname frame_i frame_f {restrict_to_Rmax 0}} {
    global params
    if {$restrict_to_Rmax == 1} {
        set outer_r2 [expr $params(Rmax)**2]
        set sel_to_sort [ atomselect top "($atseltext) and same resid as (x*x + y*y < $outer_r2)"  frame $frame_i]
    } elseif {$restrict_to_Rmax == 0} {
        set sel_to_sort [ atomselect top "$atseltext"  frame $frame_i]
    } else {
        error "restrict_leaflet_sorter_to_Rmax must be 1 or 0"
    }
    if {$frame_f > $params(end_frame)} {
        set frame_f $params(end_frame) 
    }

    set sel_num [llength [lsort -unique [$sel_to_sort get resid] ] ]
    set sel_resid_list [lsort -unique [$sel_to_sort get resid] ]
    set totals {}
    if {$sel_num < 1} {
        # No lipids to sort. Return zeros.
        set totals [list "lower 0 0" "upper 0 0"] 
    } else {
        # Assign user2 values for of each bead of each lipid in the selection.
        foreach sel_resid $sel_resid_list {
            set selstring "(${atseltext}) and (resid $sel_resid)"
            leaflet_detector $selstring $headname $tailname $frame_i $params(leaflet_sorting_algorithm)
        }

        if {$frame_i < $params(end_frame)} {
            # Copy leaflet values from $frame_i to all frames between $frame_i and 
            # $frame_f. Use index numbers for this, since $sel is based off of a 
            # radial shell when $restrict_to_Rmax is on.
            set leaflet_list [$sel_to_sort get user2] 
            set sel_to_update [atomselect top "index [$sel_to_sort get index]"]
            for {set unsorted_frame [expr $frame_i + 1]} {$unsorted_frame <= $frame_f} {incr unsorted_frame} {
                $sel_to_update frame $unsorted_frame
                $sel_to_update update
                $sel_to_update set user2 $leaflet_list
            }
            $sel_to_update delete
        }

        # Count the number of lipids and the number of beads in each leaflet.
        foreach leaf [list  "(user2<0)" "(user2>0)"] txtstr [list "lower" "upper"] {
            set leaf_sel [ atomselect top "(${atseltext}) and $leaf"  frame $frame_i]
            set num_beads [$leaf_sel num]
            set num_lipids [llength [lsort -unique [$leaf_sel get resid] ]]
            lappend totals [list $txtstr $num_beads $num_lipids]
            $leaf_sel delete
        }
    }
    $sel_to_sort delete
    return $totals
}

;# Calculates the total number of lipids and beads of the given selection in each leaflet 
;# Returns the following list : [["lower" lower_leaflet_beads lower_leaflet_lipids] ["upper" upper_leaflet_beads upper_leaflet_lipids]] 
proc trajectory_leaflet_assignment {atseltext headname tailname} { 
    global params
    set num_reassignments 0
    if {[lsearch -exact "0 1 2 3 4" $params(leaflet_sorting_algorithm)] == -1} {
        puts "Option $params(leaflet_sorting_algorithm) not recognized as a leaflet sorting option. Defaulting to option 1."
    } elseif {$params(leaflet_sorting_algorithm) == 2} {
        if {$params(leaflet_sorter_2_reference_sel) eq "none"} {
                puts "No reference selection provided for leaflet sorter 2."
                puts "Defaulting to z=0 as the reference height to sort by."
        }
    }
    for {set update_frame $params(start_frame)} {$update_frame <= $params(end_frame)} {incr update_frame $params(leaflet_reassign_interval)} {
        frame_leaflet_assignment $atseltext $headname $tailname $update_frame [expr $update_frame + $params(leaflet_reassign_interval)] $params(restrict_leaflet_sorter_to_Rmax)
        incr num_reassignments
    }
    puts "Checked for leaflet reassignments $num_reassignments times."
}
    
;#Reinitializes the user2 value for selected beads in selected frames 
proc clean_leaflet_assignments {atseltext} {
    global params
    set sel [ atomselect top "$atseltext"]
    set selnum [$sel num]

    for {set update_frame $params(start_frame)} {$update_frame <= $params(end_frame)} {incr update_frame} {
        $sel frame $update_frame
        $sel set user2 [lrepeat $selnum 0.0]
        puts "Cleaning $selnum beads of leaflet assignments in frame $update_frame"
    }
    $sel delete
}
    
#test to see if two floats are evenly divisible. Return 1 if evenly divisible.
#Return 0 if not evenly divisible.
proc test_if_evenly_divisible {dividend divisor} {
    set tolerance 1.0e-12
    set q [expr {$dividend / double($divisor)}]
    return [expr {abs($q - round($q)) <= $tolerance}]
}
    
#write radial and theta bin output to file 
proc output_bins {fl  ri rf bins} {
    global params
    puts -nonewline $fl "[format {%0.2f} $ri]  [format {%0.2f} $rf] [format {%0.2f} $params(dtheta)]  " 
    puts $fl "$bins" 
}

# histogram
#
# Turn a list of bin indices into a histogram.
# Arguments:
#   list: a list of bin indices that should be aggregated into a histogram.
#   int: the total number of bins.
# Outputs:
#   list: the number of times each index appearred in $bins
proc histogram {indices numBins} {
    global params
    # set all bins counts to 0
    set binCounts [lrepeat $numBins 0.0]
    foreach binIndex $indices {
        #increment the count for that bin index
        lset binCounts $binIndex [expr {[lindex $binCounts $binIndex] + 1.0}]
    }
    return $binCounts
}

# assignBins
#
# The inner-most 'loop' of the histogramming algorithm: a loop that assigns an
# angular (theta) and radial (r) bin to each lipid atom (or bead) occupying one
# radial shell in one frame. Angular bin numbers are saved to each atom's
# "user" field and returned in a list. Radial bin numbers are saved to each 
# atom's "user3" field, but not returned.
# Arguments:
#    str: The atomselection text for every atom (bead) of interest in the
#        radial shell on a single frame.
#    int: The number of angular bins.
#    int: The index of the current radial shell. 
# Outputs:
#    list: angular bins of all lipid atoms in the shell-frame.
# Side Effects:
#    Angular bin information is saved to each atom's (bead's) "user" field.
#    Radial bin information is saved to each atom's (bead's) "user3" field.
proc assignBins {atsel numAngularBins radialIndex} {
    set angularStepSize [expr 360.0 / $numAngularBins]
    set x_list [$atsel get x]
    set y_list [$atsel get y]
    set theta_bin_list ""
    foreach x $x_list y $y_list {
        set theta [get_theta $x $y]
        # modulo is necessary to guard against edge case
        lappend theta_bin_list [expr {int($theta/$angularStepSize) % $numAngularBins}]
    }
    $atsel set user $theta_bin_list
    if {[$atsel num] > 0} {
        $atsel set user3 [lrepeat [$atsel num] $radialIndex]
    }
    return $theta_bin_list
}

# histogramAllFramesOfShell
#
# The middle nested loop of the histogramming algorithm: a loop over all frames
# for a given radial shell. Lipid atoms (beads) are assigned an angular bin and
# then bin indices are histogrammed to generate a list of counts per bin per 
# leaflet. Individual frame histograms are output to file and a running total
# histogram is returned at the end of the loop.
# Arguments:
#    str: The atomselection text for every atom (bead) of interest in the
#        radial shell.
#    int: The frame number from which to start the loop.
#    int: The frame upon which to end the loop (inclusive).
#    float: The lower radial coordinate of the bin edge.
#    float: The upper radial coordinate of the bin edge.
#    channel: The counts output file.
#    int: The index of the radial shell.
#    str/float: '-1.0' for lower leaflet / 1.0 for upper leaflet. Single quotes
#        are required for VMD to correctly parse the negative sign.
# Outputs:
#    list: angular bin counts for this shell, histogrammed and summed over time.
# Side Effects:
#    Prints each shell-frame histogram to file.
#    Bin information is saved to user fields (via assignBins).
# Warnings:
#    If $shellSelText's atomselection contains lipids which have not been assigned
#        to a leaflet.
proc histogramAllFramesOfShell {shellSelText startFrame endFrame shellStart shellEnd outfile radialIndex leafletID} {
    global params
    set totalBinCounts [lrepeat $params(Ntheta) 0]
    set shellSel [atomselect top "$shellSelText and (user2 $leafletID)"]
    set errorCheck [atomselect top "($shellSelText) and not (user2 1.0 '-1.0')"]
    for {set frm $startFrame} {$frm <= $endFrame} {incr frm $params(dt)} {
        $shellSel frame $frm
        $shellSel update
        $errorCheck frame $frm
        $errorCheck update
        if {[$errorCheck num] != 0} {
            set indx [$errorCheck get index]
            puts "WARNING: lipid atom(s) $indx did not get assigned a leaflet for frame $frm"
        }
        set unorderedBins [assignBins $shellSel $params(Ntheta) $radialIndex]
        set histogrammedCounts [histogram $unorderedBins $params(Ntheta)]
        output_bins $outfile $shellStart $shellEnd $histogrammedCounts
        set totalBinCounts [vecadd $totalBinCounts $histogrammedCounts]
    }
    $shellSel delete
    $errorCheck delete
    return $totalBinCounts
}

# calculateAvgCountsByShell
#
# The outer loop of the 3 nested histogramming loops. 
# Unintuitively, the outermost loop is over radial shells, then the middle loop
# is over frames, and the inner most loop is over atoms/beads in the shell. 
# This odd construction improves efficiency: the radial atomselections can be 
# created using radial coordinates, and then updated for each new frame in the
# middle loop. There is no equivalent option for an angular "within" so angular
# histogramming occurs more traditionally via a loop over atoms/beads.
# Arguments:
#    str: The atomselection text for every atom (bead) of interest (both leaflets).
#    channel: The output file corresponding to the Lower leaflet counts.
#    channel: The output file corresponding to the Upper leaflet counts.
#    channel: The output file corresponding to the Lower leaflet average counts.
#    channel: The output file corresponding to the Upper leaflet average counts.
# Side Effects:
#    Prints time-averaged counts for each shell to the average counts files.
#    Prints each shell-frame histogram to counts file (via histogramAllFramesOfShell).
#    Bin information is saved to user fields (via assignBins).
proc calculateAvgCountsByShell {atselText lowerCountsOutfile upperCountsOutfile lowerAvgOutfile upperAvgOutfile} {
    global params
    set numSamples [expr {int(ceil(double($params(end_frame) - $params(start_frame) + 1.0) / $params(dt)))}]
    foreach leafletID "'-1.0' 1.0" countsOutfile [list $lowerCountsOutfile $upperCountsOutfile] avgCountsOutfile [list $lowerAvgOutfile $upperAvgOutfile] leafletStr "inner outer" {
        set radialIndex 0
        for {set ri $params(Rmin)} {$ri<$params(Rmax)} {set ri [expr $ri + $params(dr)]} {
            set rf [expr $ri + $params(dr)]
            puts "Now on $leafletStr leaflet shell {$ri $rf}"
            set ri2 [expr $ri*$ri]
            set rf2 [expr $rf*$rf]
            set shellSelText "($atselText) and ((x*x + y*y < $rf2) and  (x*x + y*y > $ri2))"
            set totalHistogram [histogramAllFramesOfShell $shellSelText $params(start_frame) $params(end_frame) $ri $rf $countsOutfile $radialIndex $leafletID]
            set timeAvg [vecscale $totalHistogram [expr 1.0 / (1.0 * $numSamples)]]
            output_bins $avgCountsOutfile $ri $rf "$timeAvg"
            incr radialIndex
        }
    }
}

proc set_parameters { config_file_script } {
    global params
    array unset params
    global params
    array set params {
        leaflet_sorting_algorithm 1
        leaflet_sorter_2_reference_sel "none"
        center_and_align 0
        use_qwrap 0
        dt 1
        leaflet_reassign_interval 1
        start_frame 0  
        backbone_selstr "name BB" 
        protein_selstr "name BB SC1 to SC4"
        atomsels {"resname POPG"}
        headnames {"name PO4"}
        tailnames {"name C4A C4B"}
        chainlist {A B C D E}
        helixlist {1 2 3 4}
        helix_assignment_script "assign_helices_ELIC_general.tcl" 
        midplane_selstr "occupancy 1 to 4"        
        Rmax 20.
        Rmin 0.
        dr 5 
        Ntheta 50
        restrict_leaflet_sorter_to_Rmax 0
        filename_stems {"POPG"}
        output_dir .
    }
    set nframes [molinfo top get numframes] 
    array set params [list end_frame [expr $nframes - 1]]

    set param_name_list [lsort -dictionary [array names params]]
    set output_dir $params(output_dir)
    source $config_file_script
    set unread_params {}
    puts "------------Configuration Parameters------------"
    foreach param_name $param_name_list {
        if {[info exists $param_name]} {
            set param_value [set $param_name] 
            array set params [list $param_name $param_value]
            puts "$param_name: $params($param_name)"
        } else {
            lappend unread_params $param_name
        }
    }
    foreach param_name $unread_params {
        puts "Warning: No value of parameter $param_name was read from the config file. Using the default value of $params($param_name)."         
    }
    puts "------------------------------------------------"
    array set params [list dtheta [expr 360.0/(1.0*($params(Ntheta)))]]
    return params
}





### polarDensity Function ###


;#The main function that initializes, constructs the densities for each lipid selection, and outputs to file. 

proc polarDensityBin { config_file_script } { 
    ;#read parameters
    global params
    global utils
    set_parameters $config_file_script
    set output_dir $params(output_dir)
    if {![file isdirectory $output_dir] || ![file writable $output_dir]
        || ($::tcl_platform(platform) eq "unix" && ![file executable $output_dir])} {
        error "output_dir must be an existing, writable directory: '$output_dir'"
    }
    set params(output_dir) [file normalize $output_dir]
    source $utils/BinTools.tcl

    ;# check to make sure Rmax is evenly divisible by dr.
    if {[test_if_evenly_divisible [expr $params(Rmax) - $params(Rmin)] $params(dr)] != 1} {
        error "(Rmax - Rmin) must be evenly divisible by dr."
    }
    if {$params(use_qwrap) == 1} {load $utils/qwrap.so}

    if {$params(leaflet_sorting_algorithm) == 0} {
        validate_equal_length_lists [list $params(atomsels) $params(filename_stems) $params(headnames) $params(tailnames)]
    } else {
        validate_equal_length_lists [list $params(atomsels) $params(filename_stems)]
    }

    foreach stem $params(filename_stems) {
        if {[file pathtype $stem] ne "relative" || [file tail $stem] ne $stem} {
            error "filename_stems entries must be plain filename stems without directory components: '$stem'"
        }
    }

    source $params(helix_assignment_script)
    foreach atseltext $params(atomsels) stem $params(filename_stems) headname $params(headnames) tailname $params(tailnames) {
        ;# make sure the atomselection exists
        set sel [atomselect top "$atseltext"]
        set sel_num [$sel num]
        $sel delete
        if {$sel_num == 0} {
            error "No lipid of matching atomselection text $atseltext"
        }

        set nframes [molinfo top get numframes]
        if { $params(start_frame) >= $nframes } {
            error "Error: specified start frame $params(start_frame) exceeds final frame [expr $nframes - 1]" 
        }
        if { $params(end_frame) >= $nframes } {
            puts "Warning: specified end frame $params(end_frame) is greater than number of frames; setting end frame to [expr $nframes - 1]" 
            set params(end_frame) [expr $nframes - 1]
        }

        if {$params(center_and_align) == 1} {
            ;# wraps and centers system at origin
            center_and_wrap_system "occupancy $params(helixlist) and $params(backbone_selstr)"
            ;# aligns protein
            Align "occupancy $params(helixlist) and $params(backbone_selstr)"
        }
        ;# outputs protein positions
        output_inclusion_centers $stem

        set area [get_avg_area]

        puts "Atomselection:\t$atseltext"
        set low_f [open [file join $params(output_dir) "${stem}.low.dat"] w]
        set upp_f [open [file join $params(output_dir) "${stem}.upp.dat"] w]
        set low_f_avg [open [file join $params(output_dir) "${stem}.low.avg.dat"] w]
        set upp_f_avg [open [file join $params(output_dir) "${stem}.upp.avg.dat"] w]
        set totals [frame_leaflet_assignment $atseltext $headname $tailname $params(end_frame) $params(end_frame)]   
        
        foreach lu [list $low_f $upp_f] avgfile [list $low_f_avg $upp_f_avg] leaf_total $totals {
            set leaflet_str [lindex $leaf_total 0]
            set expected_beads [lindex $leaf_total 1]
            set expected_lipids [lindex $leaf_total 2]
            set expected_bead_density [expr 1.0 * $expected_beads/$area]
                puts "#Selection name $stem in $leaflet_str leaflet: ${expected_lipids} molecules, Num beads : ${expected_beads} beads,  Average Area : [format {%0.0f} $area] A^2, Expected Bead Density : [format {%0.5f} [expr $expected_bead_density]]/A^2, dr*dtheta : [format {%0.5f} [expr $params(dr)*[DtoR $params(dtheta)]]] "
                puts $lu "#Selection name $stem in $leaflet_str leaflet: ${expected_lipids} molecules, Num beads : ${expected_beads} beads,  Average Area : [format {%0.0f} $area] A^2, Expected Bead Density : [format {%0.5f} [expr $expected_bead_density]]/A^2, dr*dtheta : [format {%0.5f} [expr $params(dr)*[DtoR $params(dtheta)]]] "
                puts $avgfile "#Selection name $stem in $leaflet_str leaflet: ${expected_lipids} molecules, Num beads : ${expected_beads} beads,  Average Area : [format {%0.0f} $area] A^2, Expected Bead Density : [format {%0.5f} [expr $expected_bead_density]]/A^2, dr*dtheta : [format {%0.5f} [expr $params(dr)*[DtoR $params(dtheta)]]] "
        }
        puts "Processing frames, starting at frame $params(start_frame) and ending at frame $params(end_frame)."
        trajectory_leaflet_assignment $atseltext $headname $tailname   
        ;#the core calculation 
        calculateAvgCountsByShell $atseltext $low_f $upp_f $low_f_avg $upp_f_avg  
        
        close $low_f
        close $upp_f
        close $low_f_avg
        close $upp_f_avg
    }
}    
