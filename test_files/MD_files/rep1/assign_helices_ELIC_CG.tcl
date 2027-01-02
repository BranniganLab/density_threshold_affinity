set selall [atomselect top {all}]
$selall set occupancy 0.0
$selall set user 0.0
$selall set chain "X"
$selall delete

set helix_code_list [list 1 2 3 4]
set proBeads [atomselect top "name BB SC1 to SC4"]
set nProtein [expr [$proBeads num]/3892]
$proBeads delete


set M1_start    201
set M1_end	    226
set M2_start    228
set M2_end	250
set M3_start	260
set M3_end	285
set M4_start	293
set M4_end	320

# Each subunit is contiguous in atom order and restarts its resid numbering.
set tmd [atomselect top "resid $M1_start to $M4_end and (name BB SC1 to SC4)"]
set chainIds {E D C B A}
set chains {}
set previous $M1_start
set subunit 0
foreach id [$tmd get resid] {
    if {$id < $previous} {incr subunit}
    lappend chains [lindex $chainIds $subunit]
    set previous $id
}
if {$subunit != [llength $chainIds] - 1} {
    error "Expected five ELIC subunits with repeated resid numbering"
}
$tmd set chain $chains
$tmd delete

[atomselect top "resid $M1_start to $M1_end and name BB SC1 to SC4"] set occupancy 1
[atomselect top "resid $M2_start to $M2_end and name BB SC1 to SC4"] set occupancy 2
[atomselect top "resid $M3_start to $M3_end and name BB SC1 to SC4"] set occupancy 3
[atomselect top "resid $M4_start to $M4_end and name BB SC1 to SC4"] set occupancy 4
