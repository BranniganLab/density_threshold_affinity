# Source in VMD after preparing the molecule. See coordinate_export.md.
set ::coordinateExportVersionFile [file join [file dirname [file normalize [info script]]] .. python dta _version.py]

proc jsonString {value} {
    set escapes [list \\ \\\\ \" \\\"]
    for {set i 0} {$i < 32} {incr i} {
        lappend escapes [format %c $i] [format {\u%04x} $i]
    }
    return "\"[string map $escapes $value]\""
}

proc csvRow {fields} {
    set row {}
    foreach field $fields {
        lappend row "\"[string map [list {"} {""}] $field]\""
    }
    return [join $row ,]
}

# Time is optional because some input formats lack reliable timestamps.
# time0 is the time of VMD frame zero. dt is per loaded frame before striding.
proc exportCoordinates {molid selection directory args} {
    set n [molinfo $molid get numframes]
    array set opt [list -first 0 -last [expr {$n - 1}] -stride 1 -time0 0 -dt {} -preparation {}]
    if {[llength $args] % 2} {error "Expected option/value pairs"}
    foreach {key value} $args {
        if {![info exists opt($key)]} {error "Unknown option $key"}
        set opt($key) $value
    }
    foreach key {-first -last -stride} {
        if {![string is integer -strict $opt($key)]} {error "Expected integer for $key"}
        set opt($key) [expr {int($opt($key))}]
    }
    if {$opt(-first) < 0 || $opt(-last) >= $n || $opt(-last) < $opt(-first) || $opt(-stride) < 1} {
        error "Invalid frame range or stride for $n loaded frames"
    }
    if {$opt(-dt) ne "" && !($opt(-dt) > 0 && $opt(-dt) < Inf && abs($opt(-time0)) < Inf)} {
        error "Expected positive finite -dt and finite -time0 in ps"
    }
    if {[file exists $directory]} {error "Output already exists: $directory"}
    set directory [file normalize $directory]
    set tmp "$directory.partial.[pid]"
    if {[file exists $tmp]} {error "Staging directory already exists: $tmp"}
    set channels {}
    set version unknown
    if {[file readable $::coordinateExportVersionFile]} {
        set fh [open $::coordinateExportVersionFile r]
        regexp {__version__\s*=\s*"([^"]+)"} [read $fh] match version
        close $fh
    }

    # Evaluate membership once. Changing frames must never reorder the atom rows.
    set sel [atomselect $molid $selection frame $opt(-first)]
    set failed [catch {
        set count [$sel num]
        if {!$count} {error "Selection contains no atoms"}
        file mkdir $tmp
        foreach name {atoms.csv frames.csv coordinates.bin metadata.json} {
            set out($name) [open [file join $tmp $name] w]
            lappend channels $out($name)
            fconfigure $out($name) -translation lf -encoding utf-8
        }
        fconfigure $out(coordinates.bin) -translation binary
        set fields {index resid residue fragment resname name chain segname mass occupancy}
        puts $out(atoms.csv) [join $fields ,]
        foreach row [$sel get $fields] {
            puts $out(atoms.csv) [csvRow $row]
        }
        puts $out(frames.csv) "frame,time_ps,a,b,c,alpha,beta,gamma"
        set time ""
        set frames 0
        for {set f $opt(-first)} {$f <= $opt(-last)} {incr f $opt(-stride)} {
            $sel frame $f
            set xyz [concat {*}[$sel get {x y z}]]
            if {[llength $xyz] != 3 * $count} {error "Invalid coordinates at frame $f"}
            puts -nonewline $out(coordinates.bin) [binary format r* $xyz]
            set cell [molinfo $molid get {a b c alpha beta gamma} frame $f]
            if {$opt(-dt) ne ""} {set time [expr {$opt(-time0) + $f * double($opt(-dt))}]}
            puts $out(frames.csv) "$f,$time,[join $cell ,]"
            incr frames
        }

        set paths {}
        foreach path [lindex [molinfo $molid get filename] 0] {
            lappend paths [jsonString $path]
        }
        set metadata [dict create \
            format_version 1 \
            dta_version [jsonString $version] \
            source_files [format {[%s]} [join $paths ", "]] \
            selection [jsonString $selection] \
            preparation [jsonString $opt(-preparation)] \
            first [format %d $opt(-first)] \
            last [format %d $opt(-last)] \
            stride [format %d $opt(-stride)] \
            n_atoms $count \
            n_frames $frames \
            dtype [jsonString "<f4"] \
            shape [format {[%d, %d, 3]} $frames $count] \
            order [jsonString "C"] \
            axes [jsonString "xyz"] \
            length_unit [jsonString "angstrom"] \
            angle_unit [jsonString "degree"] \
            time_unit [jsonString "ps"]]

        set fields {}
        dict for {key value} $metadata {
            lappend fields "  [jsonString $key]: $value"
        }
        set body [join $fields ",\n"]
        puts $out(metadata.json) "{\n$body\n}"

        foreach ch $channels {close $ch}
        file rename $tmp $directory
    } message options]
    $sel delete
    if {$failed} {
        foreach ch $channels {catch {close $ch}}
        file delete -force $tmp
        return -options $options $message
    }
    return $directory
}
