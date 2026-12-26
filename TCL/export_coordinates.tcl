# Source in VMD after preparing the molecule. See coordinate_export.md.
set ::coordinateExportVersionFile [file join [file dirname [file normalize [info script]]] .. python dta _version.py]

# exportCoordinates
#
# Export a prepared VMD molecule without changing its alignment or wrapping.
# Selection membership is fixed at the first exported frame so every XYZ
# triplet corresponds to the same row of atom_properties.csv throughout the export.
#
# Arguments:
#   molid       VMD molecule ID with the desired trajectory already loaded.
#   selection   Any VMD atom selection. For membrane analysis, include the
#               full protein and all beads of every membrane lipid. A spatial
#               selection misses lipids that enter the region after -first.
#               Apply radial cutoffs per frame during analysis instead.
#   directory   New output directory. Existing paths are rejected.
# Options:
#   -first, -last   Inclusive loaded frame indices (default: all frames).
#   -stride         Positive step between exported frames (default: 1).
#   -dt             Picoseconds per loaded frame before striding. Omit to
#                   leave time_ps blank in frame_properties.csv.
#   -time0          Time of loaded frame zero in ps (default: 0).
#   -user_fields    Export user, user2, user3 and user4 per atom (default: off).
#   -preparation    Optional note describing how the molecule was prepared.
# Results:
#   Return the normalized directory path after closing all output files.
#   On failure, discard the staged output and propagate the error.
proc exportCoordinates {molid selection directory args} {
    set options [coordinateExportOptions $molid {*}$args]
    if {[file exists $directory]} {error "Output already exists: $directory"}
    set directory [file normalize $directory]
    set tmp "$directory.partial.[pid]"
    if {[file exists $tmp]} {error "Staging directory already exists: $tmp"}

    set channels {}
    set sel [atomselect $molid $selection frame [dict get $options -first]]
    set failed [catch {
        set count [$sel num]
        if {!$count} {error "Selection contains no atoms"}

        # Keep channel ownership here so partial opens can be cleaned up.
        file mkdir $tmp
        set files {atom_properties.csv frame_properties.csv coordinates.bin coordinate_export.json}
        set userChannel ""
        if {[dict get $options -user_fields]} {lappend files user_fields.bin}
        foreach name $files {
            set out($name) [open [file join $tmp $name] w]
            lappend channels $out($name)
            fconfigure $out($name) -translation lf -encoding utf-8
        }
        fconfigure $out(coordinates.bin) -translation binary
        if {[info exists out(user_fields.bin)]} {
            set userChannel $out(user_fields.bin)
            fconfigure $userChannel -translation binary
        }

        writeExportAtoms $out(atom_properties.csv) $sel
        set frames [writeExportFrames $out(frame_properties.csv) $out(coordinates.bin) \
            $userChannel $molid $sel $count $options]
        writeExportMetadata $out(coordinate_export.json) $molid $selection $options $count $frames

        foreach ch $channels {close $ch}
        file rename $tmp $directory
    } message details]
    $sel delete
    if {$failed} {
        foreach ch $channels {catch {close $ch}}
        file delete -force $tmp
        return -options $details $message
    }
    return $directory
}

# coordinateExportOptions
#
# Apply defaults and validate frame bounds and timing before opening files.
# Arguments:
#   molid   VMD molecule ID used to determine the loaded frame count.
#   args    Option/value pairs documented by exportCoordinates.
# Results:
#   Return a dictionary of validated options keyed by their command flags.
proc coordinateExportOptions {molid args} {
    set n [molinfo $molid get numframes]
    array set opt [list -first 0 -last [expr {$n - 1}] -stride 1 -time0 0 -dt {} \
        -preparation {} -user_fields 0]
    if {[llength $args] % 2} {error "Expected option/value pairs"}
    foreach {key value} $args {
        if {![info exists opt($key)]} {error "Unknown option $key"}
        set opt($key) $value
    }
    if {![string is boolean -strict $opt(-user_fields)]} {
        error "Expected a boolean for -user_fields"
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
    return [array get opt]
}

# writeExportAtoms
#
# Write the static atom table in the same order used for coordinates.
# Arguments:
#   channel   Open text channel for atom_properties.csv.
#   sel       VMD atom selection command at the first exported frame.
# Results:
#   Write a header and one CSV row per atom. Leave the channel open.
proc writeExportAtoms {channel sel} {
    set fields {index resid residue fragment resname name chain segname mass occupancy}
    puts $channel [join $fields ,]
    foreach row [$sel get $fields] {
        puts $channel [csvRow $row]
    }
}

# writeExportFrames
#
# Stream one frame at a time without reevaluating selection membership.
# Arguments:
#   frameChannel   Open text channel for frame indices, times and cell data.
#   xyzChannel     Open binary channel for little-endian float32 XYZ triplets.
#   userChannel    Binary channel for user through user4, or empty to skip.
#   molid          VMD molecule ID supplying the periodic cell.
#   sel            Fixed VMD atom selection command advanced by this procedure.
#   count          Expected number of atoms per frame.
#   options        Dictionary returned by coordinateExportOptions.
# Results:
#   Return the number of frames written. Leave all channels open and the
#   selection at the last exported frame.
proc writeExportFrames {frameChannel xyzChannel userChannel molid sel count options} {
    array set opt $options
    puts $frameChannel "frame,time_ps,a,b,c,alpha,beta,gamma"
    set time ""
    set frames 0
    for {set f $opt(-first)} {$f <= $opt(-last)} {incr f $opt(-stride)} {
        $sel frame $f
        set xyz [concat {*}[$sel get {x y z}]]
        if {[llength $xyz] != 3 * $count} {error "Invalid coordinates at frame $f"}
        puts -nonewline $xyzChannel [binary format r* $xyz]
        if {$userChannel ne ""} {
            set values [concat {*}[$sel get {user user2 user3 user4}]]
            if {[llength $values] != 4 * $count} {error "Invalid user fields at frame $f"}
            puts -nonewline $userChannel [binary format r* $values]
        }

        set cell [molinfo $molid get {a b c alpha beta gamma} frame $f]
        if {$opt(-dt) ne ""} {set time [expr {$opt(-time0) + $f * double($opt(-dt))}]}
        puts $frameChannel "$f,$time,[join $cell ,]"
        incr frames
    }
    return $frames
}

# writeExportMetadata
#
# Record the source files, preparation and binary layout of a completed export.
# Arguments:
#   channel     Open text channel for coordinate_export.json.
#   molid       VMD molecule ID supplying the source filenames.
#   selection   Original VMD selection text.
#   options     Dictionary returned by coordinateExportOptions.
#   count       Number of atoms in each coordinate frame.
#   frames      Actual number of exported frames after striding.
# Results:
#   Write one JSON object and leave the channel open.
proc writeExportMetadata {channel molid selection options count frames} {
    array set opt $options
    set version unknown
    if {[file readable $::coordinateExportVersionFile]} {
        set fh [open $::coordinateExportVersionFile r]
        regexp {__version__\s*=\s*"([^"]+)"} [read $fh] match version
        close $fh
    }

    set paths {}
    foreach path [lindex [molinfo $molid get filename] 0] {
        lappend paths [jsonString $path]
    }
    set metadata [dict create \
        format_version 2 \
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

    if {$opt(-user_fields)} {
        dict set metadata user_fields {["user", "user2", "user3", "user4"]}
        dict set metadata user_shape [format {[%d, %d, 4]} $frames $count]
    }

    set fields {}
    dict for {key value} $metadata {
        lappend fields "  [jsonString $key]: $value"
    }
    set body [join $fields ",\n"]
    puts $channel "{\n$body\n}"
}

# jsonString
#
# Arguments:
#   value   Text to encode as a JSON string.
# Results:
#   Return quoted text with backslashes, quotes and control characters escaped.
proc jsonString {value} {
    set escapes [list \\ \\\\ \" \\\"]
    for {set i 0} {$i < 32} {incr i} {
        lappend escapes [format %c $i] [format {\u%04x} $i]
    }
    return "\"[string map $escapes $value]\""
}

# csvRow
#
# Arguments:
#   fields   Ordered list of values for one CSV record.
# Results:
#   Return comma-separated quoted fields with embedded quotes doubled.
#   The caller supplies the terminating newline.
proc csvRow {fields} {
    set row {}
    foreach field $fields {
        lappend row "\"[string map [list {"} {""}] $field]\""
    }
    return [join $row ,]
}
