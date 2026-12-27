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
#   -user_fields    Export populated VMD user fields per atom (default: off).
#   -preparation    Optional note describing how the molecule was prepared.
# Results:
#   Return the normalized directory path after closing all output files.
#   On failure, discard the staged output and propagate the error.
proc exportCoordinates {molid selection directory args} {
    set options [validateExportArguments $molid {*}$args]
    if {[file exists $directory]} {error "Output already exists: $directory"}
    set directory [file normalize $directory]
    set tmp "$directory.partial.[pid]"
    if {[file exists $tmp]} {error "Staging directory already exists: $tmp"}

    set channels {}
    set sel [atomselect $molid $selection frame [dict get $options -first]]
    set failed [catch {
        set count [$sel num]
        if {!$count} {error "Selection contains no atoms"}

        set files [dict create atom_properties atom_properties.csv \
            frame_properties frame_properties.csv coordinates coordinates.bin]
        set fields {}
        if {[dict get $options -user_fields]} {
            set fields [detectPopulatedUserFields $sel $options]
        }
        if {[llength $fields]} {dict set files user_fields user_fields.bin}
        dict set options fields $fields

        set plan [calculateExpectedFileSizes $count $options]
        dict set plan files $files
        printExportSummary $plan $options
        file mkdir $tmp
        set out(user_fields) ""
        dict for {key name} [dict merge $files {metadata coordinate_export.json}] {
            set out($key) [open [file join $tmp $name] w]
            lappend channels $out($key)
            if {[dict exists $plan bytes $key]} {
                fconfigure $out($key) -translation binary
            } else {
                fconfigure $out($key) -translation lf -encoding utf-8
            }
        }

        set atoms [writeAtomProperties $out(atom_properties) $sel]
        set frames [writeFramePropertiesAndBinaryData $out(frame_properties) $out(coordinates) \
            $out(user_fields) $molid $sel $count $options]
        writeExportMetadata $out(metadata) $molid $selection $options $plan

        foreach ch $channels {close $ch}
        validateCoordinateExport $tmp $plan $atoms $frames
        file rename $tmp $directory
    } message details]
    $sel delete
    if {$failed} {
        foreach ch $channels {catch {close $ch}}
        file delete -force $tmp
        return -options $details $message
    }
    puts "Export complete. Saved $frames frames to $directory"
    if {[dict get $options -user_fields] && ![llength $fields]} {
        puts stderr "WARNING: All user fields were zero across all selected atoms and exported frames. Skipped user_fields.bin."
    }
    return $directory
}

# validateExportArguments
#
# Apply defaults and validate frame bounds and timing before opening files.
# Arguments:
#   molid   VMD molecule ID used to determine the loaded frame count.
#   args    Option/value pairs documented by exportCoordinates.
# Results:
#   Return a dictionary of validated options keyed by their command flags.
proc validateExportArguments {molid args} {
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

# detectPopulatedUserFields
#
# Determine a fixed field order before writing any frames. A late nonzero
# value keeps the entire field, including zeros in earlier frames.
# Arguments:
#   sel       Fixed VMD selection at the first exported frame.
#   options   Dictionary returned by validateExportArguments.
# Results:
#   Return populated names in VMD order, or an empty list if all values are zero.
#   Restore the selection to the first frame for the static atom table.
proc detectPopulatedUserFields {sel options} {
    array set opt $options

    set fields {user user2 user3 user4}
    set active {}
    for {set f $opt(-first)} {$f <= $opt(-last)} {incr f $opt(-stride)} {
        $sel frame $f
        foreach field $fields {
            if {$field in $active} {continue}
            if {[lsearch -exact -real -not [$sel get $field] 0] >= 0} {
                lappend active $field
            }
        }
        if {[llength $active] == 4} {break}
    }
    $sel frame $opt(-first)
    return [lsort $active]
}

# calculateExpectedFileSizes
#
# Compute the expected row counts and binary storage before writing.
# Arguments:
#   count     Number of selected atoms per frame.
#   options   Validated export options including populated field names.
# Results:
#   Return a dictionary containing the atom and frame counts and the
#   expected byte count for each enabled binary output.
proc calculateExpectedFileSizes {count options} {
    array set opt $options
    set frames [expr {1 + ($opt(-last) - $opt(-first)) / $opt(-stride)}]
    set bytes [dict create coordinates [expr {12 * $count * $frames}]]
    set width [llength $opt(fields)]
    if {$width} {
        dict set bytes user_fields [expr {4 * $width * $count * $frames}]
    }
    return [dict create atoms $count frames $frames bytes $bytes]
}

# printExportSummary
#
# Summarize the export before writing begins.
# Arguments:
#   plan      Expected counts and byte sizes plus the export filenames.
#   options   Validated options used to build the plan.
# Results:
#   Print atom and frame counts, stride, user field status and estimated
#   binary storage to the console. The estimate excludes CSV and JSON files.
proc printExportSummary {plan options} {
    puts "Selected atoms: [dict get $plan atoms]"
    puts "Selected frames: [dict get $plan frames]"
    puts "Frame stride: [dict get $options -stride]"
    set status disabled
    if {[dict get $options -user_fields]} {
        set status [join [dict get $options fields] ", "]
        if {$status eq ""} {set status "none populated"}
    }
    puts "User fields: $status"
    puts "Estimated binary storage:"
    set total 0
    dict for {key size} [dict get $plan bytes] {
        set name [dict get $plan files $key]
        puts [format "  %s: %.4g GB (%d bytes)" $name [expr {$size / 1e9}] $size]
        incr total $size
    }
    puts [format "  Total: %.4g GB (%d bytes)" [expr {$total / 1e9}] $total]
}

# validateCoordinateExport
#
# Check the staged export after closing all output channels.
# Arguments:
#   directory   Staging directory containing the completed files.
#   plan        Expected counts and byte sizes plus the export filenames.
#   atoms       Atom rows written, excluding the CSV header.
#   frames      Frame rows written, excluding the CSV header.
# Results:
#   Return an empty string on success. Raise an error if row counts or
#   binary sizes differ from the plan or the metadata file is empty.
proc validateCoordinateExport {directory plan atoms frames} {
    if {$atoms != [dict get $plan atoms]} {error "Unexpected atom row count: $atoms"}
    if {$frames != [dict get $plan frames]} {error "Unexpected frame row count: $frames"}
    dict for {key expected} [dict get $plan bytes] {
        set name [dict get $plan files $key]
        set actual [file size [file join $directory $name]]
        if {$actual != $expected} {
            error "Invalid size for $name: expected $expected bytes, found $actual"
        }
    }
    if {![file size [file join $directory coordinate_export.json]]} {
        error "Empty coordinate_export.json"
    }
}

# writeAtomProperties
#
# Write the static atom table in the same order used for coordinates.
# Arguments:
#   channel   Open text channel for atom_properties.csv.
#   sel       VMD atom selection command at the first exported frame.
# Results:
#   Return the number of atom rows written, excluding the header.
proc writeAtomProperties {channel sel} {
    set fields {index resid residue fragment resname name chain segname mass occupancy}
    puts $channel [join $fields ,]
    set atoms 0
    foreach row [$sel get $fields] {
        puts $channel [csvRow $row]
        incr atoms
    }
    return $atoms
}

# writeFramePropertiesAndBinaryData
#
# Write frame_properties.csv, coordinates.bin and, when requested and populated,
# user_fields.bin in one pass over the frames with fixed selection membership.
# Arguments:
#   frameChannel   Open text channel for frame indices, times and cell data.
#   xyzChannel     Open binary channel for little-endian float32 XYZ triplets.
#   userChannel    Binary channel for populated fields, or empty to skip.
#   molid          VMD molecule ID supplying the periodic cell.
#   sel            Fixed VMD atom selection command advanced by this procedure.
#   count          Expected number of atoms per frame.
#   options        Validated export options including populated field names.
# Results:
#   Return the number of frames written.
proc writeFramePropertiesAndBinaryData {frameChannel xyzChannel userChannel molid sel count options} {
    array set opt $options
    puts $frameChannel "frame,time_ps,a,b,c,alpha,beta,gamma"
    set time ""
    set width [llength $opt(fields)]
    set frames 0
    for {set f $opt(-first)} {$f <= $opt(-last)} {incr f $opt(-stride)} {
        $sel frame $f
        set xyz [concat {*}[$sel get {x y z}]]
        if {[llength $xyz] != 3 * $count} {error "Invalid coordinates at frame $f"}
        puts -nonewline $xyzChannel [binary format r* $xyz]
        if {$userChannel ne ""} {
            set values [concat {*}[$sel get $opt(fields)]]
            if {[llength $values] != $width * $count} {error "Invalid user fields at frame $f"}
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
#   options     Validated export options including populated field names.
#   plan        Expected dimensions and filenames assembled by exportCoordinates.
# Results:
#   Write one JSON object and leave the channel open.
proc writeExportMetadata {channel molid selection options plan} {
    set count [dict get $plan atoms]
    set frames [dict get $plan frames]
    array set opt $options
    set metadata {}

    # Export format and software version
    dict set metadata format [jsonString "coordinate_export"]
    dict set metadata format_version 2
    dict set metadata dta_version [jsonString [getPackageVersion]]

    # Associated files
    set files {}
    dict for {key name} [dict get $plan files] {
        dict set files $key [jsonString $name]
    }
    dict set metadata files [exportJsonObject $files "  "]

    # Simulation provenance
    set paths [lindex [molinfo $molid get filename] 0]
    dict set metadata source_files [jsonStringArray $paths]
    dict set metadata selection [jsonString $selection]
    dict set metadata preparation [jsonString $opt(-preparation)]

    # Frame selection
    dict set metadata first $opt(-first)
    dict set metadata last $opt(-last)
    dict set metadata stride $opt(-stride)

    # Coordinate array layout
    dict set metadata n_atoms $count
    dict set metadata n_frames $frames
    dict set metadata dtype [jsonString "<f4"]
    dict set metadata shape [format {[%d, %d, 3]} $frames $count]
    dict set metadata order [jsonString "C"]
    dict set metadata axes [jsonString "xyz"]

    # Optional user fields
    set width [llength $opt(fields)]
    if {$width} {
        dict set metadata user_fields [jsonStringArray $opt(fields)]
        dict set metadata user_shape [format {[%d, %d, %d]} $frames $count $width]
    }

    # Physical units
    dict set metadata length_unit [jsonString "angstrom"]
    dict set metadata angle_unit [jsonString "degree"]
    dict set metadata time_unit [jsonString "ps"]

    puts $channel [exportJsonObject $metadata]
}

# getPackageVersion
#
# Read the package version from the Python source tree.
# Arguments:
#   None. The version file path is set when this script is sourced.
# Results:
#   Return the version string, or "unknown" if the file is unavailable
#   or contains no recognizable version assignment.
proc getPackageVersion {} {
    set version unknown
    if {[file readable $::coordinateExportVersionFile]} {
        set fh [open $::coordinateExportVersionFile r]
        regexp {__version__\s*=\s*"([^"]+)"} [read $fh] match version
        close $fh
    }
    return $version
}

# jsonStringArray
#
# Encode a Tcl list as a JSON array of strings.
# Arguments:
#   values   Ordered list of unescaped strings.
# Results:
#   Return a JSON array, preserving order and escaping each value once.
proc jsonStringArray {values} {
    set encoded {}
    foreach value $values {
        lappend encoded [jsonString $value]
    }
    return [format {[%s]} [join $encoded ", "]]
}

# exportJsonObject
#
# Assemble a JSON object from individually encoded values.
# Arguments:
#   entries   Dictionary of plain keys and JSON-encoded values.
#   indent    Optional whitespace prefix for a nested object.
# Results:
#   Return a multiline JSON object with quoted keys and values inserted
#   exactly as supplied.
proc exportJsonObject {entries {indent ""}} {
    set fields {}
    dict for {key value} $entries {
        lappend fields "$indent  [jsonString $key]: $value"
    }
    set body [join $fields ",\n"]
    return "{\n$body\n$indent}"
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
