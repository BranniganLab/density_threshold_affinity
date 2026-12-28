# Source in VMD after preparing the molecule. See coordinate_export.md.
package require Tcl 8.5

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
#   directory   New output directory. Existing paths and concurrent exports
#               to the same destination are rejected.
# Options:
#   -first, -last   Inclusive loaded frame indices (default: all frames).
#   -stride         Positive step between exported frames (default: 1).
#   -user_fields    Export populated VMD user fields per atom (default: off).
#   -preparation    Optional note describing how the molecule was prepared.
# Results:
#   Return the normalized directory path after closing all output files.
#   On failure, discard the staged output and propagate the error.
proc exportCoordinates {molid selection directory args} {
    set options [validateExportArguments $molid {*}$args]
    set directory [file normalize $directory]
    file mkdir [file dirname $directory]
    set lock "$directory.lock"
    set owner [open $lock {WRONLY CREAT EXCL}]
    catch {
        close $owner
        if {[file exists $directory]} {error "Output already exists: $directory"}
        writeCoordinateExport $molid $selection $directory $options
    } result details
    file delete $lock
    return -options $details $result
}

# writeCoordinateExport
#
# Stage, validate and publish one export while exportCoordinates owns the lock.
# Arguments:
#   molid       VMD molecule ID with the prepared trajectory loaded.
#   selection   VMD selection text evaluated at the first exported frame.
#   directory   Normalized destination reserved by the caller.
#   options     Validated export arguments.
# Results:
#   Return the published directory or discard staged files on failure.
proc writeCoordinateExport {molid selection directory options} {
    set tmp "$directory.partial.[pid]"
    if {[file exists $tmp]} {error "Staging directory already exists: $tmp"}

    set channels {}
    set sel [atomselect $molid $selection frame [dict get $options -first]]
    set status [catch {
        # Determine which data to export.
        set count [$sel num]
        if {!$count} {error "Selection contains no atoms"}
        validateCellAngles $molid $options
        set fields {}
        if {[dict get $options -user_fields]} {
            set fields [detectPopulatedUserFields $sel $options]
        }

        set expectedOutput [calculateExpectedFileSizes $count $options $fields]
        dict set expectedOutput fields $fields
        dict set expectedOutput files [getExportFilenames $fields]
        printExportSummary $expectedOutput $options

        # Write and close all files before checking the staged bundle.
        set channels [openExportFiles $tmp $expectedOutput]
        set atoms [writeAtomProperties [dict get $channels atom_properties] $sel]
        set frames [writeFramePropertiesAndBinaryData $channels $molid $sel $options $expectedOutput]
        writeMetadata [dict get $channels metadata] $molid $selection $options $expectedOutput

        dict for {key ch} $channels {close $ch}
        validateCoordinateExport $tmp $expectedOutput $atoms $frames
        if {[file exists $directory]} {error "Output already exists: $directory"}
        file rename $tmp $directory
    } message details]
    $sel delete
    if {$status} {
        dict for {key ch} $channels {catch {close $ch}}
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
# Apply defaults and validate frame bounds and stride before opening files.
# Arguments:
#   molid   VMD molecule ID used to determine the loaded frame count.
#   args    Option/value pairs documented by exportCoordinates.
# Results:
#   Return a dictionary of validated options keyed by their command flags.
proc validateExportArguments {molid args} {
    set n [molinfo $molid get numframes]
    array set opt [list -first 0 -last [expr {$n - 1}] -stride 1 \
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
    return [array get opt]
}

# validateCellAngles
#
# Check every requested frame before creating output files. Only box lengths
# are stored, so the three cell angles must all be 90 degrees.
# Arguments:
#   molid     VMD molecule ID supplying the periodic cell.
#   options   Validated frame bounds and stride.
# Results:
#   Return an empty string on success or report the first invalid frame.
proc validateCellAngles {molid options} {
    array set opt $options
    for {set f $opt(-first)} {$f <= $opt(-last)} {incr f $opt(-stride)} {
        set angles [molinfo $molid get {alpha beta gamma} frame $f]
        lassign $angles alpha beta gamma
        if {$alpha != 90 || $beta != 90 || $gamma != 90} {
            error "Frame $f: expected alpha, beta and gamma to be 90 degrees, got $angles"
        }
    }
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

# getExportFilenames
#
# Define the relative filenames for one coordinate export.
# Arguments:
#   fields   Ordered list of populated user fields, or empty to omit them.
# Results:
#   Return a dictionary mapping each output role to its filename.
proc getExportFilenames {fields} {
    set files [dict create \
        atom_properties atom_properties.csv \
        frame_properties frame_properties.csv \
        coordinates coordinates.bin \
        metadata coordinate_export.json]
    if {[llength $fields]} {dict set files user_fields user_fields.bin}
    return $files
}

# openExportFiles
#
# Create the staging directory and configure the export channels.
# Arguments:
#   directory       New staging directory for this export.
#   expectedOutput  Export filenames and expected binary sizes.
# Results:
#   Return open channels keyed by file role. The caller closes them.
#   If setup fails, close every channel opened here before propagating
#   the error to the caller for staging directory cleanup.
proc openExportFiles {directory expectedOutput} {
    file mkdir $directory
    set channels {}
    if {[catch {
        dict for {key name} [dict get $expectedOutput files] {
            set ch [open [file join $directory $name] w]
            dict set channels $key $ch
            if {[dict exists $expectedOutput bytes $key]} {
                fconfigure $ch -translation binary
            } else {
                fconfigure $ch -translation lf -encoding utf-8
            }
        }
    } message details]} {
        dict for {key ch} $channels {catch {close $ch}}
        return -options $details $message
    }
    return $channels
}

# calculateExpectedFileSizes
#
# Compute the expected row counts and binary storage before writing.
# Arguments:
#   count     Number of selected atoms per frame.
#   options   Validated export arguments.
#   fields    Ordered list of populated user fields.
# Results:
#   Return a dictionary containing the atom and frame counts and the
#   expected byte count for each enabled binary output.
proc calculateExpectedFileSizes {count options fields} {
    array set opt $options
    set frames [expr {1 + ($opt(-last) - $opt(-first)) / $opt(-stride)}]
    set bytes [dict create coordinates [expr {12 * $count * $frames}]]
    set width [llength $fields]
    if {$width} {
        dict set bytes user_fields [expr {4 * $width * $count * $frames}]
    }
    return [dict create atoms $count frames $frames bytes $bytes]
}

# printExportSummary
#
# Summarize the export before writing begins.
# Arguments:
#   expectedOutput  Expected counts, byte sizes, filenames and populated fields.
#   options         Validated options used to determine the expected output.
# Results:
#   Print atom and frame counts, stride, user field status and estimated
#   binary storage to the console. The estimate excludes CSV and JSON files.
proc printExportSummary {expectedOutput options} {
    puts "Selected atoms: [dict get $expectedOutput atoms]"
    puts "Selected frames: [dict get $expectedOutput frames]"
    puts "Frame stride: [dict get $options -stride]"
    set status disabled
    if {[dict get $options -user_fields]} {
        set status [join [dict get $expectedOutput fields] ", "]
        if {$status eq ""} {set status "none populated"}
    }
    puts "User fields: $status"
    puts "Estimated binary storage:"
    set total 0
    dict for {key size} [dict get $expectedOutput bytes] {
        set name [dict get $expectedOutput files $key]
        puts [format "  %s: %.4g GB (%d bytes)" $name [expr {$size / 1e9}] $size]
        incr total $size
    }
    puts [format "  Total: %.4g GB (%d bytes)" [expr {$total / 1e9}] $total]
}

# validateCoordinateExport
#
# Check the staged export after closing all output channels.
# Arguments:
#   directory       Staging directory containing the completed files.
#   expectedOutput  Expected counts and byte sizes plus the export filenames.
#   atoms           Atom rows written, excluding the CSV header.
#   frames          Frame rows written, excluding the CSV header.
# Results:
#   Return an empty string on success. Raise an error if row counts or
#   binary sizes differ from expected sizes or the metadata file is empty.
proc validateCoordinateExport {directory expectedOutput atoms frames} {
    if {$atoms != [dict get $expectedOutput atoms]} {error "Unexpected atom row count: $atoms"}
    if {$frames != [dict get $expectedOutput frames]} {error "Unexpected frame row count: $frames"}
    dict for {key expected} [dict get $expectedOutput bytes] {
        set name [dict get $expectedOutput files $key]
        set actual [file size [file join $directory $name]]
        if {$actual != $expected} {
            error "Invalid size for $name: expected $expected bytes, found $actual"
        }
    }
    set metadata [dict get $expectedOutput files metadata]
    if {![file size [file join $directory $metadata]]} {error "Empty $metadata"}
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
#   channels        Open output channels returned by openExportFiles.
#   molid           VMD molecule ID supplying the periodic cell.
#   sel             Fixed VMD selection advanced through the requested frames.
#   options         Validated export arguments.
#   expectedOutput  Expected atom count and populated user fields.
# Results:
#   Return the number of frames written.
proc writeFramePropertiesAndBinaryData {channels molid sel options expectedOutput} {
    set count [dict get $expectedOutput atoms]
    set fields [dict get $expectedOutput fields]
    set frameChannel [dict get $channels frame_properties]
    set xyzChannel [dict get $channels coordinates]
    array set opt $options
    puts $frameChannel "frame,a,b,c"
    set width [llength $fields]
    set frames 0
    for {set f $opt(-first)} {$f <= $opt(-last)} {incr f $opt(-stride)} {
        $sel frame $f
        set xyz [concat {*}[$sel get {x y z}]]
        if {[llength $xyz] != 3 * $count} {error "Invalid coordinates at frame $f"}
        puts -nonewline $xyzChannel [binary format r* $xyz]
        if {$width} {
            set values [concat {*}[$sel get $fields]]
            if {[llength $values] != $width * $count} {error "Invalid user fields at frame $f"}
            puts -nonewline [dict get $channels user_fields] [binary format r* $values]
        }

        set cell [molinfo $molid get {a b c} frame $f]
        puts $frameChannel "$f,[join $cell ,]"
        incr frames
    }
    return $frames
}

# writeMetadata
#
# Record the source files, preparation and binary layout of a completed export.
# Arguments:
#   channel         Open text channel for coordinate_export.json.
#   molid           VMD molecule ID supplying the source filenames.
#   selection       Original VMD selection text.
#   options         Validated export arguments.
#   expectedOutput  Expected dimensions, filenames and populated user fields.
# Results:
#   Write one JSON object and leave the channel open.
proc writeMetadata {channel molid selection options expectedOutput} {
    set count [dict get $expectedOutput atoms]
    set frames [dict get $expectedOutput frames]
    array set opt $options
    set metadata {}

    # Export format and software version
    dict set metadata format [jsonString "coordinate_export"]
    dict set metadata format_version 2
    dict set metadata dta_version [jsonString [getPackageVersion]]

    # Associated files
    set files {}
    dict for {key name} [dict remove [dict get $expectedOutput files] metadata] {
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
    set fields [dict get $expectedOutput fields]
    set width [llength $fields]
    if {$width} {
        dict set metadata user_fields [jsonStringArray $fields]
        dict set metadata user_shape [format {[%d, %d, %d]} $frames $count $width]
    }

    dict set metadata length_unit [jsonString "angstrom"]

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
        set status [catch {read $fh} contents details]
        close $fh
        if {$status} {return -options $details $contents}
        regexp {__version__\s*=\s*"([^"]+)"} $contents match version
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
