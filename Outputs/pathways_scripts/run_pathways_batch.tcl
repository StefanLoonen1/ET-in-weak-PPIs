# run_pathways_batch.tcl
#
# Run from VMD Tk Console (Windows) with:
#   source run_pathways_batch.tcl

# Plugin is on the Linux filesystem, accessed from Windows VMD via WSL mount.
# Update these two paths to your own WSL username / repo checkout location.
set p "//wsl$/Ubuntu/home/<username>/.vmd/plugins/pathways"

if {[lsearch -exact $auto_path $p] < 0} {
    lappend auto_path $p
}

package require pathways
puts ">>> Pathways loaded (version [package provide pathways]) <<<"

cd "//wsl$/Ubuntu/home/<username>/ET-in-weak-PPIs/Outputs/pathways_scripts"
puts ">>> Current working directory: [pwd] <<<"

# ----------------------------------------------------------------------
# Helper: move pathways output files into cluster-specific output folder
# ----------------------------------------------------------------------

proc move_pathways_outputs {out_dir} {
    set moved_any 0

    foreach pattern {pathways*.out pathways*.cb pathways*.hb pathways*.pdb pathways*.psf} {
        foreach f [glob -nocomplain $pattern] {
            if {[file isfile $f]} {
                file rename -force $f [file join $out_dir [file tail $f]]
                set moved_any 1
            }
        }
    }

    return $moved_any
}

# ----------------------------------------------------------------------
# Helper: run one cluster
# ----------------------------------------------------------------------

proc run_pathways_for_cluster {cluster_dir cluster_num state} {
    set oldpwd [pwd]
    cd $cluster_dir

    set psf_file "cluster${cluster_num}.psf"
    set pdb_file [format "Cluster%04d_dry.pdb" $cluster_num]
    set out_dir  "pathways_cluster${cluster_num}"

    if {![file exists $psf_file]} {
        puts "[format {[skip] Missing PSF: %s/%s} $cluster_dir $psf_file]"
        cd $oldpwd
        return
    }

    if {![file exists $pdb_file]} {
        puts "[format {[skip] Missing PDB: %s/%s} $cluster_dir $pdb_file]"
        cd $oldpwd
        return
    }

    file mkdir $out_dir

    # Remove leftover pathways output files in the working directory
    foreach pattern {pathways*.out pathways*.cb pathways*.hb pathways*.pdb pathways*.psf} {
        foreach f [glob -nocomplain $pattern] {
            if {[file isfile $f]} {
                file delete -force $f
            }
        }
    }

    mol delete all
    mol new $psf_file type psf waitfor all
    mol addfile $pdb_file type pdb waitfor all

    puts "[format {[run] %s cluster %s} $state $cluster_num]"

    if {$state eq "nhq_closed"} {
        set rc [catch {
            pathways -d "index 14323" -a "index 14285" -b "protein or resname FEO or resname FMN" -p 5
        } result]
    } elseif {$state eq "nhq_open"} {
        set rc [catch {
            pathways -d "index 14271" -a "index 14259" -b "protein or resname FEO or resname FMN" -p 5
        } result]
    } elseif {$state eq "nsq_open"} {
        set rc [catch {
            pathways -d "index 14271" -a "index 14259" -b "protein or resname FER or resname FMN" -p 5
        } result]
    } else {
        puts "[format {[skip] Unknown state: %s} $state]"
        mol delete all
        cd $oldpwd
        return
    }

    if {$rc != 0} {
        puts "[format {[error] Pathways failed for %s cluster %s: %s} $state $cluster_num $result]"
        mol delete all
        cd $oldpwd
        return
    }

    set moved_any [move_pathways_outputs $out_dir]

    if {$moved_any} {
        puts "[format {[ok] Saved outputs in %s/%s} $cluster_dir $out_dir]"
    } else {
        puts "[format {[warn] No pathways output files found for %s cluster %s} $state $cluster_num]"
    }

    mol delete all
    cd $oldpwd
}

# ----------------------------------------------------------------------
# Process one state
# ----------------------------------------------------------------------

proc process_state {state} {
    foreach rep {1 2 3} {
        set cluster_dir [file join $state "rep$rep" "raw_clusters" "clean_clusters"]

        if {![file isdirectory $cluster_dir]} {
            puts "[format {[skip] Missing folder: %s} $cluster_dir]"
            continue
        }

        puts ""
        puts "[format {=== Processing %s / rep%s ===} $state $rep]"

        set psf_files [glob -nocomplain -directory $cluster_dir "cluster*.psf"]

        if {[llength $psf_files] == 0} {
            puts "[format {[skip] No cluster PSFs found in: %s} $cluster_dir]"
            continue
        }

        set cluster_nums {}
        foreach f $psf_files {
            set base [file tail $f]
            if {[regexp {^cluster([0-9]+)\.psf$} $base -> num]} {
                lappend cluster_nums [expr {$num + 0}]
            }
        }

        set cluster_nums [lsort -integer -unique $cluster_nums]

        foreach cluster_num $cluster_nums {
            run_pathways_for_cluster $cluster_dir $cluster_num $state
        }
    }
}

# ----------------------------------------------------------------------
# Run everything
# ----------------------------------------------------------------------


process_state "nsq_open"

puts ""
puts "Done."
