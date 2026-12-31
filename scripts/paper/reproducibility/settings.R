# settings.R
#
# Settings of the reproducibility test, sourced by the other scripts.  Set the paths
# first.

# FCS files of the regulatory T cell panel (spleen, 21 mice, names with "Mouse_<number>").
fcs.dir   <- "path/to/treg_panel/fcs"
# FlowJo workspace with the drawn gates of the same files.
workspace <- "path/to/treg_panel/20170719_treg_final.wsp"
# Results.
out.dir   <- "path/to/output"

# Mice 1 to 14 are Foxp3-YFP-Cre mice with Tregs, mice 15 to 21 scurfy mice without.
mice   <- sprintf( "%03d", 1:21 )
scurfy <- mice[ 15:21 ]
# The two constant samples: Foxp3-YFP-Cre mouse with wild-type Cd25, and a scurfy mouse.
constant.samples <- c( "wild type" = "007", "scurfy" = "015" )

cells.per.sample <- 100000L
flowsom.markers  <- c( "CD304", "FoxP3", "CD62L", "CD103", "CD4", "CD3", "CD44", "CD25", "PD-1", "KLRG1", "Helios", "CD69", "NK1.1", "GITR" )
flowsom.grid     <- 10L
flowsom.k        <- 20L

for ( folder in c( "fcs", "drawn", "flowsom_input", "autogating", "flowsom" ) )
    dir.create( file.path( out.dir, folder ), recursive = TRUE, showWarnings = FALSE )
out <- function( ... ) file.path( out.dir, ... )
