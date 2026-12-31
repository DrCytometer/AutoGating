# names_only_states.R
#
# Adds the activation states to the names-only model: one gate for each marker on the
# naive, central memory, effector memory and TEMRA cells of the CD4 and CD8 T cells
# (CD127, CD27, PD1, CXCR5, CD69, CD25, CD38, HLA-DR) and on the B cells (CXCR5, CD69,
# CD11c).  build.gating.model() chooses the method of each threshold from the expected
# expression, as for the other gates of the model; no gate is set by hand.
#
# Writes in this folder:
#   names_only_states.agmodel     the definitions of all gates, not trained;
#                                 train_automated_models.R trains the new ones below the gates of the
#                                 names-only model, which keep their boundaries
#   activation_names_only.csv     the states: parent and label as in
#                                 names_only_levels.csv, the population of the model
#                                 (flowjo), the drawn states of hpap_activation.csv that
#                                 it is scored against (reference) and the drawn
#                                 population that it is counted as (flowjo.path)
#
# The drawn gates divide the naive T cells into Tnaive1 and Tnaive1-, which the
# names-only model does not have; a state of naive T cells is scored against the two
# drawn states taken together.  The CD27+ CD21hi B cells are its resting memory B cells.
#
# Both files come with the scripts; this script is only needed to make them again.  Run
# in R from this folder: source( "names_only_states.R" )

source( "automated_functions.R" )
library( AutoGating )
cfg <- benchmark.config()
fs <- setup.autogating( get.autogating.param(
    cytometer = "symphony", data.dir = file.path( cfg$hpap.dir, cfg$retrain.production.dir ),
    panel.filename = file.path( cfg$hpap.dir, "hpap_panel.csv" ),
    experiment.filename = file.path( cfg$hpap.dir, cfg$retrain.production.experiment ),
    events.per.sample = 1000L, figure.dir = tempfile(), figure.training = FALSE ) )
plain <- function( x ) gsub( "\u00ef", "i", enc2utf8( x ), fixed = TRUE )

levels <- utils::read.csv( "names_only_levels.csv", stringsAsFactors = FALSE )
types <- unique( unlist( strsplit( levels$populations, ";", fixed = TRUE ) ) )
known <- gateable.populations( fs$fcs.marker, fs$fcs.panel )$cell_type
plan <- plan.populations( known[ match( types, plain( known ) ) ], fs$fcs.marker, fs$fcs.panel )

drawn <- utils::read.csv( "hpap_activation.csv", stringsAsFactors = FALSE, check.names = FALSE )
t.parents <- levels[ levels$level == "L2" & grepl( "^CD[48] (naive|Tcm|Tem|Temra)$", levels$label ), ]
t.markers <- c( "CD127", "CD27", "PD1", "CXCR5", "CD69", "CD25", "CD38", "HLA-DR" )
states <- rbind( data.frame( parent.level = "L2", parent = rep( t.parents$label, each = length( t.markers ) ),
                             cell.type = rep( t.parents$populations, each = length( t.markers ) ), marker = t.markers ),
                 data.frame( parent.level = "L1", parent = "B cells", cell.type = "B cell", marker = c( "CXCR5", "CD69", "CD11c" ) ) )
states$label <- paste0( sub( "^B cells$", "B", states$parent ), " ", states$marker, "+" )
states$population <- paste0( states$cell.type, " ", states$marker, "+" )
for ( i in seq_len( nrow( states ) ) ) {
    path <- plan$path[ plain( plan$population ) == states$cell.type[ i ] ]
    plan <- AutoGating:::plan.add.own( plan, paste0( sub( ".* > ", "", path ), " ", states$marker[ i ], "+" ), path, paste0( states$marker[ i ], "+" ) )
}
model <- build.gating.model( plan, fs$fcs.marker, fs$fcs.panel )
write.agmodel( model, "names_only_states.agmodel", fs$fcs.panel )

states <- rbind( states, data.frame( parent.level = "L1", parent = "B cells", cell.type = "B cell", marker = "CD27+ CD21hi",
                                     label = "B CD27+ CD21hi", population = "Resting memory B cell" ) )
parts <- lapply( states$label, function( l ) which( sub( "Tnaive1-?", "naive", drawn$label ) == l ) )
if ( any( lengths( parts ) == 0L ) || !setequal( unlist( parts ), seq_len( nrow( drawn ) ) ) ) stop( "The states do not cover hpap_activation.csv." )
states$reference <- vapply( parts, function( i ) paste( drawn$label[ i ], collapse = ";" ), "" )
states$flowjo.path <- vapply( parts, function( i ) unique( sub( "/Tnaive1-?/", "/", drawn$flowjo[ i ] ) ), "" )
states$flowjo <- paste0( "names/", states$population )
utils::write.csv( states[ c( "parent.level", "parent", "label", "flowjo", "reference", "flowjo.path" ) ], "activation_names_only.csv", row.names = FALSE )
message( length( model$gate.definitions ), " gates, ", nrow( states ), " activation states" )
