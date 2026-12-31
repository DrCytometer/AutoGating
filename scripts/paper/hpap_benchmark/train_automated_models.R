# train_automated_models.R
#
# The two gating models that need no review of single gates, their retraining on other
# cells and other donors, and the tables that connect their populations to the drawn
# ones:
#
#   converted    the drawn FlowJo gates converted by convert.imported.gates()
#                (hpap_flowjo_converted.agmodel, written by convert_flowjo_model.R
#                before the review edits), trained here on the training samples;
#   names_only   built from the marker names of the panel
#                (hpap_names_only_trained.agmodel, written by names_only_model.R).
#                It is trained once more on the same cells, which must give the
#                same boundaries.  The activation states (names_only_states.agmodel,
#                see names_only_states.R) are then trained below its gates, which
#                keep their boundaries.
#
# Writes in hpap/automated:
#   converted.agmodel, converted_populations.csv
#   names_only.agmodel, names_only_populations.csv
# in this folder:
#   levels_names_only.csv    L1 and L2 populations of the names-only model
# and in the output folder of each model
#   training_time.csv, retraining/models/<model>.agmodel for the sets of
#   11_retraining_stability.R (cfg$retrain.seeds, cfg$retrain.donors)
#
# The names-only model has no path of the FlowJo workspace.  Its map gives the
# paths of the drawn populations that it also has, and every population as
# "names/<cell type>".  Drawn populations that are several of its populations
# taken together have a key "combined/<name>" with their parts in the column parts.
#
# Training skips the check of every threshold on random halves of the donors
# (stability.splits = 0): it only adds warnings and takes most of the time, and the
# retraining on other donors tests the same.
#
# All trainings run in parallel, as many as the free memory allows; those that are
# done are kept.  Started by run_automated_models.R.

source( "automated_functions.R" )
library( AutoGating )
cfg <- benchmark.config()
hpap.out <- file.path( cfg$hpap.dir, "automated" )
dir.create( hpap.out, showWarnings = FALSE )
main <- main.dir( cfg )
panel.file <- file.path( cfg$hpap.dir, "hpap_panel.csv" )
panel <- utils::read.csv( panel.file, stringsAsFactors = FALSE )
states.file <- "names_only_states.agmodel"
source.file <- c( converted = file.path( cfg$hpap.dir, "hpap_flowjo_converted.agmodel" ),
                  names_only = file.path( cfg$hpap.dir, "hpap_names_only_trained.agmodel" ) )
retrained <- function( arm, m ) file.path( arm.dir( cfg, arm ), cfg$retrain.folder, "models", paste0( m, ".agmodel" ) )
for ( arm in arms ) dir.create( dirname( retrained( arm, "A" ) ), recursive = TRUE, showWarnings = FALSE )

# ---- Training sets ------------------------------------------------------------------

samples <- utils::read.csv( file.path( main, "samples.csv" ), stringsAsFactors = FALSE )
production <- file.path( cfg$hpap.dir, cfg$retrain.production.experiment )
own.donors <- unique( samples$donor[ match( utils::read.csv( production, stringsAsFactors = FALSE )$sample, samples$sample ) ] )
sets <- c( lapply( cfg$retrain.seeds, function( s ) list( donors = own.donors, seed = s ) ),
           lapply( cfg$retrain.donors, function( d ) list( donors = d, seed = NULL ) ) )
tasks <- expand.grid( arm = arms, set = c( "production", names( sets ) ), stringsAsFactors = FALSE )
tasks$file <- mapply( retrained, tasks$arm, ifelse( tasks$set == "production", "production_check", tasks$set ) )
for ( m in names( sets ) ) {
    s <- samples[ samples$donor %in% sets[[ m ]]$donors & samples$tissue %in% cfg$retrain.tissues, ]
    sets[[ m ]]$experiment <- file.path( automated.dir( cfg ), paste0( "training_", m, ".csv" ) )
    utils::write.csv( data.frame( filename = s$filename, sample = s$sample, gate.calculation = TRUE ), sets[[ m ]]$experiment, row.names = FALSE )
}

#' The names-only model with the gates of the activation states, which are not trained:
#' the gates of `model` keep their definitions and boundaries.
add.states <- function( model, states ) {
    gate.names <- function( m ) vapply( m$gate.definitions, `[[`, "", "gate.name" )
    at <- match( gate.names( model ), gate.names( states ) )
    if ( anyNA( at ) ) stop( "Not the gates of the names-only model: ", states.file )
    states$gate.definitions[ at ] <- Map( function( g, old ) { g$gate.number <- old$gate.number; g }, model$gate.definitions, states$gate.definitions[ at ] )
    states$trained.boundaries <- model$trained.boundaries
    states
}
n.gates <- function( f ) if ( file.exists( f ) ) length( read.agmodel( f, panel )$gate.definitions ) else 0L

train <- function( i ) {
    set <- sets[[ tasks$set[ i ] ]]
    args <- list( cytometer = "symphony", panel.filename = panel.file, events.per.sample = cfg$retrain.events.per.sample,
                  data.dir = if ( is.null( set ) ) file.path( cfg$hpap.dir, cfg$retrain.production.dir ) else cfg$data.dir,
                  experiment.filename = if ( is.null( set ) ) production else set$experiment,
                  time.qc = cfg$retrain.time.qc, figure.dir = tempfile(), figure.training = FALSE, stability.splits = 0L )
    if ( !is.null( set$seed ) ) args$seed <- set$seed
    seconds <- c( setup = system.time( fs <- setup.autogating( do.call( get.autogating.param, args ) ) )[[ "elapsed" ]] )
    # A names-only model that was trained without the activation states only gets these.
    have <- file.exists( tasks$file[ i ] )
    definitions <- read.agmodel( if ( have ) tasks$file[ i ] else source.file[[ tasks$arm[ i ] ]], fs$fcs.panel )
    seconds[ "training" ] <- system.time( {
        model <- if ( have ) definitions else define.gates( fs, fs$ap, retrain = TRUE, model = definitions )
        if ( tasks$arm[ i ] == "names_only" ) model <- define.gates( fs, fs$ap, model = add.states( model, read.agmodel( states.file, fs$fcs.panel ) ) )
    } )[[ "elapsed" ]]
    if ( is.null( set ) ) utils::write.csv( data.frame( step = names( seconds ), seconds = seconds ),
                                            file.path( arm.dir( cfg, tasks$arm[ i ] ), "training_time.csv" ), row.names = FALSE )
    # Under its own name only when it is complete.
    write.agmodel( model, paste0( tasks$file[ i ], ".new" ), fs$fcs.panel )
    if ( !file.rename( paste0( tasks$file[ i ], ".new" ), tasks$file[ i ] ) ) stop( "Could not write ", tasks$file[ i ] )
    message( tasks$arm[ i ], " ", tasks$set[ i ], sprintf( ": %.0f min", sum( seconds ) / 60 ) )
}
# The converted model has more gates and takes longest, so its trainings go first.
gates <- c( converted = 1L, names_only = n.gates( states.file ) )
todo <- which( vapply( tasks$file, n.gates, 0L ) < gates[ tasks$arm ] )
todo <- todo[ order( tasks$arm[ todo ] != "converted" ) ]
workers <- min( length( todo ), sessions.for( each.gb = 6, usual = cfg$retrain.training.workers, most = 11L ) )
message( length( todo ), " trainings, ", workers, " at a time (progress in training.log)" )
if ( workers > 1L ) {
    cl <- parallel::makeCluster( workers, outfile = file.path( automated.dir( cfg ), "training.log" ) )
    parallel::clusterExport( cl, c( "cfg", "sets", "tasks", "source.file", "states.file", "add.states", "panel.file", "production", "arm.dir", "automated.dir" ) )
    parallel::clusterEvalQ( cl, library( AutoGating ) )
    parallel::parLapplyLB( cl, todo, train, chunk.size = 1L )
    parallel::stopCluster( cl )
} else for ( i in todo ) train( i )

check <- read.agmodel( retrained( "names_only", "production_check" ), panel )
named <- read.agmodel( source.file[[ "names_only" ]], panel )
same <- all.equal( check$trained.boundaries[ names( named$trained.boundaries ) ], named$trained.boundaries, tolerance = 1e-8 )
if ( !isTRUE( same ) ) stop( "Training does not reproduce the names-only model:\n", paste( utils::head( same, 10L ), collapse = "\n" ) )
copies <- retrained( arms, "production_check" )
if ( !all( file.copy( copies, file.path( hpap.out, paste0( arms, ".agmodel" ) ), overwrite = TRUE ) ) ) stop( "Could not write to ", hpap.out )

# ---- Populations of the converted model -----------------------------------------------

keys.of <- function( gate.defs ) unlist( lapply( gate.defs, function( g ) paste( g$gate.name, names( g$populations ), sep = "/" ) ), use.names = FALSE )
fs <- setup.autogating( get.autogating.param(
    cytometer = "symphony", data.dir = file.path( cfg$hpap.dir, cfg$retrain.production.dir ), panel.filename = panel.file,
    experiment.filename = production, events.per.sample = 1000L, figure.dir = tempfile(), figure.training = FALSE ) )
imported <- unlist( import.flowjo.workspace( cfg$flowjo.workspace, fs, fs$ap, source = cfg$flowjo.group )$populations )
model <- read.agmodel( file.path( hpap.out, "converted.agmodel" ), panel )
map <- data.frame( flowjo.path = names( imported ), model.key = unname( imported ),
                   present = unname( imported ) %in% keys.of( model$gate.definitions ), stringsAsFactors = FALSE )
utils::write.csv( map, file.path( hpap.out, "converted_populations.csv" ), row.names = FALSE )
message( sprintf( "Converted model: %d gates trained; %d of %d drawn populations in the model.",
                  length( model$gate.definitions ), sum( map$present ), nrow( map ) ) )

# ---- Populations of the names-only model ----------------------------------------------

plan <- readRDS( file.path( main, "names_only_plan.rds" ) )
plan <- plan[ !is.na( plan$gate ) & !duplicated( plan$cell_type ), ]
key <- stats::setNames( plan$gate, plan$cell_type )
added <- check$gate.definitions[ !( vapply( check$gate.definitions, `[[`, "", "gate.name" ) %in% names( named$trained.boundaries ) ) ]
key <- c( key, unlist( lapply( unname( added ), function( g ) stats::setNames( paste( g$gate.name, names( g$populations ), sep = "/" ),
    gsub( "\u00ef", "i", enc2utf8( names( g$populations ) ), fixed = TRUE ) ) ) ) )

pbmc <- "Single Cells/CD45+/PBMC"
t.cells <- file.path( pbmc, "T cells" ); b.cells <- file.path( pbmc, "B cells" )
other <- file.path( pbmc, "CD3-CD19-" ); rest <- file.path( other, "Non-Monocytes" )
low <- file.path( rest, "non-NK" ); nk <- file.path( rest, "NK-other", "NK cells" )
drawn <- c( "Single Cells" = "Single cells", "Single Cells/CD45+" = "Leukocyte",
            "Single Cells/CD45+/CD15+ granulocytes/Eosinophils" = "Eosinophil",
            "Single Cells/CD45+/CD15+ granulocytes/Neutrophils" = "Neutrophil",
            stats::setNames( c( "T cell", "CD4", "CD8", "CD4 Treg" ),
                             file.path( t.cells, c( "", "CD4+", "CD8+", "CD4+/Memory-Exp/Tregs" ) ) ),
            stats::setNames( paste( c( "Naive CD4 Tconv", "CD4 Tconv CM", "CD4 Tconv EM", "CD4 Tconv TEMRA" ) ),
                             file.path( t.cells, "CD4+", c( "Tnaive", "Tcm", "Tem", "Temra" ) ) ),
            stats::setNames( paste( c( "Naive CD8 Tconv", "CD8 Tconv CM", "CD8 Tconv EM", "CD8 Tconv TEMRA" ) ),
                             file.path( t.cells, "CD8+", c( "Tnaive", "Tcm", "Tem", "Temra" ) ) ),
            stats::setNames( c( "B cell", "Plasmablast" ), file.path( b.cells, c( "", "Plasmablasts" ) ) ),
            stats::setNames( c( "NK", "CD56dim NK" ), file.path( nk, c( "", "CD56dimCD16+" ) ) ),
            stats::setNames( c( "DC", "pDC", "cDC", "ILC", "HSC" ),
                             file.path( low, c( "DCs", "DCs/plasmacytoid", "DCs/conventional", "CD14-DR-/ILCs",
                                                "CD14-DR-/Immature Granulocytes/HSCs" ) ) ) )
names( drawn ) <- sub( "/$", "", names( drawn ) )
states <- utils::read.csv( "activation_names_only.csv", stringsAsFactors = FALSE )
drawn <- c( drawn, stats::setNames( sub( "^names/", "", states$flowjo ), states$flowjo.path ) )
several <- list( "Monocytes" = c( "CD14 Monocyte", "CD14+CD16+ Monocyte" ),
                 "B CD27+" = c( "Resting memory B cell", "Activated memory B cell", "CD27+CD38+ B cell" ),
                 "CD4 memory" = c( "CD4 Treg", "CD4 Tconv CM", "CD4 Tconv EM", "CD4 Tconv TEMRA" ),
                 "CD8 memory" = c( "CD8 Tconv CM", "CD8 Tconv EM", "CD8 Tconv TEMRA" ) )
several.path <- c( file.path( other, "Monocytes-other/Monocytes" ), file.path( b.cells, "CD27+" ),
                   file.path( t.cells, c( "CD4+/Memory-Exp", "CD8+/Memory-Exp" ) ) )
unknown <- setdiff( c( drawn, unlist( several ) ), names( key ) )
if ( length( unknown ) ) stop( "Not in the names-only model: ", paste( unknown, collapse = ", " ) )
unknown <- setdiff( c( names( drawn ), several.path ), names( imported ) )
if ( length( unknown ) ) stop( "Not in the FlowJo workspace: ", paste( unknown, collapse = ", " ) )

map <- rbind( data.frame( flowjo.path = names( drawn ), model.key = unname( key[ drawn ] ), parts = "", stringsAsFactors = FALSE ),
              data.frame( flowjo.path = several.path, model.key = paste0( "combined/", names( several ) ),
                          parts = vapply( several, function( p ) paste( key[ p ], collapse = ";" ), "" ), stringsAsFactors = FALSE ),
              data.frame( flowjo.path = paste0( "names/", names( key ) ), model.key = unname( key ), parts = "", stringsAsFactors = FALSE ) )
map$present <- map$parts != "" | map$model.key %in% keys.of( check$gate.definitions )
utils::write.csv( map, file.path( hpap.out, "names_only_populations.csv" ), row.names = FALSE )

# L1 as in hpap_levels.csv; L2 with the populations of names_only_levels.csv.
levels <- utils::read.csv( "hpap_levels.csv", stringsAsFactors = FALSE, check.names = FALSE )[ c( "level", "label", "flowjo" ) ]
l2 <- utils::read.csv( "names_only_levels.csv", stringsAsFactors = FALSE )
l2 <- l2[ l2$level == "L2", ]
levels <- rbind( levels[ levels$level == "L1", ],
                 data.frame( level = "L2", label = l2$label, stringsAsFactors = FALSE,
                             flowjo = gsub( "(^|;)", "\\1names/", l2$populations ) ),
                 data.frame( level = "L2", label = "Other", flowjo = cfg$anchor.flowjo, stringsAsFactors = FALSE ) )
levels$autogating <- ""
utils::write.csv( levels, "levels_names_only.csv", row.names = FALSE )
message( sprintf( "Names-only model: %d gates; %d drawn populations in the model.", length( check$gate.definitions ),
                  length( drawn ) + length( several ) ) )
