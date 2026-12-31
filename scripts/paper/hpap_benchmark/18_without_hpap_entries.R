# 18_without_hpap_entries.R
#
# Does the names-only model depend on what the package learned from HPAP?  Of the human
# entries of the table of expected expression, 357 rest wholly or partly on the drawn
# HPAP gates.  The model is built again from two other tables: one with the HPAP part
# taken out of every entry, and one with all these entries deleted, also where other
# studies contributed.
#
# hpap_expression_shares.csv holds the HPAP part: the share of positive cells and the
# number of peaks of a marker on a cell type.  The table of the package holds, over n
# studies, the mean share on the logit scale and the mean number of peaks, so the mean
# without HPAP follows from the two; entries from HPAP alone are dropped.
#
# The models are trained on the training samples and compared on the cells of these
# samples that events/ holds.
#
# Writes in <out.dir>/without_hpap:
#   gates.csv     gates of each model with a threshold that differs from the full model's
#   labels.csv    share of cells whose label changes, and mean F1, per level
#   scores.csv    precision, recall and F1 per population
#
# Runs after 01 and names_only_model.R:
#   Rscript 18_without_hpap_entries.R

source( "gating_functions.R" )
library( AutoGating )
cfg <- benchmark.config()
dir <- file.path( cfg$out.dir, "without_hpap" )
dir.create( dir, showWarnings = FALSE )
levels <- utils::read.csv( "names_only_levels.csv", stringsAsFactors = FALSE )
levels$flowjo <- levels$populations

# ---- Tables of expected expression ------------------------------------------------------

full <- utils::read.csv( system.file( "extdata", "marker_expression.csv", package = "AutoGating" ), encoding = "UTF-8", stringsAsFactors = FALSE )
hpap <- utils::read.csv( "hpap_expression_shares.csv", encoding = "UTF-8", stringsAsFactors = FALSE )
used <- full$species == "human" & grepl( "HPAP", full$sources )
row <- match( paste( full$cell_type, full$marker ), paste( hpap$cell_type, hpap$marker ) )
if ( anyNA( row[ used ] ) ) stop( "hpap_expression_shares.csv does not cover every HPAP entry of the installed AutoGating." )

logit <- function( p ) stats::qlogis( pmin( pmax( p, 0.001 ), 0.999 ) )
without <- full
mixed <- which( used & full$sources != "HPAP" )
n <- full$studies[ mixed ]
without$percent_positive[ mixed ] <- 100 * stats::plogis( ( n * logit( full$percent_positive[ mixed ] / 100 ) - logit( hpap$share[ row[ mixed ] ] ) ) / ( n - 1 ) )
without$peaks[ mixed ] <- pmax( 1, round( ( n * full$peaks[ mixed ] - hpap$peaks[ row[ mixed ] ] ) / ( n - 1 ) ) )
# The mean number of peaks is rounded in the table.  For CD56 on the cells that are
# neither T nor B cells the other two studies have a mean of 1.5, which counts as 2.
without$peaks[ without$species == "human" & without$cell_type == "Non-T non-B" & without$marker == "CD56" ] <- 2
tables <- list( full = full, without = without[ !( used & full$sources == "HPAP" ), ], deleted = full[ !used, ] )

# ---- Models -----------------------------------------------------------------------------

ap <- get.autogating.param( cytometer = "symphony", data.dir = file.path( cfg$hpap.dir, "_train_subsample" ),
    panel.filename = file.path( cfg$hpap.dir, "hpap_panel.csv" ), experiment.filename = file.path( cfg$hpap.dir, "hpap_training_experiment.csv" ),
    events.per.sample = 60000L, figure.dir = file.path( dir, "figures" ), figure.training = FALSE )
fs <- setup.autogating( ap )
# The repeats on random halves only give warnings; the boundaries do not depend on them.
fs$ap$stability.splits <- 0L
transforms <- fs$ap$transform.params
transforms <- transforms[ lengths( transforms ) > 0L ]
samples <- as.character( unique( fs$fcs.event.sample ) )
plain <- function( x ) gsub( "\u00ef", "i", enc2utf8( x ), fixed = TRUE )
known <- gateable.populations( fs$fcs.marker, fs$fcs.panel )$cell_type
types <- unique( unlist( strsplit( levels$populations, ";", fixed = TRUE ) ) )
wanted <- plan.populations( known[ match( types, plain( known ) ) ], fs$fcs.marker, fs$fcs.panel )

events <- lapply( stats::setNames( nm = samples ), function( s )
    readRDS( file.path( cfg$out.dir, "events", paste0( gsub( "[^A-Za-z0-9._+-]+", "_", s ), ".rds" ) ) ) )

#' The model of a table: its gates and its labels of the kept cells.
fit <- function( table ) {
    untrained <- build.gating.model( wanted, fs$fcs.marker, fs$fcs.panel, table = table )
    plan <- attr( untrained, "plan" )
    plan <- plan[ !is.na( plan$gate ) & !duplicated( plan$cell_type ), ]
    map <- stats::setNames( plan$gate, plain( plan$cell_type ) )
    model <- define.gates( fs, fs$ap, untrained )
    labels <- lapply( samples, function( s ) {
        e <- events[[ s ]]
        d <- read.sample.events( fs, s )
        found <- apply.model( model, d, transforms )$events
        as.data.frame( lapply( c( L1 = "L1", L2 = "L2" ), function( l ) labels.at( found, map, levels, l, nrow( d ) )[ e$rows ] ) )
    } )
    list( boundaries = model$trained.boundaries, labels = do.call( rbind, labels ) )
}
fits <- lapply( tables, fit )

# ---- Comparison -------------------------------------------------------------------------

drawn <- do.call( rbind, lapply( events, function( e ) e$labels[ , c( "flowjo.L1", "flowjo.L2" ) ] ) )
inside <- drawn$flowjo.L1 != outside
combine <- function( label, level ) {
    tab <- levels[ levels$level == level, ]
    reference <- strsplit( tab$reference, ";", fixed = TRUE )
    out <- rep( tab$label, lengths( reference ) )[ match( label, unlist( reference ) ) ]
    ifelse( is.na( out ), "Other", out )
}
truth <- list( L1 = combine( drawn$flowjo.L1, "L1" ), L2 = combine( drawn$flowjo.L2, "L2" ) )

gates <- names( fits$full$boundaries )
# A gate has moved when a threshold differs by more than 0.005 on the display scale.
thresholds <- function( f, g ) unlist( lapply( f$boundaries[[ g ]], function( b ) c( b$threshold.x, b$threshold.y ) ) )
moved <- vapply( fits, function( f ) vapply( gates, function( g )
    any( abs( thresholds( f, g ) - thresholds( fits$full, g ) ) > 0.005, na.rm = TRUE ), NA ), logical( length( gates ) ) )
utils::write.csv( data.frame( gate = gates, moved[ , -1L ] ), file.path( dir, "gates.csv" ), row.names = FALSE )

scores <- do.call( rbind, lapply( names( fits ), function( m ) do.call( rbind, lapply( c( "L1", "L2" ), function( l ) {
    populations <- setdiff( unique( levels$label[ levels$level == l ] ), rest.labels )
    do.call( rbind, lapply( populations, function( p ) cbind( table = m, one.score( l, p, truth[[ l ]][ inside ] == p, fits[[ m ]]$labels[[ l ]][ inside ] == p ) ) ) )
} ) ) ) )
utils::write.csv( scores, file.path( dir, "scores.csv" ), row.names = FALSE )
labels <- stats::aggregate( f1 ~ table + level, scores, mean )
labels$changed.pct <- mapply( function( m, l ) 100 * mean( fits[[ m ]]$labels[[ l ]] != fits$full$labels[[ l ]] ), labels$table, labels$level )
utils::write.csv( labels, file.path( dir, "labels.csv" ), row.names = FALSE )
print( colSums( moved ) )
print( labels, row.names = FALSE )
