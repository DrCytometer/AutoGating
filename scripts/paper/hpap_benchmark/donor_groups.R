# donor_groups.R
#
# Scores every method on the donors that trained the AutoGating models and on the
# other donors separately, on the scoring cells of events/<sample>.rds against the
# drawn gates.
#
# Two sets of populations:
#   all       those of hpap_levels.csv and hpap_activation.csv: converted model,
#             FlowSOM and PhenoGraph
#   combined  those that the names-only model also has (names_only_levels.csv;
#             the two naive subsets are taken together, as are the CD56bright
#             NK cells): both AutoGating models, FlowSOM and PhenoGraph
#
# A cluster takes the population holding most of its cells, and is positive for an
# activation state when most of its cells of the parent are.  This is decided within
# each donor group, which favours the clusterings.
#
# Writes in <out.dir>:
#   scores_by_donor_group.csv              method, setting, seed, group, set, level:
#                                          mean F1, F1 >= 0.8, populations kept
#   scores_by_donor_group_populations.csv  per population, AutoGating and the best
#                                          setting of each clustering
#
# Run after names_only_model.R.

source( "gating_functions.R" )
cfg <- benchmark.config()
dir <- cfg$out.dir
tables <- level.tables( cfg )
combined <- utils::read.csv( "names_only_levels.csv", stringsAsFactors = FALSE )
file.of <- function( s ) paste0( gsub( "[^A-Za-z0-9._+-]+", "_", s ), ".rds" )

samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )
train <- utils::read.csv( file.path( cfg$hpap.dir, "hpap_training_experiment.csv" ), stringsAsFactors = FALSE )
donor.of <- function( x ) sub( "^.*?HPAP-?([0-9]+).*$", "HPAP\\1", x, perl = TRUE )
training.donors <- unique( donor.of( train$sample[ train$gate.calculation %in% TRUE ] ) )

parts <- lapply( samples$sample, function( s ) {
    e <- readRDS( file.path( cfg$out.dir, "events", file.of( s ) ) )
    named <- readRDS( file.path( dir, "names_only", file.of( s ) ) )
    list( labels = e$labels[ e$score, ], own = e$act.autogating, drawn = e$act.flowjo, named = as.data.frame( named, stringsAsFactors = FALSE ),
          sample = rep( s, sum( e$score ) ) )
} )
bind <- function( k ) do.call( rbind, lapply( parts, `[[`, k ) )
labels <- bind( "labels" ); own.calls <- bind( "own" ); drawn.calls <- bind( "drawn" ); named <- bind( "named" )
group <- ifelse( donor.of( unlist( lapply( parts, `[[`, "sample" ) ) ) %in% training.donors, "training donors", "other donors" )
rm( parts )

# Labels of names_only_levels.csv from those of hpap_levels.csv.
combine <- function( lab, level ) {
    tab <- combined[ combined$level == level, ]
    ref <- strsplit( tab$reference, ";", fixed = TRUE )
    out <- rep( tab$label, lengths( ref ) )[ match( lab, unlist( ref ) ) ]
    ifelse( is.na( out ), "Other", out )
}
inside <- labels$flowjo.L1 != outside
reference <- list( all = list( L1 = labels$flowjo.L1, L2 = labels$flowjo.L2 ),
                   combined = list( L1 = combine( labels$flowjo.L1, "L1" ), L2 = combine( labels$flowjo.L2, "L2" ) ) )

# F1 and recall of every label from the two label vectors.
label.scores <- function( level, called, truth ) {
    pops <- setdiff( sort( unique( truth ) ), rest.labels )
    n <- table( factor( truth, pops ) ); m <- table( factor( called, pops ) )
    tp <- table( factor( truth[ called == truth ], pops ) )
    data.frame( level = level, population = pops, cells = as.integer( n ), recall = as.numeric( tp / n ),
                precision = as.numeric( tp / pmax( m, 1L ) ), f1 = as.numeric( 2 * tp / ( n + m ) ), stringsAsFactors = FALSE )
}
majority <- function( clusters, truth ) {
    tab <- table( clusters, truth )
    unname( stats::setNames( colnames( tab )[ max.col( tab, ties.method = "first" ) ], rownames( tab ) )[ as.character( clusters ) ] )
}

score.method <- function( method, setting, seed, own = NULL, calls = NULL, clusters = NULL, sets = names( reference ) ) {
    out <- list()
    for ( g in unique( group ) ) for ( set in sets ) {
        i <- which( inside & group == g )
        d <- lapply( c( "L1", "L2" ), function( lv ) {
            truth <- reference[[ set ]][[ lv ]][ i ]
            label.scores( lv, if ( is.null( clusters ) ) own[[ set ]][[ lv ]][ i ] else majority( clusters[ i ], truth ), truth )
        } )
        if ( set == "all" ) d <- c( d, lapply( seq_len( nrow( tables$activation ) ), function( k ) {
            a <- tables$activation[ k, ]
            j <- i[ labels[[ paste0( "flowjo.", a$parent.level ) ]][ i ] == a$parent ]
            truth <- drawn.calls[ j, a$label ]
            if ( !length( j ) || anyNA( truth ) ) return( NULL )
            called <- if ( is.null( clusters ) ) calls[ j, a$label ] else
                unname( ( tapply( truth, clusters[ j ], mean ) > 0.5 )[ as.character( clusters[ j ] ) ] )
            one.score( "L3", a$label, truth, called %in% TRUE )
        } ) )
        out[[ length( out ) + 1L ]] <- cbind( method = method, setting = setting, seed = seed, group = g, set = set,
                                              do.call( rbind, d ), stringsAsFactors = FALSE )
    }
    do.call( rbind, out )
}

own <- list( L1 = labels$autogating.L1, L2 = labels$autogating.L2 )
results <- list(
    score.method( "AutoGating, converted", "", 0L, calls = own.calls,
                  own = list( all = own, combined = list( L1 = combine( own$L1, "L1" ), L2 = combine( own$L2, "L2" ) ) ) ),
    score.method( "AutoGating, names only", "", 0L, own = list( combined = named ), sets = "combined" ) )
for ( f in list.files( file.path( cfg$out.dir, "flowsom" ), "\\.rds$", full.names = TRUE ) ) {
    r <- readRDS( f )
    if ( length( r$nodes ) != length( group ) ) stop( basename( f ), " has another number of cells than the events files." )
    results[[ length( results ) + 1L ]] <- score.method( "FlowSOM nodes", sprintf( "grid %d", r$grid ), r$seed, clusters = r$nodes )
    for ( k in names( r$meta ) )
        results[[ length( results ) + 1L ]] <- score.method( "FlowSOM", sprintf( "grid %d, k %s", r$grid, k ), r$seed, clusters = r$meta[[ k ]][ r$nodes ] )
    message( basename( f ) )
}
for ( f in list.files( file.path( cfg$out.dir, "phenograph" ), "\\.rds$", full.names = TRUE ) ) {
    r <- readRDS( f )
    if ( length( r$clusters ) != length( group ) ) stop( basename( f ), " has another number of cells than the events files." )
    results[[ length( results ) + 1L ]] <- score.method( "PhenoGraph", sprintf( "k %d", r$k ), r$seed, clusters = r$clusters )
    message( basename( f ) )
}

scores <- do.call( rbind, results )
summary <- summarise.scores( scores, c( "method", "setting", "seed", "group", "set" ) )
utils::write.csv( summary, file.path( dir, "scores_by_donor_group.csv" ), row.names = FALSE )

# The best setting of each method: highest mean F1 at L2, combined populations, donors
# outside training, averaged over the seeds.
l2 <- summary[ summary$level == "L2" & summary$group == "other donors" & summary$set == "combined", ]
mean.f1 <- stats::aggregate( mean.f1 ~ method + setting, l2, mean )
best <- do.call( rbind, lapply( split( mean.f1, mean.f1$method ), function( d ) d[ which.max( d$mean.f1 ), ] ) )
keep <- paste( scores$method, scores$setting ) %in% paste( best$method, best$setting )
utils::write.csv( scores[ keep, ], file.path( dir, "scores_by_donor_group_populations.csv" ), row.names = FALSE )
options( width = 200 )
print( merge( summary, best[ c( "method", "setting" ) ] ), row.names = FALSE )
