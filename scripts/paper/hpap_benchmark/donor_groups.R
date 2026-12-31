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
#             NK cells): both AutoGating models, FlowSOM and PhenoGraph.  With the
#             automated models gated (run_automated_models.R) also the activation
#             states of activation_names_only.csv, for these and the reviewed model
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
# Run it for the reviewed model; run_automated_models.R runs it again for the model
# converted without review.

source( "gating_functions.R" )
cfg <- benchmark.config()
dir <- cfg$out.dir
tables <- level.tables( cfg )
combined <- utils::read.csv( "names_only_levels.csv", stringsAsFactors = FALSE )
states <- utils::read.csv( "activation_names_only.csv", stringsAsFactors = FALSE )
# Results of the names-only and the reviewed model, when cfg$out.dir is the folder of an
# automated model.
names.dir <- file.path( dirname( cfg$out.dir ), "names_only" )
main <- dirname( dirname( cfg$out.dir ) )
with.states <- dir.exists( file.path( names.dir, "events" ) )
file.of <- function( s ) paste0( gsub( "[^A-Za-z0-9._+-]+", "_", s ), ".rds" )

samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )
train <- utils::read.csv( file.path( cfg$hpap.dir, "hpap_training_experiment.csv" ), stringsAsFactors = FALSE )
donor.of <- function( x ) sub( "^.*?HPAP-?([0-9]+).*$", "HPAP\\1", x, perl = TRUE )
training.donors <- unique( donor.of( train$sample[ train$gate.calculation %in% TRUE ] ) )

parts <- lapply( samples$sample, function( s ) {
    e <- readRDS( file.path( cfg$out.dir, "events", file.of( s ) ) )
    named <- readRDS( file.path( dir, "names_only", file.of( s ) ) )
    other <- before <- NULL
    if ( with.states ) {
        other <- readRDS( file.path( names.dir, "events", file.of( s ) ) )
        before <- readRDS( file.path( main, "events", file.of( s ) ) )
        rows <- e$rows[ e$score ]
        if ( !identical( rows, other$rows[ other$score ] ) || !identical( rows, before$rows[ before$score ] ) ) stop( s, ": the models were scored on different cells." )
    }
    list( labels = e$labels[ e$score, ], own = e$act.autogating, drawn = e$act.flowjo, named = as.data.frame( named, stringsAsFactors = FALSE ),
          named.states = other$act.autogating, reviewed = before$act.autogating,
          sample = rep( s, sum( e$score ) ) )
} )
bind <- function( k ) do.call( rbind, lapply( parts, `[[`, k ) )
labels <- bind( "labels" ); own.calls <- bind( "own" ); drawn.calls <- bind( "drawn" ); named <- bind( "named" )
group <- ifelse( donor.of( unlist( lapply( parts, `[[`, "sample" ) ) ) %in% training.donors, "training donors", "other donors" )
named.states <- bind( "named.states" ); reviewed.calls <- bind( "reviewed" )
rm( parts )

# Labels of names_only_levels.csv from those of hpap_levels.csv.
combine <- function( lab, level ) {
    tab <- combined[ combined$level == level, ]
    ref <- strsplit( tab$reference, ";", fixed = TRUE )
    out <- rep( tab$label, lengths( ref ) )[ match( lab, unlist( ref ) ) ]
    ifelse( is.na( out ), "Other", out )
}
inside <- labels$flowjo.L1 != outside
# Activation states of the names-only model from those of hpap_activation.csv.
join <- function( calls ) {
    out <- lapply( strsplit( states$reference, ";", fixed = TRUE ), function( s ) rowSums( calls[ , s, drop = FALSE ] ) > 0 )
    matrix( unlist( out ), nrow( calls ), dimnames = list( NULL, states$label ) )
}
reference <- list( all = list( L1 = labels$flowjo.L1, L2 = labels$flowjo.L2 ),
                   combined = list( L1 = combine( labels$flowjo.L1, "L1" ), L2 = combine( labels$flowjo.L2, "L2" ) ) )

activation <- list( all = tables$activation, combined = states[ with.states, ] )
drawn.of <- list( all = drawn.calls, combined = join( drawn.calls ) )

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

score.method <- function( method, setting, seed, own = NULL, calls = NULL, clusters = NULL, sets = names( reference ), levels = c( "L1", "L2" ) ) {
    out <- list()
    for ( g in unique( group ) ) for ( set in sets ) {
        i <- which( inside & group == g )
        d <- lapply( levels, function( lv ) {
            truth <- reference[[ set ]][[ lv ]][ i ]
            label.scores( lv, if ( is.null( clusters ) ) own[[ set ]][[ lv ]][ i ] else majority( clusters[ i ], truth ), truth )
        } )
        d <- c( d, lapply( seq_len( nrow( activation[[ set ]] ) ), function( k ) {
            a <- activation[[ set ]][ k, ]
            j <- i[ reference[[ set ]][[ a$parent.level ]][ i ] == a$parent ]
            truth <- drawn.of[[ set ]][ j, a$label ]
            if ( !length( j ) || anyNA( truth ) ) return( NULL )
            called <- if ( is.null( clusters ) ) calls[[ set ]][ j, a$label ] else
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
    score.method( if ( with.states ) "AutoGating, converted" else "AutoGating, converted and reviewed", "", 0L, calls = list( all = own.calls, combined = join( own.calls ) ),
                  own = list( all = own, combined = list( L1 = combine( own$L1, "L1" ), L2 = combine( own$L2, "L2" ) ) ) ),
    score.method( "AutoGating, names only", "", 0L, own = list( combined = named ), calls = list( combined = named.states ), sets = "combined" ),
    if ( with.states ) score.method( "AutoGating, converted and reviewed", "", 0L, calls = list( combined = join( reviewed.calls ) ), sets = "combined", levels = character( 0 ) ) )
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
keep <- scores$method == "AutoGating, converted and reviewed" | paste( scores$method, scores$setting ) %in% paste( best$method, best$setting )
utils::write.csv( scores[ keep, ], file.path( dir, "scores_by_donor_group_populations.csv" ), row.names = FALSE )
options( width = 200 )
print( merge( summary, best[ c( "method", "setting" ) ] ), row.names = FALSE )
