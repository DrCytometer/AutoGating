# summary.R
#
# The AutoGating models side by side, from the finished results:
#
#   converted    drawn gates converted, no review edits
#   names only   built from the marker names
#   reviewed     the converted model after the review of its gates (the
#                benchmark run)
#
# Writes in <out.dir>/automated/summary:
#   scores.csv               mean F1, populations with F1 >= 0.8 and populations kept,
#                            per level and donor group, with the best setting of each
#                            clustering; set "all" and set "combined" (the populations
#                            that the names-only model also has)
#   populations.csv          per population: recall, precision and F1 of each model
#   populations_shared.csv   per population of the names-only model: every method, with
#                            the best setting of each clustering, per donor group
#   lost_populations.csv     the populations with a recall below 0.5
#   recovery.csv             published disease findings recovered (07_statistics.R)
#   recovery_shared.csv      the same, only for the published populations that the
#                            names-only model also has
#   stability.csv            share of cells whose label changes after retraining
#
# Started by run_automated_models.R.

source( "automated_functions.R" )
cfg <- benchmark.config()
dir <- file.path( automated.dir( cfg ), "summary" )
dir.create( dir, showWarnings = FALSE )
folders <- c( "converted" = arm.dir( cfg, "converted" ), "names only" = arm.dir( cfg, "names_only" ), "reviewed" = main.dir( cfg ) )
read <- function( model, ... ) utils::read.csv( file.path( folders[[ model ]], ... ), stringsAsFactors = FALSE )
write.out <- function( d, f ) { rownames( d ) <- NULL; utils::write.csv( d, file.path( dir, f ), row.names = FALSE ) }
stack.models <- function( f ) do.call( rbind, lapply( names( folders ), function( m ) cbind( model = m, f( m ), stringsAsFactors = FALSE ) ) )

# ---- Scores ---------------------------------------------------------------------------

own <- read( "converted", "scores_by_donor_group.csv" )
reviewed <- read( "reviewed", "scores_by_donor_group.csv" )
reviewed <- reviewed[ reviewed$method == "AutoGating, converted", ]
reviewed$method <- "AutoGating, converted and reviewed"
own$setting[ is.na( own$setting ) ] <- ""; reviewed$setting[ is.na( reviewed$setting ) ] <- ""
s <- rbind( own, reviewed )
# Best setting of a clustering: highest mean F1 at L2 on the donors outside training,
# averaged over the seeds; the other columns are averaged over the seeds too.
s <- stats::aggregate( cbind( populations, mean.f1, f1.at.least.0.8, kept ) ~ method + setting + group + set + level, s, mean )
l2 <- s[ s$level == "L2" & s$group == "other donors", ]
if ( !nrow( l2 ) ) l2 <- s[ s$level == "L2", ]
best <- do.call( rbind, lapply( split( l2, l2[ c( "method", "set" ) ], drop = TRUE ), function( d ) d[ which.max( d$mean.f1 ), c( "method", "set", "setting" ) ] ) )
s <- merge( s, best )
write.out( s[ order( s$set, s$group, s$level, s$method ), c( "set", "group", "level", "method", "setting", "populations", "mean.f1", "f1.at.least.0.8", "kept" ) ], "scores.csv" )

# Every method on the populations that the names-only model also has.
pops <- rbind( read( "converted", "scores_by_donor_group_populations.csv" ),
               transform( subset( read( "reviewed", "scores_by_donor_group_populations.csv" ), method == "AutoGating, converted" ),
                          method = "AutoGating, converted and reviewed" ) )
pops <- pops[ pops$set == "combined", ]
pops$setting[ is.na( pops$setting ) ] <- ""
write.out( stats::aggregate( cbind( cells, recall, precision, f1 ) ~ method + setting + group + level + population, pops, mean ), "populations_shared.csv" )

catch.all <- c( cfg$sep.catch.all, "Outside anchor" )
pops <- stack.models( function( m ) { d <- read( m, "scores_populations.csv" )
    d[ d$method == "AutoGating" & !( d$population %in% catch.all ), c( "level", "population", "n.reference", "recall", "precision", "f1" ) ] } )
write.out( pops, "populations.csv" )
write.out( pops[ !is.na( pops$recall ) & pops$recall < 0.5, ], "lost_populations.csv" )

# ---- Published findings ---------------------------------------------------------------

recovery <- stack.models( function( m ) { d <- read( m, "stats_recovery.csv" ); d[ is.na( d$grid ) & is.na( d$k ), ] } )
write.out( unique( transform( recovery, model = ifelse( method == "AutoGating", model, "" ) ) ), "recovery.csv" )

published <- utils::read.csv( file.path( cfg$compare.dir, cfg$published.tests ), check.names = FALSE, stringsAsFactors = FALSE )
contrasts <- c( "AAb+ vs ND" = "AAb_ND", "T1D vs ND" = "T1D_ND", "T1D vs AAb+" = "T1D_AAb" )
have <- function( d ) unique( d$published.name[ !is.na( d$p ) & !is.na( d$published.name ) & d$published.name != "" ] )
tests <- c( lapply( stats::setNames( nm = names( folders ) ), function( m ) read( m, "stats", "autogating.csv" ) ),
            list( "FlowJo" = read( "reviewed", "stats", "flowjo.csv" ), "authors, same test" = read( "reviewed", "stats", "authors_mixed.csv" ) ) )
shared <- do.call( rbind, lapply( unique( published$tissue ), function( pool ) {
    target <- published[ published$tissue == pool & published$fig2a.filter %in% TRUE, ]
    here <- lapply( tests, function( d ) d[ d$design == paste0( "disease:", pool ), ] )
    target <- target[ target$population %in% Reduce( intersect, lapply( here, have ) ), ]
    do.call( rbind, lapply( names( here ), function( m ) {
        found <- vapply( seq_len( nrow( target ) ), function( i ) any( vapply( names( contrasts ), function( cn ) {
            way <- target[[ paste0( "dir.", contrasts[[ cn ]] ) ]][ i ]
            r <- here[[ m ]][ here[[ m ]]$published.name %in% target$population[ i ] & here[[ m ]]$contrast == cn, ]
            way %in% c( "up", "down" ) && any( r$p <= cfg$stats.alpha & sign( r$estimate ) == c( up = 1, down = -1 )[[ way ]], na.rm = TRUE )
        }, NA ) ), NA )
        data.frame( pool = pool, gating = m, published = nrow( target ), recovered = sum( found ), stringsAsFactors = FALSE )
    } ) )
} ) )
write.out( shared, "recovery_shared.csv" )

# ---- Stability -------------------------------------------------------------

write.out( stack.models( function( m ) read( m, "retraining", "label_change_pairs.csv" )[ c( "comparison", "model.a", "model.b", "changed",
    "changed.untrained.donors", "L2.median.f1", "L2.worst.f1", "L2.worst", "median.point.difference" ) ] ), "stability.csv" )
options( width = 200, digits = 3 )
print( s[ s$group == "other donors", c( "set", "level", "method", "setting", "populations", "mean.f1", "f1.at.least.0.8", "kept" ) ], row.names = FALSE )
print( shared, row.names = FALSE )
message( "Tables: ", dir )
