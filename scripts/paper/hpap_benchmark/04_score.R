# 04_score.R
#
# Scores every labelling against the reference gating on the pooled scoring
# events.  The reference is the FlowJo gating when 01_gate_events.R had a
# FlowJo workspace, otherwise AutoGating (then only the clusterings are
# scored, against AutoGating).
#
#   AutoGating: its own labels and activation calls, compared directly.
#   FlowSOM (every grid, seed, metacluster k, and the nodes themselves) and
#   PhenoGraph (every k, seed): oracle annotation, each cluster taking the
#   reference label holding most of its cells (compare_functions.R).
#
# Levels: L1 and L2 are partitions (hpap_levels.csv).  L3 is L2 plus the
# activation states (hpap_activation.csv), each scored as positive/negative
# within the cells of its parent label; for clusterings a cluster is called
# positive when most of its parent cells are positive in the reference.
# Cells outside the reference anchor are not scored.
#
# Writes in cfg$out.dir:
#   scores_populations.csv  method, grid, k, seed, n.clusters, level,
#                           population, n.reference, precision, recall, f1;
#   scores_summary.csv      per labelling and level: mean, median and
#                           event-weighted F1 (L3: L2 populations plus
#                           activation states).
#
# Run in R from the compare folder after 02 and 03:
#   source( "04_score.R" )

source( "compare_config.R" )

samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )$sample
score.set <- read.score.set( cfg, samples )
activation <- utils::read.csv( file.path( cfg$compare.dir, "hpap_activation.csv" ),
                               stringsAsFactors = FALSE, check.names = FALSE )

ref <- if ( "flowjo.L1" %in% names( score.set$labels ) ) "flowjo" else "autogating"
message( "Reference: ", ref )
ref.labels <- list( L1 = score.set$labels[[ paste0( ref, ".L1" ) ]],
                    L2 = score.set$labels[[ paste0( ref, ".L2" ) ]] )
ref.calls <- score.set[[ paste0( "act.", ref ) ]]
scored <- ref.labels$L1 != outside.label

score.labelling <- function( method, grid, k, seed, n.clusters, clusters = NULL,
                             labels = NULL, calls = NULL ) {
    rows <- list()
    for ( lv in c( "L1", "L2" ) ) {
        r <- ref.labels[[ lv ]][ scored ]
        pred <- if ( is.null( clusters ) ) labels[[ lv ]][ scored ] else
            oracle.labels( clusters[ scored ], r )
        rows[[ lv ]] <- cbind( level = lv, label.f1( pred, r ) )
    }
    act <- activation.f1( activation, lapply( ref.labels, `[`, scored ), ref.calls[ scored, , drop = FALSE ],
                          clusters = if ( !is.null( clusters ) ) clusters[ scored ],
                          calls = if ( !is.null( calls ) ) calls[ scored, , drop = FALSE ] )
    if ( !is.null( act ) ) rows$L3 <- cbind( level = "L3", act )
    cbind( method = method, grid = grid, k = k, seed = seed, n.clusters = n.clusters,
           do.call( rbind, rows ), stringsAsFactors = FALSE )
}

results <- list()

if ( ref == "flowjo" )
    results[[ "autogating" ]] <- score.labelling(
        "AutoGating", NA, NA, NA, NA,
        labels = list( L1 = score.set$labels$autogating.L1, L2 = score.set$labels$autogating.L2 ),
        calls = score.set$act.autogating )

# All labellings of one clustering file.
score.file <- function( f ) {
    r <- readRDS( f )
    if ( is.null( r$nodes ) ) return( score.labelling( "PhenoGraph", NA, r$k, r$seed, length( unique( r$clusters ) ), clusters = r$clusters ) )
    out <- list( score.labelling( "FlowSOM nodes", r$grid, r$grid^2, r$seed, length( unique( r$nodes ) ), clusters = r$nodes ) )
    for ( k in names( r$meta ) ) {
        cl <- r$meta[[ k ]][ r$nodes ]
        out[[ k ]] <- score.labelling( "FlowSOM", r$grid, as.integer( k ), r$seed, length( unique( cl ) ), clusters = cl )
    }
    do.call( rbind, out )
}

if ( is.null( cfg$clustering.scores ) ) {
    files <- unlist( lapply( c( "flowsom", "phenograph" ), function( folder )
        list.files( file.path( cfg$out.dir, folder ), "\\.rds$", full.names = TRUE ) ) )
    rm( score.set )
    workers <- min( cfg$score.workers, length( files ) )
    if ( workers > 1L ) {
        cl <- parallel::makeCluster( workers )
        parallel::clusterExport( cl, c( "ref.labels", "ref.calls", "scored", "activation", "score.labelling", "label.f1", "oracle.labels", "activation.f1" ) )
        results <- c( results, parallel::parLapplyLB( cl, files, score.file, chunk.size = 1L ) )
        parallel::stopCluster( cl )
    } else results <- c( results, lapply( files, score.file ) )
}

if ( !is.null( cfg$clustering.scores ) ) {
    earlier <- utils::read.csv( cfg$clustering.scores, stringsAsFactors = FALSE )
    results[[ "clusterings" ]] <- earlier[ earlier$method != "AutoGating", names( results[[ 1L ]] ) ]
}

scores <- do.call( rbind, results )
rownames( scores ) <- NULL
scores$preregistered <- scores$population %in% cfg$preregistered
utils::write.csv( scores, file.path( cfg$out.dir, "scores_populations.csv" ), row.names = FALSE )

# ---- Summary per labelling and level ---------------------------------------------

summarise.f1 <- function( d ) data.frame(
    n.populations = nrow( d ), mean.f1 = mean( d$f1 ), median.f1 = stats::median( d$f1 ),
    weighted.f1 = sum( d$f1 * d$n.reference ) / sum( d$n.reference ) )

id <- c( "method", "grid", "k", "seed", "n.clusters" )
by.labelling <- split( scores, do.call( paste, c( scores[ id ], sep = "|" ) ) )
summary <- do.call( rbind, lapply( by.labelling, function( d ) {
    head <- d[ 1L, id ]
    rbind( cbind( head, level = "L1", summarise.f1( d[ d$level == "L1", ] ) ),
           cbind( head, level = "L2", summarise.f1( d[ d$level == "L2", ] ) ),
           cbind( head, level = "L3", summarise.f1( d[ d$level %in% c( "L2", "L3" ), ] ) ) )
} ) )
rownames( summary ) <- NULL
utils::write.csv( summary, file.path( cfg$out.dir, "scores_summary.csv" ), row.names = FALSE )
message( sprintf( "Scored %d labellings.", length( by.labelling ) ) )
