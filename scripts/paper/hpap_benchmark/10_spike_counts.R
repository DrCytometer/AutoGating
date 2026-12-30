# 10_spike_counts.R
#
# Count-level spike-in.  The event-level spike-in of 09_spike_in.R is
# limited by how many cells of a subset a donor's spleen holds.  Here a rare
# target population is instead increased in the spiked donors' own head pLN
# counts: the target is multiplied by a fold change f, so every feature of
# every method gains (f - 1) times the target events it holds, and so does
# every denominator.  The events gained are the target's own, so each
# method's features gain them where that method puts the target's cells.
# Counts are expected values (rounded), with no sampling noise added.
#
# This changes counts, not events: AutoGating's gates and FlowSOM's nodes are
# those of the unspiked data, so how a method adapts to new events is not
# tested here (09_spike_in.R tests that).
#
# Targets (cfg$counts.targets): FlowJo paths, or list( parent, select ) for
# the target named in cfg$counts.bracket defined without the gates, on the
# recipients' events: the metacluster ("metacluster") of a SOM built on the
# parent events of every donor (cfg$spike.bracket.grid, cfg$spike.bracket.k)
# with the highest F1 against the gated target, or ("neighbourhood") each
# donor's parent events nearest (Euclidean, cfg$cluster.markers) to the
# median profile of the gated target's events over all donors, as many as
# the gate holds in that donor.
#
# Donors and splits are those of 09_spike_in.R (donors.csv and splits.csv in
# cfg$spike.folder).  The clusterings are its SOMs of arm "CD45" at level
# cfg$counts.som.level (every grid and seed), whose added events are a
# negligible share of the build; the target's events are put on their nodes
# with FlowSOM's own mapping (nearest code), as the build put the recipient's.
#
# Tests and summaries as in 09_spike_in.R (compare_functions.R): the splits
# with their background, and the paired design.  For the paired design each
# donor's recipient events are split into two disjoint random halves, like
# two aliquots: half A unspiked, and half B with the target's events in it
# multiplied by f.  Designs are identified by target and fold.
#
# Writes in cfg$out.dir/<cfg$counts.folder>:
#   bracket.rds, bracket.csv  the targets defined without the gates, and their
#                             precision, recall and F1 against the gate;
#   donors/<donor>.rds        per method: events of every population (all, and
#                             per half) and the target's events in each
#                             (indices within the target), and which target
#                             events are in half B; per SOM: the target's
#                             events per node, and the recipient's anchor
#                             events of each half and the target's events in
#                             half B per node;
#   targets.csv               events of each target per donor;
#   tests/<tag>.rds, summary_features.csv, summary_runs.csv,
#   summary_threshold.csv, paired.csv   as in 09_spike_in.R.
#
# Runs after 09_spike_in.R.  Existing result files are skipped (delete to
# redo).  Run from the scripts folder in a fresh R process:
#   Rscript 10_spike_counts.R
#   Rscript -e "cfg <- list( spike.test = TRUE ); source( '10_spike_counts.R' )"

source( "compare_config.R" )
if ( isTRUE( cfg$spike.test ) ) cfg <- utils::modifyList( cfg, c( cfg$spike.test.settings, cfg$counts.test.settings ) )
if ( cfg$install.autogating ) devtools::install( cfg$pkg.dir, upgrade = FALSE, quiet = TRUE )
library( AutoGating )
library( FlowSOM )

# Maps and nearest nodes as in 09_spike_in.R.
source( file.path( cfg$compare.dir, "som_maps.R" ) )
som.library <- setup.som.maps( cfg$out.dir, file.path( cfg$compare.dir, "som_maps.c" ) )

alpha <- cfg$stats.alpha
spike.dir <- file.path( cfg$out.dir, cfg$spike.folder )
counts.dir <- file.path( cfg$out.dir, cfg$counts.folder )
for ( d in c( "donors", "tests" ) ) dir.create( file.path( counts.dir, d ), showWarnings = FALSE, recursive = TRUE )
donor.file <- function( d ) file.path( counts.dir, "donors", paste0( d, ".rds" ) )
tests.dir <- file.path( counts.dir, "tests" )
tests.file <- function( tag ) file.path( tests.dir, paste0( tag, ".rds" ) )

# ---- Setup ----------------------------------------------------------------------------

ctx <- setup.comparison( cfg )
if ( is.null( ctx$flowjo ) ) stop( "10_spike_counts.R needs cfg$flowjo.workspace." )
smp <- ctx$samples
fj.map <- ctx$flowjo$populations
pop.map <- utils::read.csv( file.path( cfg$hpap.dir, cfg$population.map ), stringsAsFactors = FALSE )
key.maps <- list( flowjo = fj.map,
                  autogating = stats::setNames( pop.map$model.key, pop.map$flowjo.path )[ pop.map$present ] )
gate.defs <- list( autogating = ctx$model$gate.definitions, flowjo = ctx$flowjo$gate.definitions )

donors <- utils::read.csv( file.path( spike.dir, "donors.csv" ), stringsAsFactors = FALSE )$donor
splits <- utils::read.csv( file.path( spike.dir, "splits.csv" ), stringsAsFactors = FALSE )
spiked.in.split <- t( sapply( split( splits$donor, splits$split ), function( s ) donors %in% s ) )
colnames( spiked.in.split ) <- donors
message( sprintf( "Count-level spike: %d donors, %d splits", length( donors ), nrow( spiked.in.split ) ) )

som.files <- with( expand.grid( grid = cfg$spike.flowsom.grid, seed = cfg$spike.flowsom.seeds ),
                   file.path( spike.dir, "flowsom", sprintf( "CD45_L%d_grid%d_seed%d.rds", cfg$counts.som.level, grid, seed ) ) )
som.files <- som.files[ file.exists( som.files ) ]
codes <- lapply( stats::setNames( som.files, basename( som.files ) ), function( f ) readRDS( f )$codes )

targets <- cfg$counts.targets
defined <- names( targets )[ vapply( targets, is.list, NA ) ]

read.recipient <- function( d ) read.sample.qc( ctx, smp$sample[ smp$donor == d & smp$tissue == cfg$spike.recipient ] )
gate.autogating <- function( x ) {
    app <- ctx$model$application
    run.gating( ctx$model$gate.definitions, x, reference = ctx$model$trained.boundaries,
                modes = app$mode.per.gate, default.mode = app$default.mode,
                drift.limit = app$drift.limit, drift.action = app$drift.action,
                transforms = ctx$transforms )
}
gate.flowjo <- function( x ) run.gating( ctx$flowjo$gate.definitions, x, transforms = ctx$transforms )

#' `FUN` over `X` in up to `workers` R sessions, which load the package,
#' compare_functions.R and som_maps.R and receive the objects named in `export`.
over.workers <- function( X, FUN, export, workers = cfg$spike.workers ) {
    workers <- min( workers, length( X ) )
    if ( workers <= 1L ) return( lapply( X, FUN ) )
    cl <- parallel::makeCluster( workers, outfile = file.path( counts.dir, "workers.log" ) )
    on.exit( parallel::stopCluster( cl ) )
    parallel::clusterExport( cl, c( "som.library", export ) )
    parallel::clusterEvalQ( cl, { library( AutoGating )
                                  source( file.path( cfg$compare.dir, "compare_functions.R" ) )
                                  source( file.path( cfg$compare.dir, "som_maps.R" ) ); use.som.maps( som.library ) } )
    parallel::parLapplyLB( cl, X, FUN, chunk.size = 1L )
}
common <- c( "cfg", "ctx", "smp", "fj.map", "read.recipient", "gate.flowjo", "gate.autogating" )

# ---- Targets defined without the gates --------------------------------------------------

bracket.file <- file.path( counts.dir, "bracket.rds" )
bracket <- NULL
if ( length( defined ) && !file.exists( bracket.file ) ) {
    parents <- unique( vapply( targets[ defined ], `[[`, "", "parent" ) )
    gated <- targets[[ cfg$counts.bracket ]]
    collect <- function( d ) {
        x <- read.recipient( d ); fj <- gate.flowjo( x )
        lapply( stats::setNames( nm = parents ), function( p ) {
            rows <- population.rows( fj, p, fj.map )
            list( expr = x[ rows, cfg$cluster.markers, drop = FALSE ], target = rows %in% population.rows( fj, gated, fj.map ) )
        } )
    }
    parts <- stats::setNames( over.workers( donors, collect, c( common, "parents", "gated" ) ), donors )
    defs <- list(); info <- list()
    for ( t in defined ) {
        a <- targets[[ t ]]
        x <- do.call( rbind, lapply( parts, function( p ) p[[ a$parent ]]$expr ) )
        is.target <- unlist( lapply( parts, function( p ) p[[ a$parent ]]$target ) )
        donor <- rep( donors, vapply( parts, function( p ) nrow( p[[ a$parent ]]$expr ), 0L ) )
        if ( a$select == "metacluster" ) {
            som <- train.som( x, cfg$spike.bracket.grid, cfg$flowsom.rlen, cfg$spike.seed )
            meta <- consensus.metaclusters( som$codes, cfg$spike.bracket.k, cfg$spike.seed )[[ 1L ]]
            mc <- meta[ som$nodes ]
            f1 <- vapply( seq_len( cfg$spike.bracket.k ), function( m ) 2 * sum( mc == m & is.target ) / ( sum( mc == m ) + sum( is.target ) ), 0 )
            keep <- mc == which.max( f1 )
            defs[[ t ]] <- list( select = "metacluster", codes = som$codes, nodes = which( meta == which.max( f1 ) ) )
            rm( som )
        } else {
            centre <- apply( x[ is.target, , drop = FALSE ], 2, stats::median )
            dist <- sqrt( rowSums( sweep( x, 2, centre )^2 ) )
            n <- tapply( is.target, factor( donor, levels = donors ), sum )
            near <- unlist( lapply( donors, function( d ) { i <- which( donor == d ); i[ order( dist[ i ] )[ seq_len( n[[ d ]] ) ] ] } ) )
            keep <- seq_along( donor ) %in% near
            defs[[ t ]] <- list( select = "neighbourhood", centre = centre, n = n )
        }
        tp <- sum( keep & is.target )
        info[[ t ]] <- data.frame( target = t, select = a$select, gate = cfg$counts.bracket, events = sum( keep ),
                                   target.events = sum( is.target ), precision = tp / sum( keep ),
                                   recall = tp / sum( is.target ), f1 = 2 * tp / ( sum( keep ) + sum( is.target ) ) )
    }
    rm( parts, x )
    saveRDS( list( defs = defs, summary = do.call( rbind, info ) ), bracket.file )
}
if ( length( defined ) ) {
    bracket <- readRDS( bracket.file )
    utils::write.csv( bracket$summary, file.path( counts.dir, "bracket.csv" ), row.names = FALSE )
    message( "Targets defined without the gates: ",
             paste( sprintf( "%s F1 %.2f", bracket$summary$target, bracket$summary$f1 ), collapse = "; " ) )
}

# ---- Target events in every feature ------------------------------------------------------

#' Gate one donor's recipient with both methods; for every target, its
#' events within every population of each method and on every node of each
#' SOM.
count.donor <- function( d ) {
    if ( file.exists( donor.file( d ) ) ) return( invisible( NULL ) )
    x <- read.recipient( d ); n <- nrow( x )
    set.seed( cfg$spike.seed + match( d, donors ) )
    half.B <- seq_len( n ) %in% sample.int( n, n %/% 2L )
    res <- list( flowjo = gate.flowjo( x ), autogating = gate.autogating( x ) )
    rows <- lapply( stats::setNames( nm = names( targets ) ), function( t ) {
        a <- targets[[ t ]]
        if ( !is.list( a ) ) return( population.rows( res$flowjo, a, fj.map ) )
        p <- population.rows( res$flowjo, a$parent, fj.map )
        def <- bracket$defs[[ t ]]
        xp <- x[ p, cfg$cluster.markers, drop = FALSE ]
        if ( def$select == "metacluster" ) p[ nearest.node( def$codes, xp ) %in% def$nodes ] else
            p[ order( sqrt( rowSums( sweep( xp, 2, def$centre )^2 ) ) )[ seq_len( def$n[[ d ]] ) ] ]
    } )
    inside <- logical( n )
    methods <- lapply( stats::setNames( nm = names( res ) ), function( m ) {
        tab <- population.table( gate.defs[[ m ]], res[[ m ]], n )[ , c( "key", "n.events" ) ]
        tab$n.A <- tab$n.B <- 0
        member <- lapply( stats::setNames( nm = names( rows ) ), function( t ) list() )
        for ( k in tab$key ) {
            r <- res[[ m ]]$events[[ sub( "/.*$", "", k ) ]][[ sub( "^[^/]*/", "", k ) ]]
            tab$n.B[ tab$key == k ] <- sum( half.B[ r ] )
            tab$n.A[ tab$key == k ] <- length( r ) - sum( half.B[ r ] )
            inside[ r ] <- TRUE
            for ( t in names( rows ) ) member[[ t ]][[ k ]] <- which( inside[ rows[[ t ]] ] )
            inside[ r ] <- FALSE
        }
        list( counts = tab, member = member )
    } )
    on.codes <- function( cd, r ) if ( !length( r ) ) integer( nrow( cd ) ) else
        tabulate( nearest.node( cd, x[ r, colnames( cd ), drop = FALSE ] ), nrow( cd ) )
    nodes <- lapply( codes, function( cd ) lapply( rows, function( r ) on.codes( cd, r ) ) )
    # Each half per node: the recipient's anchor events, and the targets' events in half B.
    anchor <- population.rows( res$flowjo, cfg$anchor.flowjo, fj.map )
    half.nodes <- lapply( codes, function( cd ) list(
        A = on.codes( cd, anchor[ !half.B[ anchor ] ] ), B = on.codes( cd, anchor[ half.B[ anchor ] ] ),
        targets.B = lapply( rows, function( r ) on.codes( cd, r[ half.B[ r ] ] ) ) ) )
    saveRDS( list( donor = d, methods = methods, nodes = nodes, half.nodes = half.nodes, size = lengths( rows ),
                   half.B = lapply( rows, function( r ) half.B[ r ] ) ), donor.file( d ) )
    message( sprintf( "%s: targets %s", d, paste( sprintf( "%s %d", names( rows ), lengths( rows ) ), collapse = ", " ) ) )
    invisible( NULL )
}

todo <- donors[ !file.exists( donor.file( donors ) ) ]
if ( length( todo ) )
    invisible( over.workers( todo, count.donor, c( common, "donors", "targets", "bracket", "codes", "gate.defs", "donor.file", "counts.dir" ) ) )
counted <- stats::setNames( lapply( donors, function( d ) readRDS( donor.file( d ) ) ), donors )
target.size <- t( vapply( counted, `[[`, numeric( length( targets ) ), "size" ) )
utils::write.csv( data.frame( donor = donors, target.size, check.names = FALSE ), file.path( counts.dir, "targets.csv" ), row.names = FALSE )

# ---- Tests: gated populations --------------------------------------------------------------

paths <- utils::read.csv( file.path( cfg$compare.dir, cfg$column.paths ), check.names = FALSE, stringsAsFactors = FALSE )
paths[ is.na( paths ) ] <- ""

gated.tests <- function( m, t, f, den ) {
    tag <- sprintf( "%s_%s_x%s%s", m, t, f, if ( den == "parent" ) "" else "_ofCD45" )
    if ( file.exists( tests.file( tag ) ) ) return( invisible( NULL ) )
    k.num <- unname( key.maps[[ m ]][ paths$flowjo.path ] )
    k.anchor <- unname( key.maps[[ m ]][ cfg$anchor.flowjo ] )
    k.den <- if ( den == "parent" ) unname( key.maps[[ m ]][ paths$denominator.path ] ) else rep( k.anchor, nrow( paths ) )
    found <- !is.na( k.num ) & !is.na( k.den )
    by.donor <- function( FUN ) {
        v <- t( vapply( donors, FUN, numeric( sum( found ) ) ) )
        matrix( v, length( donors ), sum( found ), dimnames = list( donors, paths$csv.column[ found ] ) )
    }
    events <- function( keys, col = "n.events" ) by.donor( function( d ) {
        tab <- counted[[ d ]]$methods[[ m ]]$counts
        v <- tab[[ col ]][ match( keys, tab$key ) ]; ifelse( is.na( v ), 0, v ) } )
    in.target <- function( keys ) by.donor( function( d ) {
        mm <- counted[[ d ]]$methods[[ m ]]$member[[ t ]]; v <- lengths( mm[ keys ] ); v[ is.na( names( v ) ) ] <- 0; unname( v ) } )
    n0 <- events( k.num[ found ] ); N0 <- events( k.den[ found ] )
    a <- round( ( f - 1 ) * in.target( k.num[ found ] ) ); A <- round( ( f - 1 ) * in.target( k.den[ found ] ) )
    anchor0 <- as.vector( events( rep( k.anchor, sum( found ) ) )[ , 1 ] )
    size <- apply( 100 * n0 / anchor0, 2, stats::median, na.rm = TRUE )
    member <- stats::setNames( lapply( donors, function( d ) {
        mm <- counted[[ d ]]$methods[[ m ]]$member[[ t ]][ k.num[ found ] ]
        names( mm ) <- paths$csv.column[ found ]
        mm
    } ), donors )
    total <- target.size[ , t ]
    res <- spike.test.design( n0, N0, n0 + a, N0 + A, a, A, total, size, member, spiked.in.split, alpha,
                              cfg$stats.min.events, tag )
    in.target.B <- function( keys ) by.donor( function( d ) {
        inB <- counted[[ d ]]$half.B[[ t ]]
        vapply( counted[[ d ]]$methods[[ m ]]$member[[ t ]][ keys ], function( i ) sum( inB[ i ] ), 0, USE.NAMES = FALSE ) } )
    member.B <- lapply( stats::setNames( nm = donors ), function( d ) {
        inB <- counted[[ d ]]$half.B[[ t ]]
        lapply( member[[ d ]], function( i ) i[ inB[ i ] ] )
    } )
    h0 <- events( k.num[ found ], "n.A" ); H0 <- events( k.den[ found ], "n.A" )
    ha <- round( ( f - 1 ) * in.target.B( k.num[ found ] ) ); HA <- round( ( f - 1 ) * in.target.B( k.den[ found ] ) )
    h1 <- events( k.num[ found ], "n.B" ) + ha; H1 <- events( k.den[ found ], "n.B" ) + HA
    res$paired <- spike.test.paired( h0, H0, h1, H1, cfg$stats.min.events )
    res$paired.summary <- spike.paired.readout( res$paired, spike.truth( h1, H1, ha, HA ), member.B,
                                                vapply( counted, function( x ) sum( x$half.B[[ t ]] ), 0 ), alpha )
    res$id <- data.frame( method = c( flowjo = "FlowJo", autogating = "AutoGating" )[[ m ]], clustering = NA,
                          denominator = den, target = t, fold = f, stringsAsFactors = FALSE )
    saveRDS( res, tests.file( tag ) )
    invisible( NULL )
}
gated <- expand.grid( den = c( "parent", "CD45+" ), f = cfg$counts.folds, t = names( targets ), m = c( "flowjo", "autogating" ),
                      stringsAsFactors = FALSE )
invisible( over.workers( seq_len( nrow( gated ) ), function( i ) gated.tests( gated$m[ i ], gated$t[ i ], gated$f[ i ], gated$den[ i ] ),
                         c( "cfg", "gated", "gated.tests", "tests.dir", "tests.file", "targets", "donors", "counted", "key.maps", "paths",
                            "target.size", "spiked.in.split", "alpha" ) ) )

# ---- Tests: clusterings ---------------------------------------------------------------------

# Target events per donor and node, for every SOM and target; and for the
# paired tests, the recipient's events of each half and the targets' events
# in half B.
target.nodes <- lapply( stats::setNames( nm = names( codes ) ), function( s )
    lapply( stats::setNames( nm = names( targets ) ), function( t )
        do.call( rbind, lapply( donors, function( d ) counted[[ d ]]$nodes[[ s ]][[ t ]] ) ) ) )
half.nodes <- lapply( stats::setNames( nm = names( codes ) ), function( s ) {
    by.donor <- function( FUN ) do.call( rbind, lapply( donors, function( d ) FUN( counted[[ d ]]$half.nodes[[ s ]] ) ) )
    list( A = by.donor( function( h ) h$A ), B = by.donor( function( h ) h$B ),
          targets.B = lapply( stats::setNames( nm = names( targets ) ), function( t ) by.donor( function( h ) h$targets.B[[ t ]] ) ) )
} )
tasks <- expand.grid( file = som.files, target = names( targets ), fold = cfg$counts.folds, stringsAsFactors = FALSE )
tasks$tag <- sprintf( "flowsom_%s_%s_x%s", sub( "\\.rds$", "", basename( tasks$file ) ), tasks$target, tasks$fold )
tasks <- tasks[ !file.exists( tests.file( tasks$tag ) ), , drop = FALSE ]

som.task <- function( i ) {
    so <- readRDS( tasks$file[ i ] )
    R <- so$recipient[ donors, , drop = FALSE ]
    s <- basename( tasks$file[ i ] )
    S <- round( ( tasks$fold[ i ] - 1 ) * target.nodes[[ s ]][[ tasks$target[ i ] ]] )
    dimnames( S ) <- dimnames( R )
    h <- half.nodes[[ s ]]
    halves <- lapply( list( R0 = h$A, R1 = h$B, S1 = round( ( tasks$fold[ i ] - 1 ) * h$targets.B[[ tasks$target[ i ] ]] ) ),
                      function( mat ) { dimnames( mat ) <- dimnames( R ); mat } )
    id <- data.frame( method = "FlowSOM", clustering = sprintf( "grid%d_seed%d", so$grid, so$seed ),
                      target = tasks$target[ i ], fold = tasks$fold[ i ], stringsAsFactors = FALSE )
    saveRDS( spike.test.clusterings( R, S, so$node.L1, so$meta, spiked.in.split, alpha, cfg$stats.min.events, id, halves ),
             tests.file( tasks$tag[ i ] ) )
    invisible( NULL )
}
if ( nrow( tasks ) )
    invisible( over.workers( seq_len( nrow( tasks ) ), som.task,
                             c( "cfg", "tasks", "donors", "target.nodes", "half.nodes", "spiked.in.split", "alpha", "tests.file",
                                "tests.dir" ), cfg$test.workers ) )

# ---- Summaries ----------------------------------------------------------------------------

spike.summaries( tests.dir, counts.dir, alpha, cfg$spike.power )
