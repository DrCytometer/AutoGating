# 09_spike_in.R
#
# Spike-in sensitivity.  Each donor's own spleen cells are added in silico
# to the same donor's head pLN sample, so every added cell is known, and
# each method is asked whether the spiked samples differ from unspiked ones.
#
# Donors: donors of cfg$spike.group with both tissues; donors of the
# model's training samples are left out when cfg$spike.exclude.training
# is TRUE.  Arms (cfg$spike.arms): the population added.  An arm given as
# a FlowJo path is selected in the source sample with the FlowJo gates.  An
# arm given as list( parent, target, select ) is the same subset defined
# without the gates, to bracket the bias of selecting by gate: events of
# the parent population chosen to match the gated target, either the
# metacluster ("metacluster") of a SOM built on the parent events of every
# donor's source sample (cfg$spike.bracket.grid, cfg$spike.bracket.k) with
# the highest F1 against the target, or ("neighbourhood") each donor's
# parent events nearest (Euclidean, cfg$cluster.markers) to the median
# profile of the target's events over all donors, as many as the target
# holds in that donor.  Levels (cfg$spike.levels): numbers
# of added events, drawn without replacement and nested (the 100 are the
# first 100 of the 1,000).  A donor whose source holds fewer events than a
# level is left out of that level.
#
# Gating.  For every donor, arm and level the added events (from the source
# file after its own time QC) are appended to the recipient's events (after
# their time QC), and the mixed matrix is gated with the trained AutoGating
# model and with the FlowJo gates, as a real file would be.  Level 0 is the
# recipient alone.  FlowJo gates are fixed, so an event's FlowJo labels do
# not depend on the file it is in; AutoGating places its gates on the mixed
# data.
#
# FlowSOM.  One SOM per arm, level, grid and seed, built on the viable
# CD45+ events (cfg$anchor.flowjo) of every donor's recipient plus every
# donor's added events, uncapped.  The nodes of the recipient events give
# the unspiked counts, recipient plus added events the spiked counts, so
# every split reuses the same SOM.  Features: nodes, and metaclusters at
# every k of cfg$spike.flowsom.k below the number of nodes; as a fraction
# of CD45+ and of the clusters sharing their oracle L1 label (plurality of
# the FlowJo L1 labels of all build events).
#
# Statistics (compare_functions.R, spike.test.design()).  In each of
# cfg$spike.splits random splits, cfg$spike.n.spiked donors are spiked and
# the others are not; the same splits with no donor spiked give the
# background.  Per feature: negative-binomial GLM of the counts with the
# log of the feature's denominator as offset, quasi-likelihood F test with
# empirical-Bayes moderation (edgeR::glmQLFit, as Honeychrome's
# run_glm_counts(method = "ql")); one sample per donor, so no donor term.
# BH within method, clustering, denominator, arm, level and split.
# Detection: an increase with q (or p) at or below cfg$stats.alpha; only
# increases count, since the added events dilute every other feature.
# Paired: every donor spiked against its own unspiked sample, donor as a
# blocking factor, scored against the truth (calls that are true and false
# increases, and the fraction of added events in a called feature).  The
# two samples of a donor are disjoint random halves of the recipient's
# events, like two aliquots of one sample: half A gated alone, and half B
# with the added events gated as one file; for FlowSOM, each half's events
# on the nodes of the same SOM.
#
# Donors are gated, and the SOMs of each arm, level and seed built, in
# cfg$spike.workers and cfg$spike.som.workers parallel R sessions.
#
# Truth.  For every feature and donor: the added events counted in it in
# the mixed gating, and the change in its proportion they cause,
# log2( (n / N) / ((n - a) / (N - A)) ), with n, N the events of the feature
# and of its denominator in the mixed gating and a, A the added ones; for
# the paired tests, the same in the gating of half B with the added events.
#
# Cell-level recall: the fraction of the spiked donors' added events lying
# in at least one feature called increased; and the added events' share of
# the excess in those features (events above the donor's unspiked
# proportion times the spiked denominator).
#
# Writes in cfg$out.dir/<cfg$spike.folder>:
#   donors.csv               events, source pool sizes and realised spike
#                            fractions per donor, arm and level;
#   splits.csv               spiked donors of each split;
#   events/<donor>.rds       expression, FlowJo L1 labels and half of the
#                            recipient's anchor events, and expression and
#                            labels of the drawn source events;
#   gating/<donor>.rds       counts and added counts of every run and method
#                            (recipient, half A, recipient and half B with
#                            each arm and level added),
#                            added events in each population, compute times;
#   flowsom/<arm>_L<level>_grid<g>_seed<s>.rds
#                            codebook, metaclusters, recipient and added
#                            events per donor and node, L1 labels per node,
#                            build time;
#   flowsom/halves/<donor>.rds
#                            recipient events of each half per node, per SOM;
#   tests/<tag>.rds          tests per split and feature, truth per donor and
#                            feature, hits and recall per split;
#   summary_features.csv     per feature: detection probability (q and p), its
#                            background, median added events, median true
#                            log2 fold change and median size (% of CD45+);
#   summary_runs.csv         per method, clustering, denominator, arm and level:
#                            tests, hits and background hits per split,
#                            cell-level recall, added share of the excess, and
#                            the paired calls scored against the truth;
#   summary_threshold.csv    smallest true log2 fold change detected in at
#                            least cfg$spike.power of the splits, per decade of
#                            feature size;
#   paired.csv               paired tests, every donor spiked against itself.
#
# Existing result files are skipped (delete to redo).  With cfg$spike.test
# TRUE, cfg$spike.test.settings apply and results go to their own folder.
# Run in R from the scripts folder:
#   source( "09_spike_in.R" )

source( "compare_config.R" )
if ( isTRUE( cfg$spike.test ) ) cfg <- utils::modifyList( cfg, cfg$spike.test.settings )
if ( cfg$install.autogating ) devtools::install( cfg$pkg.dir, upgrade = FALSE, quiet = TRUE )
library( AutoGating )
library( FlowSOM )

# Maps and metaclusters of FlowSOM(), without the parts not used here.
source( file.path( cfg$compare.dir, "som_maps.R" ) )
som.library <- setup.som.maps( cfg$out.dir, file.path( cfg$compare.dir, "som_maps.c" ) )

alpha <- cfg$stats.alpha
spike.dir <- file.path( cfg$out.dir, cfg$spike.folder )
for ( d in c( "events", "gating", "flowsom", "tests" ) )
    dir.create( file.path( spike.dir, d ), showWarnings = FALSE, recursive = TRUE )
donor.file <- function( part, d ) file.path( spike.dir, part, paste0( d, ".rds" ) )

# ---- Setup ----------------------------------------------------------------------------

ctx <- setup.comparison( cfg )
if ( is.null( ctx$flowjo ) ) stop( "09_spike_in.R needs cfg$flowjo.workspace." )
smp <- ctx$samples
fj.map <- ctx$flowjo$populations

pop.map <- utils::read.csv( file.path( cfg$hpap.dir, cfg$population.map ), stringsAsFactors = FALSE )
key.maps <- list( flowjo = fj.map,
                  autogating = stats::setNames( pop.map$model.key, pop.map$flowjo.path )[ pop.map$present ] )
gate.defs <- list( autogating = ctx$model$gate.definitions, flowjo = ctx$flowjo$gate.definitions )

has <- function( t ) smp$donor[ smp$group == cfg$spike.group & smp$tissue == t ]
eligible <- sort( intersect( has( cfg$spike.recipient ), has( cfg$spike.source ) ) )
training <- unique( smp$donor[ smp$gate.calculation %in% TRUE ] )
if ( cfg$spike.exclude.training ) eligible <- setdiff( eligible, training )
donors <- if ( length( cfg$spike.donors ) ) cfg$spike.donors else eligible
if ( length( cfg$spike.n.donors ) ) donors <- utils::head( donors, cfg$spike.n.donors )
message( sprintf( "Spike-in: %d donors (%s)", length( donors ), paste( donors, collapse = ", " ) ) )

# Seeds per donor from the full eligible list, so a run on fewer donors
# draws the same events for them.
set.seed( cfg$spike.seed )
donor.seeds <- stats::setNames( sample.int( .Machine$integer.max, length( eligible ) ), eligible )

gate.autogating <- function( d ) {
    app <- ctx$model$application
    run.gating( ctx$model$gate.definitions, d, reference = ctx$model$trained.boundaries,
                modes = app$mode.per.gate, default.mode = app$default.mode,
                drift.limit = app$drift.limit, drift.action = app$drift.action,
                transforms = ctx$transforms )
}
gate.flowjo <- function( d ) run.gating( ctx$flowjo$gate.definitions, d, transforms = ctx$transforms )

# ---- Subsets defined without the gates ------------------------------------------------

defined <- names( cfg$spike.arms )[ vapply( cfg$spike.arms, is.list, NA ) ]
bracket <- NULL
bracket.file <- file.path( spike.dir, "bracket.rds" )
if ( length( defined ) && !file.exists( bracket.file ) ) {
    parents <- unique( vapply( cfg$spike.arms[ defined ], `[[`, "", "parent" ) )
    targets <- unique( vapply( cfg$spike.arms[ defined ], `[[`, "", "target" ) )
    src <- lapply( stats::setNames( nm = donors ), function( d ) {
        x <- read.sample.qc( ctx, smp$sample[ smp$donor == d & smp$tissue == cfg$spike.source ] )
        fj <- gate.flowjo( x )
        rows <- lapply( stats::setNames( nm = c( parents, targets ) ), function( p ) population.rows( fj, p, fj.map ) )
        list( rows = rows, expr = lapply( stats::setNames( nm = parents ), function( p ) x[ rows[[ p ]], cfg$cluster.markers, drop = FALSE ] ) )
    } )
    pools <- list(); info <- list()
    for ( arm in defined ) {
        a <- cfg$spike.arms[[ arm ]]
        x <- do.call( rbind, lapply( src, function( s ) s$expr[[ a$parent ]] ) )
        donor <- rep( donors, vapply( src, function( s ) length( s$rows[[ a$parent ]] ), 0L ) )
        parent.rows <- unlist( lapply( src, function( s ) s$rows[[ a$parent ]] ) )
        is.target <- unlist( lapply( src, function( s ) s$rows[[ a$parent ]] %in% s$rows[[ a$target ]] ) )
        if ( a$select == "metacluster" ) {
            som <- train.som( x, cfg$spike.bracket.grid, cfg$flowsom.rlen, cfg$spike.seed )
            mc <- consensus.metaclusters( som$codes, cfg$spike.bracket.k, cfg$spike.seed )[[ 1L ]][ som$nodes ]
            f1 <- vapply( seq_len( cfg$spike.bracket.k ), function( m ) 2 * sum( mc == m & is.target ) / ( sum( mc == m ) + sum( is.target ) ), 0 )
            keep <- mc == which.max( f1 )
            rm( som )
        } else {
            centre <- apply( x[ is.target, , drop = FALSE ], 2, stats::median )
            dist <- sqrt( rowSums( sweep( x, 2, centre )^2 ) )
            near <- unlist( lapply( split( seq_along( donor ), factor( donor, levels = donors ) ), function( i )
                i[ order( dist[ i ] )[ seq_len( sum( is.target[ i ] ) ) ] ] ) )
            keep <- seq_along( donor ) %in% near
        }
        tp <- sum( keep & is.target )
        info[[ arm ]] <- data.frame( arm = arm, select = a$select, metacluster = if ( a$select == "metacluster" ) which.max( f1 ) else NA,
                                     events = sum( keep ), target.events = sum( is.target ),
                                     precision = tp / sum( keep ), recall = tp / sum( is.target ),
                                     f1 = 2 * tp / ( sum( keep ) + sum( is.target ) ) )
        pools[[ arm ]] <- lapply( stats::setNames( nm = donors ), function( d ) parent.rows[ keep & donor == d ] )
    }
    rm( src, x )
    saveRDS( list( pools = pools, summary = do.call( rbind, info ) ), bracket.file )
}
if ( length( defined ) ) {
    bracket <- readRDS( bracket.file )
    utils::write.csv( bracket$summary, file.path( spike.dir, "bracket.csv" ), row.names = FALSE )
    message( "Subsets defined without the gates: ", paste( sprintf( "%s F1 %.2f", bracket$summary$arm, bracket$summary$f1 ), collapse = "; " ) )
}

# ---- Gating every donor ---------------------------------------------------------------

#' Gate an event matrix whose rows after `n.rec` are added events, with both
#' methods: population counts, added events per population (their indices
#' among the added rows), gating time per method and time of the whole run.
#' For the recipient alone (no added rows), also the FlowJo anchor rows and
#' L1 labels.
gate.run <- function( x, n.rec ) {
    t0 <- Sys.time()
    n <- nrow( x )
    out <- list()
    for ( m in c( "autogating", "flowjo" ) ) {
        t <- system.time( res <- if ( m == "autogating" ) gate.autogating( x ) else gate.flowjo( x ) )[[ "elapsed" ]]
        tab <- population.table( gate.defs[[ m ]], res, n )[ , c( "key", "n.events" ) ]
        member <- if ( n > n.rec ) lapply( stats::setNames( tab$key, tab$key ), function( k ) {
            r <- res$events[[ sub( "/.*$", "", k ) ]][[ sub( "^[^/]*/", "", k ) ]]
            as.integer( r[ r > n.rec ] - n.rec )
        } )
        tab$n.added <- if ( is.null( member ) ) 0L else lengths( member )
        out[[ m ]] <- list( counts = tab, added = member, seconds = t )
        if ( m == "flowjo" && n == n.rec ) {
            out$anchor <- population.rows( res, cfg$anchor.flowjo, fj.map )
            out$L1 <- level.labels( res, ctx$levels, "L1", "flowjo", n, fj.map )
        }
    }
    out$seconds <- as.numeric( difftime( Sys.time(), t0, units = "secs" ) )
    out
}

process.donor <- function( d ) {
    if ( file.exists( donor.file( "gating", d ) ) && file.exists( donor.file( "events", d ) ) ) return( invisible( NULL ) )
    s.rec <- smp$sample[ smp$donor == d & smp$tissue == cfg$spike.recipient ]
    s.src <- smp$sample[ smp$donor == d & smp$tissue == cfg$spike.source ]
    rec <- read.sample.qc( ctx, s.rec )
    src <- read.sample.qc( ctx, s.src )
    n.rec <- nrow( rec )

    fj.src <- gate.flowjo( src )
    src.anchor <- seq_len( nrow( src ) ) %in% population.rows( fj.src, cfg$anchor.flowjo, fj.map )
    src.L1 <- level.labels( fj.src, ctx$levels, "L1", "flowjo", nrow( src ), fj.map )
    set.seed( donor.seeds[[ d ]] )
    pools <- lapply( stats::setNames( nm = names( cfg$spike.arms ) ), function( arm ) {
        path <- cfg$spike.arms[[ arm ]]
        p <- if ( is.list( path ) ) bracket$pools[[ arm ]][[ d ]] else population.rows( fj.src, path, fj.map )
        if ( is.null( p ) ) stop( sprintf( "%s: no population '%s' in the FlowJo gating.", s.src, path ) )
        p
    } )
    draws <- lapply( pools, function( p ) p[ sample.int( length( p ), min( length( p ), max( cfg$spike.levels ) ) ) ] )

    # Two disjoint random halves of the recipient, as two aliquots: half A
    # unspiked, half B with the added events (paired design).
    half.B <- seq_len( n.rec ) %in% sample.int( n.rec, n.rec %/% 2L )
    runs <- list( L0 = gate.run( rec, n.rec ), H0 = gate.run( rec[ !half.B, , drop = FALSE ], sum( !half.B ) ) )
    runs$H0$anchor <- runs$H0$L1 <- NULL
    for ( arm in names( draws ) ) for ( lv in cfg$spike.levels ) {
        if ( length( draws[[ arm ]] ) < lv ) {
            message( sprintf( "%s %s: %d source events, level %d left out", d, arm, length( draws[[ arm ]] ), lv ) )
            next
        }
        added <- src[ draws[[ arm ]][ seq_len( lv ) ], , drop = FALSE ]
        r <- gate.run( rbind( rec, added ), n.rec )
        r$anchor <- r$L1 <- NULL
        runs[[ paste0( arm, "_L", lv ) ]] <- r
        r <- gate.run( rbind( rec[ half.B, , drop = FALSE ], added ), sum( half.B ) )
        r$anchor <- r$L1 <- NULL
        runs[[ paste0( "H_", arm, "_L", lv ) ]] <- r
    }

    anchor <- runs$L0$anchor
    saveRDS( list(
        donor = d,
        recipient = list( expr = rec[ anchor, cfg$cluster.markers, drop = FALSE ], L1 = runs$L0$L1[ anchor ],
                          half.B = half.B[ anchor ] ),
        added = lapply( draws, function( dr ) list( expr = src[ dr, cfg$cluster.markers, drop = FALSE ],
                                                    L1 = src.L1[ dr ], anchor = src.anchor[ dr ] ) )
    ), donor.file( "events", d ) )
    runs$L0$anchor <- runs$L0$L1 <- NULL
    rec.arm <- vapply( cfg$spike.arms, function( path ) {
        k <- fj.map[ if ( is.list( path ) ) path$target else path ]
        v <- runs$L0$flowjo$counts$n.events[ match( k, runs$L0$flowjo$counts$key ) ]
        if ( is.na( v ) ) 0 else v
    }, 0 )
    saveRDS( list( donor = d, runs = runs,
                   summary = data.frame( donor = d, n.recipient = n.rec, n.recipient.anchor = length( anchor ),
                                         n.source = nrow( src ), runs = length( runs ),
                                         seconds.per.run = mean( vapply( runs, `[[`, 0, "seconds" ) ),
                                         seconds.autogating = mean( vapply( runs, function( r ) r$autogating$seconds, 0 ) ),
                                         seconds.flowjo = mean( vapply( runs, function( r ) r$flowjo$seconds, 0 ) ),
                                         as.list( stats::setNames( lengths( pools ), paste0( "n.source.", names( pools ) ) ) ),
                                         as.list( stats::setNames( rec.arm, paste0( "n.recipient.", names( rec.arm ) ) ) ) ) ),
             donor.file( "gating", d ) )
    message( sprintf( "%s: %d recipient events (%d anchor), %d runs", d, n.rec, length( anchor ), length( runs ) ) )
    invisible( NULL )
}

todo <- donors[ !( file.exists( donor.file( "gating", donors ) ) & file.exists( donor.file( "events", donors ) ) ) ]
workers <- min( cfg$spike.workers, length( todo ) )
if ( workers > 1L ) {
    cl <- parallel::makeCluster( workers, outfile = file.path( spike.dir, "gating", "workers.log" ) )
    parallel::clusterExport( cl, c( "cfg", "ctx", "smp", "fj.map", "gate.defs", "donor.seeds", "bracket", "spike.dir",
                                    "outside.label", "donor.file", "gate.autogating", "gate.flowjo", "gate.run",
                                    "process.donor", "read.sample.qc", "population.rows", "level.labels" ) )
    parallel::clusterEvalQ( cl, library( AutoGating ) )
    message( sprintf( "Gating: %d donors on %d workers (progress in gating/workers.log)", length( todo ), workers ) )
    parallel::parLapplyLB( cl, todo, process.donor )
    parallel::stopCluster( cl )
} else for ( d in todo ) process.donor( d )

gating <- stats::setNames( lapply( donors, function( d ) readRDS( donor.file( "gating", d ) ) ), donors )
donor.table <- do.call( rbind, lapply( gating, `[[`, "summary" ) )
for ( arm in names( cfg$spike.arms ) ) for ( lv in cfg$spike.levels ) {
    donor.table[[ sprintf( "pct.of.anchor.%s.L%d", arm, lv ) ]] <- 100 * lv / donor.table$n.recipient.anchor
    donor.table[[ sprintf( "pct.of.%s.%s.L%d", arm, arm, lv ) ]] <- 100 * lv / donor.table[[ paste0( "n.recipient.", arm ) ]]
}
utils::write.csv( donor.table, file.path( spike.dir, "donors.csv" ), row.names = FALSE )

# ---- Splits ---------------------------------------------------------------------------

splits.file <- file.path( spike.dir, "splits.csv" )
if ( !file.exists( splits.file ) ) {
    set.seed( cfg$spike.seed )
    comb <- utils::combn( length( donors ), cfg$spike.n.spiked )
    pick <- comb[ , sort( sample.int( ncol( comb ), min( cfg$spike.splits, ncol( comb ) ) ) ), drop = FALSE ]
    utils::write.csv( data.frame( split = rep( seq_len( ncol( pick ) ), each = nrow( pick ) ),
                                  donor = donors[ as.vector( pick ) ] ), splits.file, row.names = FALSE )
}
splits <- utils::read.csv( splits.file, stringsAsFactors = FALSE )
spiked.in.split <- t( sapply( split( splits$donor, splits$split ), function( s ) donors %in% s ) )
colnames( spiked.in.split ) <- donors

# ---- FlowSOM ----------------------------------------------------------------------------

som.file <- function( arm, lv, grid, seed )
    file.path( spike.dir, "flowsom", sprintf( "%s_L%d_grid%d_seed%d.rds", arm, lv, grid, seed ) )
som.todo <- expand.grid( arm = names( cfg$spike.arms ), level = cfg$spike.levels, grid = cfg$spike.flowsom.grid,
                         seed = cfg$spike.flowsom.seeds, stringsAsFactors = FALSE )
som.todo <- som.todo[ !file.exists( som.file( som.todo$arm, som.todo$level, som.todo$grid, som.todo$seed ) ), , drop = FALSE ]

# Donors with a run at each arm and level.
run.donors <- lapply( stats::setNames( nm = paste0( rep( names( cfg$spike.arms ), each = length( cfg$spike.levels ) ),
                                                     "_L", cfg$spike.levels ) ), function( r )
    donors[ vapply( donors, function( d ) !is.null( gating[[ d ]]$runs[[ r ]] ), NA ) ] )

# Arms and levels with fewer donors than this are not built or tested: the
# test needs a spiked and an unspiked donor and one degree of freedom for
# the dispersion.
min.donors <- 3L
for ( r in names( run.donors )[ lengths( run.donors ) < min.donors ] )
    message( sprintf( "%s: %d donors, not built or tested", r, length( run.donors[[ r ]] ) ) )

#' Build the SOMs of every grid for one arm, level and seed, on the anchor
#' events of every donor's recipient and added events.
build.soms <- function( arm, lv, seed ) {
    use <- run.donors[[ paste0( arm, "_L", lv ) ]]
    parts <- lapply( use, function( d ) {
        e <- readRDS( donor.file( "events", d ) )
        a <- e$added[[ arm ]]
        i <- seq_len( lv )[ a$anchor[ seq_len( lv ) ] ]
        list( expr = rbind( e$recipient$expr, a$expr[ i, , drop = FALSE ] ),
              L1 = c( e$recipient$L1, a$L1[ i ] ),
              added = rep( c( FALSE, TRUE ), c( nrow( e$recipient$expr ), length( i ) ) ) )
    } )
    x <- do.call( rbind, lapply( parts, `[[`, "expr" ) )
    L1 <- unlist( lapply( parts, `[[`, "L1" ) )
    added <- unlist( lapply( parts, `[[`, "added" ) )
    donor <- factor( rep( use, vapply( parts, function( p ) nrow( p$expr ), 0L ) ), levels = use )
    rm( parts )
    for ( grid in cfg$spike.flowsom.grid ) {
        if ( file.exists( som.file( arm, lv, grid, seed ) ) ) next
        nn <- grid * grid
        ks <- cfg$spike.flowsom.k[ cfg$spike.flowsom.k < nn ]
        t.build <- system.time(
            som <- train.som( x, grid, cfg$flowsom.rlen, seed ) )[[ "elapsed" ]]
        node <- factor( som$nodes, levels = seq_len( nn ) )
        t.meta <- system.time( meta <- consensus.metaclusters( som$codes, ks, seed ) )[[ "elapsed" ]]
        saveRDS( list( arm = arm, level = lv, grid = grid, seed = seed, donors = use,
                       codes = som$codes, meta = meta,
                       recipient = unclass( table( donor[ !added ], node[ !added ] ) ),
                       added = unclass( table( donor[ added ], node[ added ] ) ),
                       node.L1 = unclass( table( node, L1 ) ),
                       n.events = nrow( x ), seconds = c( build = t.build, meta = t.meta ) ),
                 som.file( arm, lv, grid, seed ) )
        rm( som )
        message( sprintf( "FlowSOM %s level %d grid %d seed %d: %d events, build %.0f s, metaclustering %.0f s",
                          arm, lv, grid, seed, nrow( x ), t.build, t.meta ) )
    }
    invisible( NULL )
}

tasks <- unique( som.todo[ c( "arm", "level", "seed" ) ] )
tasks <- tasks[ lengths( run.donors[ paste0( tasks$arm, "_L", tasks$level ) ] ) >= min.donors, , drop = FALSE ]
if ( nrow( tasks ) ) {
    run.task <- function( i ) build.soms( tasks$arm[ i ], tasks$level[ i ], tasks$seed[ i ] )
    workers <- min( cfg$spike.som.workers, nrow( tasks ) )
    if ( workers > 1L ) {
        cl <- parallel::makeCluster( workers, outfile = file.path( spike.dir, "flowsom", "workers.log" ) )
        parallel::clusterExport( cl, c( "cfg", "spike.dir", "donor.file", "som.file", "run.donors", "build.soms", "tasks", "som.library" ) )
        parallel::clusterEvalQ( cl, { source( file.path( cfg$compare.dir, "som_maps.R" ) ); use.som.maps( som.library ) } )
        message( sprintf( "FlowSOM: %d tasks on %d workers (progress in flowsom/workers.log)", nrow( tasks ), workers ) )
        parallel::parLapplyLB( cl, seq_len( nrow( tasks ) ), run.task, chunk.size = 1L )
        parallel::stopCluster( cl )
    } else for ( i in seq_len( nrow( tasks ) ) ) run.task( i )
}

# ---- Tests --------------------------------------------------------------------------------

tests.dir <- file.path( spike.dir, "tests" )
tests.file <- function( tag ) file.path( tests.dir, paste0( tag, ".rds" ) )

# Gated populations: the authors' columns with their denominators.
paths <- utils::read.csv( file.path( cfg$compare.dir, cfg$column.paths ), check.names = FALSE, stringsAsFactors = FALSE )
paths[ is.na( paths ) ] <- ""

# Gated populations are tested as a fraction of their parent (the authors'
# denominators) and as a fraction of CD45+ (as the clusters are).
gated.tests <- function( m, arm, lv, den ) {
    tag <- sprintf( "%s_%s_L%d%s", m, arm, lv, if ( den == "parent" ) "" else "_ofCD45" )
    if ( file.exists( tests.file( tag ) ) ) return( invisible( NULL ) )
    run <- paste0( arm, "_L", lv )
    use <- run.donors[[ run ]]
    if ( length( use ) < min.donors ) return( invisible( NULL ) )
    k.num <- unname( key.maps[[ m ]][ paths$flowjo.path ] )
    k.anchor <- unname( key.maps[[ m ]][ cfg$anchor.flowjo ] )
    k.den <- if ( den == "parent" ) unname( key.maps[[ m ]][ paths$denominator.path ] ) else rep( k.anchor, nrow( paths ) )
    found <- !is.na( k.num ) & !is.na( k.den )
    get <- function( r, col, keys ) t( vapply( use, function( d ) {
        tab <- gating[[ d ]]$runs[[ r ]][[ m ]]$counts
        v <- tab[[ col ]][ match( keys, tab$key ) ]
        ifelse( is.na( v ), 0, v )
    }, numeric( length( keys ) ) ) )
    as.mat <- function( v ) { v <- matrix( v, length( use ), sum( found ), dimnames = list( use, paths$csv.column[ found ] ) ); v }
    n0 <- as.mat( get( "L0", "n.events", k.num[ found ] ) ); N0 <- as.mat( get( "L0", "n.events", k.den[ found ] ) )
    n1 <- as.mat( get( run, "n.events", k.num[ found ] ) ); N1 <- as.mat( get( run, "n.events", k.den[ found ] ) )
    a  <- as.mat( get( run, "n.added", k.num[ found ] ) ); A  <- as.mat( get( run, "n.added", k.den[ found ] ) )
    anchor0 <- as.vector( get( "L0", "n.events", k.anchor ) )
    size <- apply( 100 * n0 / anchor0, 2, stats::median, na.rm = TRUE )
    member <- stats::setNames( lapply( use, function( d ) {
        mm <- gating[[ d ]]$runs[[ run ]][[ m ]]$added[ k.num[ found ] ]
        names( mm ) <- paths$csv.column[ found ]
        mm
    } ), use )
    res <- spike.test.design( n0, N0, n1, N1, a, A, rep( lv, length( use ) ), size, member, spiked.in.split, alpha,
                              cfg$stats.min.events, tag )
    hr <- paste0( "H_", run )
    h0 <- as.mat( get( "H0", "n.events", k.num[ found ] ) ); H0 <- as.mat( get( "H0", "n.events", k.den[ found ] ) )
    h1 <- as.mat( get( hr, "n.events", k.num[ found ] ) ); H1 <- as.mat( get( hr, "n.events", k.den[ found ] ) )
    ha <- as.mat( get( hr, "n.added", k.num[ found ] ) ); HA <- as.mat( get( hr, "n.added", k.den[ found ] ) )
    h.member <- stats::setNames( lapply( use, function( d ) {
        mm <- gating[[ d ]]$runs[[ hr ]][[ m ]]$added[ k.num[ found ] ]
        names( mm ) <- paths$csv.column[ found ]
        mm
    } ), use )
    res$paired <- spike.test.paired( h0, H0, h1, H1, cfg$stats.min.events )
    res$paired.summary <- spike.paired.readout( res$paired, spike.truth( h1, H1, ha, HA ), h.member,
                                                rep( lv, length( use ) ), alpha )
    res$id <- data.frame( method = c( flowjo = "FlowJo", autogating = "AutoGating" )[[ m ]], clustering = NA,
                          denominator = den, arm = arm, level = lv, stringsAsFactors = FALSE )
    saveRDS( res, tests.file( tag ) )
    invisible( NULL )
}
gated <- expand.grid( den = c( "parent", "CD45+" ), lv = cfg$spike.levels, arm = names( cfg$spike.arms ),
                      m = c( "flowjo", "autogating" ), stringsAsFactors = FALSE )
gated.task <- function( i ) gated.tests( gated$m[ i ], gated$arm[ i ], gated$lv[ i ], gated$den[ i ] )
if ( cfg$spike.workers > 1L ) {
    cl <- parallel::makeCluster( cfg$spike.workers, outfile = file.path( tests.dir, "workers_gated.log" ) )
    parallel::clusterExport( cl, c( "cfg", "tests.dir", "tests.file", "gated", "gated.tests", "run.donors", "min.donors", "key.maps", "paths",
                                    "gating", "spiked.in.split", "alpha" ) )
    parallel::clusterEvalQ( cl, source( file.path( cfg$compare.dir, "compare_functions.R" ) ) )
    parallel::parLapplyLB( cl, seq_len( nrow( gated ) ), gated.task, chunk.size = 1L )
    parallel::stopCluster( cl )
} else for ( i in seq_len( nrow( gated ) ) ) gated.task( i )

som.files <- with( expand.grid( arm = names( cfg$spike.arms ), level = cfg$spike.levels, grid = cfg$spike.flowsom.grid,
                                seed = cfg$spike.flowsom.seeds, stringsAsFactors = FALSE ), som.file( arm, level, grid, seed ) )
som.files <- som.files[ file.exists( som.files ) ]

# Recipient events of each half per node, for the paired tests: the
# recipient's anchor events put on every SOM's codes with FlowSOM's own
# mapping (nearest code), as the build put them.
halves.dir <- file.path( spike.dir, "flowsom", "halves" )
dir.create( halves.dir, showWarnings = FALSE )
som.codes <- lapply( stats::setNames( som.files, basename( som.files ) ), function( f ) readRDS( f )$codes )
map.halves <- function( d ) {
    f <- file.path( halves.dir, paste0( d, ".rds" ) )
    if ( file.exists( f ) ) return( invisible( NULL ) )
    e <- readRDS( donor.file( "events", d ) )$recipient
    saveRDS( lapply( som.codes, function( cd ) {
        node <- nearest.node( cd, e$expr )
        list( A = tabulate( node[ !e$half.B ], nrow( cd ) ), B = tabulate( node[ e$half.B ], nrow( cd ) ) )
    } ), f )
    invisible( NULL )
}
todo <- donors[ !file.exists( file.path( halves.dir, paste0( donors, ".rds" ) ) ) ]
workers <- min( cfg$spike.workers, length( todo ) )
if ( workers > 1L ) {
    cl <- parallel::makeCluster( workers, outfile = file.path( halves.dir, "workers.log" ) )
    parallel::clusterExport( cl, c( "cfg", "halves.dir", "som.codes", "donor.file", "spike.dir", "map.halves", "som.library" ) )
    parallel::clusterEvalQ( cl, { source( file.path( cfg$compare.dir, "som_maps.R" ) ); use.som.maps( som.library ) } )
    message( sprintf( "FlowSOM halves: %d donors on %d workers", length( todo ), workers ) )
    parallel::parLapplyLB( cl, todo, map.halves )
    parallel::stopCluster( cl )
} else for ( d in todo ) map.halves( d )
half.nodes <- stats::setNames( lapply( donors, function( d ) readRDS( file.path( halves.dir, paste0( d, ".rds" ) ) ) ), donors )

#' Tests of the clusterings of one SOM file.
som.tests <- function( f ) {
    tag <- paste0( "flowsom_", sub( "\\.rds$", "", basename( f ) ) )
    if ( file.exists( tests.file( tag ) ) ) return( invisible( NULL ) )
    so <- readRDS( f )
    if ( length( so$donors ) < min.donors ) return( invisible( NULL ) )
    half <- function( h ) matrix( unlist( lapply( so$donors, function( d ) half.nodes[[ d ]][[ basename( f ) ]][[ h ]] ) ),
                                  nrow( so$recipient ), byrow = TRUE, dimnames = dimnames( so$recipient ) )
    halves <- list( R0 = half( "A" ), R1 = half( "B" ), S1 = so$added )
    moved <- sum( abs( halves$R0 + halves$R1 - so$recipient ) ) / sum( so$recipient )
    if ( moved > 0.001 ) message( sprintf( "%s: %.2f%% of recipient events on another node than in the build", tag, 100 * moved ) )
    id <- data.frame( method = "FlowSOM", clustering = sprintf( "grid%d_seed%d", so$grid, so$seed ),
                      arm = so$arm, level = so$level, stringsAsFactors = FALSE )
    saveRDS( spike.test.clusterings( so$recipient, so$added, so$node.L1, so$meta, spiked.in.split, alpha,
                                     cfg$stats.min.events, id, halves ), tests.file( tag ) )
    invisible( NULL )
}
workers <- min( cfg$test.workers, length( som.files ) )
if ( workers > 1L ) {
    cl <- parallel::makeCluster( workers, outfile = file.path( tests.dir, "workers.log" ) )
    parallel::clusterExport( cl, c( "cfg", "spiked.in.split", "alpha", "min.donors", "tests.dir", "tests.file", "som.tests",
                                    "half.nodes" ) )
    parallel::clusterEvalQ( cl, source( file.path( cfg$compare.dir, "compare_functions.R" ) ) )
    message( sprintf( "FlowSOM tests: %d SOMs on %d workers (progress in tests/workers.log)", length( som.files ), workers ) )
    parallel::parLapplyLB( cl, som.files, som.tests )
    parallel::stopCluster( cl )
} else for ( f in som.files ) som.tests( f )

# ---- Summaries ----------------------------------------------------------------------------

spike.summaries( tests.dir, spike.dir, alpha, cfg$spike.power )
