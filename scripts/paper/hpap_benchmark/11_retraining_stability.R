# 11_retraining_stability.R
#
# How much the gates, the cell labels and the frequencies of AutoGating
# change when the model is trained on other data.  The gate definitions,
# algorithms and parameters of cfg$model.file are kept; every boundary is
# recalculated (define.gates( retrain = TRUE )).  Converting the FlowJo
# workspace and reviewing the gates are not repeated.
#
# Models.
#   A  event draws   the training donors of cfg$model.file, another random
#                    draw of cfg$retrain.events.per.sample events per sample
#                    (cfg$retrain.seeds);
#   D  donor sets    other training donors (cfg$retrain.donors), none shared
#                    between sets or with cfg$model.file.
# Each donor gives cfg$retrain.tissues, read from the full FCS files.  The
# seeds of FlowSOM and PhenoGraph change the algorithm's start on the same
# cells, so A is their counterpart; D changes the donors as well.
#
# 1. Check.  Retraining on the files cfg$model.file was trained on must give
#    its boundaries back; the script stops otherwise.
# 2. Thresholds.  Lists how each gate axis is set, and how many thresholds
#    are calculated separately (gates of different subsets often share a
#    threshold calculated on a common parent population).
# 3. Training of the models, cfg$retrain.training.workers in parallel.
# 4. Gating.  Every file is read once and gated with every model and with
#    cfg$model.file, cfg$retrain.workers files in parallel.  Labels: the
#    scoring events of events/<sample>.rds.  Counts: the events left by the
#    time QC.  The boundaries are fixed, so gating all events once gives both.
#    The labels, calls and counts of cfg$model.file must equal the stored
#    ones; the script stops otherwise.
# 5. Scoring.
#
# Scoring compares pairs of models: all pairs within A, all pairs within D,
# and each model with cfg$model.file.  Cells: the scoring events that
# 04c_separation.R scores (inside CD45+ in the FlowJo gating).
#   Label change   share of cells whose L2 label differs, as for the seeds in
#                  04c.  A cell that one model leaves outside CD45+ has
#                  changed.  Also without the samples of donors that trained
#                  either model.
#   Overlap        F1 between the cells of a population in the two models, per
#                  L2 population and L3 activation state: a labelling with
#                  few populations changes few labels, but not a better F1.  The
#                  same per pair of seeds of every clustering, on its oracle
#                  labels.  The oracle annotation is made anew for every
#                  clustering run, which hides changes within a population;
#                  AutoGating gets no such correction.
#   Frequencies    the columns of the authors' table (% of parent): per
#                  column, the median over samples of the absolute difference
#                  (logit, and percentage points).
#   Findings       the disease test of 08_power.R on each model's
#                  frequencies: published findings recovered, and Spearman
#                  correlation of the effects with the published differences.
#
# Writes in cfg$out.dir/<cfg$retrain.folder>:
#   training_sets.csv        model, donor, instrument, group, sample, file;
#   thresholds.csv           per gate axis: algorithm, population it is
#                            calculated on, whether it is recalculated, and
#                            the number of the separate threshold;
#   models/<model>.agmodel   trained models;
#   gating/<sample>.rds      labels, calls and counts under every model;
#   boundaries.csv           per model and gate: thresholds, their change from
#                            cfg$model.file (display scale, 0 to 1), status;
#   boundaries_summary.csv   per gate and arm: median and largest change;
#   label_change_pairs.csv   per pair of models: label change, overlap, and
#                            differences in frequencies;
#   population_overlap.csv   per pair and population or state: cells, F1;
#   clustering_overlap.csv   per clustering configuration: label change and
#                            overlap between seeds, populations labelled;
#   counts_<model>.csv       sample, key, n.events;
#   recovery.csv             per model and tissue pool: published findings
#                            recovered, effect correlation;
#   stability_autogating.csv in cfg$out.dir/separation, with the columns of
#                            stability.csv, for the figure (in the output
#                            folder itself when only some samples or models are used).
#
# Existing models and gated samples are kept (delete to redo); a gated sample
# is redone when a model has changed.  With cfg$retrain.test TRUE,
# cfg$retrain.test.settings apply and results go to their own folder.
# Run in a fresh R session from the scripts folder, after 01b and 04c:
#   source( "11_retraining_stability.R" )

source( "compare_config.R" )
if ( isTRUE( cfg$retrain.test ) ) cfg <- utils::modifyList( cfg, cfg$retrain.test.settings )
if ( cfg$install.autogating ) devtools::install( cfg$pkg.dir, upgrade = FALSE, quiet = TRUE )
library( AutoGating )

re.dir <- file.path( cfg$out.dir, cfg$retrain.folder )
for ( d in c( "models", "gating" ) ) dir.create( file.path( re.dir, d ), showWarnings = FALSE, recursive = TRUE )
write.out <- function( d, f, dir = re.dir ) {
    rownames( d ) <- NULL
    utils::write.csv( d, file.path( dir, f ), row.names = FALSE, na = "" )
}
t.start <- Sys.time()
elapsed <- function() sprintf( "%.1f min", as.numeric( difftime( Sys.time(), t.start, units = "mins" ) ) )

# ---- Samples and training sets -------------------------------------------------------

samples <- utils::read.csv( file.path( cfg$out.dir, "samples.csv" ), stringsAsFactors = FALSE )
batch <- utils::read.csv( file.path( cfg$out.dir, "sample_batch.csv" ), stringsAsFactors = FALSE, colClasses = "character" )
samples$batch <- batch$batch[ match( samples$sample, batch$sample ) ]
samples$pool <- NA_character_
for ( p in names( cfg$stats.pools ) ) samples$pool[ samples$tissue %in% cfg$stats.pools[[ p ]] ] <- p

production.samples <- utils::read.csv( file.path( cfg$hpap.dir, cfg$retrain.production.experiment ), stringsAsFactors = FALSE )$sample
production.donors <- unique( samples$donor[ match( production.samples, samples$sample ) ] )
drawn <- unlist( cfg$retrain.donors )
if ( anyDuplicated( drawn ) || any( drawn %in% production.donors ) )
    stop( "cfg$retrain.donors shares donors between sets or with the training donors of ", cfg$model.file, "." )

model.donors <- c( lapply( cfg$retrain.seeds, function( s ) production.donors ), cfg$retrain.donors )
model.seeds <- c( as.list( cfg$retrain.seeds ), lapply( cfg$retrain.donors, function( d ) NULL ) )
models <- if ( length( cfg$retrain.models ) ) cfg$retrain.models else names( model.donors )
arms <- ifelse( models %in% names( cfg$retrain.seeds ), "event draws", "donor sets" )
names( arms ) <- models

sets <- do.call( rbind, lapply( models, function( m ) {
    s <- samples[ samples$donor %in% model.donors[[ m ]] & samples$tissue %in% cfg$retrain.tissues, ]
    if ( nrow( s ) != length( model.donors[[ m ]] ) * length( cfg$retrain.tissues ) )
        stop( sprintf( "Set %s: a donor lacks one of the training tissues.", m ) )
    if ( !all( c( cfg$boundary.batch.check, cfg$boundary.batch.template ) %in% s$batch ) )
        stop( sprintf( "Set %s has no donor from one of the two main instruments.", m ) )
    data.frame( model = m, arm = arms[[ m ]], s[ c( "donor", "batch", "group", "sample", "filename" ) ], stringsAsFactors = FALSE )
} ) )
write.out( sets, "training_sets.csv" )

# ---- Training ------------------------------------------------------------------------

#' Trains the gates of cfg$model.file on the samples of an experiment file
#' and writes the model.  `seed` NULL takes the package default, as
#' cfg$model.file did.
train.model <- function( data.dir, experiment, seed, file ) {
    args <- list( cytometer = "symphony", data.dir = data.dir, panel.filename = file.path( cfg$hpap.dir, "hpap_panel.csv" ),
                  experiment.filename = experiment, events.per.sample = cfg$retrain.events.per.sample,
                  time.qc = cfg$retrain.time.qc, figure.training = FALSE )
    if ( !is.null( seed ) ) args$seed <- seed
    fcs.setup <- setup.autogating( do.call( get.autogating.param, args ) )
    model <- define.gates( fcs.setup, fcs.setup$ap, retrain = TRUE,
                           model = read.agmodel( file.path( cfg$hpap.dir, cfg$model.file ), fcs.setup$fcs.panel ) )
    write.agmodel( model, file, fcs.setup$fcs.panel )
}

panel <- utils::read.csv( file.path( cfg$hpap.dir, "hpap_panel.csv" ), stringsAsFactors = FALSE )
production <- read.agmodel( file.path( cfg$hpap.dir, cfg$model.file ), panel )
gate.names <- vapply( production$gate.definitions, `[[`, "", "gate.name" )

check.file <- file.path( re.dir, "models", "production_check.agmodel" )
if ( !file.exists( check.file ) )
    train.model( file.path( cfg$hpap.dir, cfg$retrain.production.dir ),
                 file.path( cfg$hpap.dir, cfg$retrain.production.experiment ), NULL, check.file )
same <- all.equal( read.agmodel( check.file, panel )$trained.boundaries, production$trained.boundaries, tolerance = 1e-8 )
if ( !isTRUE( same ) )
    stop( "Retraining does not reproduce ", cfg$model.file, ":\n", paste( utils::head( same, 10L ), collapse = "\n" ) )
message( sprintf( "Retraining on the original events reproduces the %d gates of %s (%s)", length( gate.names ), cfg$model.file, elapsed() ) )

# How each gate axis is set.
thresholds <- do.call( rbind, lapply( production$gate.definitions, function( g ) {
    gp <- g$gate.param
    axes <- switch( g$gate.type, "2dsep" = c( "x", "y" ), "1dsep" = "x", NA )
    parent <- if ( is.null( g$parent.gate ) ) "root" else paste( g$parent.gate, g$parent.popul, sep = "/" )
    do.call( rbind, lapply( axes, function( ax ) {
        algorithm <- if ( is.na( ax ) || is.null( gp[[ paste0( "algorithm.", ax ) ]] ) ) g$algorithm else gp[[ paste0( "algorithm.", ax ) ]]
        channel <- if ( is.na( ax ) ) paste( g$gate.marker.x, g$gate.marker.y, sep = ", " ) else g[[ paste0( "gate.marker.", ax ) ]]
        source <- parent; how <- "calculated"
        if ( algorithm == "imported" ) how <- "as drawn"
        if ( !is.na( ax ) && !is.null( gp[[ paste0( "fixed.threshold.", ax ) ]] ) ) how <- "fixed"
        if ( algorithm == "replicate" ) {
            r <- gp[[ paste0( "replicate.", ax ) ]]
            if ( is.null( r$gate ) ) { source <- r$population; algorithm <- r$algorithm; how <- "calculated on another population" } else {
                source <- r$gate; how <- "copied from another gate" }
        }
        # Parameters of this axis only, so equal calculations are recognised.
        own <- gp[ !grepl( "^(algorithm|replicate)", names( gp ) ) & ( is.na( ax ) | !grepl( sprintf( "\\.%s$", setdiff( c( "x", "y" ), ax )[ 1L ] ), names( gp ) ) ) ]
        names( own ) <- sub( "\\.[xy]$", "", names( own ) )
        data.frame( gate = g$gate.name, axis = ax, channel = channel, algorithm = algorithm, how = how, calculated.on = source,
                    recalculated = !( how %in% c( "as drawn", "fixed" ) ),
                    signature = paste( channel, algorithm, source, paste( names( own ), vapply( own, function( v ) paste( unlist( v ), collapse = " " ), "" ), collapse = ";" ), sep = "|" ),
                    stringsAsFactors = FALSE )
    } ) )
} ) )
separate <- thresholds$how %in% c( "calculated", "calculated on another population" )
thresholds$threshold <- NA_integer_
thresholds$threshold[ separate ] <- match( thresholds$signature[ separate ], unique( thresholds$signature[ separate ] ) )
thresholds$signature <- NULL
write.out( thresholds, "thresholds.csv" )
message( sprintf( "%d gate axes in %d gates: %d not recalculated; %d separate thresholds.", nrow( thresholds ), length( gate.names ),
                  sum( !thresholds$recalculated ), max( thresholds$threshold, na.rm = TRUE ) ) )

model.file.of <- function( m ) file.path( re.dir, "models", paste0( m, ".agmodel" ) )
train.one <- function( m ) {
    s <- sets[ sets$model == m, ]
    experiment <- file.path( re.dir, "models", paste0( m, "_experiment.csv" ) )
    utils::write.csv( data.frame( filename = s$filename, sample = s$sample, gate.calculation = TRUE ), experiment, row.names = FALSE )
    train.model( cfg$data.dir, experiment, model.seeds[[ m ]], model.file.of( m ) )
    m
}

run.parallel <- function( todo, f, workers, export, log ) {
    workers <- min( workers, length( todo ) )
    if ( workers <= 1L ) { for ( x in todo ) f( x ); return( invisible( NULL ) ) }
    cl <- parallel::makeCluster( workers, outfile = file.path( re.dir, log ) )
    on.exit( parallel::stopCluster( cl ) )
    parallel::clusterExport( cl, export )
    parallel::clusterEvalQ( cl, library( AutoGating ) )
    parallel::parLapplyLB( cl, todo, f, chunk.size = 1L )
    invisible( NULL )
}

todo <- models[ !file.exists( model.file.of( models ) ) ]
if ( length( todo ) ) {
    message( sprintf( "Training %d models on up to %d workers (progress in %s/training.log)", length( todo ), cfg$retrain.training.workers, cfg$retrain.folder ) )
    run.parallel( todo, train.one, cfg$retrain.training.workers,
                  c( "cfg", "sets", "re.dir", "model.seeds", "model.file.of", "train.model" ), "training.log" )
    message( sprintf( "Models trained (%s)", elapsed() ) )
}
trained <- lapply( stats::setNames( nm = models ), function( m ) read.agmodel( model.file.of( m ), panel ) )

# ---- Boundaries ----------------------------------------------------------------------

boundaries <- do.call( rbind, lapply( models, function( m ) do.call( rbind, lapply( production$gate.definitions, function( g ) {
    a <- trained[[ m ]]$trained.boundaries[[ g$gate.name ]]; b <- production$trained.boundaries[[ g$gate.name ]]
    status <- trained[[ m ]]$training.summary$gate.status[[ g$gate.name ]]
    value <- function( e, k ) { v <- if ( length( e ) ) e[[ 1L ]][[ k ]]; if ( is.null( v ) || is.na( v ) ) NA_real_ else v }
    flag <- status$flag
    data.frame( model = m, arm = arms[[ m ]], gate = g$gate.name, type = g$gate.type,
                threshold.x = value( a, "threshold.x" ), production.x = value( b, "threshold.x" ),
                threshold.y = value( a, "threshold.y" ), production.y = value( b, "threshold.y" ),
                change = AutoGating:::boundary.drift( g, a, b ),
                status = if ( length( a ) == 0L ) "not trained" else if ( is.null( flag ) || is.na( flag ) ) "trained" else flag,
                message = if ( is.null( status$message ) ) "" else status$message, stringsAsFactors = FALSE )
} ) ) ) )
write.out( boundaries, "boundaries.csv" )
bounds.summary <- do.call( rbind, lapply( split( boundaries, paste( boundaries$arm, match( boundaries$gate, gate.names ), sep = "|" ) ), function( d )
    data.frame( d[ 1L, c( "arm", "gate", "type" ) ], models = nrow( d ), not.trained = sum( d$status != "trained" ),
                median.change = stats::median( d$change, na.rm = TRUE ),
                largest.change = if ( all( is.na( d$change ) ) ) NA_real_ else max( d$change, na.rm = TRUE ), stringsAsFactors = FALSE ) ) )
write.out( bounds.summary[ order( bounds.summary$arm, -bounds.summary$median.change ), ], "boundaries_summary.csv" )
if ( any( boundaries$status != "trained" ) )
    message( "Gates not trained in a model: ", paste( unique( with( boundaries[ boundaries$status != "trained", ], paste( model, gate ) ) ), collapse = "; " ) )

# ---- Gating --------------------------------------------------------------------------

ctx <- setup.comparison( utils::modifyList( cfg, list( flowjo.workspace = "", n.samples.test = NULL ) ) )
pop.map <- utils::read.csv( file.path( cfg$hpap.dir, cfg$population.map ), stringsAsFactors = FALSE )
ag.map <- stats::setNames( pop.map$model.key, pop.map$flowjo.path )[ pop.map$present ]
all.models <- lapply( c( list( production = production ), trained ), function( m ) remap.model( m, ctx$transforms )$model )
md5 <- unname( tools::md5sum( file.path( cfg$hpap.dir, cfg$model.file ) ) )
stamp <- c( production = md5, stats::setNames( unname( tools::md5sum( model.file.of( models ) ) ), models ) )

run.samples <- if ( length( cfg$retrain.samples ) ) cfg$retrain.samples else samples$sample
if ( !all( run.samples %in% samples$sample ) ) stop( "cfg$retrain.samples has samples that are not in samples.csv." )
gating.file <- function( s ) file.path( re.dir, "gating", basename( sample.file( cfg, s ) ) )

gate.one <- function( s ) {
    if ( file.exists( gating.file( s ) ) && identical( readRDS( gating.file( s ) )$stamp, stamp ) ) return( invisible( NULL ) )
    ev <- readRDS( sample.file( cfg, s ) )
    if ( is.null( ev$rows ) || !identical( ev$labelled.with[[ "model.md5" ]], stamp[[ "production" ]] ) )
        stop( sprintf( "%s was not labelled with the current %s: run 01b_relabel_events.R first.", s, cfg$model.file ) )
    fs <- ctx$fcs.setup
    d <- read.sample.events( fs, s )
    in.qc <- rep( TRUE, nrow( d ) )
    if ( isTRUE( ctx$ap$time.qc ) ) {
        time.ch <- fs$fcs.panel$antigen[ fs$fcs.panel.time.idx ][ 1L ]
        in.qc <- qc.time( d, c( fs$fcs.marker.scatter, fs$fcs.marker.lineage, fs$fcs.marker.activation ),
                          if ( is.na( time.ch ) ) NULL else time.ch, ctx$ap$time.qc.param )$keep
    }
    rows <- ev$rows[ ev$score ]
    position <- integer( nrow( d ) )
    position[ rows ] <- seq_along( rows )
    counts <- list(); L1 <- list(); L2 <- list(); calls <- list()
    for ( m in names( all.models ) ) {
        model <- all.models[[ m ]]
        res <- add.combined( run.gating( model$gate.definitions, d, reference = model$trained.boundaries, default.mode = "fixed", transforms = ctx$transforms ),
                             ctx$combined )
        counts[[ m ]] <- unlist( lapply( names( res$events ), function( g )
            vapply( stats::setNames( res$events[[ g ]], paste( g, names( res$events[[ g ]] ), sep = "/" ) ), function( i ) sum( in.qc[ i ] ), 0L ) ) )
        res$events <- lapply( res$events, lapply, function( i ) { p <- position[ i ]; p[ p > 0L ] } )
        L1[[ m ]] <- level.labels( res, ctx$levels, "L1", "flowjo", length( rows ), ag.map )
        L2[[ m ]] <- level.labels( res, ctx$levels, "L2", "flowjo", length( rows ), ag.map )
        calls[[ m ]] <- activation.calls( res, ctx$activation, "flowjo", seq_along( rows ), ag.map )
    }
    stored <- stats::setNames( ev$counts.autogating$n.events, ev$counts.autogating$key )
    if ( !identical( L2$production, ev$labels$autogating.L2[ ev$score ] ) || !identical( calls$production, ev$act.autogating ) ||
         !setequal( names( counts$production ), names( stored ) ) || any( counts$production != stored[ names( counts$production ) ] ) )
        stop( sprintf( "%s: gating with %s does not give the stored labels and counts.", s, cfg$model.file ) )
    saveRDS( list( sample = s, stamp = stamp, counts = counts, L1 = L1, L2 = L2, calls = calls,
                   scored = ev$labels$flowjo.L1[ ev$score ] != outside.label ), gating.file( s ) )
    message( sprintf( "%s: %d events", s, nrow( d ) ) )
    invisible( NULL )
}
message( sprintf( "Gating %d samples with %d models on up to %d workers (progress in %s/gating.log)", length( run.samples ), length( all.models ),
                  cfg$retrain.workers, cfg$retrain.folder ) )
run.parallel( run.samples, gate.one, cfg$retrain.workers,
              c( "cfg", "ctx", "all.models", "ag.map", "stamp", "re.dir", "gating.file", "sample.file", "outside.label", "add.combined", "population.rows",
                 "level.labels", "activation.calls" ), "gating.log" )
message( sprintf( "Samples gated (%s)", elapsed() ) )

# ---- Label change and overlap --------------------------------------------------------

inner.pairs <- function( arm ) { m <- models[ arms == arm ]; if ( length( m ) > 1L ) t( utils::combn( m, 2L ) ) }
pairs <- rbind( inner.pairs( "event draws" ), inner.pairs( "donor sets" ), cbind( models, "production" ) )
pairs <- data.frame( comparison = c( ifelse( arms[ pairs[ pairs[ , 2L ] != "production", 1L ] ] == "event draws", "between event draws", "between donor sets" ),
                                     paste( arms, "against production" ) ),
                     model.a = pairs[ , 1L ], model.b = pairs[ , 2L ], stringsAsFactors = FALSE )
training.donors <- c( model.donors[ models ], list( production = production.donors ) )

l2 <- c( ctx$levels$label[ ctx$levels$level == "L2" ], outside.label )
K <- length( l2 )
states <- ctx$activation$label
confusion <- confusion.held <- array( 0, c( K, K, nrow( pairs ) ) )
l3 <- array( 0, c( length( states ), 3L, nrow( pairs ) ), list( states, c( "a", "b", "both" ), NULL ) )
counts <- list()
for ( s in run.samples ) {
    r <- readRDS( gating.file( s ) )
    keep <- r$scored
    codes <- lapply( r$L2, function( v ) match( v[ keep ], l2 ) )
    calls <- lapply( r$calls, function( v ) { v <- v[ keep, , drop = FALSE ]; v[ is.na( v ) ] <- FALSE; v } )
    positive <- lapply( calls, colSums )
    donor <- samples$donor[ match( s, samples$sample ) ]
    for ( i in seq_len( nrow( pairs ) ) ) {
        a <- pairs$model.a[ i ]; b <- pairs$model.b[ i ]
        tab <- matrix( tabulate( codes[[ a ]] + K * ( codes[[ b ]] - 1L ), K * K ), K, K )
        confusion[ , , i ] <- confusion[ , , i ] + tab
        if ( !( donor %in% c( training.donors[[ a ]], training.donors[[ b ]] ) ) ) confusion.held[ , , i ] <- confusion.held[ , , i ] + tab
        l3[ , , i ] <- l3[ , , i ] + cbind( positive[[ a ]], positive[[ b ]], colSums( calls[[ a ]] & calls[[ b ]] ) )
    }
    for ( m in names( r$counts ) ) counts[[ m ]][[ s ]] <- data.frame( sample = s, key = names( r$counts[[ m ]] ), n.events = unname( r$counts[[ m ]] ), stringsAsFactors = FALSE )
}
counts <- lapply( counts, function( l ) do.call( rbind, l ) )
for ( m in names( counts ) ) write.out( counts[[ m ]], paste0( "counts_", m, ".csv" ) )

changed <- function( tab ) if ( sum( tab ) ) 1 - sum( diag( tab ) ) / sum( tab ) else NA_real_
f1.of <- function( a, b, both ) ifelse( a + b > 0, 2 * both / ( a + b ), NA_real_ )
overlap <- do.call( rbind, lapply( seq_len( nrow( pairs ) ), function( i ) {
    tab <- confusion[ , , i ]
    d <- rbind( data.frame( level = "L2", population = l2, cells.a = rowSums( tab ), cells.b = colSums( tab ), cells.both = diag( tab ) ),
                data.frame( level = "L3", population = states, cells.a = l3[ , "a", i ], cells.b = l3[ , "b", i ], cells.both = l3[ , "both", i ] ) )
    d$f1 <- f1.of( d$cells.a, d$cells.b, d$cells.both )
    cbind( pairs[ i, ], d[ !( d$population %in% cfg$sep.catch.all ) & !is.na( d$f1 ), ], row.names = NULL )
} ) )
write.out( overlap, "population_overlap.csv" )

# ---- Frequencies ---------------------------------------------------------------------

paths <- utils::read.csv( file.path( cfg$compare.dir, cfg$column.paths ), check.names = FALSE, stringsAsFactors = FALSE )
paths[ is.na( paths ) ] <- ""
used <- samples[ match( run.samples, samples$sample ), ]
freq <- lapply( counts, function( d ) {
    g <- table.counts( d, ag.map, paths, used, cfg$anchor.flowjo )
    list( n = g$n, y = logit.proportion( g$n, g$N ), pct = ifelse( g$N > 0, 100 * g$n / g$N, NA ) )
} )
difference <- function( a, b, what ) {
    j <- intersect( colnames( freq[[ a ]][[ what ]] ), colnames( freq[[ b ]][[ what ]] ) )
    column.medians( abs( freq[[ a ]][[ what ]][ , j, drop = FALSE ] - freq[[ b ]][[ what ]][ , j, drop = FALSE ] ) )
}

pair.table <- cbind( pairs, do.call( rbind, lapply( seq_len( nrow( pairs ) ), function( i ) {
    a <- pairs$model.a[ i ]; b <- pairs$model.b[ i ]
    o <- overlap[ overlap$model.a == a & overlap$model.b == b, ]
    o2 <- o[ o$level == "L2" & o$population != outside.label, ]; o3 <- o[ o$level == "L3", ]
    dl <- difference( a, b, "y" ); dp <- difference( a, b, "pct" )
    data.frame( cells = sum( confusion[ , , i ] ), changed = changed( confusion[ , , i ] ),
                cells.untrained.donors = sum( confusion.held[ , , i ] ), changed.untrained.donors = changed( confusion.held[ , , i ] ),
                L2.populations = nrow( o2 ), L2.median.f1 = stats::median( o2$f1 ), L2.worst.f1 = min( o2$f1 ), L2.worst = o2$population[ which.min( o2$f1 ) ],
                L3.states = nrow( o3 ), L3.median.f1 = stats::median( o3$f1 ), L3.worst.f1 = if ( nrow( o3 ) ) min( o3$f1 ) else NA_real_, L3.worst = if ( nrow( o3 ) ) o3$population[ which.min( o3$f1 ) ] else NA_character_,
                columns = length( dl ), median.logit.difference = stats::median( dl, na.rm = TRUE ),
                q95.logit.difference = stats::quantile( dl, 0.95, na.rm = TRUE, names = FALSE ),
                median.point.difference = stats::median( dp, na.rm = TRUE ),
                q95.point.difference = stats::quantile( dp, 0.95, na.rm = TRUE, names = FALSE ), stringsAsFactors = FALSE )
} ) ) )
write.out( pair.table, "label_change_pairs.csv" )

complete <- setequal( run.samples, samples$sample ) && setequal( models, names( model.donors ) )
within <- pair.table[ pair.table$model.b != "production", ]
if ( nrow( within ) ) {
    stability <- do.call( rbind, lapply( split( within, within$comparison ), function( d )
        data.frame( method = c( "between event draws" = "AutoGating, event draws", "between donor sets" = "AutoGating, donor sets" )[[ d$comparison[ 1L ] ]],
                    grid = NA, k = sum( ctx$levels$level == "L2" ), seed = NA, seeds = length( unique( c( d$model.a, d$model.b ) ) ), pairs = nrow( d ),
                    median.changed = stats::median( d$changed ), min.changed = min( d$changed ), max.changed = max( d$changed ) ) ) )
    write.out( stability, "stability_autogating.csv", if ( complete ) file.path( cfg$out.dir, "separation" ) else re.dir )
}
message( sprintf( "Label change, overlap and frequencies written (%s)", elapsed() ) )

# ---- Overlap between the seeds of the clusterings ------------------------------------

if ( complete ) {
    ref <- unlist( lapply( samples$sample, function( s ) { ev <- readRDS( sample.file( cfg, s ) )
        ifelse( ev$labels$flowjo.L1[ ev$score ] != outside.label, ev$labels$flowjo.L2[ ev$score ], NA ) } ) )
    scored <- !is.na( ref )
    ref <- ref[ scored ]
    rows <- list()
    add.clustering <- function( method, grid, k, runs ) {
        codes <- lapply( runs, function( cl ) match( oracle.labels( cl[ scored ], ref ), l2 ) )
        each <- utils::combn( length( codes ), 2L, function( p ) {
            tab <- matrix( tabulate( codes[[ p[ 1L ] ]] + K * ( codes[[ p[ 2L ] ]] - 1L ), K * K ), K, K )
            f1 <- f1.of( rowSums( tab ), colSums( tab ), diag( tab ) )[ !( l2 %in% c( cfg$sep.catch.all, outside.label ) ) ]
            c( changed( tab ), stats::median( f1, na.rm = TRUE ), min( f1, na.rm = TRUE ), stats::median( ifelse( is.na( f1 ), 0, f1 ) ) )
        } )
        labelled <- vapply( codes, function( v ) sum( !( l2[ unique( v ) ] %in% c( cfg$sep.catch.all, outside.label ) ) ), 0L )
        rows[[ length( rows ) + 1L ]] <<- data.frame( method = method, grid = grid, k = k, pairs = ncol( each ),
            populations.labelled = stats::median( labelled ), median.changed = stats::median( each[ 1L, ] ),
            median.f1 = stats::median( each[ 2L, ] ), worst.f1 = stats::median( each[ 3L, ] ),
            median.f1.all.populations = stats::median( each[ 4L, ] ), stringsAsFactors = FALSE )
    }
    files <- list.files( file.path( cfg$out.dir, "flowsom" ), "^grid[0-9]+_seed[0-9]+\\.rds$", full.names = TRUE )
    for ( f in split( files, as.integer( sub( "^grid([0-9]+)_.*", "\\1", basename( files ) ) ) ) ) {
        if ( length( f ) < 2L ) next
        res <- lapply( f, readRDS )
        add.clustering( "FlowSOM nodes", res[[ 1L ]]$grid, res[[ 1L ]]$grid^2, lapply( res, `[[`, "nodes" ) )
        for ( k in names( res[[ 1L ]]$meta ) ) add.clustering( "FlowSOM", res[[ 1L ]]$grid, as.integer( k ), lapply( res, function( r ) r$meta[[ k ]][ r$nodes ] ) )
    }
    files <- list.files( file.path( cfg$out.dir, "phenograph" ), "^k[0-9]+_seed[0-9]+\\.rds$", full.names = TRUE )
    for ( f in split( files, as.integer( sub( "^k([0-9]+)_.*", "\\1", basename( files ) ) ) ) ) if ( length( f ) > 1L )
        add.clustering( "PhenoGraph", NA, as.integer( sub( "^k([0-9]+)_.*", "\\1", basename( f[ 1L ] ) ) ), lapply( f, function( x ) readRDS( x )$clusters ) )
    clustering <- do.call( rbind, rows )
    write.out( clustering, "clustering_overlap.csv" )
    # The label change must be that of 04c.
    stb <- utils::read.csv( file.path( cfg$out.dir, "separation", "stability.csv" ), stringsAsFactors = FALSE )
    i <- match( paste( clustering$method, clustering$grid, clustering$k ), paste( stb$method, stb$grid, stb$k ) )
    off <- abs( clustering$median.changed - stb$median.changed[ i ] )
    if ( anyNA( off ) || any( off > 1e-9 ) ) warning( "The label change between seeds differs from separation/stability.csv; rerun 04c_separation.R." )
    message( sprintf( "Overlap between seeds written for %d clusterings (%s)", nrow( clustering ), elapsed() ) )
}

# ---- Published findings --------------------------------------------------------------

if ( setequal( run.samples, samples$sample ) ) {
    published <- utils::read.csv( file.path( cfg$compare.dir, cfg$published.tests ), check.names = FALSE, stringsAsFactors = FALSE )
    contrasts <- list( "AAb+ vs ND" = c( "AAb+", "ND" ), "T1D vs ND" = c( "T1D", "ND" ), "T1D vs AAb+" = c( "T1D", "AAb+" ) )
    suffix <- c( "AAb+ vs ND" = "AAb_ND", "T1D vs ND" = "T1D_ND", "T1D vs AAb+" = "T1D_AAb" )
    recovery <- list()
    for ( m in names( freq ) ) for ( pool in cfg$stats.disease.pools ) {
        rare <- colSums( freq[[ m ]]$n[ samples$pool %in% pool, ], na.rm = TRUE ) < cfg$stats.min.events
        Y <- donor.means( freq[[ m ]]$y, samples, pool )
        Y[ , rare ] <- NA
        r <- disease.contrasts( Y, samples$group[ match( rownames( Y ), samples$donor ) ], contrasts )
        name <- paths$published.name[ match( colnames( Y ), paths$csv.column ) ]
        pub <- published[ published$tissue == pool, ]
        i <- match( pub$population, name )
        difference <- vapply( names( contrasts ), function( cn ) {
            g <- sub( "AAb+", "AAb", contrasts[[ cn ]], fixed = TRUE )
            pub[[ paste0( "tmean.", g[ 1L ] ) ]] - pub[[ paste0( "tmean.", g[ 2L ] ) ]] }, numeric( nrow( pub ) ) )
        direction <- vapply( suffix, function( x ) { d <- pub[[ paste0( "dir.", x ) ]]; ifelse( d %in% "up", 1, ifelse( d %in% "down", -1, NA ) ) }, numeric( nrow( pub ) ) )
        hit <- r$p[ i, , drop = FALSE ] <= cfg$stats.alpha & sign( r$est[ i, , drop = FALSE ] ) == direction
        target <- pub$fig2a.filter %in% TRUE & !is.na( i )
        recovery[[ length( recovery ) + 1L ]] <- data.frame( model = m, arm = if ( m == "production" ) "production" else arms[[ m ]], pool = pool,
            published = sum( pub$fig2a.filter %in% TRUE ), evaluable = sum( target ),
            recovered = sum( rowSums( hit[ target, , drop = FALSE ], na.rm = TRUE ) > 0 ),
            effect.correlation = stats::cor( as.vector( r$est[ i, , drop = FALSE ] ), as.vector( difference ), method = "spearman", use = "complete.obs" ),
            stringsAsFactors = FALSE )
    }
    recovery <- do.call( rbind, recovery )
    write.out( recovery, "recovery.csv" )
    print( recovery[ recovery$pool == "pLN", ], row.names = FALSE, digits = 3 )
}

print( pair.table[ c( "comparison", "model.a", "model.b", "changed", "changed.untrained.donors", "L2.median.f1", "L2.worst", "median.logit.difference" ) ],
       row.names = FALSE, digits = 3 )
message( sprintf( "11_retraining_stability.R finished (%s).", elapsed() ) )
