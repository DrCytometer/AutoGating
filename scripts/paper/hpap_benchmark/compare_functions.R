# compare_functions.R
#
# Functions shared by the comparison scripts: setting up AutoGating and the
# FlowJo reference gates for the cohort, gating one sample with both,
# turning gate membership into per-cell population labels, oracle F1
# scoring of clusterings, and figure helpers (palettes, MST layout).
#
# Population labels.  hpap_levels.csv defines, for each complexity level,
# an ordered list of labels, each a union of populations ("gate/pop" keys
# for AutoGating, FlowJo population paths for the reference, ";"-separated).
# A cell takes the first label of the level whose populations contain it,
# so later rows act as "the rest of" earlier ones (e.g. "B CD27-" after the
# plasmablast and CD27+ rows).  Cells outside every label of the level are
# "Outside anchor".
#
# Activation states (hpap_activation.csv) overlap, so they are not labels:
# each is a positive/negative call scored within the cells of its parent
# label.


outside.label <- "Outside anchor"


# ---- Setup ------------------------------------------------------------------

#' Samples of the comparison, from hpap_samples.csv and hpap_experiment.csv.
comparison.samples <- function( cfg ) {
    smp <- utils::read.csv( file.path( cfg$hpap.dir, "hpap_samples.csv" ),
                            stringsAsFactors = FALSE, check.names = FALSE )
    exp <- utils::read.csv( file.path( cfg$hpap.dir, "hpap_experiment.csv" ),
                            stringsAsFactors = FALSE, check.names = FALSE )
    smp <- merge( smp, exp, by = "sample", sort = FALSE )
    smp <- smp[ smp$tissue %in% cfg$tissues, , drop = FALSE ]
    smp <- smp[ order( smp$donor, smp$tissue ), , drop = FALSE ]
    if ( length( cfg$n.samples.test ) )
        smp <- smp[ seq_len( min( cfg$n.samples.test, nrow( smp ) ) ), , drop = FALSE ]
    rownames( smp ) <- NULL
    smp
}


#' AutoGating setup, trained model and (optionally) the FlowJo reference gates.
#'
#' setup.autogating() reads the panel, transforms and the training samples
#' marked in the experiment file; only 1,000 events of each are read here,
#' since the trained model is applied as it is.
setup.comparison <- function( cfg ) {
    smp <- comparison.samples( cfg )
    exp.file <- file.path( cfg$out.dir, "comparison_experiment.csv" )
    exp <- smp[ , c( "filename", "sample", "gate.calculation" ) ]
    if ( !any( exp$gate.calculation %in% TRUE ) ) exp$gate.calculation[ 1L ] <- TRUE
    utils::write.csv( exp, exp.file, row.names = FALSE, na = "" )

    ap <- get.autogating.param(
        cytometer           = "symphony",
        data.dir            = cfg$data.dir,
        panel.filename      = file.path( cfg$hpap.dir, "hpap_panel.csv" ),
        experiment.filename = exp.file,
        events.per.sample   = 1000L,
        time.qc             = cfg$time.qc
    )
    fcs.setup <- setup.autogating( ap )
    ap <- fcs.setup$ap

    transforms <- ap$transform.params
    transforms <- transforms[ lengths( transforms ) > 0L ]
    model <- read.agmodel( file.path( cfg$hpap.dir, cfg$model.file ), fcs.setup$fcs.panel )
    model <- remap.model( model, transforms )$model

    fj <- if ( length( cfg$flowjo.workspace ) && file.exists( cfg$flowjo.workspace ) )
        import.flowjo.gates( cfg$flowjo.workspace, cfg$flowjo.group, fcs.setup, ap )

    list( samples = smp, ap = ap, fcs.setup = fcs.setup, model = model,
          transforms = transforms, flowjo = fj,
          combined = combined.of( utils::read.csv( file.path( cfg$hpap.dir, cfg$population.map ), stringsAsFactors = FALSE ) ),
          levels = utils::read.csv( file.path( cfg$compare.dir, cfg$levels.file ),
                                    stringsAsFactors = FALSE, check.names = FALSE ),
          activation = utils::read.csv( file.path( cfg$compare.dir, "hpap_activation.csv" ),
                                        stringsAsFactors = FALSE, check.names = FALSE ) )
}


#' Gates of a FlowJo workspace group as drawn: gate definitions and the map
#' FlowJo population path -> "gate/pop".
import.flowjo.gates <- function( path, group, fcs.setup, ap ) {
    imp <- import.flowjo.workspace( path, fcs.setup, ap, source = group )
    list( gate.definitions = imp$gate.definitions, populations = unlist( imp$populations ) )
}


# ---- Gating one sample --------------------------------------------------------

#' Events of one sample on the display scale, after time QC when it is on.
read.sample.qc <- function( ctx, s ) {
    fs <- ctx$fcs.setup
    d <- read.sample.events( fs, s )
    n.read <- nrow( d )
    if ( isTRUE( ctx$ap$time.qc ) ) {
        qc.channels <- c( fs$fcs.marker.scatter, fs$fcs.marker.lineage, fs$fcs.marker.activation )
        time.ch <- fs$fcs.panel$antigen[ fs$fcs.panel.time.idx ][ 1L ]
        q <- qc.time( d, qc.channels, if ( is.na( time.ch ) ) NULL else time.ch,
                      ctx$ap$time.qc.param )
        d <- d[ q$keep, , drop = FALSE ]
    }
    attr( d, "n.read" ) <- n.read
    d
}


#' Read one sample, remove disturbances in the flow, and gate it with the
#' trained AutoGating model (as run.autogating() does) and with the FlowJo
#' gates as drawn.  Both are applied to the same event matrix.
gate.sample.events <- function( ctx, s ) {
    d <- read.sample.qc( ctx, s )
    n.read <- attr( d, "n.read" )

    app <- ctx$model$application
    t.ag <- system.time(
        res.ag <- run.gating( ctx$model$gate.definitions, d,
                              reference = ctx$model$trained.boundaries,
                              modes = app$mode.per.gate, default.mode = app$default.mode,
                              drift.limit = app$drift.limit, drift.action = app$drift.action,
                              transforms = ctx$transforms ) )[[ "elapsed" ]]
    res.fj <- if ( !is.null( ctx$flowjo ) )
        run.gating( ctx$flowjo$gate.definitions, d, transforms = ctx$transforms )

    list( data = d, n.read = n.read, autogating = res.ag, flowjo = res.fj,
          seconds.autogating = t.ag )
}



#' Populations made of several populations of the model, as "combined/<name>".
#' `combined` is a named list of the model populations ("gate/population") of
#' each; NULL leaves the gating result as it is.
add.combined <- function( result, combined ) {
    if ( !length( combined ) ) return( result )
    result$events$combined <- lapply( combined, function( keys )
        sort( unique( unlist( lapply( keys, function( k )
            result$events[[ sub( "/.*$", "", k ) ]][[ sub( "^[^/]*/", "", k ) ]] ) ) ) ) )
    result
}

#' Gate definitions with one entry for the combined populations, for the counts.
combined.definitions <- function( gate.defs, combined ) {
    if ( !length( combined ) ) return( gate.defs )
    c( gate.defs, list( combined = list( gate.name = "combined", gate.type = "combined",
        populations = lapply( stats::setNames( nm = names( combined ) ), function( p ) list( label = p ) ) ) ) )
}

#' The combined populations of a population map: rows whose model.key begins
#' with "combined/", with their parts, separated by ";", in the column parts.
combined.of <- function( pop.map ) {
    i <- which( startsWith( pop.map$model.key, "combined/" ) )
    if ( !length( i ) ) return( NULL )
    stats::setNames( strsplit( pop.map$parts[ i ], ";", fixed = TRUE ), sub( "^combined/", "", pop.map$model.key[ i ] ) )
}


#' Row indices of the events in a population of a gating result.  Keys are
#' "gate/pop" (AutoGating) or FlowJo paths, translated through the import
#' map; a ";"-separated list gives the union.
population.rows <- function( result, keys, flowjo.map = NULL ) {
    keys <- trimws( strsplit( keys, ";", fixed = TRUE )[[ 1L ]] )
    rows <- lapply( keys, function( k ) {
        if ( !is.null( flowjo.map ) ) {
            if ( !( k %in% names( flowjo.map ) ) ) return( NULL )
            k <- flowjo.map[[ k ]]
        }
        gate <- sub( "/.*$", "", k )
        pop  <- sub( "^[^/]*/", "", k )
        result$events[[ gate ]][[ pop ]]
    } )
    if ( all( vapply( rows, is.null, logical( 1 ) ) ) ) return( NULL )
    sort( unique( unlist( rows ) ) )
}


#' Label of every event at one level (character vector of length n).
level.labels <- function( result, levels, level, source, n, flowjo.map = NULL ) {
    tab <- levels[ levels$level == level, , drop = FALSE ]
    lab <- rep( NA_character_, n )
    for ( i in seq_len( nrow( tab ) ) ) {
        rows <- population.rows( result, tab[[ source ]][ i ], flowjo.map )
        if ( is.null( rows ) ) next
        free <- rows[ is.na( lab[ rows ] ) ]
        lab[ free ] <- tab$label[ i ]
    }
    lab[ is.na( lab ) ] <- outside.label
    lab
}


#' Positive/negative call of every activation state for the given rows
#' (logical matrix rows x states; a whole column NA when the population is
#' not in the gating).
activation.calls <- function( result, activation, source, rows, flowjo.map = NULL ) {
    out <- matrix( FALSE, length( rows ), nrow( activation ),
                   dimnames = list( NULL, activation$label ) )
    for ( i in seq_len( nrow( activation ) ) ) {
        key <- activation[[ source ]][ i ]
        missing <- is.na( key ) || !nzchar( key ) ||
            ( !is.null( flowjo.map ) && !( key %in% names( flowjo.map ) ) )
        out[ , i ] <- if ( missing ) NA else
            rows %in% population.rows( result, key, flowjo.map )
    }
    out
}


# ---- Reading the per-sample event files ---------------------------------------

sample.file <- function( cfg, s ) file.path( cfg$out.dir, "events", paste0( gsub( "[^A-Za-z0-9._+-]+", "_", s ), ".rds" ) )

#' Scoring rows of every sample stacked: expression, sample, labels and
#' activation calls of both gatings.
read.score.set <- function( cfg, samples ) {
    parts <- lapply( samples, function( s ) {
        e <- readRDS( sample.file( cfg, s ) )
        i <- which( e$score )
        list( expr = e$expr[ i, , drop = FALSE ], sample = rep( s, length( i ) ),
              labels = e$labels[ i, , drop = FALSE ],
              act.autogating = e$act.autogating, act.flowjo = e$act.flowjo )
    } )
    bind <- function( k ) do.call( rbind, lapply( parts, `[[`, k ) )
    list( expr = bind( "expr" ), sample = unlist( lapply( parts, `[[`, "sample" ) ),
          labels = bind( "labels" ), act.autogating = bind( "act.autogating" ),
          act.flowjo = if ( !is.null( parts[[ 1L ]]$act.flowjo ) ) bind( "act.flowjo" ) )
}


# ---- Scoring ------------------------------------------------------------------

#' Precision, recall and F1 of each reference population for a predicted
#' labelling (both character/factor vectors over the same cells).
label.f1 <- function( predicted, reference ) {
    pops <- sort( unique( reference ) )
    do.call( rbind, lapply( pops, function( p ) {
        tp <- sum( predicted == p & reference == p )
        n.pred <- sum( predicted == p )
        n.ref <- sum( reference == p )
        prec <- if ( n.pred ) tp / n.pred else NA_real_
        rec  <- tp / n.ref
        data.frame( population = p, n.reference = n.ref, precision = prec, recall = rec,
                    f1 = if ( tp ) 2 * prec * rec / ( prec + rec ) else 0,
                    stringsAsFactors = FALSE )
    } ) )
}


#' Oracle annotation: each cluster takes the reference label holding most of
#' its cells.  Returns the predicted label of every cell.
oracle.labels <- function( clusters, reference ) {
    tab <- table( clusters, reference )
    best <- colnames( tab )[ max.col( tab, ties.method = "first" ) ]
    names( best ) <- rownames( tab )
    unname( best[ as.character( clusters ) ] )
}


#' F1 of activation states within their parent label.  `calls` gives the
#' method's positive calls (gating) or is NULL, in which case `clusters` are
#' called positive when most of their parent cells are positive in the
#' reference (oracle).
activation.f1 <- function( activation, ref.labels, ref.calls, clusters = NULL, calls = NULL ) {
    rows <- list()
    for ( i in seq_len( nrow( activation ) ) ) {
        a <- activation$label[ i ]
        truth <- ref.calls[ , a ]
        if ( all( is.na( truth ) ) ) next
        in.parent <- ref.labels[[ activation$parent.level[ i ] ]] == activation$parent[ i ]
        if ( !any( in.parent ) ) next
        truth <- truth[ in.parent ]
        pred <- if ( is.null( calls ) ) {
            cl <- clusters[ in.parent ]
            frac <- tapply( truth, cl, mean )
            ( frac > 0.5 )[ as.character( cl ) ]
        } else calls[ in.parent, a ]
        if ( all( is.na( pred ) ) ) next
        tp <- sum( pred & truth ); n.pred <- sum( pred ); n.ref <- sum( truth )
        prec <- if ( n.pred ) tp / n.pred else NA_real_
        rec  <- if ( n.ref ) tp / n.ref else NA_real_
        rows[[ length( rows ) + 1L ]] <- data.frame(
            population = a, n.reference = n.ref, precision = prec, recall = rec,
            f1 = if ( tp ) 2 * prec * rec / ( prec + rec ) else 0, stringsAsFactors = FALSE )
    }
    do.call( rbind, rows )
}


# ---- Figures ------------------------------------------------------------------

#' Distinct colours from the RColorBrewer qualitative palettes, in a fixed
#' order; `offset` starts further along so two variables get different sets.
qualitative.colours <- function( n, offset = 0L ) {
    pal <- c( RColorBrewer::brewer.pal( 9, "Set1" )[ -9 ], RColorBrewer::brewer.pal( 8, "Dark2" )[ -8 ],
              RColorBrewer::brewer.pal( 12, "Paired" ), RColorBrewer::brewer.pal( 8, "Set2" )[ -8 ],
              RColorBrewer::brewer.pal( 8, "Accent" )[ -8 ], RColorBrewer::brewer.pal( 12, "Set3" )[ -9 ] )
    # Drop colours close to an earlier one (the palettes share several hues).
    rgb <- t( grDevices::col2rgb( pal ) )
    keep <- rep( TRUE, length( pal ) )
    for ( i in seq_along( pal )[ -1L ] )
        keep[ i ] <- all( sqrt( colSums( ( t( rgb[ which( keep[ seq_len( i - 1L ) ] ), , drop = FALSE ] ) -
                                           rgb[ i, ] )^2 ) ) > 40 )
    pal <- pal[ keep ]
    pal[ ( ( seq_len( n ) - 1L + offset ) %% length( pal ) ) + 1L ]
}


#' Colours of the population labels of a level; the catch-all labels grey.
label.colours <- function( levels, level ) {
    labs <- levels$label[ levels$level == level ]
    grey <- labs %in% c( "Other", "T other", "NK other", "DC other" )
    col <- stats::setNames( character( length( labs ) ), labs )
    col[ !grey ] <- qualitative.colours( sum( !grey ) )
    col[ grey ] <- grDevices::grey.colors( sum( grey ), 0.55, 0.8 )
    c( col, stats::setNames( "grey85", outside.label ) )
}


#' Minimum spanning tree of the groups of a labelling, on the median marker
#' profile of each group, with a Kamada-Kawai layout.
group.mst <- function( expr, groups, seed = 1L ) {
    groups <- as.character( groups )
    med <- do.call( rbind, lapply( split( seq_len( nrow( expr ) ), groups ), function( i )
        apply( expr[ i, , drop = FALSE ], 2, stats::median ) ) )
    n <- table( groups )[ rownames( med ) ]
    g <- igraph::graph_from_adjacency_matrix( as.matrix( stats::dist( med ) ),
                                              mode = "undirected", weighted = TRUE )
    tree <- igraph::mst( g )
    set.seed( seed )
    xy <- igraph::layout_with_kk( tree )
    el <- igraph::as_edgelist( tree, names = FALSE )
    list( nodes = data.frame( group = rownames( med ), x = xy[ , 1 ], y = xy[ , 2 ],
                              n = as.integer( n ), stringsAsFactors = FALSE ),
          edges = data.frame( x = xy[ el[ , 1 ], 1 ], y = xy[ el[ , 1 ], 2 ],
                              xend = xy[ el[ , 2 ], 1 ], yend = xy[ el[ , 2 ], 2 ] ) )
}


# ---- FlowJo boundary checks ---------------------------------------------------
#
# A gate set on one batch is checked on another through landmarks: the
# lowest and highest density peaks of the gate's parent population on each
# of the gate's channels.  The sample's values are mapped linearly so that
# its landmarks fall on those of the template batch (same tissue), and the
# gate is applied, on its own, to the parent events before and after the
# mapping.  Events that change population are the estimated misassigned
# events.  Sensitivity is the fraction of the parent that changes population
# when the gate is moved by `delta` along a channel: high where the
# boundary crosses a dense region.

#' Density peaks of a vector (positions), highest first; peaks lower than
#' `min.height` of the highest are dropped.
density.peaks <- function( v, min.height = 0.05 ) {
    v <- v[ is.finite( v ) ]
    if ( length( v ) < 50L ) return( numeric( 0 ) )
    q <- stats::quantile( v, c( 0.001, 0.999 ), names = FALSE )
    if ( q[ 2 ] <= q[ 1 ] ) return( numeric( 0 ) )
    d <- stats::density( v, n = 512L, from = q[ 1 ], to = q[ 2 ] )
    i <- which( diff( sign( diff( d$y ) ) ) == -2L ) + 1L
    i <- i[ d$y[ i ] >= min.height * max( d$y ) ]
    d$x[ i[ order( -d$y[ i ] ) ] ]
}


#' Low and high landmarks of a vector: the lowest and highest peaks when
#' they are at least `min.gap` apart, otherwise the highest peak only.
landmarks <- function( v, min.height = 0.05, min.gap = 0.05 ) {
    p <- density.peaks( v, min.height )
    if ( length( p ) == 0L ) return( c( lo = NA_real_, hi = NA_real_ ) )
    if ( diff( range( p ) ) >= min.gap ) c( lo = min( p ), hi = max( p ) ) else c( lo = p[ 1 ], hi = NA_real_ )
}


#' Linear map taking a sample's landmarks onto the reference landmarks: both
#' landmarks when both are found within `max.shift`, a shift when one is,
#' identity otherwise.  Returns c(a, b) for x -> a + b x and the number of
#' landmarks used.
landmark.map <- function( own, ref, max.shift = 0.15 ) {
    ok <- is.finite( own ) & is.finite( ref ) & abs( own - ref ) <= max.shift
    if ( all( ok ) ) {
        b <- ( ref[ "hi" ] - ref[ "lo" ] ) / ( own[ "hi" ] - own[ "lo" ] )
        if ( is.finite( b ) && b > 0.5 && b < 2 )
            return( c( a = unname( ref[ "lo" ] - b * own[ "lo" ] ), b = unname( b ), n = 2 ) )
    }
    if ( any( ok ) ) {
        k <- which( ok )[ 1L ]
        return( c( a = unname( ref[ k ] - own[ k ] ), b = 1, n = 1 ) )
    }
    c( a = 0, b = 1, n = 0 )
}


#' A gate applied on its own to the given events (its parent taken as the
#' root); returns population -> logical membership.
apply.gate.alone <- function( gate.def, data, transforms ) {
    g <- gate.def
    g$parent.gate <- NULL
    g$parent.popul <- "root"
    res <- run.gating( list( g ), data, transforms = transforms )
    lapply( res$events[[ g$gate.name ]], function( i ) seq_len( nrow( data ) ) %in% i )
}


#' Channels a gate separates on: its separating channel for a 1D gate, both
#' channels otherwise.
gate.axes <- function( gate.def ) {
    if ( identical( gate.def$gate.type, "1dsep" ) )
        return( if ( identical( gate.def$sep.axis, "y" ) ) gate.def$gate.marker.y else gate.def$gate.marker.x )
    unique( stats::na.omit( c( gate.def$gate.marker.x, gate.def$gate.marker.y ) ) )
}


# ---- Spike-in tests -------------------------------------------------------------
#
# Shared by 09_spike_in.R (events added to the recipient files) and
# 10_spike_counts.R (counts added to a target population).  Matrices are
# donors x features: n0, N0 events of each feature and of its denominator
# in the unspiked samples; n1, N1 in the spiked samples; a, A the added
# events among them.  `splits` is a logical matrix splits x donors (TRUE:
# spiked in that split).  A detection is an increase with q at or below
# `alpha`; only increases count, since added events dilute every other
# feature.

#' Quasi-likelihood F test of one coefficient for every feature, as
#' Honeychrome's run_glm_counts(method = "ql"): negative-binomial GLM of the
#' counts with the log of each feature's own denominator as offset, and
#' quasi-dispersions moderated by empirical Bayes (edgeR::glmQLFit, edgeR 4).
#' `counts` and `denominators` are samples x features, `design` a model
#' matrix over the samples, `coef` the tested column.  Returns features x 3:
#' estimate (log2 fold change), F and p; NA for features with fewer than
#' `min.events` events, with every denominator event in the feature, or with
#' an empty denominator.
ql.tests <- function( counts, denominators, design, coef, min.events = 10L ) {
    out <- matrix( NA_real_, ncol( counts ), 3L, dimnames = list( colnames( counts ), c( "estimate", "F", "p" ) ) )
    keep <- colSums( counts ) >= min.events & colSums( counts ) < colSums( denominators ) &
        colSums( denominators <= 0 ) == 0L
    if ( sum( keep ) < 3L ) return( out )
    dge <- edgeR::DGEList( unname( t( counts[ , keep, drop = FALSE ] ) ) )
    dge$offset <- unname( log( t( denominators[ , keep, drop = FALSE ] ) ) )
    res <- tryCatch( edgeR::glmQLFTest( edgeR::glmQLFit( dge, design, legacy = FALSE ), coef = coef )$table,
                     error = function( e ) NULL )
    if ( !is.null( res ) ) out[ keep, ] <- cbind( res$logFC, res$F, res$PValue )
    out
}

#' Tests of one design over every split (spiked against unspiked donors) and
#' over the same splits with no donor spiked (background).  `added.total`
#' added events per donor (the recall denominator); `member` (gating) is, per
#' donor, the list feature -> indices of the added events in it, NULL for
#' clusterings, whose features do not overlap; `size` median % of CD45+ per
#' feature.  Returns the tests, per-split hits and recall, and the truth per
#' donor and feature: added events, and the change in proportion they cause,
#' log2( (n / N) / ((n - a) / (N - A)) ).
spike.test.design <- function( n0, N0, n1, N1, a, A, added.total, size, member, splits, alpha,
                               min.events, id ) {
    use <- rownames( n0 )
    sp.all <- splits[ , use, drop = FALSE ]
    t0 <- Sys.time()
    tests <- list(); runs <- list()
    for ( s in seq_len( nrow( sp.all ) ) ) for ( bg in c( FALSE, TRUE ) ) {
        sp <- sp.all[ s, ]
        if ( !any( sp ) || all( sp ) ) next
        n <- n0; N <- N0
        if ( !bg ) { n[ sp, ] <- n1[ sp, ]; N[ sp, ] <- N1[ sp, ] }
        r <- ql.tests( n, N, cbind( intercept = 1, spiked = as.numeric( sp ) ), "spiked", min.events )
        q <- stats::p.adjust( r[ , "p" ], "BH" )
        tests[[ length( tests ) + 1L ]] <- data.frame( split = s, background = bg, feature = colnames( n ), r, q = q,
                                                       stringsAsFactors = FALSE )
        hit <- !is.na( q ) & q <= alpha & r[ , "estimate" ] > 0
        hit.p <- !is.na( r[ , "p" ] ) & r[ , "p" ] <= alpha & r[ , "estimate" ] > 0
        recall <- share <- NA_real_
        if ( !bg ) {
            recall <- 0
            if ( any( hit ) ) {
                inside <- if ( is.null( member ) ) sum( a[ sp, hit ] ) else
                    sum( vapply( use[ sp ], function( d ) length( unique( unlist( member[[ d ]][ colnames( n )[ hit ] ] ) ) ), 0 ) )
                recall <- inside / sum( added.total[ sp ] )
                excess <- n1[ sp, hit, drop = FALSE ] - N1[ sp, hit, drop = FALSE ] * n0[ sp, hit, drop = FALSE ] / N0[ sp, hit, drop = FALSE ]
                share <- sum( a[ sp, hit ] ) / sum( excess[ is.finite( excess ) ] )
            }
        }
        runs[[ length( runs ) + 1L ]] <- data.frame( split = s, background = bg, tests = sum( !is.na( r[ , "p" ] ) ),
                                                     hits = sum( hit ), hits.p = sum( hit.p ), recall = recall,
                                                     added.share = share )
    }
    message( sprintf( "%s: %d features, %d splits, %.1f s", id, ncol( n0 ), nrow( sp.all ),
                      as.numeric( difftime( Sys.time(), t0, units = "secs" ) ) ) )
    list( tests = if ( length( tests ) ) do.call( rbind, tests ), runs = if ( length( runs ) ) do.call( rbind, runs ),
          truth = spike.truth( n1, N1, a, A ),
          size = data.frame( feature = names( size ), median.pct = unname( size ) ) )
}

#' Truth per donor and feature of a spiked sample: added events, and the
#' change in proportion they cause, log2( (n / N) / ((n - a) / (N - A)) ).
spike.truth <- function( n1, N1, a, A ) {
    use <- rownames( n1 )
    lfc <- log2( ( n1 / N1 ) / ( ( n1 - a ) / ( N1 - A ) ) )
    data.frame( donor = rep( use, ncol( n1 ) ), feature = rep( colnames( n1 ), each = length( use ) ),
                added = as.vector( a ), true.log2fc = as.vector( lfc ), stringsAsFactors = FALSE )
}

#' Paired tests: every donor spiked against its own unspiked sample, donor
#' as a blocking factor.  The two samples are disjoint random halves of the
#' donor's events (n0, N0: one half; n1, N1: the other half with the added
#' events), so they carry the sampling noise of two aliquots.
spike.test.paired <- function( n0, N0, n1, N1, min.events ) {
    use <- rownames( n0 )
    design <- stats::model.matrix( ~ donor + spiked, data.frame( donor = factor( c( use, use ) ),
                                                                 spiked = rep( c( 0, 1 ), each = length( use ) ) ) )
    r <- ql.tests( rbind( n0, n1 ), rbind( N0, N1 ), design, "spiked", min.events )
    data.frame( feature = colnames( n0 ), r, q = stats::p.adjust( r[ , "p" ], "BH" ), stringsAsFactors = FALSE )
}

#' Paired tests against the truth: features called increased, how many of
#' them truly increase (median true log2 fold change above 0), how many truly
#' increase among those tested, and the fraction of added events lying in at
#' least one called feature.  `member` as in spike.test.design().
spike.paired.readout <- function( paired, truth, member, added.total, alpha ) {
    called <- paired$feature[ !is.na( paired$q ) & paired$q <= alpha & paired$estimate > 0 ]
    gain <- tapply( truth$true.log2fc, truth$feature, stats::median, na.rm = TRUE )
    up <- names( gain )[ !is.na( gain ) & gain > 0 ]
    inside <- if ( is.null( member ) ) sum( truth$added[ truth$feature %in% called ] ) else
        sum( vapply( names( member ), function( d ) length( unique( unlist( member[[ d ]][ called ] ) ) ), 0 ) )
    data.frame( paired.calls = length( called ), paired.true = sum( called %in% up ),
                paired.false = sum( !( called %in% up ) ),
                paired.increased = sum( paired$feature[ !is.na( paired$p ) ] %in% up ),
                paired.recall = inside / sum( added.total ) )
}

#' Every design of one clustering: nodes and each metaclustering (`meta`,
#' node -> metacluster), as a fraction of CD45+ and of the clusters sharing
#' their oracle L1 label (plurality of `node.L1`, nodes x L1 labels).  `R`
#' and `S` are donors x nodes: unspiked events, and the events added in the
#' spiked samples.  `halves` (donors x nodes) are the inputs of the paired
#' tests: R0 the unspiked half, R1 the other half and S1 the events added
#' to it.  `id` is a one-row data frame with method, clustering prefix and
#' the columns that identify the design (arm and level, or target and fold).
spike.test.clusterings <- function( R.nodes, S.nodes, node.L1, meta, splits, alpha, min.events, id, halves ) {
    out <- list()
    for ( cl in c( "nodes", names( meta ) ) ) {
        g <- if ( cl == "nodes" ) seq_len( ncol( R.nodes ) ) else meta[[ cl ]]
        agg <- function( mat ) { r <- t( rowsum( t( mat ), g ) ); colnames( r ) <- sort( unique( g ) ); r }
        R <- agg( R.nodes ); S <- agg( S.nodes )
        L1 <- rowsum( node.L1, g )
        oracle <- ifelse( rowSums( L1 ) > 0, colnames( L1 )[ max.col( L1, ties.method = "first" ) ], NA )
        size <- apply( 100 * R / rowSums( R ), 2, stats::median, na.rm = TRUE )
        clustering <- paste0( id$clustering, "_", if ( cl == "nodes" ) "nodes" else paste0( "k", cl ) )
        what <- paste( id$method, clustering, paste( unlist( id[ setdiff( names( id ), c( "method", "clustering" ) ) ] ), collapse = " " ) )
        H <- lapply( halves, agg )
        keep <- !is.na( oracle ) & table( oracle )[ oracle ] >= 2L
        # Denominators of every feature: all CD45+ events, or the events of
        # the clusters sharing its oracle L1 label.
        den.of <- function( mat, den ) {
            if ( den == "CD45+" ) return( matrix( rowSums( mat ), nrow( mat ), ncol( mat ), dimnames = dimnames( mat ) ) )
            matrix( vapply( which( keep ), function( j ) rowSums( mat[ , which( oracle == oracle[ j ] ), drop = FALSE ] ),
                            numeric( nrow( mat ) ) ), nrow( mat ), dimnames = list( rownames( mat ), colnames( mat )[ keep ] ) )
        }
        added.total <- rowSums( S )
        for ( den in c( "CD45+", if ( sum( keep ) ) "lineage" ) ) {
            j <- if ( den == "CD45+" ) seq_len( ncol( R ) ) else which( keep )
            n <- R[ , j, drop = FALSE ]; a <- S[ , j, drop = FALSE ]
            r <- spike.test.design( n, den.of( R, den ), n + a, den.of( R + S, den ), a, den.of( S, den ), added.total,
                                    size[ j ], NULL, splits, alpha, min.events, paste( what, "of", den ) )
            h1 <- H$R1[ , j, drop = FALSE ] + H$S1[ , j, drop = FALSE ]
            H1 <- den.of( H$R1 + H$S1, den )
            r$paired <- spike.test.paired( H$R0[ , j, drop = FALSE ], den.of( H$R0, den ), h1, H1, min.events )
            r$paired.summary <- spike.paired.readout( r$paired, spike.truth( h1, H1, H$S1[ , j, drop = FALSE ], den.of( H$S1, den ) ),
                                                      NULL, rowSums( H$S1 ), alpha )
            r$id <- data.frame( id[ setdiff( names( id ), "clustering" ) ], clustering = clustering, denominator = den,
                                stringsAsFactors = FALSE )
            out[[ paste( cl, den ) ]] <- r
        }
    }
    out
}

#' Summary tables of every result file in `tests.dir`, written to `out.dir`:
#' summary_features.csv (detection probability per feature with its truth),
#' summary_runs.csv (hits, background, recall and paired readout per
#' design), summary_threshold.csv (smallest true log2 fold change detected
#' in at least `power` of the splits, per decade of feature size) and
#' paired.csv (the paired tests).  Columns identifying a design are those of
#' each result's `id`.
spike.summaries <- function( tests.dir, out.dir, alpha, power ) {
    results <- unlist( lapply( list.files( tests.dir, "\\.rds$", full.names = TRUE ), function( f ) {
        r <- readRDS( f )
        if ( !is.null( r$id ) ) list( r ) else unname( r )
    } ), recursive = FALSE )
    # Designs in which no split had both a spiked and an unspiked donor hold no tests.
    results <- Filter( function( r ) !is.null( r$tests ) && nrow( r$tests ) > 0L, results )
    id.cols <- unique( unlist( lapply( results, function( r ) names( r$id ) ) ) )
    id.of <- function( r, k ) { x <- r$id; for ( c in setdiff( id.cols, names( x ) ) ) x[[ c ]] <- NA; x[ rep( 1L, k ), id.cols, drop = FALSE ] }
    size.breaks <- c( 0, 0.01, 0.1, 1, 10, Inf )
    size.names <- c( "below.0.01", "0.01.to.0.1", "0.1.to.1", "1.to.10", "above.10" )

    features <- do.call( rbind, lapply( results, function( r ) {
        tt <- r$tests
        up <- function( v ) !is.na( v ) & v <= alpha & !is.na( tt$estimate ) & tt$estimate > 0
        x <- data.frame( feature = tt$feature, background = tt$background,
                         detect.q = up( tt$q ), detect.p = up( tt$p ), tested = !is.na( tt$p ) )
        det <- stats::aggregate( cbind( detect.q, detect.p, tested ) ~ feature + background, data = x, FUN = mean )
        main <- det[ !det$background, c( "feature", "detect.q", "detect.p", "tested" ) ]
        bg <- det[ det$background, c( "feature", "detect.q" ) ]; names( bg )[ 2 ] <- "background.detect.q"
        truth <- data.frame( feature = sort( unique( r$truth$feature ) ), stringsAsFactors = FALSE )
        truth$added <- tapply( r$truth$added, r$truth$feature, stats::median )[ truth$feature ]
        truth$true.log2fc <- tapply( r$truth$true.log2fc, r$truth$feature, stats::median )[ truth$feature ]
        pq <- r$paired[ , c( "feature", "estimate", "q" ) ]; names( pq )[ 2:3 ] <- c( "paired.estimate", "paired.q" )
        d <- merge( merge( merge( merge( main, bg, by = "feature", all.x = TRUE ), truth, by = "feature", all.x = TRUE ),
                           r$size, by = "feature", all.x = TRUE ), pq, by = "feature", all.x = TRUE )
        cbind( id.of( r, nrow( d ) ), d, row.names = NULL )
    } ) )
    features$size.class <- cut( features$median.pct, size.breaks, labels = size.names, right = FALSE )
    utils::write.csv( features, file.path( out.dir, "summary_features.csv" ), row.names = FALSE )

    runs <- do.call( rbind, lapply( results, function( r ) {
        s <- r$runs; main <- s[ !s$background, ]; bg <- s[ s$background, ]
        cbind( id.of( r, 1L ), splits = nrow( main ), tests = mean( main$tests ), hits = mean( main$hits ),
               hits.p = mean( main$hits.p ), background.hits = mean( bg$hits ), background.hits.p = mean( bg$hits.p ),
               recall = mean( main$recall, na.rm = TRUE ), added.share = stats::median( main$added.share, na.rm = TRUE ),
               r$paired.summary, row.names = NULL )
    } ) )
    utils::write.csv( runs, file.path( out.dir, "summary_runs.csv" ), row.names = FALSE )

    threshold <- do.call( rbind, lapply( split( features, do.call( paste, c( features[ c( id.cols, "size.class" ) ], sep = "|" ) ) ), function( d ) {
        smallest <- function( ok ) { v <- d$true.log2fc[ ok & is.finite( d$true.log2fc ) ]; if ( length( v ) ) min( v ) else NA_real_ }
        cbind( d[ 1L, c( id.cols, "size.class" ) ], features = nrow( d ),
               detected.q = sum( d$detect.q >= power, na.rm = TRUE ),
               min.log2fc.q = smallest( !is.na( d$detect.q ) & d$detect.q >= power ),
               min.log2fc.p = smallest( !is.na( d$detect.p ) & d$detect.p >= power ) )
    } ) )
    rownames( threshold ) <- NULL
    utils::write.csv( threshold, file.path( out.dir, "summary_threshold.csv" ), row.names = FALSE )

    paired <- do.call( rbind, lapply( results, function( r ) cbind( id.of( r, nrow( r$paired ) ), r$paired, row.names = NULL ) ) )
    utils::write.csv( paired, file.path( out.dir, "paired.csv" ), row.names = FALSE )
    message( sprintf( "Summarised %d designs.", length( results ) ) )
    invisible( NULL )
}


# ---- Donor-level frequencies ------------------------------------------------------
#
# Shared by 11_retraining_stability.R and 12_batch_shift.R.  Matrices are
# samples x features; `samples` has the columns donor and pool.

#' Logit of n out of N, with N a vector over the samples or a matrix like n;
#' counts enter as (n + 0.5) / (N + 1).  NA where the denominator is empty.
logit.proportion <- function( n, N ) {
    if ( is.null( dim( N ) ) ) N <- matrix( N, nrow( n ), ncol( n ) )
    y <- stats::qlogis( ( n + 0.5 ) / ( N + 1 ) )
    y[ is.na( N ) | N <= 0 | is.na( n ) ] <- NA
    y
}


#' Counts of the populations of the authors' table (`paths`, from
#' hpap_column_paths.csv) in a gating: n, their denominators N and the
#' anchor events, samples x columns.  `counts` has the columns sample, key
#' and n.events; `keys` names the key of each FlowJo path.
table.counts <- function( counts, keys, paths, samples, anchor ) {
    tab <- tapply( counts$n.events, list( counts$sample, counts$key ), sum )
    tab[ is.na( tab ) ] <- 0
    tab <- tab[ match( samples$sample, rownames( tab ) ), , drop = FALSE ]
    key.of <- function( path ) { k <- unname( keys[ path ] ); ifelse( k %in% colnames( tab ), k, NA ) }
    k.num <- key.of( paths$flowjo.path ); k.den <- key.of( paths$denominator.path )
    found <- !is.na( k.num ) & !is.na( k.den )
    n <- tab[ , k.num[ found ], drop = FALSE ]; N <- tab[ , k.den[ found ], drop = FALSE ]
    dimnames( n ) <- dimnames( N ) <- list( samples$sample, paths$csv.column[ found ] )
    list( n = n, N = N, anchor = unname( tab[ , key.of( anchor ) ] ) )
}


#' Mean over each donor's samples in one tissue pool (donors x features).
donor.means <- function( y, samples, pool ) {
    rows <- which( samples$pool %in% pool )
    y <- y[ rows, , drop = FALSE ]
    m <- !is.na( y )
    y[ !m ] <- 0
    v <- rowsum( y, samples$donor[ rows ], reorder = TRUE ) / rowsum( m * 1, samples$donor[ rows ], reorder = TRUE )
    v[ !is.finite( v ) ] <- NA
    v
}


#' The disease test of 08_power.R on donor values Y (donors x features):
#' one-way linear model on `group` with pooled variance.  `contrasts` lists
#' the pairs of groups compared (first minus second).  Returns estimate and
#' p, features x contrasts.
disease.contrasts <- function( Y, group, contrasts ) {
    M <- !is.na( Y ); Y0 <- Y; Y0[ !M ] <- 0
    levels <- unique( unlist( contrasts ) )
    G <- outer( group, levels, "==" ) * 1
    n <- crossprod( G, M * 1 ); s <- crossprod( G, Y0 )
    rownames( n ) <- levels
    m <- s / n
    within <- pmax( crossprod( G, Y0^2 ) - s * m, 0 )
    within[ n == 0 ] <- 0
    df <- colSums( n ) - colSums( n > 0 )
    s2 <- colSums( within ) / df
    est <- p <- matrix( NA_real_, ncol( Y ), length( contrasts ), dimnames = list( colnames( Y ), names( contrasts ) ) )
    for ( j in seq_along( contrasts ) ) {
        a <- match( contrasts[[ j ]][ 1L ], levels ); b <- match( contrasts[[ j ]][ 2L ], levels )
        e <- m[ a, ] - m[ b, ]
        se <- sqrt( s2 * ( 1 / n[ a, ] + 1 / n[ b, ] ) )
        ok <- n[ a, ] > 0 & n[ b, ] > 0 & df > 0 & is.finite( se ) & se > 0
        est[ ok, j ] <- e[ ok ]
        p[ ok, j ] <- 2 * stats::pt( -abs( e[ ok ] / se[ ok ] ), df[ ok ] )
    }
    list( est = est, p = p )
}


#' Column medians, ignoring NA.
column.medians <- function( Y ) {
    o <- order( col( Y ), Y, method = "radix", na.last = TRUE )
    S <- matrix( Y[ o ], nrow( Y ) )
    n <- colSums( !is.na( Y ) )
    j <- seq_len( ncol( Y ) )
    lower <- pmax( ( n + 1L ) %/% 2L, 1L ); upper <- pmin( n %/% 2L + 1L, nrow( Y ) )
    m <- ( S[ cbind( lower, j ) ] + S[ cbind( upper, j ) ] ) / 2
    m[ n == 0L ] <- NA
    stats::setNames( m, colnames( Y ) )
}
