# Cells near the CD19 threshold that the other markers show to be B cells.

channels <- c( "CD3", "CD19", "CD20", "IgD", "CD11c", "CD1c", "HLA-DR" )
scale <- function() make.transform( list( id = "logicle", scale.t = 262144, logicle.w = 0.5, logicle.m = 4.5, logicle.a = 0 ) )

# 4,000 T cells, 3,000 B cells, 400 B cells with dim CD19, 900 dendritic cells and
# 60 doublets of a B cell and a dendritic cell with dim CD19.
blood <- function( seed = 5L, dim = 0.36 ) seeded.call( seed, function() {
    of <- function( n, ... ) {
        at <- c( ... )
        sapply( stats::setNames( nm = channels ), function( ch ) stats::rnorm( n, if ( ch %in% names( at ) ) at[[ ch ]] else 0.2, 0.035 ) )
    }
    b <- of( 3000, CD19 = 0.7, CD20 = 0.65, IgD = 0.6, `HLA-DR` = 0.7 )
    dc <- of( 900, CD11c = 0.7, CD1c = 0.55, CD20 = 0.22, `HLA-DR` = 0.7 )
    raw <- scale()
    two <- raw$forward( raw$inverse( b[ 1:60, ] ) + raw$inverse( dc[ 1:60, ] ) )
    dim( two ) <- c( 60L, length( channels ) )
    colnames( two ) <- channels
    two[ , "CD19" ] <- stats::rnorm( 60, dim, 0.02 )
    out <- rbind( of( 4000, CD3 = 0.7 ), b, of( 400, CD19 = dim, CD20 = 0.65, IgD = 0.6, `HLA-DR` = 0.7 ), dc, two )
    attr( out, "cell" ) <- rep( c( "T", "B", "dim B", "DC", "doublet" ), c( 4000, 3000, 400, 900, 60 ) )
    out
} )

blood.model <- function() {
    gate <- function( name, x, above, below, parent = NULL, at = NULL )
        list( gate.name = name, gate.type = "1dsep", gate.marker.x = x, algorithm = "mixture",
              gate.param = if ( is.null( at ) ) list() else list( fixed.threshold.x = at ),
              parent.gate = names( parent ), parent.popul = unname( parent ),
              populations = stats::setNames( list( list( label = above, region = "above" ), list( label = below, region = "below" ) ),
                                             c( above, below ) ) )
    model <- new.agmodel( list( gate( "T", "CD3", "T cell", "CD3-", at = 0.45 ), gate( "B", "CD19", "B cell", "CD19-", c( T = "CD3-" ), at = 0.4 ),
                                gate( "DC", "HLA-DR", "cDC", "other", c( B = "CD19-" ), at = 0.45 ) ) )
    model$transforms <- lapply( stats::setNames( nm = channels ), function( ch )
        list( id = "logicle", scale.t = 262144, logicle.w = 0.5, logicle.m = 4.5, logicle.a = 0 ) )
    model
}

trained <- function( model, data = blood() ) {
    result <- train.boundaries( model$gate.definitions, data, transforms = model$transforms )
    model$trained.boundaries <- result$boundaries
    record.boundary.corrections( model, result, list( data = data, seed = 1L ) )
}
in.gate <- function( result, data, gate, population ) table( factor( attr( data, "cell" )[ result$events[[ gate ]][[ population ]] ],
                                                                     c( "T", "B", "dim B", "DC", "doublet" ) ) )

test_that( "dim B cells leave the dendritic cells, which stay", {
    data <- blood()
    before <- in.gate( trained( blood.model(), data )$result, data, "DC", "cDC" )
    expect_message( now <- trained( set.boundary.correction( blood.model() ), data ), "moved to B cell" )
    after <- in.gate( now$result, data, "DC", "cDC" )
    expect_gt( before[[ "dim B" ]], 300 )
    expect_lt( after[[ "dim B" ]], 0.1 * before[[ "dim B" ]] )
    expect_gte( after[[ "DC" ]], 0.99 * before[[ "DC" ]] )
    expect_gt( after[[ "doublet" ]], 0.8 * before[[ "doublet" ]] )
    # They are B cells now, and in no population below the threshold.
    expect_gt( in.gate( now$result, data, "B", "B cell" )[[ "dim B" ]], 300 )
    expect_length( intersect( now$result$events$B[[ "B cell" ]], now$result$events$B[[ "CD19-" ]] ), 0L )
    expect_length( setdiff( now$result$events$DC$cDC, now$result$events$B[[ "CD19-" ]] ), 0L )
    expect_match( now$result$status$B$message, "cells near the threshold moved to B cell" )
    # The thresholds are those of the model without correction.
    heights <- function( r ) vapply( r$boundaries, function( b ) b[[ 1L ]]$threshold.x, numeric( 1 ) )
    expect_equal( heights( now$result ), heights( trained( blood.model(), data )$result ) )
} )

test_that( "the correction is off by default and can be switched off again", {
    model <- blood.model()
    plain <- trained( model )
    expect_null( plain$model$boundary.corrections )
    expect_null( model$application$boundary.correction )
    on <- suppressMessages( trained( set.boundary.correction( model ) ) )$model
    expect_length( on$boundary.corrections, 1L )
    off <- set.boundary.correction( on, FALSE )
    expect_null( off$boundary.corrections )
    expect_identical( stored.gating( off, blood() )$events, plain$result$events )
    for ( bad in list( NA, "yes", NULL, c( TRUE, FALSE ) ) ) expect_error( set.boundary.correction( model, bad ), "TRUE or FALSE" )
} )

test_that( "a sample is corrected with the stored description", {
    model <- suppressMessages( trained( set.boundary.correction( blood.model() ) ) )$model
    sample <- blood( seed = 11L )
    result <- stored.gating( model, sample )
    expect_lt( in.gate( result, sample, "DC", "cDC" )[[ "dim B" ]], 40 )
    # Any part of the sample gives the same cells.
    part <- sample[ seq( 1, nrow( sample ), 2 ), ]
    expect_equal( stored.gating( model, part )$events$DC$cDC * 2L - 1L, Filter( function( i ) i %% 2L == 1L, result$events$DC$cDC ) )
    # A sample without one of the markers is gated without the correction.
    bare <- corrected.cells( model$boundary.corrections[[ 1L ]], model$gate.definitions, result, sample[ , channels != "IgD" ] )
    expect_length( bare$rows, 0L )
} )

test_that( "the table says what was compared and moved", {
    expect_equal( nrow( boundary.correction.table( blood.model() ) ), 0L )
    model <- suppressMessages( trained( set.boundary.correction( blood.model() ) ) )$model
    t <- boundary.correction.table( model )
    expect_equal( t$gate, "B" )
    expect_equal( t$to, "B cell" )
    expect_false( grepl( "CD19", t$markers ) )
    expect_match( t$examples, "B cell 3000" )
    expect_gt( t$moved, 300 )
    both <- boundary.correction.table( list( one = model, two = model ) )
    expect_equal( both$batch, c( "one", "two" ) )
} )

test_that( "a correction survives the model file, renaming and editing", {
    model <- suppressMessages( trained( set.boundary.correction( blood.model() ) ) )$model
    file <- withr::local_tempfile( fileext = ".agmodel" )
    write.agmodel( model, file )
    back <- suppressMessages( read.agmodel( file ) )
    expect_true( back$application$boundary.correction )
    expect_equal( stored.gating( back, blood() )$events, stored.gating( model, blood() )$events )
    expect_equal( boundary.correction.table( back ), boundary.correction.table( model ) )

    renamed <- rename.model.channels( model, c( IgD = "IgD-BV421", CD19 = "CD19-PE" ) )
    data <- blood()
    colnames( data )[ match( c( "IgD", "CD19" ), channels ) ] <- c( "IgD-BV421", "CD19-PE" )
    expect_equal( stored.gating( renamed, data )$events, stored.gating( model, blood() )$events )

    expect_null( drop.gate( model, "DC" )$model$boundary.corrections )
    other <- model$transforms
    other$IgD$logicle.w <- 1
    left <- matching.corrections( model, other )
    expect_null( left$model$boundary.corrections )
    expect_match( left$messages, "CD19" )
    expect_length( matching.corrections( model, model$transforms )$messages, 0L )
} )

test_that( "a model that cannot be corrected says why", {
    model <- set.boundary.correction( blood.model() )
    model <- drop.gate( model, "DC" )$model
    expect_message( now <- trained( model ), "No boundary correction at the CD19 threshold" )
    expect_null( now$model$boundary.corrections )
} )

test_that( "T cells with dim CD3 leave the innate lymphoid cells", {
    panel <- c( "CD3", "CD19", "CD127", "CD4", "TCRbeta", "NK1.1" )
    of <- function( n, ... ) {
        at <- c( ... )
        sapply( stats::setNames( nm = panel ), function( ch ) stats::rnorm( n, if ( ch %in% names( at ) ) at[[ ch ]] else 0.2, 0.035 ) )
    }
    data <- seeded.call( 2L, function() rbind( of( 3000, CD3 = 0.7, CD127 = 0.6, CD4 = 0.65, TCRbeta = 0.7 ), of( 3000, CD19 = 0.7 ),
                                               of( 200, CD3 = 0.38, CD127 = 0.6, CD4 = 0.65, TCRbeta = 0.7 ), of( 500, CD127 = 0.6 ) ) )
    above <- function( name, x, label, rest, at, parent = NULL )
        list( gate.name = name, gate.type = "1dsep", gate.marker.x = x, algorithm = "mixture", gate.param = list( fixed.threshold.x = at ),
              parent.gate = names( parent ), parent.popul = unname( parent ),
              populations = stats::setNames( list( list( label = label, region = "above" ), list( label = rest, region = "below" ) ), c( label, rest ) ) )
    model <- new.agmodel( list( above( "T", "CD3", "T cell", "CD3-", 0.45 ), above( "CD4", "CD4", "CD4", "CD4-", 0.45, c( T = "T cell" ) ),
                                above( "B", "CD19", "B cell", "CD19-", 0.45, c( T = "CD3-" ) ),
                                above( "ILC", "CD127", "ILC", "CD127-", 0.4, c( B = "CD19-" ) ) ) )
    model$transforms <- lapply( stats::setNames( nm = panel ), function( ch ) blood.model()$transforms$CD3 )
    dim.T <- 6001:6200
    expect_gt( sum( dim.T %in% trained( model, data )$result$events$ILC$ILC ), 190 )
    now <- suppressMessages( trained( set.boundary.correction( model ), data ) )$result
    expect_lt( sum( dim.T %in% now$events$ILC$ILC ), 20 )
    expect_gt( sum( dim.T %in% now$events$CD4$CD4 ), 180 )
    expect_gt( sum( 6201:6700 %in% now$events$ILC$ILC ), 495 )
    expect_match( now$status$T$message, "moved to T cell" )
} )
