# NSP12 (X) against CD57 (Y): the negatives spread wider on NSP12 the
# brighter their CD57 (the trumpet); 2% true positives lie above the
# negatives' edge everywhere (0.45 + 0.3 * CD57).
leaning.data <- function( n = 30000L, seed = 5L ) {
    set.seed( seed )
    y <- stats::runif( n, 0.1, 0.9 )
    neg <- 0.25 + stats::rnorm( n ) * ( 0.015 + 0.08 * y )
    pos <- stats::runif( n ) < 0.02
    x <- ifelse( pos, 0.45 + 0.3 * y + stats::rnorm( n, 0, 0.01 ), neg )
    list( data = cbind( X = x, Y = y ), pos = pos )
}

# Spike (X) against CD57 (Y): a main population at (0.15, 0.2), a diagonal
# stream of spillover leaving it from CD57-bright cells, and 0.3% true
# positives at Spike 0.8, low CD57.
stream.data <- function( n = 20000L, seed = 11L ) {
    set.seed( seed )
    n.main <- as.integer( 0.75 * n )
    n.stream <- as.integer( 0.247 * n )
    n.pos <- n - n.main - n.stream
    y <- stats::runif( n.stream, 0.2, 0.7 )
    data <- rbind( cbind( stats::rnorm( n.main, 0.15, 0.03 ), stats::rnorm( n.main, 0.2, 0.04 ) ),
                   cbind( 0.15 + 1.1 * ( y - 0.2 ) + stats::rnorm( n.stream, 0, 0.025 ), y ),
                   cbind( stats::rnorm( n.pos, 0.8, 0.03 ), stats::runif( n.pos, 0.1, 0.4 ) ) )
    colnames( data ) <- c( "X", "Y" )
    list( data = data, truth = c( logical( n.main + n.stream ), rep( TRUE, n.pos ) ) )
}

# CD8 (x) against CD4 (y) with spillover spread: DN, CD4 and CD8 T cells,
# each positive population spreading on the other channel more the
# brighter it is.
tilted.cd4.cd8 <- function( n = 30000L, seed = 6L, widening = 0.35 ) {
    set.seed( seed )
    k <- sample( 0:2, n, replace = TRUE, prob = c( 0.45, 0.35, 0.20 ) )
    own <- stats::rnorm( n, 0.65, 0.05 )
    other <- 0.25 + stats::rnorm( n ) * ( 0.02 + widening * pmax( own - 0.45, 0 ) )
    x <- ifelse( k == 0, other, ifelse( k == 1, own, stats::rnorm( n, 0.25, 0.02 ) ) )
    y <- ifelse( k == 0, own, ifelse( k == 1, other, stats::rnorm( n, 0.25, 0.02 ) ) )
    list( data = cbind( CD8 = x, CD4 = y ), k = k )
}

sloped.1dsep <- function( shape, ... ) {
    list( gate.name = "g", gate.number = 1L, gate.type = "1dsep", gate.marker.x = "X",
          gate.marker.y = "Y", algorithm = "tail",
          populations = list( neg = list( label = "neg", region = "below" ),
                              pos = list( label = "pos", region = "above" ) ),
          gate.param = c( list( boundary.shape = shape ), list( ... ) ) )
}

quadrant.gate <- function( regions = c( DN = "x-y-", `X+` = "x+y-", `Y+` = "x-y+", DP = "x+y+" ) ) {
    list( gate.name = "q", gate.number = 1L, gate.type = "2dsep", gate.marker.x = "CD8",
          gate.marker.y = "CD4", algorithm = "mixture",
          populations = lapply( regions, function( r ) list( region = r ) ),
          gate.param = list( boundary.shape.x = "sloped", boundary.shape.y = "sloped" ) )
}

test_that( "a sloped 1dsep threshold follows the leaning negatives", {
    d <- leaning.data()
    ctx <- gate.context( list( X = c( 0, 1.5 ), Y = c( 0, 1 ) ) )
    straight <- calculate.gate( d$data, sloped.1dsep( "straight" ), ctx )
    g <- sloped.1dsep( "sloped" )
    b <- calculate.gate( d$data, g, ctx )
    expect_null( straight$pos$curve.x )
    expect_equal( gate.channels( g ), c( "X", "Y" ) )
    m <- population.masks( g, b, d$data )
    # The straight threshold is set by the widest negatives; the sloped one
    # sits lower where they are narrow and opens as they widen.
    knots <- b$pos$curve.x
    expect_lt( curve.values( knots, 0.2 ), straight$pos$threshold.x - 0.05 )
    expect_gt( curve.values( knots, 0.85 ), curve.values( knots, 0.2 ) + 0.08 )
    expect_gte( sum( m$pos & d$pos ), 0.99 * sum( d$pos ) )
    expect_lt( sum( m$pos & !d$pos ), 0.005 * sum( !d$pos ) )
    expect_identical( m$neg, !m$pos )
} )

test_that( "the sloped boundary mirrors the traced lower edge", {
    set.seed( 3 )
    c <- stats::runif( 40000 )
    v <- 0.3 + stats::rnorm( 40000 ) * ( 0.02 + 0.06 * c )
    fit <- fit.sloped.threshold( v, c, "tail", list( tail.fraction = 1e-3 ) )
    expect_identical( fit$note, "" )
    knots <- fit$knots
    inner <- knots[ , 1 ] > 0.1 & knots[ , 1 ] < 0.9
    # 3.09: the 0.001 quantile of a normal population.
    expect_true( all( abs( knots[ inner, 2 ] - ( 0.3 + 3.09 * ( 0.02 + 0.06 * knots[ inner, 1 ] ) ) ) < 0.02 ) )
    # Main body 2% to 98%, extended by 5% of its width, flat beyond.
    expect_equal( knots[ 1, 1 ], 0.02 - 0.05 * 0.96, tolerance = 0.03 )
    expect_equal( knots[ nrow( knots ), 1 ], 0.98 + 0.05 * 0.96, tolerance = 0.03 )
    expect_equal( curve.values( knots, 2 ), knots[ nrow( knots ), 2 ] )
    # Names of an earlier form load as the sloped boundary.
    expect_identical( boundary.shape( sloped.1dsep( "hinge" ) ), "sloped" )
} )

test_that( "rare-population negatives follow a diagonal spillover stream", {
    d <- stream.data()
    ctx <- gate.context( list( X = c( 0, 1 ), Y = c( 0, 1 ) ) )
    rare <- sloped.1dsep( "sloped", slope.negatives = "rare" )
    k.main <- calculate.gate( d$data, sloped.1dsep( "sloped" ), ctx )$pos$curve.x
    b <- calculate.gate( d$data, rare, ctx )
    k.rare <- b$pos$curve.x
    # The main population's trace stays near it and cuts through the stream;
    # the rare-population trace runs beside the stream on its positive side.
    expect_lt( curve.values( k.main, 0.5 ), 0.4 )
    expect_gt( curve.values( k.rare, 0.5 ), 0.5 )
    expect_lt( curve.values( k.rare, 0.5 ), 0.7 )
    expect_gt( curve.values( k.rare, 0.6 ), curve.values( k.rare, 0.4 ) + 0.1 )
    # Closed off horizontally above the top knot: nothing there is positive.
    n <- nrow( k.rare )
    expect_equal( k.rare[ n, 1 ], k.rare[ n - 1L, 1 ], tolerance = 1e-4 )
    expect_gt( curve.values( k.rare, k.rare[ n - 1L, 1 ] + 0.01 ), 1 )
    m <- population.masks( rare, b, d$data )
    expect_gte( sum( m$pos & d$truth ), 0.95 * sum( d$truth ) )
    expect_lt( sum( m$pos & !d$truth ), 0.005 * sum( !d$truth ) )
} )

test_that( "a sloped threshold falls back to straight with too few events", {
    d <- leaning.data( n = 150L )
    ctx <- gate.context()
    b <- calculate.gate( d$data, sloped.1dsep( "sloped" ), ctx )
    expect_null( b$pos$curve.x )
    expect_true( any( grepl( "too few for a sloped threshold", ctx$notes ) ) )
} )

test_that( "sloped 2dsep masks match the outlines of every region", {
    d <- tilted.cd4.cd8()
    g <- quadrant.gate()
    ctx <- gate.context( list( CD8 = c( 0, 1 ), CD4 = c( 0, 1 ) ) )
    b <- calculate.gate( d$data, g, ctx )
    first <- b[[ 1L ]]
    for ( axis in c( "x", "y" ) ) {
        knots <- first[[ paste0( "curve.", axis ) ]]
        # The trumpet: the boundary opens as the other channel brightens.
        expect_equal( knots[ 1, 2 ], first[[ paste0( "threshold.", axis ) ]] )
        expect_gt( knots[ nrow( knots ), 2 ], knots[ 1, 2 ] + 0.05 )
    }
    x <- d$data[ , 1 ]
    y <- d$data[ , 2 ]
    inner <- x > 0.01 & x < 0.99 & y > 0.01 & y < 0.99
    for ( region in c( "x-y-", "x+y-", "x-y+", "x+y+", "x-y-|x+y-", "x-y-|x-y+",
                       "x-y-|x-y+|x+y+", "x+y-|x-y+" ) ) {
        gr <- g
        gr$populations <- list( P = list( region = region ) )
        e <- threshold.boundaries( gr, first$threshold.x, first$threshold.y, x, y, ctx,
                                   curves = list( x = first$curve.x, y = first$curve.y ) )
        mask <- population.masks( gr, e, d$data )$P
        inside <- inside.polygon( x, y, e$P$boundary )
        expect_gt( mean( ( inside == mask )[ inner ] ), 0.998, label = region )
    }
} )

test_that( "a sloped 2dsep separates leaning populations better than straight", {
    d <- tilted.cd4.cd8()
    truth <- list( DN = d$k == 2, `X+` = d$k == 1, `Y+` = d$k == 0 )
    errors <- c()
    for ( shape in c( "straight", "sloped" ) ) {
        g <- quadrant.gate()
        g$gate.param <- list( boundary.shape.x = shape, boundary.shape.y = shape )
        b <- calculate.gate( d$data, g, gate.context( list( CD8 = c( 0, 1 ), CD4 = c( 0, 1 ) ) ) )
        m <- population.masks( g, b, d$data )
        errors[ shape ] <- sum( vapply( names( truth ), function( p ) sum( m[[ p ]] != truth[[ p ]] ), numeric( 1 ) ) )
    }
    expect_lt( errors[[ "sloped" ]], errors[[ "straight" ]] )
} )

test_that( "a sloped threshold is replicated from a gate and from a reference population", {
    d <- leaning.data()
    data <- cbind( d$data, Z = d$data[ , "X" ] )
    src <- sloped.1dsep( "sloped" )
    src$gate.name <- "src"
    copy <- list( gate.name = "copy", gate.number = 2L, gate.type = "1dsep", gate.marker.x = "X",
                  gate.marker.y = "Y", parent.gate = "src", parent.popul = "neg", algorithm = "replicate",
                  populations = src$populations,
                  gate.param = list( replicate.x = list( gate = "src" ), boundary.shape = "sloped" ) )
    flat <- copy
    flat$gate.name <- "flat"
    flat$gate.number <- 3L
    flat$gate.param <- list( replicate.x = list( gate = "src" ) )
    ref <- copy
    ref$gate.name <- "ref"
    ref$gate.number <- 4L
    ref$gate.marker.x <- "Z"
    ref$parent.popul <- "pos"
    ref$gate.param <- list( replicate.x = list( population = "src/neg", algorithm = "tail" ),
                            boundary.shape = "sloped" )
    res <- train.boundaries( list( src, copy, flat, ref ), data,
                             axis.limits = list( X = c( 0, 1.5 ), Y = c( 0, 1 ), Z = c( 0, 1.5 ) ) )
    expect_identical( res$boundaries$copy$pos$curve.x, res$boundaries$src$pos$curve.x )
    expect_null( res$boundaries$flat$pos$curve.x )
    expect_identical( res$boundaries$flat$pos$threshold.x, res$boundaries$src$pos$threshold.x )
    expect_gte( nrow( res$boundaries$ref$pos$curve.x ), 2L )
} )

test_that( "sloped thresholds drift, remap and survive a model round trip", {
    d <- leaning.data()
    g <- sloped.1dsep( "sloped" )
    b <- calculate.gate( d$data, g, gate.context( list( X = c( 0, 1.5 ), Y = c( 0, 1 ) ) ) )
    moved <- lapply( b, function( e ) {
        e$curve.x[ , 2 ] <- e$curve.x[ , 2 ] + 0.1
        e$threshold.x <- e$threshold.x + 0.1
        e
    } )
    expect_equal( boundary.drift( g, moved, b ), 0.1 )
    src <- list( X = list( id = 2, scale.t = 262144, log.m = 4.5 ),
                 Y = list( id = 2, scale.t = 262144, log.m = 4.5 ) )
    dst <- lapply( src, function( p ) { p$log.m <- 5; p } )
    there <- remap.boundaries( list( g ), list( g = b ), src, dst )
    back <- remap.boundaries( list( g ), there$boundaries, dst, src )
    expect_equal( unname( there$report[ c( "X", "Y" ) ] ), c( "remapped", "remapped" ) )
    expect_equal( back$boundaries$g$pos$curve.x, b$pos$curve.x, tolerance = 1e-9 )
    path <- tempfile( fileext = ".agmodel" )
    on.exit( unlink( path ) )
    write.agmodel( new.agmodel( list( g ), list( g = b ), transforms = src ), path )
    again <- read.agmodel( path )$trained.boundaries$g
    expect_equal( again$pos$curve.x, b$pos$curve.x )
    expect_identical( population.masks( g, again, d$data )$pos, population.masks( g, b, d$data )$pos )
} )

test_that( "tail mirrors the negatives when the positives outnumber them", {
    set.seed( 1 )
    x <- c( stats::rnorm( 3000, 0.3, 0.05 ), stats::rnorm( 7000, 0.8, 0.05 ) )
    t <- threshold.tail( x, 0.01 )
    expect_gt( t, 0.3 + 2 * 0.05 )
    expect_lt( t, 0.3 + 3 * 0.05 )
} )

test_that( "a leaning drawn edge proposes a sloped threshold", {
    imported <- function( boundary ) list(
        gate.name = "NSP12+", gate.number = 1L, gate.type = "1dsep", gate.marker.x = "NSP12",
        gate.marker.y = "CD57", sep.axis = "x", parent.popul = "root", algorithm = "imported",
        proposed.algorithm = "tail", gate.param = list(),
        populations = list( `NSP12+` = list( label = "NSP12+", label.pos = 2L, region = "above" ) ),
        template = list( `NSP12+` = list( shape.channels = c( "NSP12", "CD57" ),
                                          boundary = boundary, region = "above" ) ) )
    leaning <- rbind( c( 0.45, 0.2 ), c( 0.45, 0.45 ), c( 0.5, 0.55 ), c( 0.6, 0.65 ), c( 0.75, 0.8 ),
                      c( 0.95, 0.85 ), c( 0.98, 0.2 ), c( 0.45, 0.2 ) )
    box <- rbind( c( 0.45, 0.2 ), c( 0.98, 0.2 ), c( 0.98, 0.85 ), c( 0.45, 0.85 ), c( 0.45, 0.2 ) )
    t <- seq( 0, 2 * pi, length.out = 11 )
    ellipse <- cbind( 0.7 + 0.2 * cos( t ), 0.5 + 0.3 * sin( t ) )
    g <- imported( leaning )
    expect_identical( fj.sloped.edge.channels( g ), "NSP12" )
    expect_identical( boundary.shape( fj.proposed.definition( g, list() )$definition ), "sloped" )
    for ( shape in list( box, ellipse ) ) {
        g <- imported( shape )
        expect_length( fj.sloped.edge.channels( g ), 0L )
        expect_identical( boundary.shape( fj.proposed.definition( g, list() )$definition ), "straight" )
    }
    # A shape chosen by hand is kept.
    g <- imported( leaning )
    g$gate.param$boundary.shape <- "straight"
    expect_identical( boundary.shape( fj.proposed.definition( g, list() )$definition ), "straight" )
} )

test_that( "one diagonal edge of a drawn quadrant becomes a sloped 1dsep", {
    quadrant <- function( boundary ) list(
        gate.name = "Spike+", gate.number = 1L, gate.type = "2dsep", gate.marker.x = "Spike",
        gate.marker.y = "CD57", parent.popul = "root", algorithm = "imported", gate.param = list(),
        populations = list( `x+y-` = list( label = "x+y-", region = "x+y-" ) ),
        template = list( `x+y-` = list( shape.channels = c( "Spike", "CD57" ), boundary = boundary,
                                        region = "x+y-" ) ) )
    # Drawn under a diagonal stream: the left edge leans with the stream and
    # is also the shape's upper edge.
    under <- rbind( c( 0.26, 0.05 ), c( 0.31, 0.14 ), c( 0.58, 0.39 ), c( 0.91, 0.66 ), c( 0.98, 0.66 ),
                    c( 0.99, 0.04 ), c( 0.35, 0.04 ), c( 0.26, 0.05 ) )
    box <- rbind( c( 0.3, 0.05 ), c( 0.95, 0.05 ), c( 0.95, 0.6 ), c( 0.3, 0.6 ), c( 0.3, 0.05 ) )
    g <- quadrant( under )
    expect_identical( fj.diagonal.axis.dropped( g ), "y" )
    expect_null( fj.diagonal.axis.dropped( quadrant( box ) ) )
    ev <- list( definition = fj.without.axis( g, "y" ), drop.axis = "y", positive = list( x = 0.003 ) )
    proposed <- fj.proposed.definition( g, ev )$definition
    expect_identical( proposed$gate.type, "1dsep" )
    expect_identical( c( proposed$gate.marker.x, proposed$gate.marker.y ), c( "Spike", "CD57" ) )
    expect_identical( boundary.shape( proposed ), "sloped" )
    expect_identical( proposed$gate.param$slope.negatives, "rare" )
    # A common population keeps the main-population trace.
    ev$positive <- list( x = 0.3 )
    expect_null( fj.proposed.definition( g, ev )$definition$gate.param$slope.negatives )
} )

test_that( "the sloped shape moves with the kept axis of a dropped 2dsep axis", {
    g <- quadrant.gate( c( a = "x+y-", b = "x-y+" ) )
    g$gate.param <- list( boundary.shape.x = "straight", boundary.shape.y = "sloped" )
    one <- fj.without.axis( g, "x" )
    expect_identical( c( one$gate.marker.x, one$gate.marker.y ), c( "CD4", "CD8" ) )
    expect_identical( boundary.shape( one ), "sloped" )
} )

test_that( "the gate form carries the boundary shape, and mixture starts from defaults", {
    g <- sloped.1dsep( "sloped", slope.negatives = "rare", mixture.components = 3L, mixture.cut = "lower" )
    v <- gate.form.values( g )
    expect_identical( v$boundary.shape.x, "sloped" )
    expect_identical( v$slope.negatives, "rare" )
    v$algorithm <- "mixture"
    out <- gate.from.form( v, g )
    expect_identical( out$gate.param$boundary.shape, "sloped" )
    expect_identical( out$gate.param$slope.negatives, "rare" )
    expect_null( out$gate.param$mixture.components )
    expect_null( out$gate.param$mixture.cut )
    v$boundary.shape.x <- "straight"
    v$slope.negatives <- "main"
    out <- gate.from.form( v, g )
    expect_identical( boundary.shape( out ), "straight" )
    expect_null( out$gate.param$slope.negatives )
} )

test_that( "a sloped threshold is drawn along its curve", {
    d <- leaning.data()
    g <- sloped.1dsep( "sloped" )
    b <- calculate.gate( d$data, g, gate.context( list( X = c( 0, 1.5 ), Y = c( 0, 1 ) ) ) )
    ann <- gate.annotations( g, b, c( "X", "Y" ), c( 0, 1.5 ), c( 0, 1 ) )
    expect_equal( nrow( ann$lines ), 0L )
    expect_equal( range( ann$paths$y ), c( 0, 1 ) )
    expect_equal( ann$paths$x, curve.values( b$pos$curve.x, ann$paths$y ) )
} )

test_that( "a sloped mixture boundary passes through the straight mixture threshold", {
    set.seed( 4 )
    n <- 40000
    c <- stats::runif( n )
    neg <- stats::runif( n ) < 0.7
    v <- ifelse( neg, 0.3 + stats::rnorm( n ) * ( 0.02 + 0.04 * c ), stats::rnorm( n, 0.7, 0.04 ) )
    fit <- fit.sloped.threshold( v, c, "mixture" )
    expect_equal( fit$note, "" )
    calc <- crop.to.region( v, default.axis.lo( "mixture" ), ag.defaults$axis.hi )
    t0 <- compute.threshold( calc, "mixture" )
    mid <- stats::median( c[ v < t0 ] )
    expect_equal( curve.values( fit$knots, mid ), t0, tolerance = 1e-3 )
    tail <- fit.sloped.threshold( v, c, "tail" )
    expect_gt( fit$knots[ nrow( fit$knots ), 2 ] - fit$knots[ 1L, 2 ], 0.05 )
    expect_lt( curve.values( tail$knots, mid ), t0 - 0.02 )
} )

test_that( "a sloped threshold follows the drift of the negatives and never falls", {
    set.seed( 8 )
    n <- 30000
    c <- stats::runif( n )
    up <- 0.2 + 0.25 * c + stats::rnorm( n, 0, 0.03 )
    # 3% positives, all at the low end of the other channel.
    rare <- c < 0.3 & stats::runif( n ) < 0.1
    up[ rare ] <- stats::rnorm( sum( rare ), 0.6, 0.03 )
    for ( algorithm in c( "tail", "robust_tail", "blend" ) ) {
        knots <- fit.sloped.threshold( up, c, algorithm )$knots
        rise <- curve.values( knots, 0.9 ) - curve.values( knots, 0.1 )
        expect_equal( rise, 0.2, tolerance = 0.25 )
        expect_false( is.unsorted( knots[ , 2 ] ) )
    }
    # Negatives that are wider at the low end do not raise the line there.
    narrowing <- 0.3 + stats::rnorm( n ) * ( 0.06 - 0.04 * c )
    expect_false( is.unsorted( fit.sloped.threshold( narrowing, c, "robust_tail" )$knots[ , 2 ] ) )
} )

test_that( "a sloped mixture threshold falls at most one spread below the straight one", {
    set.seed( 12 )
    n <- 12000
    other <- stats::runif( n, 0.1, 0.6 )
    # Mostly positive at the high end of the other marker, where the few cells
    # below the threshold are the lower end of the positives.
    positive <- stats::runif( n ) < ifelse( other > 0.35, 0.95, 0.35 )
    v <- ifelse( positive, stats::rnorm( n, 0.36, 0.05 ), stats::rnorm( n, 0.18, 0.05 ) )
    t0 <- compute.threshold( v, "mixture", list() )
    knots <- fit.sloped.threshold( v, other, "mixture", list() )$knots
    expect_true( all( diff( knots[ , 2 ] ) >= 0 ) )
    expect_gt( min( knots[ , 2 ] ), t0 - 0.09 )
} )

test_that( "a sloped threshold with knots far beyond the scale can be remapped", {
    from <- list( id = 1L, scale.t = 262144, logicle.w = 1.26, logicle.m = 4.42, logicle.a = 0 )
    to <- list( id = 1L, scale.t = 262144, logicle.w = 0.7, logicle.m = 3.48, logicle.a = 0 )
    gate <- list( gate.name = "g", gate.type = "2dsep", gate.marker.x = "a", gate.marker.y = "b",
                  populations = list( neg = list( region = "x-y-" ), pos = list( region = "x-y+" ) ) )
    knots <- cbind( c( 0.2, 0.6, 400 ), c( 0.4, 0.5, 0.5 ) )
    entry <- list( threshold.x = 0.5, threshold.y = 0.4, curve.y = knots, region = "x-y+",
                   boundary = cbind( c( 0.2, 0.6, 400 ), c( 0.4, 0.5, 0.5 ) ) )
    moved <- remap.boundaries( list( gate ), list( g = list( pos = entry ) ), list( a = from, b = from ), list( a = to, b = to ) )$boundaries$g$pos
    convert <- function( v ) make.transform( to )$forward( make.transform( from )$inverse( v ) )
    expect_true( all( is.finite( moved$curve.y ) ) && all( is.finite( moved$boundary ) ) )
    expect_equal( curve.values( moved$curve.y, convert( c( 0.2, 0.6 ) ) ), convert( c( 0.4, 0.5 ) ), tolerance = 1e-6 )
} )

test_that( "CD44 and CD62L get thresholds along the gap, also within one side", {
    g <- list( gate.name = "g", gate.type = "2dsep", gate.marker.x = "a", gate.marker.y = "b",
               populations = list( naive = list( region = "x-y+" ) ), gate.param = list() )
    for ( within in list( NULL, "+" ) ) {
        g$gate.param$within.x <- within
        gp <- give.slopes( g, list( a = "CD44", b = "CD62L" ) )$gate.param
        expect_identical( gp[ c( "boundary.shape.x", "boundary.shape.y" ) ],
                          list( boundary.shape.x = "sloped", boundary.shape.y = "sloped" ) )
        expect_identical( gp$slope.negatives, "gap" )
    }
    g$gate.param <- list()
    expect_identical( give.slopes( g, list( a = "CD4", b = "CD8" ) )$gate.param$boundary.shape.y, "sloped" )
} )
