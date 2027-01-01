qc.events <- function( n, seed, slow = integer( 0 ), fast = integer( 0 ) ) {
    set.seed( seed )
    gap <- stats::rexp( n, 5000 )
    ssc <- stats::rnorm( n, 0.15, 0.03 )
    gap[ slow ] <- gap[ slow ] * 5
    ssc[ slow ] <- ssc[ slow ] * 1.3
    gap[ fast ] <- gap[ fast ] / 5
    cbind( `FSC-A` = stats::rnorm( n, 0.35, 0.05 ), `SSC-A` = ssc, Time = cumsum( gap ),
           CD3 = ifelse( stats::runif( n ) < 0.3, stats::rnorm( n, 0.6, 0.05 ), stats::rnorm( n, 0.25, 0.04 ) ) )
}
qc.channels <- c( "FSC-A", "SSC-A", "CD3" )
qc.param <- get.autogating.param.minimal()$time.qc.param

test_that( "a clog and a surge in flow rate are removed, the stable events kept", {
    clog <- 100001:103000
    surge <- 200001:202000
    q <- qc.time( qc.events( 300000, 1, slow = clog, fast = surge ), qc.channels, "Time", qc.param )
    expect_true( all( !q$keep[ c( clog, surge ) ] ) )
    expect_lt( mean( !q$keep[ -c( clog, surge ) ] ), 0.01 )
    expect_gt( q$summary$fraction.rate, 0 )
    expect_true( is.na( q$summary$flag ) )
} )

test_that( "a short stable run between disturbances is removed with them", {
    q <- qc.time( qc.events( 300000, 2, slow = c( 100001:103000, 104201:107200 ) ), qc.channels, NULL, qc.param )
    expect_true( all( !q$keep[ 100001:107200 ] ) )
    expect_gt( q$summary$fraction.consecutive, 0 )
} )

test_that( "too few events for time QC keeps every event", {
    q <- qc.time( qc.events( 2000, 3 ), qc.channels, "Time", qc.param )
    expect_true( all( q$keep ) )
    expect_match( q$summary$message, "Too few events" )
} )

test_that( "a channel split evenly between two populations is flagged by bin medians, not by quartile fractions", {
    set.seed( 4 )
    n <- 60000
    d <- cbind( `SSC-A` = ifelse( stats::runif( n ) < 0.52, stats::rnorm( n, 0.02, 0.005 ), stats::rnorm( n, 0.2, 0.03 ) ) )
    expect_lt( qc.time( d, "SSC-A", NULL, qc.param )$summary$fraction.removed, 0.01 )
    expect_gt( qc.time( d, "SSC-A", NULL, modifyList( qc.param, list( signal = "median" ) ) )$summary$fraction.removed, 0.5 )
} )

test_that( "a lasting change in flow rate is kept, a brief one removed", {
    d <- qc.events( 300000, 5, slow = 1:60000 )
    d[ , "SSC-A" ] <- qc.events( 300000, 5 )[ , "SSC-A" ]
    q <- qc.time( d, qc.channels, "Time", qc.param )
    expect_lt( q$summary$fraction.removed, 0.01 )
} )

test_that( "min.shift keeps a small lasting shift that the MAD alone removes", {
    d <- qc.events( 300000, 6 )
    late <- 240001:300000
    d[ late, "CD3" ] <- d[ late, "CD3" ] + 0.03
    expect_gt( qc.time( d, qc.channels, NULL, qc.param )$summary$fraction.removed, 0.19 )
    q <- qc.time( d, qc.channels, NULL, modifyList( qc.param, list( min.shift = 0.25 ) ) )
    expect_equal( q$summary$fraction.removed, 0 )
    expect_true( all( c( "shift", "shift.channel" ) %in% names( q$bins ) ) )
} )

test_that( "a coarse clock is not taken for a disturbance, and a clog is still found with one", {
    coarse <- function( d ) { d[ , "Time" ] <- round( d[ , "Time" ] / 0.01 ) * 0.01; d }
    q <- qc.time( coarse( qc.events( 90000, 7 ) ), qc.channels, "Time", qc.param )
    expect_lt( q$summary$fraction.removed, 0.01 )
    clog <- 45001:47700
    q <- qc.time( coarse( qc.events( 90000, 7, slow = clog ) ), qc.channels[ -2L ], "Time", qc.param )
    expect_true( all( !q$keep[ clog ] ) )
    expect_lt( mean( !q$keep[ -clog ] ), 0.01 )
    expect_gt( q$summary$fraction.rate, 0 )
} )

# The signal of CD3 is brighter in four stretches that hold 45 % of the events.
qc.jumping <- function( n = 30000, seed = 8 ) {
    d <- qc.events( n, seed )
    d[ , "CD3" ] <- stats::rnorm( n, 0.3, 0.05 )
    jumped <- ( ( seq_len( n ) - 1 ) * 4 / n ) %% 1 >= 0.55
    d[ jumped, "CD3" ] <- d[ jumped, "CD3" ] + 0.06
    list( data = d, jumped = jumped )
}

test_that( "a signal that keeps jumping is kept, and a second cut proposed that is made on request", {
    d <- qc.jumping()
    q <- qc.time( d$data, qc.channels, "Time", qc.param )
    expect_equal( q$summary$second.cut, "proposed" )
    expect_equal( q$summary$proposed.channel, "CD3" )
    expect_equal( q$summary$fraction.proposed, 0.45, tolerance = 0.1 )
    expect_lt( q$summary$fraction.removed, 0.05 )
    made <- qc.time( d$data, qc.channels, "Time", qc.param, second.cut = TRUE )
    expect_equal( made$summary$second.cut, "made" )
    expect_gt( mean( made$keep == !d$jumped ), 0.95 )
    expect_equal( made$summary$fraction.removed, q$summary$fraction.removed + q$summary$fraction.proposed )
    expect_equal( made$summary$flag, "time.qc" )
    expect_s3_class( qc.time.figure( q, "s" ), "ggplot" )
} )

test_that( "a clog that time QC removes leaves nothing to review", {
    q <- qc.time( qc.events( 300000, 1, slow = 100001:103000 ), qc.channels, "Time", qc.param, second.cut = TRUE )
    expect_true( is.na( q$summary$second.cut ) )
    expect_false( any( q$bins$proposed ) )
} )

test_that( "review.time.qc draws the samples to review and makes no decision by itself", {
    events <- list( jumping = qc.jumping()$data, steady = qc.events( 30000, 9 ) )
    local_mocked_bindings( read.sample.events = function( fcs.setup, s ) events[[ s ]] )
    setup <- list( fcs.sample = names( events ), fcs.panel = data.frame( antigen = "Time" ), fcs.panel.time.idx = 1L,
                   fcs.marker.scatter = c( "FSC-A", "SSC-A" ), fcs.marker.lineage = "CD3" )
    ap <- list( statistics.dir = tempfile(), time.qc.param = qc.param )
    review <- suppressMessages( review.time.qc( setup, ap, ask = FALSE ) )
    expect_equal( review$sample, "jumping" )
    expect_true( is.na( review$approved ) && file.exists( review$figure ) )
    setup$fcs.sample <- "steady"
    expect_equal( nrow( suppressMessages( review.time.qc( setup, ap, ask = FALSE ) ) ), 0L )
} )
