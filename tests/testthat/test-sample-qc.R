test_that( "sample QC combines time QC and viability and flags outlying samples", {
    s <- sprintf( "s%d", 1:6 )
    kept <- c( 9000, 9100, 8900, 9050, 6000, 9000 )
    live <- c( 0.90, 0.88, 0.91, 0.89, 0.90, 0.40 ) * kept
    gating <- list(
        population.table = data.frame( sample = s, key = "live/live", parent.key = "root",
                                       n.events = live, n.parent = kept ),
        time.qc = data.frame( sample = s, n.events = 10000 ),
        model = list( gate.definitions = list() ) )
    ap <- get.autogating.param.minimal()
    ap$statistics.dir <- tempfile()
    ap$sample.qc.filename <- "sample_qc.csv"
    q <- suppressMessages( sample.qc( gating, ap, viable = "live/live" ) )
    expect_equal( q$fraction.usable, live / 10000 )
    expect_equal( q$flag[ 5 ], "time.qc;time.qc.outlier;usable.outlier" )
    expect_equal( q$flag[ 6 ], "viability;viability.outlier;usable.outlier" )
    expect_true( all( is.na( q$flag[ 1:4 ] ) ) )
    expect_true( file.exists( file.path( ap$statistics.dir, "sample_qc.csv" ) ) )
    gating$time.qc$second.cut <- c( "proposed", "made", rep( NA, 4 ) )
    q <- suppressMessages( sample.qc( gating, ap, viable = "live/live" ) )
    expect_equal( q$flag[ 1:2 ], c( "time.qc.review", NA ) )
} )
