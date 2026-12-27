scale.panel <- data.frame( dye = c( "FSC-A", "BV421-A", "PE-A", "APC-A", "FITC-A" ), antigen = c( "FSC-A", "CD3", "CD4", "CD8", "CD19" ),
                           type = c( "scatter", rep( "lineage", 4L ) ), stringsAsFactors = FALSE )

# The part of a setup that import.transform() uses.
scale.setup <- function( n = 200L ) {
    params <- c( list( `FSC-A` = list( id = 0L, scale.t = 262144, linear.a = 0 ) ),
                 stats::setNames( rep( list( list( id = 1L, scale.t = 262144, logicle.w = 1, logicle.m = 4.5, logicle.a = 0 ) ), 4L ),
                                  scale.panel$antigen[ -1L ] ) )
    fns <- lapply( params, make.transform )
    set.seed( 1 )
    raw <- vapply( params, function( p ) stats::rnorm( n, 2000, 3000 ), numeric( n ) )
    data <- vapply( names( params ), function( ch ) fns[[ ch ]]$forward( raw[ , ch ] ), numeric( n ) )
    list( raw = raw, setup = list( fcs.panel = scale.panel, fcs.expr.data = data,
        ap = list( transform = lapply( fns, `[[`, "forward" ), transform.inv = lapply( fns, `[[`, "inverse" ), transform.params = params ) ) )
}

flowjo.file <- function( ext = "wsp" ) {
    biex <- function( name, neg, width ) sprintf(
        '<transforms:biex transforms:length="256" transforms:maxRange="1000000" transforms:neg="%s" transforms:width="%s" transforms:pos="4.4"><data-type:parameter data-type:name="%s"/></transforms:biex>',
        neg, width, name )
    sample <- function( id, width ) paste0(
        '<Sample><Transformations>', biex( "BV421-A", 0, -10 ), biex( "Comp-BV421-A", 0, width ), biex( "Comp-PE-A", 1, width ),
        '<transforms:log transforms:offset="10" transforms:decades="5"><data-type:parameter data-type:name="Comp-APC-A"/></transforms:log>',
        '<transforms:linear transforms:minRange="0" transforms:maxRange="262144"><data-type:parameter data-type:name="FSC-A"/></transforms:linear>',
        '</Transformations><Keywords/><SampleNode name="', id, '" sampleID="', id, '" count="10"/></Sample>' )
    f <- tempfile( fileext = paste0( ".", ext ) )
    writeLines( paste0( '<Workspace xmlns:transforms="http://www.isac-net.org/std/Gating-ML/v2.0/transformations" ',
                        'xmlns:data-type="http://www.isac-net.org/std/Gating-ML/v2.0/datatypes" flowJoVersion="10.10"><SampleList>',
                        sample( "1", -100 ), sample( "2", -1000 ), '</SampleList></Workspace>' ), f )
    f
}

spectroflo.file <- function( ext = "Expt" ) {
    param <- function( id, dye, label ) sprintf( paste0(
        '<P z:Id="%d"><_Fluorochrome z:Id="%d">%s</_Fluorochrome><_IsScatter>false</_IsScatter><_Label z:Id="%d">%s</_Label>',
        '<_DataRange><Max>4194304</Max><Min>0</Min></_DataRange></P>' ), id, id + 1L, dye, id + 2L, label )
    axes <- function( element, params, x, y, scales = c( "Biexponential", "Biexponential" ), extra = "", list = "_GateParameters" ) sprintf(
        '<%s>%s<%s>%s</%s><_ParameterScales><Scale>%s</Scale><Scale>%s</Scale></_ParameterScales><_XRValue>%s</_XRValue><_YRValue>%s</_YRValue></%s>',
        element, extra, list, params, list, scales[ 1L ], scales[ 2L ], x, y, element )
    mode <- function( m ) sprintf( "<_BiexponentialScaleModeX>%s</_BiexponentialScaleModeX><_BiexponentialScaleModeY>%s</_BiexponentialScaleModeY>", m, m )
    f <- tempfile( fileext = paste0( ".", ext ) )
    writeLines( paste0( '<Experiment xmlns:z="http://schemas.microsoft.com/2003/10/Serialization/" xmlns="urn:test">',
        axes( "GateDesc", paste0( param( 10L, "BV421", "CD3" ), param( 20L, "PE", "CD4" ) ), -1000, 0 ),
        axes( "GateDesc", '<P z:Ref="10"/><P z:Ref="20"/>', -4000, -3000 ),
        axes( "GateDesc", '<P z:Ref="10"/><P z:Ref="20"/>', -16000, 100, c( "Biexponential", "Linear" ) ),
        axes( "_LowerLeftGate", '<P z:Ref="10"/><P z:Ref="20"/>', 0, 0 ),
        '<TubeScaleSetting><MatchingParameter z:Ref="10"/><RValue>-99</RValue></TubeScaleSetting>',
        '<TubeScaleSetting><MatchingParameter>', sub( "</P>$", "", sub( "^<P[^>]*>", "", param( 30L, "APC", "CD8" ) ) ),
        '</MatchingParameter><RValue>-2000</RValue></TubeScaleSetting>',
        axes( "PlotDesc", paste0( param( 40L, "FITC", "CD19" ), '<P z:Ref="10"/>' ), -1000, -1000, extra = mode( "Auto" ), list = "_PlotParameters" ),
        '</Experiment>' ), f )
    f
}

test_that( "the scales of a FlowJo workspace are those of the chosen sample", {
    f <- flowjo.file()
    s <- read.display.scales( f )
    expect_equal( s$source, "1" )
    expect_equal( s$transforms[[ "Comp-BV421-A" ]], list( id = 1L, scale.t = 1e6, logicle.w = 1, logicle.m = 4.4, logicle.a = 0 ) )
    expect_equal( read.display.scales( f, "2" )$transforms[[ "Comp-BV421-A" ]]$logicle.w, 1.5 )
    expect_error( read.display.scales( f, "3" ), "No group or sample '3'" )
    expect_equal( s$shortened, "Comp-PE-A" )
    expect_false( "FSC-A" %in% names( s$transforms ) )

    # FlowJo's log scale starts at the offset and spans the decades.
    log <- make.transform( s$transforms[[ "Comp-APC-A" ]] )
    expect_equal( log$forward( c( 10, 1e6 ) ), c( 0, 1 ) )
} )

test_that( "a SpectroFlo marker takes the median width of the plots with its gates", {
    s <- read.display.scales( spectroflo.file() )
    w <- function( r ) ( 4.5 - log10( 4194304 / r ) ) / 2
    expect_equal( s$transforms[[ "BV421-A" ]], list( id = 1L, scale.t = 4194304, logicle.w = w( 4000 ), logicle.m = 4.5, logicle.a = 0 ) )
    # A range of 0 does not count beside another; the linear axis has none.
    expect_equal( s$transforms[[ "PE-A" ]]$logicle.w, w( 3000 ) )
    # Without gates: the range set for the tube. A plot on automatic range says nothing.
    expect_equal( s$transforms[[ "APC-A" ]]$logicle.w, w( 2000 ) )
    expect_null( s$transforms[[ "FITC-A" ]] )
    expect_equal( s$labels[[ "APC-A" ]], "CD8" )
} )

test_that( "the events are put on the scales of the file and channels without one stay", {
    x <- scale.setup()
    expect_message( out <- import.transform( x$setup, flowjo.file() ), "3 of 4 fluorescence channels take their scale" )
    expect_message( import.transform( x$setup, flowjo.file() ), "left unchanged: CD19" )
    # The compensated parameter comes before the raw one.
    expect_equal( out$ap$transform.params$CD3$logicle.w, 1 )
    expect_equal( out$ap$transform.params$CD19, x$setup$ap$transform.params$CD19 )
    expect_equal( out$fcs.expr.data[ , c( "CD19", "FSC-A" ) ], x$setup$fcs.expr.data[ , c( "CD19", "FSC-A" ) ] )
    expect_equal( unname( out$fcs.expr.data[ , "CD4" ] ), unname( make.transform( out$ap$transform.params$CD4 )$forward( x$raw[ , "CD4" ] ) ), tolerance = 1e-3 )
    one <- suppressMessages( import.transform( x$setup, spectroflo.file(), channels = "CD8" ) )
    expect_equal( one$ap$transform.params[ -4L ], x$setup$ap$transform.params[ -4L ] )
    expect_equal( one$ap$transform.params$CD8$scale.t, 4194304 )
} )

test_that( "a scale file can take the place of the transformation CSV", {
    ap <- list( transform.defaults = list( fluorescence = list( id = 1L, scale.t = 262144, logicle.w = 1, logicle.m = 4.5, logicle.a = 0 ),
                                           scatter = list( id = 0L, scale.t = 262144, linear.a = 0 ) ) )
    for ( f in c( flowjo.file( "wspt" ), spectroflo.file( "WTML" ) ) ) {
        scales <- read.display.scales( f )
        params <- suppressMessages( read.transformation( f, scale.panel, 1L, 2:5, integer( 0 ), ap ) )[[ 3L ]]
        expect_equal( params$CD8, scales$transforms[[ grep( "APC-A$", names( scales$transforms ) ) ]] )
        expect_equal( params$CD19, ap$transform.defaults$fluorescence )
        expect_equal( params[[ "FSC-A" ]], ap$transform.defaults$scatter )
    }
} )

test_that( "other files are refused", {
    f <- tempfile( fileext = ".wsp" )
    writeLines( "<Something/>", f )
    expect_error( read.display.scales( f ), "not a FlowJo workspace or a SpectroFlo" )
    writeLines( "dye,id", f )
    expect_error( read.display.scales( f ), "not a FlowJo workspace or a SpectroFlo" )
    writeLines( "<Workspace/>", f )
    expect_error( read.display.scales( f ), "no logarithmic or biexponential scale" )
} )
