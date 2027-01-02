# results_page.R
#
# Results page: the run opened on the Run page.  Population shares and
# flagged gates per sample, the sample QC, the figures drawn for each sample,
# and the statistics: groups of samples compared, or trends with a number such
# as age.  A click on a population in a table or a plot opens it on the
# Populations page.  Returns the result, the statistics and the choices made
# for them, which the pages that follow use too.

comparison.result.file <- file.path( "comparison", "comparison.rds" )

results.page.ui <- function( id ) {
    ns <- NS( id )
    div( class = "ag-outer",
         div( class = "ag-sidebar",
              section.label( "Run" ),
              div( class = "dir-display", textOutput( ns( "run" ) ) ),
              section.label( "Statistics" ),
              radioButtons( ns( "mode" ), NULL, c( "Compare groups" = "groups", "Trend with a number" = "trend" ) ),
              conditionalPanel( "input.mode == 'trend'", ns = ns,
                                selectInput( ns( "variable" ), "Number, e.g. age or day", c( "(choose)" = "" ), width = "100%" ),
                                textInput( ns( "unit" ), "Its unit (optional)", "", width = "100%" ) ),
              selectInput( ns( "group" ), "Group column", c( "(none)" = "" ), width = "100%" ),
              conditionalPanel( "input.mode == 'groups'", ns = ns,
                                radioButtons( ns( "contrast" ), "Comparisons", c( "Each group with a reference" = "reference", "Every pair of groups" = "pairwise" ) ) ),
              conditionalPanel( "input.mode == 'trend' && input.group != ''", ns = ns,
                                checkboxInput( ns( "interaction" ), "Does the trend differ between two groups?", FALSE ),
                                conditionalPanel( "input.interaction", ns = ns, selectInput( ns( "second" ), "Group compared with the reference", NULL, width = "100%" ) ) ),
              conditionalPanel( "( input.mode == 'groups' && input.contrast == 'reference' ) || ( input.mode == 'trend' && input.interaction && input.group != '' )",
                                ns = ns, selectInput( ns( "reference" ), "Reference group", NULL, width = "100%" ) ),
              selectInput( ns( "pairing" ), "Paired by (optional)", c( "(none)" = "" ), width = "100%" ),
              selectInput( ns( "covariates" ), "Adjusted for (optional)", NULL, multiple = TRUE, width = "100%" ),
              checkboxInput( ns( "markers" ), "Marker medians too", TRUE ),
              checkboxInput( ns( "counts" ), "Counts too", FALSE ),
              conditionalPanel( "input.counts", ns = ns,
                                selectInput( ns( "anchor" ), "Counts relative to", c( "All events" = "root" ), width = "100%" ) ),
              conditionalPanel( "input.mode == 'groups'", ns = ns,
                                checkboxInput( ns( "variance" ), "ANOVA: what explains the variation", FALSE ) ),
              tags$details( class = "ag-advanced",
                            tags$summary( "Thresholds and options" ),
                            numericInput( ns( "fdr" ), "False discovery rate", ds.defaults$pval.threshold, min = 0, max = 1, step = 0.01 ),
                            conditionalPanel( "input.mode == 'groups'", ns = ns,
                                              numericInput( ns( "fc" ), "Smallest log2 ratio of a population", ds.defaults$fc.threshold, min = 0, step = 0.1 ),
                                              numericInput( ns( "marker" ), "Smallest difference of a marker median (display units)", ds.defaults$marker.threshold, min = 0, step = 0.01 ),
                                              conditionalPanel( "input.counts", ns = ns,
                                                                radioButtons( ns( "counts_method" ), "Counts tested with",
                                                                              c( "Moderated linear model (limma)" = "moderated", "Quasi-likelihood model (edgeR)" = "ql" ) ) ) ),
                            conditionalPanel( "input.mode == 'trend'", ns = ns,
                                              radioButtons( ns( "shape" ), "Shape of the trend", c( "Chosen by the data" = "", "Smooth curve" = "curve", "Straight line" = "line", "Separate time points" = "points" ) ),
                                              radioButtons( ns( "scale" ), "Scale of the number", c( "As it is" = "linear", "Logarithmic, log2( x + 1 )" = "log2" ) ),
                                              numericInput( ns( "df" ), "Flexibility of the curve (degrees of freedom)", trend.defaults$df, min = 2, max = 5, step = 1 ),
                                              radioButtons( ns( "call" ), "Called when significant", c( "Slope or curve" = "either", "Slope" = "slope", "Curve" = "curve" ) ),
                                              numericInput( ns( "min_r2" ), "Smallest share explained (partial R-squared)", trend.defaults$min.r2, min = 0, max = 1, step = 0.05 ),
                                              numericInput( ns( "patterns" ), "Shape patterns (0: chosen by their stability)", 0, min = 0, max = 8, step = 1 ) ) ),
              actionButton( ns( "compare" ), "Run the statistics", class = "btn-ag-save" ),
              page.instructions(
                  "Open or start a run on the Run page; its results appear here when it has finished.",
                  "The groups come from the columns of the experiment table (Data page), read again when the comparison starts, so groups can be filled in after the run.",
                  "Population frequencies are compared as the log2 odds within the parent with a moderated linear model (limma). The false discovery rate is the expected share of false positives among the results called significant.",
                  "A trend asks which populations change with a number: the slope of a straight line, and any change along a smooth curve.",
                  "Click a row of a table or a point of a plot to open that population on the Populations page.",
                  "Tables and figures are written to the comparison folder of the run." ) ),
         div( class = "ag-main",
              page.card( "Populations",
                         div( class = "ag-form-row",
                              selectInput( ns( "value" ), "Shown as", c( "% of parent" = "parent", "% of all events" = "all", "Events" = "events" ), width = "180px" ) ),
                         table.frame( ns( "populations" ), "ag-clickable" ) ),
              page.card( textOutput( ns( "flag_title" ), inline = TRUE ), dot = "dot-amber", table.frame( ns( "flags" ), "ag-resizable-short" ) ),
              page.card( "Samples", dot = "dot-violet", table.frame( ns( "qc" ), "ag-resizable-short" ) ),
              conditionalPanel( "output.has_controls", ns = ns,
                                page.card( "Cells of the controls above the gates", dot = "dot-amber", table.frame( ns( "controls" ), "ag-resizable-short" ),
                                           hint( control.hint ) ) ),
              conditionalPanel( "output.has_combinations", ns = ns,
                                page.card( "Marker combinations", dot = "dot-green",
                                           div( class = "ag-form-row", selectInput( ns( "combination" ), "Combinations", NULL, width = "320px" ) ),
                                           plotOutput( ns( "combination_figure" ), height = "auto" ),
                                           table.frame( ns( "combination_table" ), "ag-resizable-short" ),
                                           hint( "% of the parent population in each sample. Every cell is in one combination. The colours are the groups of the group column; run the statistics to test the combinations too." ) ) ),
              conditionalPanel( "output.has_discovery", ns = ns,
                                page.card( "Cells without a name (exploratory)", dot = "dot-amber",
                                           hint( "Markers that divide cells without a gated subset into two clear groups. The groups are defined by their markers; they are not cell types. Each group of samples was explored by itself." ),
                                           uiOutput( ns( "discovery_none" ) ),
                                           conditionalPanel( "output.has_splits", ns = ns,
                                                             div( class = "ag-form-row", selectInput( ns( "explored" ), "Population", NULL, width = "320px" ),
                                                                  selectInput( ns( "split_markers" ), "Markers drawn", NULL, multiple = TRUE, width = "420px" ) ),
                                                             plotOutput( ns( "split_figure" ), height = "auto" ),
                                                             hint( "The markers on the whole population, at first those that divide it first; one line per sample. Dashed: the cut, the same in every sample (of a batch)." ),
                                                             plotOutput( ns( "discovery_figure" ), height = "auto" ),
                                                             hint( "% of the population in each group of cells. Read the top panel first: each level below divides the groups above it again, and can cut one cell type into several. Run the statistics to test the groups too." ),
                                                             div( class = "ag-subhead", "Splits" ), table.frame( ns( "splits" ), "ag-resizable-short" ),
                                                             div( class = "ag-subhead", "Groups of cells" ), table.frame( ns( "discovered" ), "ag-resizable-short" ) ) ) ),
              conditionalPanel( "output.has_figures", ns = ns,
                                page.card( "Gate figures", dot = "dot-violet",
                                           div( class = "ag-form-row",
                                                radioButtons( ns( "by" ), "Show", c( "One gate, every sample" = "gate", "One sample, every gate" = "sample" ), inline = TRUE ),
                                                selectInput( ns( "shown" ), NULL, NULL, width = "320px" ) ),
                                           uiOutput( ns( "figures" ) ) ) ),
              conditionalPanel( "output.compared", ns = ns,
                                page.card( textOutput( ns( "statistics_title" ), inline = TRUE ), dot = "dot-green",
                                           uiOutput( ns( "notes" ) ),
                                           radioButtons( ns( "table" ), NULL, c( "Population frequencies" = "frequencies" ), inline = TRUE ),
                                           conditionalPanel( "input.table != 'variance'", ns = ns,
                                                             table.frame( ns( "tests" ), "ag-clickable" ),
                                                             div( class = "ag-form-row",
                                                                  radioButtons( ns( "plot" ), NULL, c( "Volcano plot" = "volcano" ), inline = TRUE ) ),
                                                             hint( "Click a point or a row of the plot to open the population." ),
                                                             plotOutput( ns( "picture" ), height = "auto", click = ns( "picture_click" ),
                                                                         hover = hoverOpts( ns( "picture_hover" ), delay = 80, delayType = "throttle" ) ),
                                                             textOutput( ns( "picture_pointed" ) ) ),
                                           conditionalPanel( "input.table == 'variance'", ns = ns,
                                                             div( class = "ag-form-row",
                                                                  radioButtons( ns( "variance_of" ), NULL, c( "Population frequencies" = "frequencies", "Marker medians" = "markers" ), inline = TRUE ) ),
                                                             table.frame( ns( "variance_table" ), "ag-clickable" ),
                                                             hint( paste( "How much of the variation between samples goes with the groups, the individuals and each covariate (%, each allowing for the others; the rest is unexplained),",
                                                                          "and the false discovery rate of each." ) ) ) ),
                                page.card( "All figures", dot = "dot-violet", tags$details( tags$summary( "Show the figures written to the comparison folder" ),
                                                                                            uiOutput( ns( "comparison_figures" ) ) ) ) ) )
    )
}

# `open.population` is called when a population is clicked.
results.page.server <- function( id, engine, run.dir, open.population = function() NULL ) {
    moduleServer( id, function( input, output, session ) {
        rv <- engine$rv
        resource <- paste0( "ag-run-", gsub( "[^A-Za-z0-9]", "", session$token ) )
        observeEvent( run.dir(), addResourcePath( resource, run.dir() ) )
        session$onSessionEnded( function() if ( resource %in% names( resourcePaths() ) ) removeResourcePath( resource ) )
        state <- run.poller( run.dir )
        images <- function( files ) {
            stamp <- as.integer( file.mtime( file.path( run.dir(), files ) ) )
            div( class = "ag-gallery", Map( function( f, s ) {
                src <- sprintf( "%s/%s?%d", resource, utils::URLencode( f ), s )
                tags$figure( tags$a( href = src, target = "_blank", tags$img( src = src, alt = f, loading = "lazy" ) ) )
            }, files, stamp ) )
        }

        result <- reactive( {
            if ( is.null( run.dir() ) || !identical( state()$overall, "finished" ) ) return( NULL )
            f <- file.path( run.dir(), run.result.file )
            if ( file.exists( f ) ) tryCatch( readRDS( f ), error = function( e ) NULL )
        } )
        gating <- reactive( {
            validate( need( !is.null( result() ), "Open a finished run on the Run page." ) )
            result()$gating
        } )
        chosen <- reactiveVal( NULL )
        choose <- function( key, channel = NULL, measure = "percent" ) {
            if ( length( key ) != 1L || is.na( key ) ) return( invisible( NULL ) )
            chosen( list( key = key, measure = if ( length( channel ) && !is.na( channel ) ) paste0( "marker:", channel ) else measure, at = as.numeric( Sys.time() ) ) )
            open.population()
        }
        output$run <- renderText( if ( is.null( run.dir() ) ) "No run opened" else sprintf( "%s\n%s", run.dir(), state()$overall %||% "" ) )

        # ---- Tables ----
        output$populations <- DT::renderDT( {
            pt <- gating()$population.table
            samples <- unique( pt$sample )
            keys <- unique( pt$key )
            root <- pt[ pt$parent.key == "root", , drop = FALSE ]
            value <- switch( input$value, events = pt$n.events, parent = round( 100 * pt$fraction.of.parent, 2 ),
                             all = round( 100 * pt$n.events / root$n.parent[ match( pt$sample, root$sample ) ], 3 ) )
            wide <- matrix( value[ match( outer( keys, samples, paste, sep = "\r" ), paste( pt$key, pt$sample, sep = "\r" ) ) ],
                            length( keys ), dimnames = list( NULL, samples ) )
            tbl <- data.frame( population = pt$label[ match( keys, pt$key ) ], parent = pt$parent.key[ match( keys, pt$key ) ],
                               wide, check.names = FALSE )
            plain.table( tbl, options = list( dom = "ft", scrollX = TRUE ) )
        } )
        observeEvent( input$populations_cell_clicked, {
            row <- input$populations_cell_clicked$row
            if ( length( row ) ) choose( unique( gating()$population.table$key )[ row ], measure = if ( input$value == "events" ) "events" else "percent" )
        } )
        flags <- reactive( { st <- gating()$status; st[ !is.na( st$flag ), c( "sample", "gate", "source", "flag", "drift", "message" ), drop = FALSE ] } )
        output$flag_title <- renderText( if ( is.null( result() ) ) "Flagged gates" else sprintf( "Flagged gates (%d)", nrow( flags() ) ) )
        output$flags <- DT::renderDT( {
            f <- flags()
            validate( need( nrow( f ) > 0L, "No gate was flagged in any sample." ) )
            f$drift <- round( as.numeric( f$drift ), 3 )
            plain.table( f, options = list( dom = "ft", ordering = TRUE ) )
        } )
        output$qc <- DT::renderDT( {
            gating()
            q <- result()$sample.qc
            percent <- function( x ) round( 100 * x, 1 )
            plain.table( data.frame( sample = q$sample, events = q$n.events, `% removed by time QC` = percent( q$fraction.removed ),
                                     `% viable` = percent( q$fraction.viable ), `% usable` = percent( q$fraction.usable ), flag = q$flag, check.names = FALSE ) )
        } )

        # ---- Controls and marker combinations ----
        # Group of each sample in the figures, and the tests of those groups.
        groups.shown <- function( samples ) {
            tbl <- sample.table()
            group <- as.character( if ( nzchar( input$group %||% "" ) ) tbl[[ input$group ]] else "All samples" )
            groups <- stats::setNames( rep_len( group, nrow( tbl ) ), tbl$sample )[ samples ]
            groups <- groups[ !is.na( groups ) & nzchar( groups ) ]
            validate( need( length( groups ) > 0L, "No sample of this run has a group." ) )
            groups
        }
        stats.shown <- function( kind ) {
            tested <- compared()
            if ( identical( tested$mode, "groups" ) && identical( tested$choices$group.column, input$group ) ) list( frequencies = tested$stats[[ kind ]] )
        }
        output$has_controls <- reactive( NROW( result()$gating$controls ) > 0L )
        output$controls <- DT::renderDT( { req( gating()$controls ); control.table( gating()$controls ) } )
        output$has_combinations <- reactive( NROW( result()$gating$combinations ) > 0L )
        observeEvent( result(), updateSelectInput( session, "combination", choices = unique( result()$gating$combinations$gate ) ) )
        output$combination_figure <- renderPlot( {
            req( gating()$combinations, input$combination %in% gating()$combinations$gate )
            groups <- groups.shown( unique( gating()$combinations$sample ) )
            combination.figure( gating(), groups, sort( unique( groups ) ), input$combination, stats.shown( "combinations" ) )
        }, res = 88, height = function() {
            d <- result()$gating$combinations
            120 + 30 * max( 1L, length( unique( d$population[ d$gate == ( input$combination %||% "" ) ] ) ) )
        } )
        output$combination_table <- DT::renderDT( {
            d <- gating()$combinations
            req( d, input$combination )
            d <- d[ d$gate == input$combination, , drop = FALSE ]
            wide <- tapply( round( 100 * d$fraction.of.parent, 3 ), list( factor( d$population, unique( d$population ) ), factor( d$sample, unique( d$sample ) ) ), sum )
            plain.table( data.frame( combination = rownames( wide ), wide, check.names = FALSE ), options = list( scrollX = TRUE ) )
        } )

        # ---- Cells without a name ----
        found <- reactive( result()$gating$discovery )
        output$has_discovery <- reactive( !is.null( found() ) )
        output$has_splits <- reactive( NROW( found()$splits ) > 0L )
        output$discovery_none <- renderUI( if ( !is.null( found() ) && NROW( found()$splits ) == 0L )
            hint( sprintf( "No marker divides these cells into two clear groups: %s.", paste( found()$starts, collapse = ", " ) ) ) )
        observeEvent( result(), updateSelectInput( session, "explored", choices = unique( found()$splits$start ) ) )
        of.start <- function( d ) { req( NROW( d ), input$explored ); d[ d$start == input$explored, , drop = FALSE ] }
        observeEvent( input$explored, {
            d <- of.start( found()$splits )
            updateSelectInput( session, "split_markers", choices = unique( d$marker ), selected = unique( d$marker[ d$level == 1L ] ) )
        } )
        output$split_figure <- renderPlot( {
            req( nrow( of.start( found()$splits ) ) )
            req( all( input$split_markers %in% of.start( found()$splits )$marker ) )
            discovery.split.figure( gating(), input$explored, input$split_markers, dir = file.path( run.dir(), "statistics" ) )
        }, res = 88, height = function() 90 + 150 * max( 1L, length( unique( stats::na.omit( found()$groups ) ) ) ) )
        output$discovery_figure <- renderPlot( {
            d <- found()$table
            req( d, input$explored %in% d$gate )
            groups <- groups.shown( unique( d$sample ) )
            discovery.figure( gating(), groups, input$explored, sort( unique( groups ) ), stats.shown( "discovered" ) )
        }, res = 88, height = function() {
            d <- found()$populations
            150 + 30 * max( 1L, sum( d$start == ( input$explored %||% "" ) ) )
        } )
        output$splits <- DT::renderDT( {
            d <- of.start( found()$splits )
            plain.table( data.frame( level = d$level, marker = d$marker, `divides` = ifelse( nzchar( d$above ), d$above, d$start ), `found in` = d$group,
                                     samples = sprintf( "%.0f of %.0f", d$samples, d$tested ), `follows marker` = d$follows, check.names = FALSE ) )
        } )
        output$discovered <- DT::renderDT( {
            d <- of.start( found()$populations )
            shares <- found()$table
            shares <- shares[ shares$gate == input$explored, , drop = FALSE ]
            wide <- tapply( round( 100 * shares$fraction.of.parent, 2 ), list( factor( shares$population, unique( shares$population ) ), factor( shares$sample, unique( shares$sample ) ) ), sum )
            plain.table( data.frame( level = d$level, `group of cells` = d$population, `found in` = d$found.in, `check for` = d$flags,
                                     wide[ d$population, , drop = FALSE ], check.names = FALSE ), options = list( scrollX = TRUE ) )
        } )

        # ---- Gate figures ----
        figure.files <- reactive( {
            if ( is.null( result() ) ) return( character( 0 ) )
            list.files( file.path( run.dir(), "figures" ), "\\.png$", recursive = TRUE )
        } )
        output$has_figures <- reactive( length( figure.files() ) > 0L )
        observe( {
            f <- figure.files()
            updateSelectInput( session, "shown", choices = if ( input$by == "gate" ) sort( unique( basename( f ) ) ) else sort( unique( dirname( f ) ) ) )
        } )
        output$figures <- renderUI( {
            f <- figure.files()
            f <- f[ ( if ( input$by == "gate" ) basename( f ) else dirname( f ) ) == ( input$shown %||% "" ) ]
            req( length( f ) > 0L )
            images( file.path( "figures", f ) )
        } )

        # ---- Choices of the statistics ----
        # The experiment table being edited, when it lists the run's samples,
        # else the one the run was started with.
        sample.table <- function() {
            files <- c( rv$ap$experiment.filename, file.path( run.dir(), "run_inputs", "experiment.csv" ) )
            for ( f in files[ file.exists( files ) ] ) {
                tbl <- utils::read.csv( f, stringsAsFactors = FALSE, check.names = FALSE )
                if ( all( unique( gating()$population.table$sample ) %in% tbl$sample ) ) return( tbl )
            }
            stop( "No experiment table lists the samples of this run.", call. = FALSE )
        }
        observeEvent( list( result(), rv$fcs.setup ), {
            if ( is.null( result() ) ) return()
            tbl <- sample.table()
            columns <- setdiff( names( tbl ), c( "filename", "sample", "gate.calculation" ) )
            now <- isolate( input$group ) %||% ""
            if ( !( now %in% columns ) ) now <- c( columns[ tolower( columns ) == "group" ], "" )[ 1L ]
            updateSelectInput( session, "group", choices = c( "(none)" = "", columns ), selected = now )
            number <- vapply( tbl[ columns ], function( v ) {
                v <- suppressWarnings( as.numeric( v[ !is.na( v ) & nzchar( trimws( v ) ) ] ) )
                length( unique( v ) ) > 2L && !anyNA( v )
            }, logical( 1 ) )
            updateSelectInput( session, "variable", choices = c( "(choose)" = "", columns[ number ] ), selected = intersect( isolate( input$variable ), columns ) )
            kinds <- population.kinds( gating()$model$gate.definitions )
            updateSelectInput( session, "anchor", choices = c( "Each population's parent" = "parent", "All events" = "root", stats::setNames( kinds$key, make.unique( kinds$label ) ) ),
                               selected = anchor.population( gating()$model$gate.definitions ) %||% "root" )
            paired <- intersect( isolate( input$pairing ), columns )
            updateSelectInput( session, "pairing", choices = c( "(none)" = "", columns ), selected = if ( length( paired ) ) paired else "" )
            updateSelectInput( session, "covariates", choices = columns, selected = intersect( isolate( input$covariates ), columns ) )
        } )
        observeEvent( list( input$group, result() ), {
            if ( is.null( result() ) || !nzchar( input$group %||% "" ) ) return( updateSelectInput( session, "reference", choices = character( 0 ) ) )
            groups <- as.character( sample.table()[[ input$group ]] )
            groups <- sort( unique( groups[ !is.na( groups ) & nzchar( groups ) ] ) )
            updateSelectInput( session, "reference", choices = groups )
            updateSelectInput( session, "second", choices = groups, selected = groups[ min( 2L, length( groups ) ) ] )
        } )

        given <- function( x ) if ( length( x ) && nzchar( x[ 1L ] ) ) x
        mode <- reactive( input$mode )
        groups <- reactive( list( group.column = input$group, contrast.mode = input$contrast, reference = given( input$reference ),
                                  pairing.column = given( input$pairing ), covariates = input$covariates %||% character( 0 ) ) )
        trend <- reactive( {
            differs <- isTRUE( input$interaction ) && !is.null( given( input$group ) )
            list( variable = input$variable, unit = trimws( input$unit ), group.column = given( input$group ),
                  groups = if ( differs ) c( input$reference, input$second ), interaction = differs, reference = if ( differs ) input$reference,
                  pairing.column = given( input$pairing ), covariates = setdiff( input$covariates, input$variable ), scale = input$scale,
                  shape = given( input$shape ), df = as.integer( input$df ) )
        } )

        # ---- Statistics ----
        compared <- reactiveVal( NULL )
        observeEvent( result(), {
            file <- if ( !is.null( result() ) ) file.path( run.dir(), comparison.result.file )
            compared( if ( !is.null( file ) && file.exists( file ) ) tryCatch( readRDS( file ), error = function( e ) NULL ) )
        }, ignoreNULL = FALSE )
        observeEvent( input$compare, engine$run.step( "Statistics", {
            if ( is.null( result() ) ) stop( "Open a finished run on the Run page.", call. = FALSE )
            along <- input$mode == "trend"
            if ( along && !nzchar( input$variable %||% "" ) ) stop( "Choose the column with the number.", call. = FALSE )
            if ( !along && !nzchar( input$group %||% "" ) ) stop( "Choose the column with the groups.", call. = FALSE )
            if ( along && trend()$interaction && identical( input$reference, input$second ) ) stop( "Choose two different groups.", call. = FALSE )
            out <- file.path( run.dir(), dirname( comparison.result.file ) )
            # Written aside first, so that a test that fails leaves the last results.
            fresh <- tempfile( ".comparison_", run.dir() )
            on.exit( unlink( fresh, recursive = TRUE ), add = TRUE )
            shared <- list( gating(), sample.table(), pval.threshold = input$fdr, run.markers = isTRUE( input$markers ), run.counts = isTRUE( input$counts ),
                            counts.anchor = input$anchor, output.dir = fresh )
            stats <- withProgress( message = "Testing and drawing the figures", value = 0.4, if ( along ) do.call( trend.statistics, c(
                shared, list( min.r2 = input$min_r2, call = input$call, patterns = as.integer( input$patterns ) ), trend() ) ) else do.call( differential.statistics, c(
                shared, list( fc.threshold = input$fc, marker.threshold = input$marker, counts.method = input$counts_method, run.variance = isTRUE( input$variance ) ), groups() ) ) )
            unlink( list.files( out, "\\.(png|csv|rds)$", full.names = TRUE ) )
            dir.create( out, showWarnings = FALSE )
            file.copy( list.files( fresh, full.names = TRUE ), out )
            # The marker combinations and the discovered groups of cells go through the same test.
            more <- list( combinations = gating()$combinations, discovered = gating()$discovery$table )
            for ( kind in names( more )[ vapply( more, NROW, integer( 1 ) ) > 0L ] ) {
                apart <- file.path( fresh, kind )
                own <- utils::modifyList( shared, list( run.markers = FALSE, run.counts = FALSE, output.dir = apart ) )
                own[[ 1L ]]$population.table <- more[[ kind ]]
                tested <- tryCatch( if ( along ) do.call( trend.statistics, c( own, list( min.r2 = input$min_r2, call = input$call ), trend() ) ) else
                    do.call( differential.statistics, c( own, list( fc.threshold = input$fc ), groups() ) ),
                    error = function( e ) { message( sprintf( "%s not tested: %s", c( combinations = "Marker combinations", discovered = "Cells without a name" )[[ kind ]], conditionMessage( e ) ) ); NULL } )
                stats[[ kind ]] <- tested$frequencies
                file.copy( list.files( apart, full.names = TRUE ), file.path( out, paste0( sub( "s$", "", kind ), "_", list.files( apart ) ) ) )
            }
            for ( text in stats$notes ) message( text )
            found <- list( mode = input$mode, stats = stats, choices = if ( along ) trend() else groups(),
                           files = file.path( "comparison", list.files( out, "\\.png$" ) ) )
            save.rds.safely( found, file.path( run.dir(), comparison.result.file ) )
            compared( found )
        } ) )
        output$compared <- reactive( !is.null( compared() ) )
        for ( name in c( "has_figures", "compared", "has_controls", "has_combinations", "has_discovery", "has_splits" ) ) outputOptions( output, name, suspendWhenHidden = FALSE )
        along <- reactive( identical( compared()$mode, "trend" ) )
        output$statistics_title <- renderText( {
            s <- compared()$stats
            if ( along() ) sprintf( "Trend with %s", variable.label( s$settings ) ) else "Comparison of the groups"
        } )
        observeEvent( compared(), {
            s <- compared()$stats
            have <- c( "Population frequencies" = "frequencies", if ( !is.null( s$counts ) ) c( Counts = "counts" ), if ( !is.null( s$markers ) ) c( "Marker medians" = "markers" ),
                       if ( !is.null( s$combinations ) ) c( "Marker combinations" = "combinations" ),
                       if ( !is.null( s$discovered ) ) c( "Cells without a name" = "discovered" ),
                       if ( !is.null( s$variance$frequencies ) ) c( "ANOVA: what explains the variation" = "variance" ) )
            updateRadioButtons( session, "table", choices = have, selected = if ( isTRUE( input$table %in% have ) ) input$table else "frequencies", inline = TRUE )
            plots <- if ( along() ) c( "Volcano plot" = "volcano", "Fitted curves" = "map", "Shape patterns" = "patterns" ) else
                c( "Volcano plot" = "volcano", "Effects of the significant results" = "map" )
            updateRadioButtons( session, "plot", choices = plots, selected = if ( isTRUE( input$plot %in% plots ) ) input$plot else "volcano", inline = TRUE )
        } )
        output$notes <- renderUI( {
            s <- compared()$stats
            head <- if ( along() ) sprintf( "%d samples%s. Shape: %s.", length( s$settings$samples ),
                                            if ( s$settings$interaction ) sprintf( ", difference in the trend: %s vs %s", s$settings$group.levels[ 2L ], s$settings$group.levels[ 1L ] ) else
                                                if ( length( s$settings$group.levels ) > 1L ) sprintf( ", allowing for the groups %s", paste( s$settings$group.levels, collapse = ", " ) ) else "",
                                            c( curve = "smooth curve", line = "straight line", points = "separate time points" )[[ s$settings$shape ]] ) else
                sprintf( "Groups compared: %s.", paste( s$comparisons, collapse = "; " ) )
            tagList( hint( head ), lapply( s$notes, hint ) )
        } )
        test <- reactive( { req( compared(), input$table != "variance" ); compared()$stats[[ input$table ]] } )
        # The rows of the table shown, smallest p-value first.
        tests <- reactive( {
            x <- if ( along() ) test()$table else test()
            req( x )
            x[ order( x$P.Value ), , drop = FALSE ]
        } )
        key.of <- function( row ) if ( "population" %in% names( row ) ) row$population else row$feature
        open.row <- function( row ) if ( nrow( row ) == 1L && !( input$table %in% c( "combinations", "discovered" ) ) )
            choose( key.of( row ), if ( input$table == "markers" ) row$channel, if ( input$table == "counts" ) "events" else "percent" )
        output$tests <- DT::renderDT( {
            x <- tests()
            keep <- intersect( if ( along() ) c( "label", "channel", "direction", "pattern", "slope", "slope.adj.P.Val", "P.Value", "adj.P.Val", "R2", "significant" ) else
                c( "comparison", "label", "channel", "logFC", "SE", "P.Value", "adj.P.Val.global", "stagewise.adj.P.Val", "significant" ), names( x ) )
            x <- x[ , keep, drop = FALSE ]
            for ( col in names( x )[ vapply( x, is.numeric, logical( 1 ) ) ] ) x[[ col ]] <- signif( x[[ col ]], 3 )
            names <- c( label = "population", logFC = "log2 ratio", P.Value = if ( along() ) "p (curve)" else "p", adj.P.Val = "FDR (curve)", adj.P.Val.global = "FDR",
                        stagewise.adj.P.Val = "FDR by population first", slope.adj.P.Val = "FDR (slope)", R2 = "R-squared", channel = "marker" )
            if ( input$table == "markers" ) names[[ "logFC" ]] <- "difference"
            hit <- names( x ) %in% names( names )
            names( x )[ hit ] <- names[ names( x )[ hit ] ]
            plain.table( x, options = list( dom = "ft", ordering = TRUE ) )
        } )
        observeEvent( input$tests_cell_clicked, {
            row <- input$tests_cell_clicked$row
            if ( length( row ) ) open.row( tests()[ row, , drop = FALSE ] )
        } )

        # ---- Plots ----
        picture <- reactive( {
            req( test(), input$plot )
            words <- list( frequencies = c( "Difference (log2 odds ratio)", "log2 odds\nratio" ), counts = c( "Difference (log2 ratio)", "log2\nratio" ),
                           combinations = c( "Difference (log2 odds ratio)", "log2 odds\nratio" ), discovered = c( "Difference (log2 odds ratio)", "log2 odds\nratio" ),
                           markers = c( "Difference in median (display scale)", "Difference" ) )[[ input$table ]]
            if ( along() ) switch( input$plot, map = trajectory.figure( test() ), patterns = pattern.figure( test() ), trend.volcano.figure( test() ) ) else
                switch( input$plot, map = effect.map( test(), words[ 2L ] ), volcano.figure( test(), words[ 1L ] ) )
        } )
        rows.of.map <- reactive( if ( identical( input$plot, "map" ) && !is.null( picture() ) ) attr( picture(), "features" ) )
        output$picture <- renderPlot( {
            validate( need( !is.null( picture() ), if ( identical( input$plot, "volcano" ) ) "Nothing was tested." else "Nothing is significant." ) )
            picture()
        }, res = 88, height = function() {
            n <- length( tryCatch( rows.of.map(), error = function( e ) NULL ) )
            if ( n ) return( max( 194, 150 + 19 * n ) )
            panels <- if ( along() ) 1L else length( compared()$stats$comparisons )
            430 * max( 1, ceiling( panels / 3 ) )
        } )
        # The result under the pointer.
        pointed <- function( at ) {
            none <- tests()[ 0L, , drop = FALSE ]
            if ( is.null( at ) || is.null( picture() ) ) return( none )
            if ( identical( input$plot, "volcano" ) )
                return( nearPoints( picture()$data, at, xvar = if ( along() ) "slope" else "logFC", yvar = "neglog10p", threshold = 10, maxpoints = 1 ) )
            if ( !identical( input$plot, "map" ) ) return( none )
            shown <- rows.of.map()
            i <- round( at$y )
            if ( along() && length( at$panelvar1 ) ) {
                inside <- shown[ tests()$pattern[ match( shown, tests()$feature ) ] %in% at$panelvar1 ]
                shown <- inside
            }
            if ( i < 1L || i > length( shown ) ) return( none )
            tests()[ match( shown[ i ], tests()$feature ), , drop = FALSE ]
        }
        observeEvent( input$picture_click, open.row( pointed( input$picture_click ) ) )
        output$picture_pointed <- renderText( {
            row <- pointed( input$picture_hover )
            if ( nrow( row ) ) result.labels( row ) else " "
        } )
        varied <- reactive( {
            v <- compared()$stats$variance[[ input$variance_of ]]
            validate( need( !is.null( v ), "The marker medians were not tested." ) )
            variance.wide( v )
        } )
        output$variance_table <- DT::renderDT( {
            v <- varied()[ , -1L, drop = FALSE ]
            for ( col in names( v )[ vapply( v, is.numeric, logical( 1 ) ) ] ) v[[ col ]] <- if ( endsWith( col, "%" ) ) round( v[[ col ]], 1 ) else signif( v[[ col ]], 2 )
            names( v )[ names( v ) == "label" ] <- "population"
            plain.table( v, options = list( dom = "ft", ordering = TRUE, scrollX = TRUE ) )
        } )
        observeEvent( input$variance_table_cell_clicked, {
            row <- input$variance_table_cell_clicked$row
            if ( length( row ) == 0L ) return()
            feature <- varied()$feature[ row ]
            m <- compared()$stats$markers
            if ( input$variance_of == "markers" ) choose( m$population[ match( feature, m$feature ) ], m$channel[ match( feature, m$feature ) ] ) else choose( feature )
        } )
        output$comparison_figures <- renderUI( { req( compared() ); images( compared()$files ) } )

        list( result = result, sample.table = sample.table, groups = groups, mode = mode, trend = trend, compared = compared, chosen = chosen )
    } )
}
