# enrichment_page.R
#
# Enrichment page: which immune states differ between the groups compared on
# the Results page, or change with its number.  The library of the chosen
# species is matched to the populations of the run, which the user can check
# and correct, and the states are tested (immune.state.enrichment(),
# trend.enrichment()).  For groups, the coherence of each state and the
# network of states can follow (state.coherence()).

enrichment.result.file <- file.path( "enrichment", "enrichment.rds" )
coherence.result.file <- file.path( "enrichment", "coherence.rds" )

enrichment.page.ui <- function( id, saved = NULL, species = NULL ) {
    ns <- NS( id )
    div( class = "ag-outer",
         div( class = "ag-sidebar",
              section.label( "Run" ),
              div( class = "dir-display", textOutput( ns( "run" ) ) ),
              section.label( "Library" ),
              species.field( ns, species, "Species of the samples" ),
              path.field( ns, "library", "Your own library (CSV, optional)", saved$library, types = "csv" ),
              section.label( "Compared" ),
              textOutput( ns( "groups" ) ),
              tags$details( class = "ag-advanced",
                            tags$summary( "Features and permutations" ),
                            selectInput( ns( "anchor" ), "Abundance as a share of", NULL, width = "100%" ),
                            checkboxGroupInput( ns( "types" ), "Features",
                                                c( "Share of a population positive for a marker" = "positivity", "Population, share of its parent" = "subset",
                                                   "Population, share of the one above" = "abundance", "Marker medians" = "marker" ),
                                                selected = enrichment.feature.types ),
                            radioButtons( ns( "readout" ), "A marker of the library is read as",
                                          c( "Share positive, else median" = "positivity", "Median, else share positive" = "median" ) ),
                            radioButtons( ns( "statistic" ), "Features are ranked by",
                                          c( "Signed -log10 p-value" = "signed.log10p", "Moderated t" = "moderated.t" ) ),
                            numericInput( ns( "permutations" ), "Permutations", enrichment.defaults$permutations, min = 100, max = 20000, step = 500 ),
                            numericInput( ns( "set_size" ), "Fewest features of a state", enrichment.defaults$min.set.size, min = 3, max = 100, step = 1 ),
                            numericInput( ns( "seed" ), "Random seed", 42, min = 0, step = 1 ) ),
              actionButton( ns( "match" ), "Check the matching", class = "btn-tool", width = "100%" ),
              actionButton( ns( "start" ), "Run the enrichment", class = "btn-ag-save" ),
              page.instructions(
                  "An immune state is a list of cell types and markers that move together, such as PD-1, TIGIT and LAG3 up on exhausted CD8 T cells. The enrichment asks whether they shift together between two groups.",
                  "The groups or the number, the pairing and the covariates are those chosen on the Results page. A comparison needs 30 samples in its two groups and 10 in each; a trend needs 30 samples.",
                  "Coherence asks whether the features of a state move together from donor to donor within a group, and needs 20 samples in each group.",
                  "Check the matching first and correct any population taken for the wrong cell type.",
                  "The library that comes with the app is a draft shared with Honeychrome: its rows cite their sources but have not been reviewed." ) ),
         div( class = "ag-main",
              conditionalPanel( "output.tested", ns = ns,
                                page.card( "Immune states", dot = "dot-green",
                                           uiOutput( ns( "notes" ) ),
                                           selectInput( ns( "comparison" ), "Comparison", NULL, width = "320px" ),
                                           table.frame( ns( "states" ) ),
                                           hint( paste( "NES: normalised enrichment score, positive when the state is gained in the first group named and negative when it is lost.",
                                                        "FDR: expected share of false positives among the states called at that level.",
                                                        "Changed: FDR of whether the state's features changed at all. More than others: FDR of whether they changed more than the other features.",
                                                        "Leading edge: the features that carry the score." ) ),
                                           conditionalPanel( "output.along", ns = ns, hint( paste( "Any direction: FDR of whether the state changes along the number at all, also when it rises and falls again.",
                                                                                                   "Gained means more of the state at higher values." ) ) ) ),
                                div( class = "ag-columns",
                                     div( class = "ag-wide", page.card( "All comparisons", dot = "dot-violet", plotOutput( ns( "dots" ), height = "auto" ) ) ),
                                     div( class = "ag-wide", page.card( textOutput( ns( "state_title" ), inline = TRUE ), dot = "dot-violet",
                                                                        plotOutput( ns( "sum" ), height = "380px" ),
                                                                        plotOutput( ns( "members" ), height = "auto" ) ) ) ) ),
              conditionalPanel( "output.has_patterns", ns = ns,
                                page.card( "Immune states among the shape patterns", dot = "dot-violet", table.frame( ns( "patterns" ), "ag-resizable-short" ),
                                           hint( "Populations of a state found among those whose trend has the same shape, more often than expected by chance (fold: how many times more)." ) ) ),
              conditionalPanel( "output.can_cohere", ns = ns,
                                page.card( "Coherence of the states and their network", dot = "dot-green",
                                           div( class = "ag-form-row",
                                                checkboxInput( ns( "background" ), "Allow for the background of each marker", TRUE ),
                                                numericInput( ns( "reliability" ), "Smallest reliability of a feature", coherence.defaults$min.reliability, min = 0, max = 0.9, step = 0.1, width = "210px" ),
                                                numericInput( ns( "relabellings" ), "Relabellings", coherence.defaults$relabellings, min = 100, max = coherence.defaults$max.relabellings, step = 500, width = "130px" ),
                                                selectInput( ns( "also" ), "Also take out a number, e.g. age", c( "(none)" = "" ), width = "230px" ) ),
                                           actionButton( ns( "cohere" ), "Test the coherence", class = "btn-ag-primary btn-inline" ),
                                           conditionalPanel( "output.cohered", ns = ns,
                                                             uiOutput( ns( "coherence_notes" ) ),
                                                             selectInput( ns( "coherence_comparison" ), "Comparison", NULL, width = "320px" ),
                                                             plotOutput( ns( "coherence" ), height = "auto" ),
                                                             table.frame( ns( "coherence_table" ), "ag-resizable-short" ),
                                                             hint( paste( "Only the shares of populations are used, not marker medians, so a state needs gates for its markers (at least three pairs of features).",
                                                                          "Coherence is 1 when all features of a state rise and fall together across donors in the expected directions, and 0 when they are unrelated; bars are 95% intervals.",
                                                                          "A star or a small FDR says that the coherence differs between the two groups." ) ),
                                                             plotOutput( ns( "network" ), height = "680px" ),
                                                             hint( "Each point is a state, larger when more coherent. A faint line joins two states whose scores go together across the donors of that group (FDR below 0.05); a solid one marks a relation that differs between the groups." ),
                                                             div( class = "ag-form-row", selectInput( ns( "one" ), "State", NULL, width = "260px" ), selectInput( ns( "two" ), "against", NULL, width = "260px" ) ),
                                                             plotOutput( ns( "pair" ), height = "380px" ),
                                                             table.frame( ns( "edges" ), "ag-resizable-short" ) ) ) ),
              page.card( textOutput( ns( "cells_title" ), inline = TRUE ), table.frame( ns( "cells" ) ),
                         hint( "Populations are recognised by their name and by the populations they are gated from. A state's cell type uses its own population only, not those below it." ) ),
              page.card( textOutput( ns( "rows_title" ), inline = TRUE ),
                         checkboxInput( ns( "only_open" ), "Show only the rows without a match", FALSE ),
                         table.frame( ns( "rows" ) ) ) )
    )
}

# `results`: what the Results page returns: the result of the run, the
# table of its samples and the groups chosen to compare.
# Returns the results shown: tested (enrichment) and cohered (coherence).
enrichment.page.server <- function( id, engine, run.dir, results, saved = NULL, kept = NULL ) {
    moduleServer( id, function( input, output, session ) {
        rv <- engine$rv
        path.server( input, session, "library", types = "csv" )
        gating <- reactive( results$result()$gating )
        output$run <- renderText( if ( is.null( run.dir() ) ) "No run opened" else if ( is.null( gating() ) ) "The run opened has not finished" else run.dir() )

        # The species recorded in the run's model, else the one chosen here or on
        # the Setup page.
        recorded <- function() gating()$model$metadata$species
        observeEvent( list( gating(), rv$species ), updateRadioButtons( session, "species", selected = recorded() %||% rv$species ) )
        observeEvent( input$species, if ( is.null( recorded() ) ) rv$species <- input$species, ignoreInit = TRUE )

        library.file <- debounce( reactive( path.of( input$library ) ), 600 )
        library <- reactive( {
            file <- library.file()
            if ( is.null( file ) ) return( enrichment.library( input$species ) )
            if ( !file.exists( file ) || dir.exists( file ) ) return( NULL )
            lib <- NULL
            engine$run.step( "Immune state library", lib <- enrichment.library( input$species, file ) )
            lib
        } )

        # ---- Groups ----
        along <- reactive( identical( results$mode(), "trend" ) )
        # The samples with a value of the number, or why the trend cannot be tested.
        trend.ready <- reactive( {
            t <- results$trend()
            if ( is.null( gating() ) || !nzchar( t$variable %||% "" ) ) return( "Choose the number on the Results page." )
            tryCatch( {
                from <- trend.samples( gating(), results$sample.table(), t$variable, t$group.column, t$groups, t$pairing.column, t$covariates )
                n <- sum( is.finite( from$time ) )
                if ( n < enrichment.defaults$min.samples ) sprintf( "%d samples have a value of %s; the enrichment needs %d.", n, t$variable, enrichment.defaults$min.samples ) else n
            }, error = conditionMessage )
        } )
        design <- reactive( {
            g <- results$groups()
            if ( along() || is.null( gating() ) || !nzchar( g$group.column %||% "" ) ) return( NULL )
            tryCatch( do.call( comparison.design, c( list( gating(), results$sample.table() ), g ) ), error = conditionMessage )
        } )
        plans <- reactive( if ( is.list( design() ) )
            enrichment.plans( design(), enrichment.defaults$min.samples, enrichment.defaults$min.group.samples, enrichment.defaults$min.relabellings ) )
        output$groups <- renderText( {
            if ( along() ) {
                t <- results$trend()
                n <- trend.ready()
                return( if ( is.character( n ) ) n else paste( c( sprintf( "Trend with %s, %d samples.", t$variable, n ),
                    if ( t$interaction ) sprintf( "Difference in the trend between %s.", paste( t$groups, collapse = " and " ) ) else if ( length( t$group.column ) ) sprintf( "Allowing for %s.", t$group.column ),
                    if ( length( t$covariates ) ) sprintf( "Adjusted for %s.", paste( t$covariates, collapse = ", " ) ) ), collapse = " " ) )
            }
            d <- design()
            if ( is.null( d ) ) return( "Choose the group column on the Results page." )
            if ( is.character( d ) ) return( d )
            sizes <- table( factor( d$group, levels = d$group.levels ) )
            blocked <- plans()$blocked
            g <- results$groups()
            paste( c( sprintf( "%s: %s samples.", g$group.column, paste( names( sizes ), sizes, collapse = ", " ) ),
                      if ( length( g$pairing.column ) ) sprintf( "Paired by %s.", g$pairing.column ),
                      if ( length( g$covariates ) ) sprintf( "Adjusted for %s.", paste( g$covariates, collapse = ", " ) ),
                      if ( length( blocked ) ) sprintf( "Not tested: %s (%s).", names( blocked ), blocked ) ), collapse = " " )
        } )
        observe( shinyjs::toggleState( "start", condition = !is.null( library() ) && ( if ( along() ) is.numeric( trend.ready() ) else length( plans()$plans ) > 0L ) ) )
        observe( shinyjs::toggleState( "match", condition = !is.null( gating() ) && !is.null( library() ) ) )

        # ---- Matching ----
        chosen <- reactiveVal( unlist( saved$cell.types ) )
        kinds <- reactive( { req( gating() ); population.kinds( gating()$model$gate.definitions ) } )
        cells <- reactive( map.cell.types( kinds(), chosen()[ names( chosen() ) %in% kinds()$key ] ) )
        observeEvent( kinds(), {
            defs <- gating()$model$gate.definitions
            keys <- kinds()$key[ kinds()$kind == "phenotype" ]
            updateSelectInput( session, "anchor", choices = c( "All events" = "root", stats::setNames( keys, make.unique( kinds()[ keys, "label" ] ) ) ),
                               selected = abundance.anchor( defs, kinds(), isolate( cells() ) ) )
        } )
        output$cells_title <- renderText( if ( is.null( gating() ) ) "Cell types of the populations" else
            sprintf( "Cell types of the populations (%d of %d recognised)", sum( !is.na( cells()$cell_type ) ), nrow( cells() ) ) )
        shown <- reactiveVal( 0L )
        observeEvent( kinds(), shown( shown() + 1L ) )
        output$cells <- DT::renderDT( {
            validate( need( !is.null( gating() ), "Open a finished run on the Run page." ) )
            shown()
            tbl <- isolate( cells() )
            esc <- htmltools::htmlEscape
            types <- enrichment.cell.types()$cell_type
            options <- sprintf( "<option value=\"%s\">%s</option>", esc( types, TRUE ), esc( types ) )
            choose <- vapply( seq_len( nrow( tbl ) ), function( i ) {
                now <- match( tbl$cell_type[ i ], types )
                if ( !is.na( now ) ) options[ now ] <- sub( "<option", "<option selected", options[ now ], fixed = TRUE )
                sprintf( "<select onchange=\"Shiny.setInputValue('%s', {row: %d, value: this.value}, {priority: 'event'})\"><option value=\"\">(none)</option>%s</select>",
                         session$ns( "cell" ), i, paste( options, collapse = "" ) )
            }, "" )
            from <- kinds()[ kinds()[ tbl$key, "parent" ], "label" ]
            plain.table( data.frame( population = sprintf( "<span style=\"padding-left: %.1fem\">%s</span>", kinds()[ tbl$key, "depth" ] * 0.8, esc( tbl$label ) ),
                                     `gated from` = esc( ifelse( is.na( from ), "all events", from ) ), `cell type` = choose,
                                     found = chip( c( chosen = "chosen by you", name = "by name", `name with parent` = "by name",
                                                      `other lineage` = "name of another lineage", none = "not recognised" )[ tbl$method ],
                                                   c( chosen = "good", name = "good", `name with parent` = "good", `other lineage` = "check", none = "plain" )[ tbl$method ] ),
                                     check.names = FALSE, stringsAsFactors = FALSE ), escape = FALSE, options = list( dom = "ft" ) )
        }, server = FALSE )
        observeEvent( input$cell, {
            now <- chosen()
            now[ cells()$key[ as.integer( input$cell$row ) ] ] <- input$cell$value
            chosen( now )
        } )

        settings <- function() {
            if ( length( input$types ) == 0L ) stop( "Choose at least one kind of feature.", call. = FALSE )
            list( library = library(), anchor = input$anchor, cell.types = chosen()[ names( chosen() ) %in% kinds()$key ], feature.types = input$types,
                  marker.readout = input$readout, min.set.size = as.integer( input$set_size ) )
        }
        matching <- reactiveVal( NULL )
        observeEvent( list( gating(), library(), chosen(), input$anchor, input$types, input$readout, input$set_size ), matching( NULL ), ignoreNULL = FALSE )
        observeEvent( input$match, engine$run.step( "Matching the immune states", withProgress( message = "Matching the library", value = 0.5, {
            m <- do.call( match.immune.states, c( list( gating() ), settings() ) )
            for ( text in m$notes ) message( text )
            matching( m )
        } ) ) )
        output$rows_title <- renderText( {
            m <- matching()
            if ( is.null( m ) ) return( if ( is.null( library() ) ) "Immune state library" else
                sprintf( "Immune state library (%d states)", length( unique( library()$immune_state ) ) ) )
            sprintf( "Immune state library (%d of %d rows matched, %d of %d states can be tested)", sum( m$matches$status == "matched" ),
                     nrow( m$matches ), sum( vapply( m$sets, `[[`, NA, "testable" ) ), length( m$sets ) )
        } )
        output$rows <- DT::renderDT( {
            validate( need( !is.null( library() ), "Choose a library file, or leave the field empty for the library of the app." ) )
            m <- matching()
            tbl <- if ( is.null( m ) ) library() else m$matches
            if ( !is.null( m ) && isTRUE( input$only_open ) ) tbl <- tbl[ tbl$status != "matched", , drop = FALSE ]
            esc <- htmltools::htmlEscape
            out <- data.frame( `immune state` = esc( tbl$immune_state ), `cell type` = esc( tbl$cell_type ),
                               feature = ifelse( tbl$feature_kind == "Abund", "abundance", esc( tbl$marker ) ), direction = tolower( tbl$direction ),
                               check.names = FALSE, stringsAsFactors = FALSE )
            if ( !is.null( m ) ) {
                out$match <- chip( tbl$status, c( matched = "good", `no feature` = "check", `no population` = "plain" )[ tbl$status ] )
                out$`read from` <- esc( ifelse( nzchar( tbl$feature ), m$features[ match( tbl$feature, m$features$feature ), "label" ], "" ) )
            }
            out$source <- esc( tbl$citation )
            plain.table( out, escape = FALSE, options = list( dom = "ft" ) )
        } )

        # ---- Test ----
        tested <- reactiveVal( NULL )
        observeEvent( list( run.dir(), gating() ), {
            file <- if ( !is.null( gating() ) ) file.path( run.dir(), enrichment.result.file )
            tested( if ( !is.null( file ) && file.exists( file ) ) tryCatch( readRDS( file ), error = function( e ) NULL ) )
        }, ignoreNULL = FALSE )
        observeEvent( input$start, engine$run.step( "Enrichment", {
            out <- file.path( run.dir(), dirname( enrichment.result.file ) )
            unlink( list.files( out, "\\.(png|csv|rds)$", full.names = TRUE ) )
            shared <- c( list( gating(), results$sample.table(), species = input$species, statistic = input$statistic,
                               permutations = as.integer( input$permutations ), seed = as.integer( input$seed ), output.dir = out,
                               progress = function( fraction, text ) setProgress( fraction, detail = text ) ), settings() )
            result <- withProgress( message = "Enrichment", value = 0, if ( along() ) {
                last <- results$compared()
                shapes <- if ( identical( last$mode, "trend" ) && identical( last$choices$variable, results$trend()$variable ) ) last$stats$frequencies$table
                do.call( trend.enrichment, c( shared, results$trend(), list( patterns = if ( any( nzchar( shapes$pattern ) ) ) stats::setNames( shapes$pattern, shapes$feature ) ) ) )
            } else do.call( immune.state.enrichment, c( shared, results$groups() ) ) )
            save.rds.safely( result, file.path( run.dir(), enrichment.result.file ) )
            matching( result$matching )
            tested( result )
            cohered( NULL )
            message( sprintf( "Tables and figures written to %s.", out ) )
        } ) )
        output$tested <- reactive( !is.null( tested() ) )
        trended <- reactive( identical( tested()$settings$kind, "trend" ) )
        output$along <- reactive( trended() )
        output$has_patterns <- reactive( !is.null( tested()$pattern.states ) )
        output$can_cohere <- reactive( !is.null( tested() ) && !trended() )
        for ( name in c( "along", "has_patterns", "can_cohere" ) ) outputOptions( output, name, suspendWhenHidden = FALSE )
        outputOptions( output, "tested", suspendWhenHidden = FALSE )
        observeEvent( tested(), updateSelectInput( session, "comparison", choices = tested()$comparisons ) )
        output$notes <- renderUI( {
            s <- tested()$settings
            tagList( hint( sprintf( "%s library, %d permutations, %d samples; abundances are shares of %s.", unname( species.choices[ s$species ] ),
                                    s$permutations, length( tested()$samples ),
                                    if ( s$anchor == "root" ) "all events" else tested()$matching$cell.types[ s$anchor, "label" ] ) ),
                     lapply( tested()$notes, hint ) )
        } )
        states <- reactive( {
            req( tested(), input$comparison %in% tested()$comparisons )
            s <- tested()$states
            s[ s$comparison == input$comparison, , drop = FALSE ]
        } )
        output$states <- DT::renderDT( {
            s <- states()
            esc <- htmltools::htmlEscape
            number <- function( x ) vapply( x, function( v ) if ( is.na( v ) ) "" else format( signif( v, 2 ) ), "" )
            called <- s$adj.P.Val < 0.05
            tbl <- data.frame( `immune state` = esc( s$immune_state ),
                               direction = chip( ifelse( is.na( s$direction ), "", s$direction ), ifelse( called %in% TRUE, "good", "plain" ) ),
                               NES = number( s$NES ), p = number( s$P.Value ), FDR = number( s$adj.P.Val ), check.names = FALSE, stringsAsFactors = FALSE )
            if ( trended() ) tbl$`any direction` <- number( s$any.adj.P.Val )
            tbl <- data.frame( tbl, changed = number( s$self.adj.P.Val ), `more than others` = number( s$camera.adj.P.Val ),
                               features = sprintf( "%d of %d", s$n.tested, as.integer( s$n.library ) ),
                               `leading edge` = esc( ifelse( is.na( s$leading.edge ), "", s$leading.edge ) ), note = esc( s$note ),
                               check.names = FALSE, stringsAsFactors = FALSE )
            plain.table( tbl, escape = FALSE, selection = list( mode = "single", selected = 1L ), options = list( dom = "ft" ) )
        }, server = FALSE )
        state <- reactive( {
            i <- input$states_rows_selected
            s <- states()
            req( length( i ) == 1L, i <= nrow( s ) )
            validate( need( is.finite( s$ES[ i ] ), "This state could not be tested." ) )
            s$immune_state[ i ]
        } )
        output$state_title <- renderText( tryCatch( state(), error = function( e ) "Immune state" ) )
        output$dots <- renderPlot( { req( tested() ); print( enrichment.dot.plot( tested() ) ) }, res = 80, height = function()
            max( 330, 140 + 24 * length( unique( tested()$states$immune_state[ is.finite( tested()$states$NES ) ] ) ) ) )
        output$sum <- renderPlot( running.sum.figure( tested(), state(), input$comparison ), res = 80 )
        output$members <- renderPlot( print( state.members.figure( tested(), state(), input$comparison ) ), res = 80, height = function()
            tryCatch( 110 + 24 * sum( tested()$members$immune_state == state() & tested()$members$comparison == input$comparison ), error = function( e ) 200 ) )

        output$patterns <- DT::renderDT( {
            p <- tested()$pattern.states
            req( p )
            plain.table( data.frame( pattern = p$pattern, `immune state` = p$immune_state, shared = sprintf( "%d of %d", p$overlap, p$n.state ), fold = round( p$fold, 2 ),
                                     p = signif( p$P.Value, 2 ), FDR = signif( p$adj.P.Val, 2 ), populations = p$populations, check.names = FALSE ), options = list( dom = "ft" ) )
        } )

        # ---- Coherence ----
        cohered <- reactiveVal( NULL )
        observeEvent( list( run.dir(), gating() ), {
            file <- if ( !is.null( gating() ) ) file.path( run.dir(), coherence.result.file )
            cohered( if ( !is.null( file ) && file.exists( file ) ) tryCatch( readRDS( file ), error = function( e ) NULL ) )
        }, ignoreNULL = FALSE )
        observeEvent( tested(), {
            tbl <- results$sample.table()
            number <- vapply( tbl, function( v ) { v <- suppressWarnings( as.numeric( v[ !is.na( v ) ] ) ); length( unique( v ) ) > 2L && !anyNA( v ) }, logical( 1 ) )
            updateSelectInput( session, "also", choices = c( "(none)" = "", setdiff( names( tbl )[ number ], c( "filename", "sample", "gate.calculation" ) ) ) )
        } )
        observeEvent( input$cohere, engine$run.step( "Coherence", {
            if ( along() || !is.list( design() ) ) stop( "Choose the groups on the Results page.", call. = FALSE )
            result <- withProgress( message = "Coherence", value = 0, do.call( state.coherence, c(
                list( gating(), results$sample.table(), tested(), background = isTRUE( input$background ), min.reliability = input$reliability,
                      relabellings = as.integer( input$relabellings ), variable = if ( nzchar( input$also ) ) input$also, seed = as.integer( input$seed ),
                      output.dir = file.path( run.dir(), dirname( coherence.result.file ) ),
                      progress = function( fraction, text ) setProgress( fraction, detail = text ) ), results$groups() ) ) )
            save.rds.safely( result, file.path( run.dir(), coherence.result.file ) )
            cohered( result )
        } ) )
        output$cohered <- reactive( !is.null( cohered() ) )
        outputOptions( output, "cohered", suspendWhenHidden = FALSE )
        observeEvent( cohered(), {
            updateSelectInput( session, "coherence_comparison", choices = cohered()$comparisons )
            used <- cohered()$coherence$n.used > 0L
            states <- unique( cohered()$coherence$immune_state[ used ] )
            updateSelectInput( session, "one", choices = states )
            updateSelectInput( session, "two", choices = states, selected = states[ min( 2L, length( states ) ) ] )
        } )
        output$coherence_notes <- renderUI( lapply( cohered()$notes, hint ) )
        compared <- reactive( { req( cohered(), input$coherence_comparison %in% cohered()$comparisons ); input$coherence_comparison } )
        output$coherence <- renderPlot( {
            fig <- coherence.figure( cohered(), compared() )
            validate( need( !is.null( fig ), "No state had enough reliable features." ) )
            fig
        }, res = 88, height = function() tryCatch( {
            d <- cohered()$coherence
            130 + 30 * sum( d$comparison == compared() & is.finite( d$coherence.group ) & is.finite( d$coherence.baseline ) )
        }, error = function( e ) 200 ) )
        output$coherence_table <- DT::renderDT( {
            d <- cohered()$coherence
            d <- d[ d$comparison == compared(), ]
            range <- function( v, low, high ) ifelse( is.finite( v ), sprintf( "%.2f (%.2f to %.2f)", v, low, high ), "" )
            tbl <- data.frame( state = d$immune_state, range( d$coherence.group, d$low.group, d$high.group ),
                               range( d$coherence.baseline, d$low.baseline, d$high.baseline ), difference = round( d$difference, 2 ), p = signif( d$P.Value, 2 ),
                               FDR = signif( d$adj.P.Val, 2 ), features = sprintf( "%d of %d", d$n.used, d$n.features ), stringsAsFactors = FALSE )
            names( tbl )[ 2:3 ] <- c( d$group[ 1L ], d$baseline[ 1L ] )
            plain.table( tbl )
        } )
        output$network <- renderPlot( {
            fig <- state.network.figure( cohered(), compared() )
            validate( need( !is.null( fig ), "Fewer than two states have reliable features." ) )
            fig
        }, res = 88 )
        output$pair <- renderPlot( {
            fig <- state.pair.figure( cohered(), compared(), input$one, input$two )
            validate( need( !is.null( fig ), "Choose two states that have features of their own." ) )
            fig
        }, res = 88 )
        output$edges <- DT::renderDT( {
            e <- cohered()$edges
            e <- e[ e$comparison == compared(), ]
            e <- e[ order( e$P.Value ), ]
            row <- cohered()$coherence[ cohered()$coherence$comparison == compared(), ][ 1L, ]
            tbl <- data.frame( state = e$state.1, with = e$state.2, round( e$r.group, 2 ), round( e$r.baseline, 2 ), p = signif( e$P.Value, 2 ), FDR = signif( e$adj.P.Val, 2 ) )
            names( tbl )[ 3:4 ] <- paste( "correlation in", c( row$group, row$baseline ) )
            plain.table( tbl, options = list( dom = "ft" ) )
        } )

        observe( kept$enrichment <- list( library = input$library, cell.types = as.list( chosen() ) ) )
        list( tested = tested, cohered = cohered )
    } )
}
