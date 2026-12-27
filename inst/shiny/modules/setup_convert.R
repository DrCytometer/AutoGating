# setup_convert.R
#
# Convert: the gates of a FlowJo workspace.  The parameters its gates use are
# matched to the panel, then the gates are imported as drawn and a calculated
# gate is proposed for each.  The names alone can be taken instead: they
# become a gating plan on the Auto page.

setup.convert.ui <- function( id, saved = NULL, species = NULL ) {
    ns <- NS( id )
    page.card( "FlowJo workspace",
        div( class = "ag-columns",
             div( class = "ag-side ag-side-narrow", style = "position: static",
                  path.field( ns, "file", "Workspace (.wsp or .wspt)", saved$file, types = c( "wsp", "wspt" ) ),
                  selectInput( ns( "source" ), "Group or sample with the gates", NULL, width = "100%" ),
                  radioButtons( ns( "use" ), "Take from it",
                                c( "The gates" = "gates", "The names and their hierarchy, as a plan" = "hierarchy",
                                   "The names, in the database's hierarchy, as a plan" = "names" ) ),
                  species.field( ns, species, "Species of the samples" ),
                  conditionalPanel( "input.use == 'gates'", ns = ns,
                      checkboxInput( ns( "scales" ), "Use the workspace's display scales for the events", TRUE ),
                      checkboxInput( ns( "merge" ), "Combine sibling gates drawn on the same parameters", TRUE ),
                      checkboxInput( ns( "propose" ), "Propose calculated gates after the import", TRUE ),
                      div( class = "tbl-toolbar",
                           actionButton( ns( "add" ), "Add to the gates", class = "btn-tool" ),
                           actionButton( ns( "replace" ), "Replace the gates", class = "btn-ag-primary btn-inline" ) ) ),
                  conditionalPanel( "input.use != 'gates'", ns = ns,
                      actionButton( ns( "plan" ), "Make the plan", class = "btn-ag-primary btn-inline" ) ) ),
             div( class = "ag-wide",
                  conditionalPanel( "input.use == 'gates'", ns = ns,
                      match.table.ui( ns ),
                      div( id = ns( "state_panel" ), class = "ag-check-output", style = "margin-top: 12px", textOutput( ns( "state" ), container = pre ) ) ) ) ) )
}

setup.convert.server <- function( id, engine, put, use.plan ) {
    moduleServer( id, function( input, output, session ) {
        rv <- engine$rv
        path.server( input, session, "file", types = c( "wsp", "wspt" ) )
        species.server( input, session, engine )
        file <- debounce( reactive( path.of( input$file ) ), 600 )
        workspace <- reactiveVal( NULL )

        observeEvent( file(), {
            workspace( NULL )
            if ( is.null( file() ) || !file.exists( file() ) || dir.exists( file() ) ) return()
            engine$run.step( "FlowJo workspace", {
                ws <- withProgress( message = "Reading the workspace", value = 0.5, read.flowjo.workspace( file() ) )
                default <- fj.default.source( ws )
                if ( is.null( default ) ) stop( "The workspace has no gates.", call. = FALSE )
                n <- vapply( ws$sources, function( s ) length( fj.populations( s ) ), integer( 1 ) )
                kind <- vapply( ws$sources, function( s ) if ( s$kind == "group" ) "Group" else "Sample", character( 1 ) )
                name <- vapply( ws$sources, function( s ) s$name, character( 1 ) )
                keep <- which( n > 0L )
                choices <- stats::setNames( as.character( keep ), sprintf( "%s: %s (%d populations)", kind[ keep ], name[ keep ], n[ keep ] ) )
                at <- which( vapply( ws$sources, identical, logical( 1 ), default ) )[ 1L ]
                updateSelectInput( session, "source", choices = choices, selected = as.character( at ) )
                workspace( ws )
            } )
        }, ignoreNULL = FALSE )

        source <- reactive( {
            req( workspace(), nzchar( input$source %||% "" ) )
            i <- as.integer( input$source )
            req( i <= length( workspace()$sources ) )
            workspace()$sources[[ i ]]
        } )
        experiment <- reactive( {
            req( rv$fcs.setup )
            fj.experiment( rv$fcs.setup$fcs.panel, engine$data.transforms(), rv$ap$singlet.scatter.parameter )
        } )
        matches <- reactive( {
            m <- align.flowjo.parameters( fj.gated.parameters( source() ), source()$labels, experiment(), workspace()$affixes )
            data.frame( name = m$parameter, label = m$label, match = m$channel, method = m$method, note = m$note, stringsAsFactors = FALSE )
        } )
        chosen <- match.table.server( input, output, session, engine, matches, c( "name", "fluorophore" ) )

        # Time gates are skipped, so their parameter needs no channel.
        problems <- reactive( {
            now <- chosen()
            match.problems( now[ !grepl( "^time$", names( now ), ignore.case = TRUE ) ] )
        } )
        mapping <- function() { m <- chosen(); m[ m %in% "" ] <- NA_character_; m }
        output$state <- renderText( {
            if ( is.null( rv$fcs.setup ) ) return( "Load an experiment on the Data page." )
            if ( is.null( workspace() ) ) return( "Choose a workspace." )
            p <- problems()
            plan <- fj.plan.import( source(), mapping(), experiment()$time )
            paste( c( sprintf( "%d of %d populations will be imported.", length( plan$keep ), length( fj.populations( source() ) ) ),
                      p, fj.plan.messages( plan ) ), collapse = "\n" )
        } )
        observe( {
            shinyjs::toggleClass( "state_panel", "has-warnings", condition = !is.null( workspace() ) && length( problems() ) > 0L )
            ready <- !is.null( rv$fcs.setup ) && !is.null( workspace() )
            for ( b in c( "add", "replace" ) ) shinyjs::toggleState( b, condition = ready && !length( problems() ) )
            shinyjs::toggleState( "plan", condition = ready )
        } )

        import <- function( replace ) {
            ok <- engine$run.step( "FlowJo workspace", {
                engine$need.experiment()
                if ( isTRUE( input$scales ) ) {
                    scales <- flowjo.scales( workspace(), source() )
                    if ( length( scales$transforms ) ) engine$take.scales( c( list( path = file() ), scales ) )
                }
                res <- fj.build.gate.definitions( source(), mapping(), experiment(), merge.siblings = isTRUE( input$merge ),
                                                  existing.names = if ( replace ) character( 0 ) else names( engine$by.name() ),
                                                  workspace.name = basename( file() ) )
                if ( !length( res$gate.definitions ) ) stop( "None of the gates can be imported: see the notes beside the table.", call. = FALSE )
                put( res$gate.definitions, replace )
                message( sprintf( "%d gate(s) imported from %s.", length( res$gate.definitions ), basename( file() ) ) )
                for ( text in fj.plan.messages( res$plan ) ) message( text )
            } )
            if ( ok && isTRUE( input$propose ) ) engine$run.step( "Proposed conversions", engine$propose() )
        }
        observeEvent( input$add, import( FALSE ) )
        observeEvent( input$replace, import( TRUE ) )

        observeEvent( input$plan, engine$run.step( "FlowJo workspace", {
            engine$need.experiment()
            plan <- plan.flowjo.hierarchy( file(), rv$fcs.setup$fcs.marker, rv$fcs.setup$fcs.panel, source = source()$name,
                                           keep.hierarchy = input$use == "hierarchy", species = rv$species )
            use.plan( plan.tree.order( plan ) )
            unknown <- sum( is.na( plan$gate_markers ) )
            if ( unknown ) engine$note( "FlowJo workspace", sprintf( "%d name(s) were not recognised: fill in their markers in the plan, or remove them.", unknown ), "warning" )
        } ) )
        reactive( list( file = input$file ) )
    } )
}
