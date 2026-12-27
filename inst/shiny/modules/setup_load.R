# setup_load.R
#
# Load: a saved gating model.  Its channels are matched to the panel of the
# experiment; gates on a channel the experiment lacks can be left out.  The
# gate lists of AutoGating versions before the .agmodel format are read here
# too.

setup.load.ui <- function( id, saved = NULL ) {
    ns <- NS( id )
    ap <- app.start()$ap
    page.card( "Saved gating model",
        div( class = "ag-columns",
             div( class = "ag-side ag-side-narrow", style = "position: static",
                  path.field( ns, "file", "Model (.agmodel)", saved$file, types = "agmodel" ),
                  actionButton( ns( "load" ), "Load the model", class = "btn-ag-primary btn-inline" ),
                  hint( "The model replaces the gates there are now. Its boundaries are kept: recalculate them on the Train page to fit this experiment." ),
                  tags$details( class = "ag-advanced",
                                tags$summary( "Earlier R gate lists" ),
                                path.field( ns, "population_file", "Population gates (.r or .rds)", ap$population.gates.filename, types = c( "r", "R", "rds" ) ),
                                path.field( ns, "activation_file", "Activation gates (optional)", ap$activation.gates.filename, types = c( "r", "R", "rds" ) ),
                                actionButton( ns( "load_lists" ), "Load the lists", class = "btn-tool" ) ) ),
             div( class = "ag-wide",
                  match.table.ui( ns ),
                  div( id = ns( "state_panel" ), class = "ag-check-output", style = "margin-top: 12px", textOutput( ns( "state" ), container = pre ) ) ) ) )
}

setup.load.server <- function( id, engine ) {
    moduleServer( id, function( input, output, session ) {
        rv <- engine$rv
        path.server( input, session, "file", types = "agmodel" )
        path.server( input, session, "population_file", types = c( "r", "R", "rds" ) )
        path.server( input, session, "activation_file", types = c( "r", "R", "rds" ) )
        file <- debounce( reactive( path.of( input$file ) ), 600 )
        model <- reactiveVal( NULL )
        observeEvent( file(), {
            model( NULL )
            if ( is.null( file() ) || !file.exists( file() ) || dir.exists( file() ) ) return()
            engine$run.step( "Gating model", model( read.agmodel( file() ) ) )
        }, ignoreNULL = FALSE )

        matches <- reactive( {
            req( model(), rv$fcs.setup )
            m <- align.model.channels( model(), rv$fcs.setup$fcs.panel )
            data.frame( name = m$channel, label = m$antigen, match = m$match, method = m$method, note = m$note, stringsAsFactors = FALSE )
        } )
        chosen <- match.table.server( input, output, session, engine, matches, c( "exact", "antigen" ) )
        problems <- reactive( match.problems( chosen(), unique.channels = TRUE ) )
        output$state <- renderText( {
            if ( is.null( rv$fcs.setup ) ) return( "Load an experiment on the Data page." )
            m <- model()
            if ( is.null( m ) ) return( "Choose an .agmodel file." )
            p <- problems()
            gone <- if ( !length( p ) ) tryCatch( apply.model.alignment( m, chosen(), rv$fcs.setup$fcs.panel ), error = function( e ) NULL )
            paste( c( sprintf( "%d gate(s), %d with a boundary%s.", length( m$gate.definitions ), length( m$trained.boundaries ),
                               if ( has.value( m$metadata$created ) ) paste( "; saved", m$metadata$created ) else "" ), p,
                      if ( length( gone$removed ) ) sprintf( "Left out with their channels: %s.", paste( gone$removed, collapse = ", " ) ),
                      if ( length( gone$broken ) ) sprintf( "These gates take their threshold from one left out: %s.", paste( gone$broken, collapse = ", " ) ) ),
                   collapse = "\n" )
        } )
        observe( {
            shinyjs::toggleClass( "state_panel", "has-warnings", condition = !is.null( model() ) && length( problems() ) > 0L )
            shinyjs::toggleState( "load", condition = !is.null( model() ) && !is.null( rv$fcs.setup ) && !length( problems() ) )
        } )
        use <- function( m ) {
            engine$set.model( m )
            if ( isTRUE( m$metadata$species %in% names( species.choices ) ) ) rv$species <- m$metadata$species
            if ( length( engine$defs() ) ) rv$selected <- ordered.gate.defs( engine$defs() )[[ 1L ]]$gate.name
            message( sprintf( "Model loaded: %d gate(s).", length( engine$defs() ) ) )
        }
        observeEvent( input$load, engine$run.step( "Gating model", {
            aligned <- apply.model.alignment( model(), chosen(), rv$fcs.setup$fcs.panel )
            use( aligned$model )
        } ) )
        observeEvent( input$load_lists, engine$run.step( "Earlier gate lists", {
            engine$need.experiment()
            activation <- if ( !is.null( path.of( input$activation_file ) ) ) existing.path( input$activation_file, "Activation gates" )
            up <- convert.gate.definitions( load.gate.definitions( existing.path( input$population_file, "Population gates" ) ),
                                            load.gate.definitions( activation ) )
            for ( text in up$messages ) message( text )
            use( new.agmodel( up$gate.definitions ) )
        } ) )
        reactive( list( file = input$file ) )
    } )
}
