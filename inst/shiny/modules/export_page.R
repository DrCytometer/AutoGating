# export_page.R
#
# Export page: saves the gating model for Honeychrome or another experiment,
# the transforms, the figures of the training events and a report of the
# results, and returns the model to R.

export.page.ui <- function( id ) {
    ns <- NS( id )
    in.start <- function( name ) file.path( app.dir(), name )
    div( class = "ag-outer",
         div( class = "ag-sidebar",
              section.label( "Finish" ),
              actionButton( ns( "finish" ), "Return to R", class = "btn-ag-save" ),
              page.instructions(
                  "The .agmodel file opens in Honeychrome's Automated Gating and on the Setup page (Load).",
                  "Return to R closes the app; autogating.app() gives back the model and the experiment with its transforms.",
                  "When the app is opened in the same folder again, it takes up the files, transforms and gates you left." ) ),
         div( class = "ag-main",
              page.card( "Report of the results", dot = "dot-green",
                         checkboxGroupInput( ns( "sections" ), "Sections", report.sections, report.sections, inline = TRUE ),
                         textOutput( ns( "ticked" ) ),
                         path.field( ns, "report_file", "Report (HTML)", in.start( "report.html" ), "save", "html" ),
                         actionButton( ns( "save_report" ), "Write the report", class = "btn-ag-primary btn-inline" ),
                         hint( "One file with the figures and tables of the run opened on the Run page and of the analyses made on it. It opens in any browser, which can print it to PDF. Sections without results are left out." ) ),
              page.card( "Gating model",
                         path.field( ns, "model_file", "Gating model (.agmodel)", in.start( "model.agmodel" ), "save", "agmodel" ),
                         actionButton( ns( "save_model" ), "Save the model", class = "btn-ag-primary btn-inline" ),
                         textOutput( ns( "model_text" ) ) ),
              page.card( "Transforms", dot = "dot-violet",
                         path.field( ns, "transform_file", "Transformation CSV", in.start( "transformation.csv" ), "save", "csv" ),
                         actionButton( ns( "save_transforms" ), "Save the transforms", class = "btn-ag-primary btn-inline" ) ),
              page.card( "Figures of the training events", dot = "dot-green",
                         path.field( ns, "figure_dir", "Folder", file.path( app.dir(), "figures", "training" ), "dir" ),
                         actionButton( ns( "save_figures" ), "Write the figures", class = "btn-ag-primary btn-inline" ) ) )
    )
}

# `results`, `ticked`, `explored` and `enriched`: what the pages of the
# results return.
export.page.server <- function( id, engine, run.dir, results, ticked, explored, enriched ) {
    moduleServer( id, function( input, output, session ) {
        rv <- engine$rv
        path.server( input, session, "model_file", "save", "agmodel" )
        path.server( input, session, "transform_file", "save", "csv" )
        path.server( input, session, "figure_dir", "dir" )
        path.server( input, session, "report_file", "save", "html" )
        observeEvent( run.dir(), updateTextInput( session, "report_file", value = file.path( run.dir(), "report.html" ) ) )
        output$ticked <- renderText( {
            pt <- results$result()$gating$population.table
            if ( is.null( pt ) ) return( "Open a finished run on the Run page." )
            if ( length( ticked() ) == 0L ) return( "No population is ticked for the report on the Populations page." )
            sprintf( "Populations ticked for the report: %s.", paste( pt$label[ match( ticked(), pt$key ) ], collapse = ", " ) )
        } )
        output$model_text <- renderText( {
            defs <- engine$defs()
            drawn <- sum( vapply( defs, function( g ) identical( g$algorithm, "imported" ), logical( 1 ) ) )
            sprintf( "%d gate(s), %d with a boundary%s.", length( defs ), length( rv$model$trained.boundaries ),
                     if ( drawn ) sprintf( ", %d applied as drawn", drawn ) else "" )
        } )
        done <- function( text ) { message( text ); showNotification( text, type = "message" ) }
        # Writes to `file`, after asking when it exists.
        writing <- reactiveVal( NULL )
        ask.before <- function( file, write ) {
            if ( !file.exists( file ) ) return( write() )
            writing( write )
            showModal( modalDialog( title = "Replace the file?", file,
                footer = tagList( modalButton( "Cancel" ), actionButton( session$ns( "replace" ), "Replace", class = "btn-danger" ) ) ) )
        }
        observeEvent( input$replace, { removeModal(); engine$run.step( "Export", writing()() ) } )

        observeEvent( input$save_report, engine$run.step( "Report", {
            run <- results$result()
            if ( is.null( run ) ) stop( "Open a finished run on the Run page.", call. = FALSE )
            if ( length( input$sections ) == 0L ) stop( "Choose at least one section.", call. = FALSE )
            file <- output.path( input$report_file, "Report" )
            ask.before( file, function() {
                stats <- results$compared()$stats
                age <- explored$age()
                map <- if ( !is.null( stats ) ) tryCatch( explored$pca(), error = function( e ) NULL )
                withProgress( message = "Writing the report", value = 0, write.result.report(
                    file, run$gating, run$sample.qc, stats, ticked(), map, explored$prediction(), age, age$variable %||% "age", age$unit %||% "",
                    enriched$tested(), enriched$cohered(), input$sections, sprintf( "AutoGating report: %s", basename( run.dir() ) ), file.path( run.dir(), "statistics" ),
                    function( fraction, text ) setProgress( fraction, detail = text ) ) )
                done( sprintf( "Report written to %s.", file ) )
            } )
        } ) )
        observeEvent( input$save_model, engine$run.step( "Export", {
            engine$need.experiment()
            file <- output.path( input$model_file, "Gating model" )
            ask.before( file, function() {
                write.agmodel( rv$model, file, rv$fcs.setup$fcs.panel )
                done( sprintf( "Model saved to %s.", file ) )
            } )
        } ) )
        observeEvent( input$save_transforms, engine$run.step( "Export", {
            engine$need.experiment()
            file <- output.path( input$transform_file, "Transformation CSV" )
            ask.before( file, function() {
                write.transformation.csv( rv$fcs.setup, file )
                done( sprintf( "Transforms saved to %s.", file ) )
            } )
        } ) )
        observeEvent( input$save_figures, engine$run.step( "Export", {
            engine$need.experiment()
            dir <- path.of( input$figure_dir )
            if ( is.null( dir ) ) stop( "Choose a folder for the figures.", call. = FALSE )
            files <- withProgress( message = "Writing figures", value = 0.5,
                write.gate.figures( engine$defs(), rv$result, rv$ts$data, rv$fcs.setup, rv$ap, dir, title = "Training" ) )
            done( sprintf( "%d figure(s) written to %s.", length( files ), dir ) )
        } ) )
        observeEvent( input$finish, stopApp( if ( !is.null( rv$fcs.setup ) ) list( model = rv$model, fcs.setup = rv$fcs.setup ) ) )
    } )
}
