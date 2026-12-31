# app_shell.R
#
# The app's frame: banner with the cytometer, page tabs (Data, Transforms,
# Setup, Hierarchy, Train, Run, Results, Populations, Explore, Enrichment,
# Export), the notes panel shared by the pages, the session kept between launches, and helpers.

# ---- Start ----

# What autogating.app() was called with: fcs.setup, ap, model and dir.
app.start <- function() getOption( "autogating.app.start", default = list() )

app.dir <- function() app.start()$dir %||% getwd()

cytometer.choices <- c( Aurora = "aurora", ID7000 = "id7000", Symphony = "symphony", Fortessa = "fortessa" )

# ---- Files ----

# Places offered when browsing for files: the start folder, home, and the
# drives (Windows) or the file system root.
app.roots <- function() {
    base <- c( "Working dir" = app.dir(), "Home" = normalizePath( "~" ) )
    base <- base[ !duplicated( base ) ]
    if ( .Platform$OS.type != "windows" )
        return( c( base, "/" = "/" ) )
    ok <- vapply( LETTERS, function( l )
        tryCatch( isTRUE( file.info( paste0( l, ":/" ) )$isdir ),
                  warning = function( w ) FALSE, error = function( e ) FALSE ), logical( 1 ) )
    drives <- stats::setNames( paste0( LETTERS[ ok ], ":/" ), paste0( LETTERS[ ok ], ":" ) )
    c( base, drives[ !( drives %in% base ) ] )
}

# A text box for a path with its Browse button; `kind` is "dir", "file" or
# "save".
path.field <- function( ns, id, label, value = "", kind = "file", types = NULL ) {
    button <- ns( paste0( id, "_browse" ) )
    title <- paste( "Choose:", label )
    div( class = "ag-path",
         textInput( ns( id ), label, value %||% "", width = "100%" ),
         switch( kind,
                 dir  = shinyFiles::shinyDirButton( button, "Browse", title ),
                 file = shinyFiles::shinyFilesButton( button, "Browse", title, multiple = FALSE ),
                 save = shinyFiles::shinySaveButton( button, "Browse", title,
                                                     filetype = stats::setNames( list( types ), types[ 1L ] ) ) ) )
}

# Server part of path.field().
path.server <- function( input, session, id, kind = "file", types = NULL ) {
    roots <- app.roots()
    button <- paste0( id, "_browse" )
    switch( kind,
            dir  = shinyFiles::shinyDirChoose( input, button, roots = roots, session = session ),
            file = shinyFiles::shinyFileChoose( input, button, roots = roots, session = session, filetypes = types ),
            save = shinyFiles::shinyFileSave( input, button, roots = roots, session = session, filetypes = types ) )
    observeEvent( input[[ button ]], {
        path <- switch( kind,
                        dir  = shinyFiles::parseDirPath( roots, input[[ button ]] ),
                        file = shinyFiles::parseFilePaths( roots, input[[ button ]] )$datapath,
                        save = shinyFiles::parseSavePath( roots, input[[ button ]] )$datapath )
        if ( length( path ) == 1L && nzchar( path ) )
            updateTextInput( session, id, value = as.character( path ) )
    } )
}

# A path typed in a text box, or NULL.
path.of <- function( x ) {
    x <- trimws( x %||% "" )
    if ( nzchar( x ) ) path.expand( x ) else NULL
}

existing.path <- function( x, what ) {
    f <- path.of( x )
    if ( is.null( f ) ) stop( sprintf( "%s: enter a path.", what ), call. = FALSE )
    if ( !file.exists( f ) ) stop( sprintf( "%s not found: %s", what, f ), call. = FALSE )
    normalizePath( f )
}

# The path to write a file to; its folder has to exist.
output.path <- function( x, what ) {
    f <- path.of( x )
    if ( is.null( f ) ) stop( sprintf( "%s: enter a path.", what ), call. = FALSE )
    if ( !dir.exists( dirname( f ) ) ) stop( sprintf( "Folder not found: %s", dirname( f ) ), call. = FALSE )
    file.path( normalizePath( dirname( f ) ), basename( f ) )
}

# Writes `obj` with saveRDS() through a temporary file in the same folder,
# so the file is never left half written.
save.rds.safely <- function( obj, path ) {
    tmp <- tempfile( tmpdir = dirname( path ), fileext = ".rds.tmp" )
    saveRDS( obj, tmp )
    if ( !file.rename( tmp, path ) ) {
        unlink( tmp )
        stop( "Could not write ", path, call. = FALSE )
    }
    invisible( path )
}

# ---- Page parts ----

page.card <- function( title, ..., dot = "" )
    div( class = "ag-card",
         div( class = "ag-card-header", span( class = paste( "dot", dot ) ), title ), ... )

page.instructions <- function( ... )
    tagList( hr( class = "ag-hr" ), div( class = "ag-section-label", "Instructions" ),
             tags$ul( class = "ag-instructions", lapply( list( ... ), tags$li ) ) )

section.label <- function( text ) div( class = "ag-section-label", text )

hint <- function( ... ) p( class = "row-editor-hint", ... )

# A table that scrolls in a frame the user can resize.
table.frame <- function( id, class = "" )
    div( class = paste( "ag-dt-wrapper ag-resizable", class ), DT::DTOutput( id ) )

plain.table <- function( x, selection = "none", ... , options = list() )
    DT::datatable( x, rownames = FALSE, selection = selection, class = "stripe hover compact", ...,
                   options = utils::modifyList( list( dom = "t", paging = FALSE, ordering = FALSE ), options ) )

chip <- function( text, kind = "plain" )
    ifelse( nzchar( text ), sprintf( "<span class=\"ag-chip ag-chip-%s\">%s</span>", kind, htmltools::htmlEscape( text ) ), "" )

# ---- Notes ----

notes.panel.ui <- function() {
    div( class = "ag-main", style = "padding-top: 0",
         div( class = "ag-card",
              tags$details( id = "notes_details", class = "ag-notes",
                            tags$summary( class = "ag-card-header", span( class = "dot dot-amber" ),
                                          textOutput( "notes_title", inline = TRUE ) ),
                            div( class = "ag-notes-body", uiOutput( "notes_list" ),
                                 actionButton( "clear_notes", "Clear notes", class = "btn-tool" ) ) ) ) )
}

# Returns note( source, text, type ): keeps lines under a heading; type
# "warning" and "error" also open the panel.
notes.server <- function( input, output, session ) {
    notes <- reactiveVal( list() )
    output$notes_title <- renderText( {
        n <- sum( lengths( lapply( notes(), `[[`, "text" ) ) )
        if ( n ) sprintf( "Notes and warnings (%d)", n ) else "Notes and warnings (none)"
    } )
    output$notes_list <- renderUI( {
        if ( !length( notes() ) ) return( hint( "Nothing to review." ) )
        lapply( rev( notes() ), function( g )
            div( class = "ag-notes-group", div( class = "ag-notes-head", paste( g$time, g$source, sep = "  " ) ),
                 tags$ul( lapply( g$text, tags$li ) ) ) )
    } )
    observeEvent( input$clear_notes, notes( list() ) )
    function( source, text, type = "message" ) {
        text <- unique( trimws( gsub( "\033\\[[0-9;]*m", "", text ) ) )
        text <- text[ nzchar( text ) ]
        if ( !length( text ) ) return( invisible( NULL ) )
        isolate( notes( utils::tail( c( notes(), list( list( time = format( Sys.time(), "%H:%M:%S" ), source = source, text = text ) ) ), 100L ) ) )
        if ( type != "message" ) {
            shinyjs::runjs( "document.getElementById('notes_details').open = true;" )
            showNotification( if ( length( text ) == 1L && nchar( text ) < 200L ) text else
                                  sprintf( "%d notes from %s: see Notes and warnings.", length( text ), tolower( source ) ),
                              type = type, duration = 8 )
        }
        invisible( NULL )
    }
}

# ---- Saved session ----
# Where the app was left: the files of the experiment, the transforms, the
# plan, the model and the run folder.  Kept in the start folder and restored
# when the app is opened there again; "Start afresh" removes it.  Not used
# when an experiment is passed to autogating.app().

app.state.path <- function() file.path( app.dir(), "autogating_app_state.rds" )

app.read.state <- function() {
    if ( !is.null( app.start()$fcs.setup ) || !file.exists( app.state.path() ) ) return( list() )
    s <- tryCatch( readRDS( app.state.path() ), error = function( e ) NULL )
    if ( is.list( s ) ) s else list()
}

# ---- App ----

app.ui <- function() {
    saved <- app.read.state()
    cytometer <- tolower( ( app.start()$ap %||% app.start()$fcs.setup$ap )$cytometer %||% saved$cytometer %||% "aurora" )
    fluidPage(
        title = "AutoGating",
        tags$head(
            tags$link( rel = "stylesheet",
                       href = paste0( "https://fonts.googleapis.com/css2?family=DM+Mono:ital,wght@0,300;0,400;",
                                      "0,500;1,400&family=DM+Sans:opsz,wght@9..40,300;9..40,400;9..40,500;",
                                      "9..40,600&display=swap" ) ),
            tags$link( rel = "stylesheet", href = "autogating.css" ),
            tags$script( src = "drawing.js" ) ),
        shinyjs::useShinyjs(),
        div( class = "ag-banner",
             h1( "AutoGating" ),
             span( class = "ag-subtitle", paste( "version", as.character( utils::packageVersion( "AutoGating" ) ) ) ),
             div( class = "ag-banner-cytometer",
                  selectInput( "cytometer", "Cytometer", cytometer.choices, selected = cytometer, width = "auto", selectize = FALSE ) ),
             div( class = "ag-banner-reset",
                  actionButton( "undo", "Undo", class = "btn-tool", title = "Take back the last change to the gates" ),
                  if ( is.null( app.start()$fcs.setup ) )
                      actionButton( "reset_state", "Start afresh", class = "btn-tool",
                                    title = "Forget the files, plan and model kept from earlier sessions" ) ) ),
        tabsetPanel(
            id = "page", type = "tabs",
            tabPanel( "Data", value = "data", data.page.ui( "data", saved$data ) ),
            tabPanel( "Transforms", value = "transforms", transforms.page.ui( "transforms" ) ),
            tabPanel( "Setup", value = "setup", setup.page.ui( "setup", saved$setup ) ),
            tabPanel( "Hierarchy", value = "hierarchy", hierarchy.page.ui( "hierarchy" ) ),
            tabPanel( "Train", value = "train", train.page.ui( "train" ) ),
            tabPanel( "Run", value = "run", run.page.ui( "run" ) ),
            tabPanel( "Results", value = "results", results.page.ui( "results" ) ),
            tabPanel( "Populations", value = "populations", populations.page.ui( "populations" ) ),
            tabPanel( "Explore", value = "explore", explore.page.ui( "explore" ) ),
            tabPanel( "Enrichment", value = "enrichment", enrichment.page.ui( "enrichment", saved$enrichment, saved$setup$species ) ),
            tabPanel( "Export", value = "export", export.page.ui( "export" ) ) ),
        notes.panel.ui()
    )
}

# Open browser sessions.  The app stops a few seconds after the last one
# closes, so that a page reload does not stop it.  Runs started from the Run
# page are separate R processes and go on.
app.sessions <- new.env()
app.sessions$n <- 0L

app.server <- function( input, output, session ) {
    app.sessions$n <- app.sessions$n + 1L
    session$onSessionEnded( function() {
        app.sessions$n <- app.sessions$n - 1L
        later::later( function() if ( app.sessions$n <= 0L ) stopApp(), 5 )
    } )

    saved <- app.read.state()
    note <- notes.server( input, output, session )
    engine <- gating.engine( note, saved )
    kept <- reactiveValues()
    run.dir <- reactiveVal( NULL )

    data.page.server( "data", engine, cytometer = reactive( input$cytometer ), saved = saved$data, kept = kept )
    transforms.page.server( "transforms", engine )
    setup.page.server( "setup", engine, saved = saved$setup, kept = kept )
    hierarchy.page.server( "hierarchy", engine )
    train.page.server( "train", engine )
    run.page.server( "run", engine, run.dir, saved = saved$run, kept = kept )
    results <- results.page.server( "results", engine, run.dir, open.population = function() {
        updateTabsetPanel( session, "page", selected = "populations" )
        shinyjs::runjs( "window.scrollTo(0, 0);" )
    } )
    ticked <- populations.page.server( "populations", run.dir, results )
    explored <- explore.page.server( "explore", engine, run.dir, results )
    enriched <- enrichment.page.server( "enrichment", engine, run.dir, results, saved = saved$enrichment, kept = kept )
    export.page.server( "export", engine, run.dir, results, ticked, explored, enriched )

    if ( !is.null( app.start()$fcs.setup ) )
        updateTabsetPanel( session, "page", selected = if ( length( isolate( engine$defs() ) ) ) "hierarchy" else "setup" )

    observeEvent( input$undo, engine$run.step( "Undo", engine$undo() ) )

    # The session is written a second after the last change.
    keep <- reactiveVal( is.null( app.start()$fcs.setup ) )
    state <- debounce( reactive( list(
        cytometer = input$cytometer, data = kept$data, setup = kept$setup, run = kept$run,
        enrichment = kept$enrichment, second.cuts = engine$rv$second.cuts,
        model = engine$rv$model %||% saved$model,
        transforms = engine$rv$fcs.setup$ap$transform.params %||% saved$transforms ) ), 1000 )
    observe( {
        s <- state()
        if ( isolate( keep() ) ) tryCatch( save.rds.safely( s, app.state.path() ), error = function( e ) NULL )
    } )
    observeEvent( input$reset_state, showModal( modalDialog(
        title = "Start afresh",
        "Forget the files, plan, model and run folder kept from earlier sessions? Files on disk are not touched.",
        footer = tagList( modalButton( "Cancel" ), actionButton( "confirm_reset", "Start afresh", class = "btn-danger" ) ) ) ) )
    observeEvent( input$confirm_reset, {
        keep( FALSE )
        unlink( app.state.path() )
        session$reload()
    } )
}
