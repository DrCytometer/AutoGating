# The functions of the app's pages, without a browser.

app.functions <- function() {
    skip_if_not_installed( "shiny" )
    skip_if_not_installed( "DT" )
    dir <- system.file( "shiny", "modules", package = "AutoGating" )
    if ( !nzchar( dir ) ) skip( "The app is not installed." )
    env <- new.env( parent = asNamespace( "AutoGating" ) )
    suppressPackageStartupMessages( library( shiny ) )
    for ( f in list.files( dir, full.names = TRUE ) ) sys.source( f, envir = env )
    env
}
