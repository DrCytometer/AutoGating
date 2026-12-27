# app.R
#
# The AutoGating app.  Start it with AutoGating::autogating.app().
#
# The files in modules/ are sourced into an environment whose parent is the
# AutoGating namespace, so they call the package's own functions (exported
# and internal) directly.

library( shiny )

app.env <- new.env( parent = asNamespace( "AutoGating" ) )
for ( f in sort( list.files( "modules", pattern = "\\.R$", full.names = TRUE ) ) )
    sys.source( f, envir = app.env )

# The page is built on each load, so it starts from the session saved last.
shinyApp( ui = function( request ) app.env$app.ui(), server = app.env$app.server )
