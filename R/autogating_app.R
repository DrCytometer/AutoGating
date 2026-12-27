# autogating_app.R
#
# Starts the AutoGating app (inst/shiny).  The pages are in
# inst/shiny/modules and call the same functions as the pipeline.  shiny, DT,
# shinyFiles (file and folder browsers), shinyjs, callr and ps (runs in a
# separate process) are needed only for the app (Suggests).


#' Open the AutoGating app
#'
#' @title AutoGating App
#'
#' @description
#' Opens the app in a browser.  Start it empty and choose a folder of FCS
#' files, or pass an experiment already read with
#' \code{\link{setup.autogating}} (and optionally a model).  Gates are
#' calculated on the pooled training events (\code{ap$events.per.sample}
#' events from each sample marked \code{gate.calculation}), as
#' \code{\link{define.gates}} does.
#'
#' The app has eight pages:
#' \describe{
#'   \item{Data}{The samples and the panel, read from a folder of FCS files
#'     or from CSV files, corrected in the page and loaded.}
#'   \item{Transforms}{The logicle, log or linear transform of each channel,
#'     previewed on the training events or any population; stored boundaries
#'     follow the change.}
#'   \item{Setup}{Four ways to make the gates.  \emph{Auto} lists the
#'     populations of the cell type database that the panel can gate
#'     (\code{\link{gateable.populations}}) and builds those chosen, with
#'     populations of your own, into gates
#'     (\code{\link{build.gating.model}}).  \emph{Draw} takes polygons,
#'     rectangles and quadrants drawn on any population
#'     (\code{\link{drawn.gates}}).  \emph{Convert} imports the gates of a
#'     FlowJo workspace.  \emph{Load} opens an \code{.agmodel} file and
#'     matches its channels to the panel.  Drawn and imported gates get a
#'     proposed calculated gate each
#'     (\code{\link{convert.imported.gates}}), to take or leave.}
#'   \item{Hierarchy}{The gates with each population's share of its parent,
#'     the figure of the selected gate and its editor.  Clicking the figure
#'     sets a threshold by hand.}
#'   \item{Train}{The training samples, the calculation of every gate and the
#'     test of how far each gate depends on the donors.}
#'   \item{Run}{Gates every sample (\code{\link{run.autogating}}) in a
#'     separate R process that goes on when the app is closed, from a script
#'     that also runs without the app.}
#'   \item{Results}{Population shares, flagged gates and sample QC of a run,
#'     and the comparison of groups of samples
#'     (\code{\link{differential.statistics}}).}
#'   \item{Export}{Saves the model (\code{\link{write.agmodel}}), the
#'     transforms and the training figures, and returns the model to R.}
#' }
#'
#' Changes to the gates can be undone.  Opened without an experiment, the app
#' keeps its state in \code{autogating_app_state.rds} in \code{dir} and takes
#' it up when it is opened there again.
#'
#' @param fcs.setup Optional experiment returned by
#'   \code{\link{setup.autogating}}.
#' @param ap Optional autogating parameter object: with \code{fcs.setup} it
#'   sets the training events, figure and output settings; without, it fills
#'   the files of the Data page.
#' @param model Optional gating model; without one, the files named in
#'   \code{ap} are used (as in \code{\link{define.gates}}), else the model
#'   starts empty.
#' @param launch.browser Passed to \code{\link[shiny]{runApp}}.
#' @param dir Folder the app starts in, for browsing, saving and new runs.
#' @param port Optional port, passed to \code{\link[shiny]{runApp}}.
#'
#' @return When closed with "Return to R", a list with the \code{model} and
#'   the \code{fcs.setup} (whose transforms may have changed); otherwise
#'   \code{NULL}.
#'
#' @export
autogating.app <- function( fcs.setup = NULL, ap = NULL, model = NULL,
                            launch.browser = interactive(), dir = getwd(), port = NULL ) {
    needed <- c( "shiny", "DT", "shinyFiles", "shinyjs", "callr", "ps" )
    missing <- needed[ !vapply( needed, requireNamespace, logical( 1 ), quietly = TRUE ) ]
    if ( length( missing ) )
        stop( sprintf( "The app needs the package(s) %s: install.packages(c(%s)).",
                       paste( missing, collapse = ", " ),
                       paste( sprintf( "\"%s\"", missing ), collapse = ", " ) ) )
    app.folder <- system.file( "shiny", package = "AutoGating" )
    if ( !nzchar( app.folder ) )
        stop( "The app folder inst/shiny is not installed." )
    before <- options( autogating.app.start = list( fcs.setup = fcs.setup, ap = ap, model = model,
                                                    dir = normalizePath( dir ) ) )
    on.exit( options( before ), add = TRUE )
    invisible( shiny::runApp( app.folder, port = port, launch.browser = launch.browser ) )
}
