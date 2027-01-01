# Tissues of the samples.  Cell types that live in one tissue, such as microglia,
# are offered for samples of that tissue only.  The cell type database marks them
# in its notes ("Brain-resident"); tissue_cell_types.csv adds gating definitions
# for those that have none there, and for macrophages with little CD45, which
# are found in nearly every tissue.
#
# A model keeps the tissue of such a cell type with its population
# (gate.def$populations[[name]]$tissue).  Samples whose file or sample name
# mentions only other tissues do not get the population: the CD11b+ cells with
# little CD45 of the blood are not microglia.

# Words that name a tissue in a file name.  A word counts when it stands alone
# between other characters than letters ("Brain_mouse_001.fcs").
ag.tissue.words <- list(
    Adipose         = c( "adipose", "fat", "wat", "bat", "vat", "ewat", "iwat" ),
    Blood           = c( "blood", "pbmc", "pbmcs" ),
    `Bone marrow`   = c( "bone marrow", "marrow", "bm" ),
    Brain           = c( "brain", "cns", "cortex", "ctx", "hippocampus", "cerebellum", "midbrain", "forebrain", "hindbrain", "striatum" ),
    Gut             = c( "gut", "colon", "ileum", "jejunum", "duodenum", "caecum", "cecum", "intestine", "si", "lpl", "iel", "iels", "jejlpl", "jejiel" ),
    Heart           = c( "heart", "cardiac" ),
    Kidney          = c( "kidney", "kidneys" ),
    Liver           = c( "liver" ),
    Lung            = c( "lung", "lungs", "bal", "balf" ),
    `Lymph node`    = c( "lymph node", "lymph nodes", "ln", "lns", "mln", "dln", "iln", "pln", "ingln", "medln" ),
    Muscle          = c( "muscle" ),
    Pancreas        = c( "pancreas", "islets" ),
    Peritoneum      = c( "peritoneum", "peritoneal", "pec", "perc" ),
    Skin            = c( "skin", "ear", "epidermis", "dermis" ),
    Spleen          = c( "spleen", "spl", "splenocytes" ),
    Thymus          = c( "thymus", "thymocytes" ),
    Tonsil          = c( "tonsil", "tonsils" ),
    Tumour          = c( "tumour", "tumor", "tumours", "tumors", "til", "tils" )
)


#' Tissues named in file or sample names
#'
#' @title Detect Tissue
#'
#' @param names Character vector of file, sample or group names.
#'
#' @return Named list, tissue (as in \code{ag.tissue.words}) to the \code{names}
#'   that carry one of its words; empty when none does.
#'
#' @examples
#' names( detect.tissue( c( "Brain_mouse_001.fcs", "Spleen 2.fcs" ) ) )
#'
#' @export
detect.tissue <- function( names ) {
    names <- unique( as.character( unlist( names ) ) )
    names <- names[ !is.na( names ) ]
    # Words also part at a capital after small letters ("mouseBrain").
    apart <- gsub( "([a-z])([A-Z][a-z])", "\\1 \\2", names )
    plain <- paste0( " ", tolower( gsub( "[^A-Za-z]+", " ", c( apart, names ) ) ), " " )
    found <- lapply( ag.tissue.words, function( words ) {
        hit <- Reduce( `|`, lapply( words, function( w ) grepl( paste0( " ", w, " " ), plain, fixed = TRUE ) ) )
        names[ hit[ seq_along( names ) ] | hit[ length( names ) + seq_along( names ) ] ]
    } )
    found[ lengths( found ) > 0L ]
}


#' Tissue that a cell type lives in
#'
#' @title Tissue Of
#'
#' @param notes Notes of the cell type database.
#'
#' @return The tissue of notes such as "Brain-resident", "" for others.
#'
#' @keywords internal
tissue.of <- function( notes ) ifelse( grepl( "^[A-Za-z ]+-resident$", notes ), sub( "-resident$", "", notes ), "" )


#' Whether a cell type is offered for the tissues of an experiment
#'
#' @title Offered In
#'
#' @param lives.in Tissue of each cell type (\code{\link{tissue.of}}): "" for
#'   those found anywhere, "Tissue" for those found in any tissue but blood.
#' @param tissue Tissues of the samples (names of \code{ag.tissue.words}), with
#'   "Tissue" for one of unknown kind; \code{NULL} when not known.
#'
#' @return Logical vector.
#'
#' @keywords internal
offered.in <- function( lives.in, tissue = NULL ) {
    tissue <- tolower( unlist( tissue ) )
    !nzchar( lives.in ) | tolower( lives.in ) %in% tissue |
        ( lives.in == "Tissue" & any( tissue != "blood" ) )
}


#' Tissues named by each sample
#'
#' @title Sample Tissue
#'
#' @param fcs.setup Named list returned by \code{\link{setup.autogating}}.
#' @param samples Sample names.
#'
#' @return Character vector named by sample: the tissues that the file and sample
#'   name mention (\code{\link{detect.tissue}}), separated by ";", or "".
#'
#' @keywords internal
sample.tissue <- function( fcs.setup, samples = fcs.setup$fcs.sample ) {
    file <- fcs.setup$fcs.sample.filename[ match( samples, fcs.setup$fcs.sample ) ]
    out <- mapply( function( ... ) paste( names( detect.tissue( c( ... ) ) ), collapse = ";" ), file, samples )
    stats::setNames( as.character( out ), samples )
}


#' Events that a population of one tissue can hold
#'
#' @title Lives Here
#'
#' @param lives.in Tissue of the population, or \code{NULL} for one found
#'   anywhere.
#' @param tissue Tissues of the events as in \code{\link{sample.tissue}}, one
#'   value for all or one per event; \code{NULL} or "" when not known.
#'
#' @return Logical vector as long as \code{tissue} (\code{TRUE} without it).
#'   Events of unknown tissue count as possible.
#'
#' @keywords internal
lives.here <- function( lives.in, tissue = NULL ) {
    if ( !has.value( lives.in ) || length( tissue ) == 0L ) return( TRUE )
    kinds <- unique( tissue )
    possible <- vapply( strsplit( kinds, ";", fixed = TRUE ), function( t )
        length( t ) == 0L || offered.in( lives.in, t ), logical( 1 ) )
    possible[ match( tissue, kinds ) ]
}


#' Sets of cell types for one tissue
#'
#' @title Tissue Presets
#'
#' @description
#' Published gating strategies for the macrophages and other myeloid cells of a
#' tissue, each as a list of cell types to add to a gating plan
#' (\code{tissue_presets.csv}).  Without \code{channel.map} the whole table is
#' returned, otherwise the presets of which the panel can gate at least one
#' population.
#'
#' @inheritParams gateable.populations
#' @param tissue Tissues of the samples (\code{\link{detect.tissue}}), or
#'   \code{NULL} for the presets of every tissue.
#'
#' @return Data frame with \code{preset}, \code{tissue}, \code{populations} (the
#'   ones the panel can gate, separated by ";"), \code{not.gated} (those it has
#'   no markers for) and \code{source}.
#'
#' @examples
#' tissue.presets( species = "mouse", tissue = "Lung" )$preset
#'
#' @seealso \code{\link{plan.populations}}, which takes the populations of a
#'   preset after \code{strsplit( populations, ";" )}.
#'
#' @export
tissue.presets <- function( channel.map = NULL, panel = NULL, species = "mouse", tissue = NULL ) {
    out <- utils::read.csv( system.file( "extdata", "tissue_presets.csv", package = "AutoGating" ), stringsAsFactors = FALSE )
    out <- out[ of.species( out$species, species ) & ( is.null( tissue ) | tolower( out$tissue ) %in% tolower( unlist( tissue ) ) ), ]
    wanted <- strsplit( out$populations, ";", fixed = TRUE )
    can <- if ( is.null( channel.map ) || nrow( out ) == 0L ) unlist( wanted ) else
        gateable.populations( channel.map, panel, species = species, tissue = unique( out$tissue ) )$cell_type
    join <- function( sets ) vapply( sets, paste, character( 1 ), collapse = ";" )
    out$populations <- join( lapply( wanted, intersect, can ) )
    out$not.gated <- join( lapply( wanted, setdiff, can ) )
    out <- out[ nzchar( out$populations ), c( "preset", "tissue", "populations", "not.gated", "source" ) ]
    rownames( out ) <- NULL
    out
}
