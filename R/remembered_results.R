# remembered_results.R
#
# Results of the density, mixture and spread calculations, kept while R runs.
# Converting and training a model asks for them again and again on the same cells:
# for each algorithm that is compared, each slope and each round of backgating.  The
# result depends on the arguments alone, so it is stored under a hash of them.
# Processes started from this one have their own store.

ag.remembered <- new.env( parent = emptyenv() )
ag.remembered$results <- new.env( parent = emptyenv() )
ag.remembered$count <- 0L
# A density takes about 8 kB; beyond this number the store is emptied.
ag.remembered$limit <- 20000L


#' Take a result from the store, or calculate and store it
#'
#' @title Remember a Result
#'
#' @param key List of everything the result depends on, with the name of the
#'   calculation.
#' @param result The calculation; evaluated only when it is not in the store.
#'
#' @return The result.
#'
#' @keywords internal
remember <- function( key, result ) {
    id <- rlang::hash( key )
    known <- ag.remembered$results[[ id ]]
    if ( !is.null( known ) ) return( known )
    force( result )
    if ( ag.remembered$count >= ag.remembered$limit ) forget.results()
    ag.remembered$results[[ id ]] <- result
    ag.remembered$count <- ag.remembered$count + 1L
    result
}


#' Empty the store of remembered results
#'
#' @title Forget Results
#'
#' @return \code{NULL}, invisibly.
#'
#' @keywords internal
forget.results <- function() {
    ag.remembered$results <- new.env( parent = emptyenv() )
    ag.remembered$count <- 0L
    invisible( NULL )
}
