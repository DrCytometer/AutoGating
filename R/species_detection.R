# species_detection.R
#
# Species of the samples from the marker list.
#
# inst/extdata/species_markers.csv lists markers that are stained in panels of
# one species, with a weight:
#   3   antigens or alleles of one species only (NK1.1, Ly6G, CD45RA, HLA-DR)
#   2   markers seldom stained in the other species (CD14, B220)
#   1   markers more usual in one species, such as those that define its memory
#       T cells (CD44 and CD62L in mouse, CCR7 and CD27 in human)
# Names are compared as by plain.marker().  The score is the difference between
# the human and the mouse weights over their sum, from -1 (every weight is for
# mouse) to 1 (every weight is for human).

# min.weight: smallest difference between the two sums that decides the species;
# spelling: weight of the gene's spelling, Foxp3 in mouse, FoxP3 or FOXP3 in human, which
# only decides when no other marker does.
ag.species.score <- list(
    min.weight = 1,
    spelling   = 1
)


#' Species that a marker list belongs to
#'
#' @title Detect Species
#'
#' @description
#' Scores how human or mouse the stained markers are.
#'
#' @inheritParams stained.channels
#' @param table Marker weights: a data frame with \code{marker},
#'   \code{species} and \code{weight}.
#'
#' @return List: \code{species} ("human", "mouse", or \code{NA} when the markers
#'   do not decide), \code{score} (-1 mouse to 1 human, \code{NA} without a
#'   marker that tells), and \code{human} and \code{mouse}, the markers that
#'   count for each, those of most weight first.
#'
#' @examples
#' detect.species( c( "CD3", "CD4", "NK1.1", "F4/80" ) )$species
#'
#' @export
detect.species <- function( channel.map, panel = NULL,
                            table = utils::read.csv( system.file( "extdata", "species_markers.csv", package = "AutoGating" ),
                                                     stringsAsFactors = FALSE ) ) {
    stained <- names( stained.channels( channel.map, panel ) )
    table <- table[ plain.marker( table$marker ) %in% stained, , drop = FALSE ]
    table <- table[ !duplicated( plain.marker( table$marker ) ), , drop = FALSE ]
    table <- table[ order( -table$weight ), , drop = FALSE ]
    if ( nrow( table ) == 0L ) {
        names <- unlist( strsplit( unlist( channel.map ), "_", fixed = TRUE ) )
        spelled <- c( mouse = any( grepl( "^Foxp3\\b", names ) ), human = any( grepl( "^(FOX|Fox)P3\\b", names ) ) )
        if ( sum( spelled ) == 1L )
            table <- data.frame( marker = c( mouse = "Foxp3", human = "FOXP3" )[[ names( which( spelled ) ) ]],
                                 species = names( which( spelled ) ), weight = ag.species.score$spelling )
    }
    of <- function( s ) table[ table$species == s, , drop = FALSE ]
    human <- of( "human" )
    mouse <- of( "mouse" )
    difference <- sum( human$weight ) - sum( mouse$weight )
    list( species = if ( abs( difference ) < ag.species.score$min.weight ) NA_character_
                    else if ( difference > 0 ) "human" else "mouse",
          score = if ( nrow( table ) ) difference / sum( table$weight ) else NA_real_,
          human = human$marker, mouse = mouse$marker )
}
