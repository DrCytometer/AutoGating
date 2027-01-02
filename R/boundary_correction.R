# boundary_correction.R
#
# Moves single cells near a one-marker threshold to the other side when their
# other lineage markers show that they belong there.
#
# The main case is CD19.  A threshold on it separates the B cells from everything else.  Where CD19 is
# dim, some B cells fall below it and are gated as dendritic cells, which share
# HLA-DR (MHC class II) with them and are far fewer.  Lowering the threshold
# would lose dendritic cells.  The other markers of the panel tell the two
# apart, so the cells near the threshold are compared with cells that lie
# clearly on either side of it.  T cells with dim CD3 among the innate lymphoid
# cells are treated the same way.
#
#
#   1. Examples are the cells of named populations (B cells, T cells,
#      conventional and plasmacytoid dendritic cells, monocytes, ...) outside a
#      band around the threshold.  The band runs from half way between the
#      median of the gate to be cleaned (or of B cells, for CD3) and the threshold, to half way between
#      the threshold and the median of the positive population.  Cells that
#      belong to no named population are not used: the missed cells collect
#      among them.
#   2. Each population is described by its mean on the lineage markers, all by
#      one covariance matrix, the average of theirs (linear discriminant
#      analysis).  Every population has the same weight, whatever its size.
#      The marker of the threshold is left out, as the examples were chosen on it.
#   3. A cell of the gate that lies in the band moves to the positive population
#      when that fits ag.correction$odds times better than every other one.
#   4. Doublets of two cell types lie between them.  Artificial doublets, sums of
#      the signals of two example cells, are further populations; a cell that
#      fits one of them best by the same factor stays where it is.
#
# Cells only ever move from the gate to the positive population, never back:
# natural killer T cells, for example, differ from natural killer cells in CD3
# alone.
#
# The description is calculated when the model is trained, on the pooled training
# samples of a batch, stored in the model (boundary.corrections) and applied to
# each sample unchanged.  The moved cells change sides at the gate of the
# threshold, so every population below follows.


# marker      channels with a threshold that can be corrected, the first stained one
# to          population on the positive side
# to.parts    its parts, described one by one where they are gated
# rest        parts of which the first stands for the cells in none of the parts, where none of these is gated
# from        populations that lose the cells
# negative    population that shows where negative cells lie, where not those of from
ag.corrected.cuts <- list(
    CD19 = list( marker = "CD19", to = "B cell", to.parts = character( 0 ), from = c( "DC", "pDC", "cDC" ) ),
    CD3  = list( marker = "CD3", to = "T cell", to.parts = c( "CD4", "CD4 Tconv", "CD8", "gd T cell" ), rest = c( "CD4", "CD4 Tconv" ), from = "ILC", negative = "B cell" )
)

# Populations that can be examples of the cells on the negative side.
ag.correction.examples <- c( "cDC", "pDC", "NK", "ILC", "CD14 Monocyte", "CD14+CD16+ Monocyte", "CD16 Monocyte", "Monocyte",
                             "Macrophage", "Basophil", "Mast cell", "Neutrophil", "Eosinophil", "HSC" )

# Lineage markers that the cells are compared on.  Activation and memory markers
# are left out, as they differ between the cells of one type, and so are HLA-DR
# and MHC class II, which B cells and dendritic cells share.
ag.correction.markers <- c( "FSC-A", "SSC-A", "CD1c", "CD2", "CD3", "CD4", "CD5", "CD7", "CD8", "CD11b", "CD11c", "CD14", "CD15",
                            "CD16", "CD19", "CD20", "CD21", "CD22", "CD23", "CD24", "CD28", "CD33", "CD34", "CD56", "CD64", "CD66b",
                            "CD79b", "CD90", "CD90.2", "CD103", "CD117", "CD123", "CD127", "CD141", "CD161", "CD163", "CD172a", "CD303",
                            "CD304", "CD335", "CD337", "NKp46", "NKp30", "B220", "CXCR5", "FceRIa", "IgD", "IgE", "IgM", "TCRab",
                            "TCRbeta", "TCRgd", "TCR Va7.2", "TCR Va24-Ja18", "TCR Vd1", "TCR Vd2", "TCR Vg9", "NK1.1", "CD49b",
                            "F4/80", "Gr-1", "Ly6C", "Ly6G", "PDCA-1", "Siglec F", "Siglec H", "XCR1", "CLEC9A", "CX3CR1" )

# odds          how many times better a population has to fit
# min.examples  fewest example cells of a population
# max.examples  most example cells used of a population
# trim          fraction of the outermost example cells left out
# doublets      artificial doublets of each pair of populations
ag.correction <- list(
    odds         = 10,
    min.examples = 20L,
    max.examples = 20000L,
    trim         = 0.02,
    doublets     = 200L
)


#' Move B cells and T cells that a dim marker left in the wrong gate
#'
#' @title Set Boundary Correction
#'
#' @description
#' Some B cells carry too little CD19 to lie above its threshold, and are
#' gated as dendritic cells.  With this correction, each cell of the dendritic
#' cell gates near the CD19 threshold is compared with the cells that lie
#' clearly on either side of it, on the other lineage markers of the panel.
#' It is moved to the B cells when it looks like one of them, by a factor of
#' 10 or more.  Cells that look like a doublet of two cell types stay where they
#' are.  No cell is moved out of the B cells, and no threshold changes.
#'
#' T cells with dim CD3 are moved out of the innate lymphoid cells (ILC) in the same way.
#' This needs T cells, B cells and ILC among the populations, and markers such as
#' CD4, CD8, CD28 or a T cell receptor.
#'
#' It is off by default.  For the dendritic cells it needs, in human or mouse:
#' \itemize{
#'   \item a threshold on CD19, with the B cells above it and the dendritic cells below
#'   \item conventional or plasmacytoid dendritic cells among the populations
#'   \item other lineage markers that differ between B cells and dendritic cells, such
#'     as CD20, CD21, IgD, CD11c, CD1c or CD123
#' }
#' It helps where CD19 separates badly.  B cells that carry little of every B cell
#' marker, such as plasma cells, are not found by it.
#'
#' @details
#' The comparison is a linear discriminant analysis with equal weight for each
#' cell type.  It is calculated by \code{\link{define.gates}} on the pooled training
#' samples, or on those of each batch with \code{\link{define.gates.by.batch}},
#' and applied unchanged to every sample by \code{\link{run.autogating}}.
#' \code{\link{boundary.correction.table}} lists what it used and how many cells
#' it moved.  The number of cells moved in each sample is in the gating status
#' of the gate with the threshold.  The correction is saved in the
#' \code{.agmodel} file.  Honeychrome does not apply it.
#'
#' @param model Gating model.
#' @param correct Logical.  Switch the correction on or off.
#'
#' @return The model.  When a model that is trained already is switched on, its
#'   thresholds are kept and \code{\link{define.gates}} adds the correction.
#'
#' @examples
#' \dontrun{
#' model  <- set.boundary.correction( model )
#' model  <- define.gates( fcs.setup, ap, model )
#' boundary.correction.table( model )
#' gating <- run.autogating( fcs.setup, model, ap )
#' }
#'
#' @seealso \code{\link{define.gates}}, \code{\link{boundary.correction.table}}
#'
#' @export
set.boundary.correction <- function( model, correct = TRUE ) {
    if ( !is.logical( correct ) || length( correct ) != 1L || is.na( correct ) )
        stop( "Give TRUE or FALSE for the boundary correction.", call. = FALSE )
    model$application$boundary.correction <- if ( correct ) TRUE
    if ( !correct ) model$boundary.corrections <- NULL
    model
}


#' Gate and populations of a boundary correction
#'
#' @title Correction Places
#'
#' @description
#' Finds the gate whose threshold on the marker has the positive population on
#' one side and the populations to be cleaned on the other.
#'
#' @param model Gating model.
#' @param cut Entry of \code{ag.corrected.cuts}.
#'
#' @return List with gate, axis, channel, leave and enter (populations of the
#'   gate), to (key) and from (keys); a character string with the reason when the model has no
#'   such gate.
#'
#' @keywords internal
correction.places <- function( model, cut ) {
    by.name <- gates.by.name( model$gate.definitions )
    keys <- population.keys( model$gate.definitions )
    named <- function( wanted ) keys[ match( wanted, key.cell.types( keys, by.name ), nomatch = 0L ) ]
    to <- named( cut$to )
    from <- named( cut$from )
    if ( length( to ) == 0L ) return( sprintf( "there is no population named %s", cut$to ) )
    if ( length( from ) == 0L ) return( sprintf( "there is no population named %s", paste( cut$from, collapse = " or " ) ) )
    antigen <- function( channel ) model$channel.map[[ channel ]] %||% channel
    on.marker <- function( key, side ) Filter( function( cond )
        cond$side == side && plain.label( antigen( cond$channel ) ) %in% plain.label( cut$marker ), population.conditions( key, by.name ) )
    above <- on.marker( to, "+" )
    for ( a in above ) {
        below <- lapply( from, function( key ) Filter( function( b ) b$gate == a$gate && b$axis == a$axis, on.marker( key, "-" ) ) )
        here <- lengths( below ) > 0L
        if ( !any( here ) ) next
        return( list( gate = a$gate, axis = a$axis, channel = a$channel, leave = below[ here ][[ 1L ]][[ 1L ]]$population,
                      enter = a$population, to = to, from = from[ here ] ) )
    }
    sprintf( "no threshold on %s divides %s from %s", paste( cut$marker, collapse = " or " ), cut$to, paste( cut$from, collapse = " or " ) )
}


#' Cell types that populations are named after
#'
#' @title Population Cell Types
#'
#' @param keys Population keys.
#' @param by.name Gate definitions by name.
#'
#' @return Cell type of each key: its population name, or the cell type that
#'   the name is another name of.
#'
#' @keywords internal
key.cell.types <- function( keys, by.name ) {
    names <- vapply( keys, function( k ) parse.population.key( k, by.name )[ 2L ], character( 1 ), USE.NAMES = FALSE )
    other <- rbind( cell.type.aliases( "human" ), cell.type.aliases( "mouse" ) )
    hit <- match( tolower( names ), tolower( other$alias ) )
    ifelse( is.na( hit ), names, other$cell_type[ hit ] )
}


#' Events of a population in a gating result
#' @title Key Events
#' @param result Gating result.
#' @param key Population key.
#' @param by.name Gate definitions by name.
#' @return Row indices.
#' @keywords internal
key.events <- function( result, key, by.name ) {
    at <- parse.population.key( key, by.name )
    result$events[[ at[ 1L ] ]][[ at[ 2L ] ]] %||% integer( 0 )
}


#' Mean of each population and their average covariance
#'
#' @title Population Centres
#'
#' @param X Matrix of cells by markers.
#' @param members List of row indices, one entry per population.
#'
#' @return List with means (populations by markers) and covariance.
#'
#' @keywords internal
population.centres <- function( X, members ) {
    p <- ncol( X )
    ridge <- diag( 1e-6, p )
    kept <- lapply( members, function( i ) {
        x <- X[ i, , drop = FALSE ]
        if ( nrow( x ) < 5L * p ) return( x )
        d <- stats::mahalanobis( x, apply( x, 2L, stats::median ), stats::cov( x ) + ridge )
        x[ d <= stats::quantile( d, 1 - ag.correction$trim ), , drop = FALSE ]
    } )
    list( means = do.call( rbind, lapply( kept, colMeans ) ),
          covariance = Reduce( `+`, lapply( kept, stats::cov ) ) / length( kept ) + ridge )
}


#' How well each population fits each cell
#'
#' @title Population Fit
#'
#' @param centres Result of \code{\link{population.centres}}.
#' @param X Matrix of cells by the same markers.
#'
#' @return Matrix of cells by populations: log density up to a constant.
#'
#' @keywords internal
population.fit <- function( centres, X ) {
    R <- chol( centres$covariance )
    z <- backsolve( R, t( X ), transpose = TRUE )
    m <- backsolve( R, t( centres$means ), transpose = TRUE )
    out <- crossprod( z, m ) - rep( 0.5 * colSums( m^2 ), each = ncol( z ) )
    dimnames( out ) <- list( NULL, rownames( centres$means ) )
    out
}


#' Artificial doublets
#'
#' @title Artificial Doublets
#'
#' @description
#' Adds the signals of two cells of different populations on the raw scale.
#'
#' @param X Matrix of cells by markers on the display scale.
#' @param members List of row indices, one entry per population.
#' @param transforms Named list channel -> transform parameters.
#' @param n Doublets of each pair.
#'
#' @return List with data (doublets by markers) and members (rows of each pair).
#'
#' @keywords internal
artificial.doublets <- function( X, members, transforms, n = ag.correction$doublets ) {
    scales <- lapply( stats::setNames( nm = colnames( X ) ), function( ch ) make.transform( transforms[[ ch ]] ) )
    change <- function( x, way ) {
        for ( ch in colnames( x ) ) x[ , ch ] <- scales[[ ch ]][[ way ]]( x[ , ch ] )
        x
    }
    pairs <- utils::combn( length( members ), 2L )
    one <- function( i ) X[ i[ sample.int( length( i ), n, replace = TRUE ) ], , drop = FALSE ]
    data <- lapply( seq_len( ncol( pairs ) ), function( j )
        change( change( one( members[[ pairs[ 1L, j ] ]] ), "inverse" ) + change( one( members[[ pairs[ 2L, j ] ]] ), "inverse" ), "forward" ) )
    list( data = do.call( rbind, data ),
          members = stats::setNames( split( seq_len( n * ncol( pairs ) ), rep( seq_len( ncol( pairs ) ), each = n ) ),
                                     paste( names( members )[ pairs[ 1L, ] ], names( members )[ pairs[ 2L, ] ], sep = " + " ) ) )
}


#' Calculate a boundary correction
#'
#' @title Train Boundary Correction
#'
#' @param model Gating model.
#' @param result Gating result on the training events, without correction.
#' @param data Event matrix of the training events.
#' @param cut Entry of \code{ag.corrected.cuts}.
#' @param seed Seed of the example cells and doublets.
#'
#' @return The correction: gate, axis, channel, leave, enter, to, from, band
#'   (distance below and above the threshold), channels, positive (names of the
#'   populations on the positive side), examples (number of example cells of each population), and singlets and
#'   doublets (\code{\link{population.centres}}).  A character string with the
#'   reason when it cannot be calculated.
#'
#' @keywords internal
train.boundary.correction <- function( model, result, data, cut, seed = 0L ) {
    at <- correction.places( model, cut )
    if ( is.character( at ) ) return( at )
    by.name <- gates.by.name( model$gate.definitions )
    boundary <- result$boundaries[[ at$gate ]]
    if ( length( boundary ) == 0L ) return( sprintf( "gate '%s' has no boundary", at$gate ) )
    antigen <- vapply( colnames( data ), function( ch ) as.character( model$channel.map[[ ch ]] %||% ch ), character( 1 ) )
    channels <- setdiff( colnames( data )[ plain.label( antigen ) %in% plain.label( ag.correction.markers ) ], at$channel )
    if ( length( setdiff( channels, c( "FSC-A", "SSC-A" ) ) ) < 2L ) return( "the panel has too few other lineage markers" )

    keys <- population.keys( model$gate.definitions )
    types <- key.cell.types( keys, by.name )
    match.key <- function( type ) keys[ match( type, types, nomatch = 0L ) ]
    distance <- threshold.distance( effective.gate.def( by.name[[ at$gate ]], by.name ), boundary, at$axis, data )
    gate <- unique( unlist( lapply( at$from, key.events, result = result, by.name = by.name ) ) )
    positive <- key.events( result, at$to, by.name )
    if ( min( length( gate ), length( positive ) ) < ag.correction$min.examples ) return( "too few cells" )
    negative <- if ( is.null( cut$negative ) ) gate else key.events( result, match.key( cut$negative ), by.name )
    if ( length( negative ) < ag.correction$min.examples ) return( sprintf( "too few cells of %s", cut$negative ) )
    band <- c( stats::median( distance[ negative ] ), stats::median( distance[ positive ] ) ) / 2

    of.type <- function( wanted ) {
        found <- keys[ match( wanted, types, nomatch = 0L ) ]
        stats::setNames( lapply( found, key.events, result = result, by.name = by.name ), intersect( wanted, types ) )
    }
    beyond <- function( cells, side ) Filter( function( i ) length( i ) >= ag.correction$min.examples, lapply( cells, side ) )
    above <- function( i ) i[ distance[ i ] > band[ 2L ] ]
    below <- function( i ) i[ distance[ i ] < band[ 1L ] ]
    parts <- of.type( cut$to.parts )
    if ( length( parts ) && !any( cut$rest %in% names( parts ) ) )
        parts[[ cut$rest[ 1L ] ]] <- setdiff( positive, unlist( parts ) )
    yes <- beyond( parts, above )
    if ( length( yes ) == 0L ) yes <- beyond( of.type( cut$to ), above )
    no <- beyond( of.type( setdiff( c( ag.correction.examples, "T cell", "B cell" ), cut$to ) ), below )
    own <- intersect( names( no ), setdiff( cut$from, "DC" ) )
    if ( length( yes ) == 0L ) return( sprintf( "too few clear cells of %s", cut$to ) )
    if ( length( own ) == 0L ) return( sprintf( "too few clear cells of %s", paste( setdiff( cut$from, "DC" ), collapse = " or " ) ) )

    members <- c( yes, no )
    seeded.call( seed, function() {
        members <- lapply( members, function( i ) if ( length( i ) > ag.correction$max.examples ) i[ sample.int( length( i ), ag.correction$max.examples ) ] else i )
        rows <- unlist( members, use.names = FALSE )
        X <- data[ rows, channels, drop = FALSE ]
        at.rows <- split( seq_along( rows ), factor( rep( names( members ), lengths( members ) ), levels = names( members ) ) )
        two <- artificial.doublets( X, at.rows, model$transforms )
        c( at, list( band = band, channels = channels, positive = names( yes ), examples = lengths( members ),
                     singlets = population.centres( X, at.rows ),
                     doublets = population.centres( rbind( X, two$data ), c( at.rows, lapply( two$members, `+`, nrow( X ) ) ) ) ) )
    } )
}


#' Cells that a boundary correction moves
#'
#' @title Corrected Cells
#'
#' @param correction Result of \code{\link{train.boundary.correction}}.
#' @param gate.defs List of gate definitions.
#' @param result Gating result without correction.
#' @param data Event matrix.
#'
#' @return List with gate, leave, enter, rows (the cells to move), near (number of cells in
#'   the band) and doublets (number left because they look like one).
#'
#' @keywords internal
corrected.cells <- function( correction, gate.defs, result, data ) {
    by.name <- gates.by.name( gate.defs )
    out <- c( correction[ c( "gate", "leave", "enter" ) ], list( rows = integer( 0 ), near = 0L, doublets = 0L ) )
    boundary <- result$boundaries[[ correction$gate ]]
    rows <- unique( unlist( lapply( correction$from, key.events, result = result, by.name = by.name ) ) )
    if ( length( boundary ) == 0L || length( rows ) == 0L || !all( correction$channels %in% colnames( data ) ) ) return( out )
    distance <- threshold.distance( effective.gate.def( by.name[[ correction$gate ]], by.name ), boundary, correction$axis,
                                    data[ rows, , drop = FALSE ] )
    rows <- rows[ distance >= correction$band[ 1L ] ]
    out$near <- length( rows )
    if ( length( rows ) == 0L ) return( out )
    X <- data[ rows, correction$channels, drop = FALSE ]
    best <- function( fit, of ) do.call( pmax, lapply( of, function( p ) fit[ , p ] ) )
    fit <- population.fit( correction$singlets, X )
    move <- best( fit, correction$positive ) - best( fit, setdiff( colnames( fit ), correction$positive ) ) > log( ag.correction$odds )
    fit <- population.fit( correction$doublets, X )
    single <- rownames( correction$singlets$means )
    doublet <- best( fit, setdiff( colnames( fit ), single ) ) - best( fit, single ) > log( ag.correction$odds )
    out$rows <- sort( rows[ move & !doublet ] )
    out$doublets <- sum( move & doublet )
    out
}


#' Corrections calculated on the training events
#'
#' @title Record Boundary Corrections
#'
#' @description
#' Calculates the corrections of a model that has them switched on
#' (\code{\link{set.boundary.correction}}) and applies them to the gating result of
#' the training events.  A message tells how many cells moved, or why there is no
#' correction.
#'
#' @param model Gating model.
#' @param result Gating result on the training events, without correction.
#' @param ts Training set (\code{\link{training.set}}).
#'
#' @return List with model (corrections in \code{boundary.corrections}) and
#'   result.
#'
#' @keywords internal
record.boundary.corrections <- function( model, result, ts ) {
    model$boundary.corrections <- NULL
    if ( !isTRUE( model$application$boundary.correction ) ) return( list( model = model, result = result ) )
    stored <- list()
    for ( name in names( ag.corrected.cuts ) ) {
        cut <- ag.corrected.cuts[[ name ]]
        correction <- train.boundary.correction( model, result, ts$data, cut, ts$seed %||% 0L )
        if ( is.character( correction ) ) {
            message( sprintf( "No boundary correction at the %s threshold: %s.", name, correction ) )
            next
        }
        moved <- corrected.cells( correction, model$gate.definitions, result, ts$data )
        correction$training <- list( near = moved$near, moved = length( moved$rows ), doublets = moved$doublets )
        stored[[ name ]] <- correction
        message( sprintf( "Boundary correction at the %s threshold: %d of %d cells of %s near it moved to %s.", name,
                          length( moved$rows ), moved$near, paste( population.names( correction$from ), collapse = ", " ), population.names( correction$to ) ) )
    }
    if ( length( stored ) == 0L ) return( list( model = model, result = result ) )
    model$boundary.corrections <- stored
    list( model = model, result = corrected.result( stored, model$gate.definitions, result, ts$data, ts$tissue ) )
}


#' Gating result with the corrected cells on their new side
#'
#' @title Result with Corrected Cells
#'
#' @description
#' Moves the cells at the gate of the threshold and selects every population
#' again with the boundaries of \code{result}.
#'
#' @param corrections List of corrections.
#' @param gate.defs List of gate definitions.
#' @param result Gating result without correction.
#' @param data Event matrix.
#' @param tissue,axis.limits,transforms See \code{\link{run.gating}}.
#'
#' @return Gating result; the status of each gate with moved cells says how many.
#'
#' @keywords internal
corrected.result <- function( corrections, gate.defs, result, data, tissue = NULL, axis.limits = NULL, transforms = NULL ) {
    found <- lapply( unname( corrections ), corrected.cells, gate.defs = gate.defs, result = result, data = data )
    for ( i in seq_along( found )[ -1L ] )
        found[[ i ]]$rows <- setdiff( found[[ i ]]$rows, unlist( lapply( found[ seq_len( i - 1L ) ], `[[`, "rows" ) ) )
    found <- Filter( function( f ) length( f$rows ) > 0L, found )
    if ( length( found ) == 0L ) return( result )
    status <- result$status
    for ( f in found ) {
        text <- sprintf( "%d of %d cells near the threshold moved to %s by their other markers", length( f$rows ), f$near, f$enter )
        said <- status[[ f$gate ]]$message %||% ""
        status[[ f$gate ]]$message <- paste( c( if ( nzchar( said ) ) said, text ), collapse = "; " )
    }
    out <- run.gating( gate.defs, data, reference = result$boundaries, default.mode = "fixed", tissue = tissue,
                       axis.limits = axis.limits, transforms = transforms, moved = found )
    out$status <- status
    out
}


#' Names of populations without their gates
#' @title Population Names
#' @param keys Population keys.
#' @return Character vector.
#' @keywords internal
population.names <- function( keys ) sub( "^.*/", "", unlist( keys ) )


#' What a boundary correction used and did
#'
#' @title Boundary Correction Table
#'
#' @param model Trained gating model with \code{\link{set.boundary.correction}}
#'   switched on, or a list of such models named by batch.
#'
#' @return \code{data.frame} with one row per corrected threshold (and batch):
#'   gate, channel, from (populations that lose cells), to, near (training cells of these
#'   populations near the threshold), moved, doublets (cells that would have moved but
#'   look like a doublet), examples (cell types compared, with their number of
#'   cells) and markers.  No rows when there is no correction.
#'
#' @seealso \code{\link{set.boundary.correction}}
#'
#' @export
boundary.correction.table <- function( model ) {
    if ( is.batch.models( model ) ) {
        rows <- lapply( names( model ), function( b ) {
            t <- boundary.correction.table( model[[ b ]] )
            cbind( batch = rep( b, nrow( t ) ), t )
        } )
        return( do.call( rbind, rows ) )
    }
    empty <- data.frame( gate = character( 0 ), channel = character( 0 ), from = character( 0 ), to = character( 0 ), near = integer( 0 ),
                         moved = integer( 0 ), doublets = integer( 0 ), examples = character( 0 ), markers = character( 0 ) )
    rows <- lapply( unname( model$boundary.corrections ), function( b ) data.frame(
        gate = b$gate, channel = b$channel, from = paste( population.names( b$from ), collapse = ", " ), to = population.names( b$to ),
        near = b$training$near, moved = b$training$moved, doublets = b$training$doublets,
        examples = paste( names( b$examples ), b$examples, collapse = ", " ), markers = paste( b$channels, collapse = ", " ) ) )
    do.call( rbind, c( list( empty ), rows ) )
}


#' Boundary corrections as they are written to a model file
#' @title Corrections to JSON
#' @param corrections List of corrections.
#' @return List with file keys.
#' @keywords internal
corrections.to.json <- function( corrections ) lapply( corrections, function( b ) {
    centres <- function( x ) list( populations = as.list( rownames( x$means ) ), means = unname( x$means ), covariance = unname( x$covariance ) )
    list( gate = b$gate, axis = b$axis, channel = b$channel, leave = b$leave, enter = b$enter, to = b$to, from = as.list( unname( b$from ) ),
          band = as.list( unname( b$band ) ), channels = as.list( b$channels ), positive = as.list( b$positive ), examples = as.list( b$examples ),
          singlets = centres( b$singlets ), doublets = centres( b$doublets ), training = b$training )
} )


#' Boundary corrections read from a model file
#' @title Corrections from JSON
#' @param corrections List as parsed from JSON.
#' @return List of corrections.
#' @keywords internal
corrections.from.json <- function( corrections ) lapply( json.object( corrections ), function( b ) {
    for ( key in c( "from", "channels", "positive" ) ) b[[ key ]] <- as.character( unlist( b[[ key ]] ) )
    b$band <- as.numeric( unlist( b$band ) )
    b$examples <- unlist( b$examples )
    square <- function( x ) matrix( as.numeric( unlist( x ) ), ncol = length( b$channels ), byrow = TRUE )
    for ( key in c( "singlets", "doublets" ) ) {
        x <- b[[ key ]]
        means <- square( x$means )
        rownames( means ) <- as.character( unlist( x$populations ) )
        b[[ key ]] <- list( means = means, covariance = square( x$covariance ) )
    }
    b
} )


#' Keep the boundary corrections that fit the scales of the data
#'
#' @title Matching Corrections
#'
#' @description
#' The markers are compared on their display scales.  A correction calculated on
#' other scales than those of the data is left out.
#'
#' @param model Gating model.
#' @param transforms Named list channel -> transform parameters of the data.
#'
#' @return List with model and messages.
#'
#' @keywords internal
matching.corrections <- function( model, transforms ) {
    fits <- vapply( model$boundary.corrections, function( b ) all( vapply( b$channels, function( ch )
        ch %in% names( transforms ) && same.transform( model$transforms[[ ch ]], transforms[[ ch ]] ), logical( 1 ) ) ), logical( 1 ) )
    if ( all( fits ) ) return( list( model = model, messages = character( 0 ) ) )
    model$boundary.corrections <- if ( any( fits ) ) model$boundary.corrections[ fits ]
    list( model = model, messages = sprintf( "The boundary correction at the %s threshold was calculated on other axis transforms and is left out: train the gates on these data.",
                                             names( fits )[ !fits ] ) )
}
