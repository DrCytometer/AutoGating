# tableS4_pvalue_excess.R
#
# Supplementary Table 4: disease contrasts in the authors' table, under the
# authors' own test (07a_published_tests.R: each sample a data point,
# Hochberg adjustment across the three contrasts only) and under the
# donor-level mixed model used for every method here (07_statistics.R).
# Per tissue pool: tests, p-values at or below 0.05 and below 0.01 with the
# number expected if no population differed, the estimated fraction of
# non-null tests (1 - pi0, Storey's estimator at lambda = 0.5), and tests
# surviving Benjamini-Hochberg adjustment across all populations and
# contrasts (q <= 0.05).
#
# Inputs: hpap_published_tests.csv (scripts folder), stats/authors_mixed.csv
# (cfg$out.dir).  Output: figures_paper/TableS_pvalue_excess.csv.
# Run in R from the scripts folder: source( "figures_paper/tableS4_pvalue_excess.R" )

source( file.path( "figures_paper", "figure_theme.R" ) )

compare.dir <- if ( is.null( cfg$compare.dir ) ) "." else cfg$compare.dir
pub <- fread( file.path( compare.dir, "hpap_published_tests.csv" ) )
mixed <- fread( file.path( cfg$out.dir, "stats", "authors_mixed.csv" ) )[ grepl( "^disease:", design ) ]
mixed[ , pool := sub( "^disease:", "", design ) ]

storey.pi1 <- function( p, lambda = 0.5 ) 1 - min( 1, mean( p > lambda ) / ( 1 - lambda ) )
summarise.p <- function( p ) {
    p <- p[ !is.na( p ) ]
    data.table( tests = length( p ),
                p.05 = sum( p <= 0.05 ), expected.05 = round( 0.05 * length( p ), 1 ),
                p.01 = sum( p < 0.01 ), expected.01 = round( 0.01 * length( p ), 1 ),
                non.null = round( storey.pi1( p ), 2 ),
                bh.05 = sum( stats::p.adjust( p, "BH" ) <= 0.05 ) )
}

pools <- c( "pLN", "mLN", "Spleen" )
tab <- rbind(
    rbindlist( lapply( pools, function( pp ) cbind( test = "Authors' test, each sample a data point", pool = pp,
        summarise.p( unlist( pub[ tissue == pp, .( p.AAb_ND, p.T1D_ND, p.T1D_AAb ) ] ) ) ) ) ),
    rbindlist( lapply( pools, function( pp ) cbind( test = "Mixed model, donor random effect", pool = pp,
        summarise.p( mixed[ pool == pp, p ] ) ) ) ) )
fwrite( tab, file.path( paper.dir, "TableS_pvalue_excess.csv" ) )
print( tab )
