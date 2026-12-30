# 07a_published_tests.R
#
# The published tests of Golden et al. (Nat Commun 2025, Fig. 2a) applied to
# the authors' frequency table, following the data preparation and
# statistics of their repository (github.com/betts-lab/hpap-tissue-citeseq:
# figures/greg_flow_data/greg_flow_minimal.R and figures/fig2_v1.R).  The
# result is the reference for "published findings" in 07_statistics.R.
#
# Preparation, as the authors': fresh samples; thymus, mixed pLN, PBMC,
# whole blood and islet supernatant removed; Tnaive columns dropped, Tnaive1
# named "Tn" and Tnaive1- "Tnl"; values below 0.01 set to 0.005; for 16
# populations that differed between researchers A and D, researcher A's
# values removed.
#
# Tests, per population and tissue pool (pLN, mLN, spleen), every sample a
# data point: robust one-way ANOVA contrasts (WRS2::lincon, 10% trimmed
# means, Hochberg adjustment over the three contrasts), or, for populations
# correlated with cold ischaemia time (Spearman |rho| >= 0.3 in ND samples
# outside the spleen), ANCOVA on cold ischaemia with Tukey contrasts.  There
# is no adjustment across populations.
#
# Needs Lineage_MasterV3.csv (cfg$data.dir/cfg$authors.csv) and the authors'
# Donor_Metadata.csv (cfg$donor.metadata; columns donor, cold_ischemia; in
# the repository under figures/greg_flow_data).
#
# Writes cfg$compare.dir/cfg$published.tests: population, tissue, test,
# samples and 10% trimmed mean per group, p-value of each contrast,
# whether any is at most 0.05 (sig.05) or below 0.01 (fig2a.filter, the
# rule of the published heatmap), and the direction of the significant
# contrasts (first group relative to second).
#
# Run in R from the scripts folder:
#   source( "07a_published_tests.R" )

source( "compare_config.R" )

d <- utils::read.csv( file.path( cfg$data.dir, cfg$authors.csv ), check.names = FALSE, stringsAsFactors = FALSE )
meta <- utils::read.csv( cfg$donor.metadata, check.names = FALSE, stringsAsFactors = FALSE )
metric.cols <- names( d )[ match( "CD45+", names( d ) ):match( "CD4 Tnaive1- CD127+", names( d ) ) ]

# ---- Preparation ------------------------------------------------------------------

d <- d[ d$`Fresh/Thawed` == "fresh" & !( d$Tissue %in% c( "Thymus", "pLN_mix_pLN", "PBMC", "Islet_Sup", "Whole_Blood" ) ), ]
d$pool <- ifelse( grepl( "_pLN$", d$Tissue ), "pLN", ifelse( grepl( "_mLN$", d$Tissue ), "mLN", d$Tissue ) )
d$cold.ischaemia <- meta$cold_ischemia[ match( d$`HPAP Donor`, meta$donor ) ]

metric.cols <- metric.cols[ !grepl( "Tnaive( |$)", metric.cols ) ]
values <- sapply( metric.cols, function( m ) {
    v <- suppressWarnings( as.numeric( sub( "%$", "", d[[ m ]] ) ) )
    v[ !is.na( v ) & v < 0.01 ] <- 0.005
    v
} )
population <- trimws( metric.cols )
population <- gsub( "Tnaive1", "Tn", gsub( "Tnaive1-", "Tnl", population ) )
population <- sub( " \\(%CD45\\+?\\)", "", population )
population <- sub( " \\(%T cells\\)", " T cells", population )
colnames( values ) <- population

researcher.filter <- c( "CD4 Mem PD1+", "CD4 Tcm PD1+", "CD4 Tem PD1+", "CD4 Temra PD1+", "CD4 Tn PD1+",
                        "CD4 Tnl PD1+", "CD4 Tem HLA-DR+", "CD4 Temra HLA-DR+", "CD4 Tcm HLA-DR+",
                        "CD8 Temra HLA-DR+", "CD4 Tem HLA-DR+ CD38+", "CD4 Temra HLA-DR+ CD38+",
                        "CD4 Tcm HLA-DR+ CD38+", "CD8 Temra HLA-DR+ CD38+", "CD4 Tcm CD25+", "CD4 Tnl CD25+" )
stopifnot( all( researcher.filter %in% population ) )
values[ d$Staining_Flow_Researcher == "A", researcher.filter ] <- NA

# ---- Populations tested and populations adjusted for cold ischaemia -----------------

ci <- !is.na( d$cold.ischaemia ) & d$`Disease Status` == "ND" & d$Tissue != "Spleen"
rho <- apply( values[ ci, ], 2, function( v )
    suppressWarnings( signif( stats::cor( v, d$cold.ischaemia[ ci ], method = "spearman", use = "complete.obs" ), 2 ) ) )
cold.populations <- population[ !is.na( rho ) & abs( rho ) >= 0.3 ]

# Populations the authors leave out: naive CD27/CD127 states (no variance)
# and the Memory-Exp states.
ignore <- "^(CD. Tn CD127.CD27.|CD. Tn CD27.|CD. Tn CD127.|CD. Tnl CD127\\+CD27\\+|CD. Mem CD.*|CD. Mem .*\\+)$"
tested <- population[ !grepl( ignore, population ) ]

# ---- Tests ------------------------------------------------------------------------

trimmed <- function( v ) mean( v, trim = 0.1, na.rm = TRUE )
contrast.name <- function( a, b ) paste( sort( c( a, b ) ), collapse = "_" )

test.population <- function( p, pool ) {
    x <- data.frame( value = values[ d$pool == pool, p ], cold.ischaemia = d$cold.ischaemia[ d$pool == pool ],
                     group = d$`Disease Status`[ d$pool == pool ] )
    x$group <- factor( x$group, levels = unique( x$group ) )
    by.group <- function( f ) vapply( c( "ND", "AAb+", "T1D" ), function( g ) f( x$value[ x$group == g ] ), 0 )
    n <- by.group( function( v ) sum( !is.na( v ) ) )
    m <- by.group( trimmed )
    ancova <- p %in% cold.populations
    pv <- tryCatch( {
        if ( ancova ) {
            g <- summary( multcomp::glht( stats::aov( value ~ cold.ischaemia + group, data = x ),
                                          linfct = multcomp::mcp( group = "Tukey" ) ) )
            pairs <- strsplit( names( g$test$coefficients ), " - " )
            stats::setNames( as.numeric( g$test$pvalues ), vapply( pairs, function( s ) contrast.name( s[ 1 ], s[ 2 ] ), "" ) )
        } else {
            cp <- WRS2::lincon( value ~ group, data = x, tr = 0.1 )$comp
            lv <- levels( x$group )
            stats::setNames( cp[ , 6 ], vapply( seq_len( nrow( cp ) ), function( i )
                contrast.name( lv[ cp[ i, 1 ] ], lv[ cp[ i, 2 ] ] ), "" ) )
        }
    }, error = function( e ) c( "AAb+_ND" = NA_real_, "ND_T1D" = NA_real_, "AAb+_T1D" = NA_real_ ) )
    data.frame( population = p, tissue = pool, test = if ( ancova ) "ancova" else "robust anova",
                n.ND = n[[ "ND" ]], n.AAb = n[[ "AAb+" ]], n.T1D = n[[ "T1D" ]],
                tmean.ND = m[[ "ND" ]], tmean.AAb = m[[ "AAb+" ]], tmean.T1D = m[[ "T1D" ]],
                p.AAb_ND = pv[[ "AAb+_ND" ]], p.T1D_ND = pv[[ "ND_T1D" ]], p.T1D_AAb = pv[[ "AAb+_T1D" ]],
                stringsAsFactors = FALSE )
}

set.seed( cfg$seed )
res <- do.call( rbind, lapply( c( "pLN", "mLN", "Spleen" ), function( pool )
    do.call( rbind, lapply( tested, test.population, pool = pool ) ) ) )

p.cols <- c( "p.AAb_ND", "p.T1D_ND", "p.T1D_AAb" )
res$complete <- stats::complete.cases( res[ p.cols ] )
res$min.p <- ifelse( res$complete, do.call( pmin, res[ p.cols ] ), NA )
res$sig.05 <- res$complete & res$min.p <= 0.05
res$fig2a.filter <- res$complete & res$min.p < 0.01
direction <- function( p, a, b ) ifelse( is.na( p ) | p > 0.05, "", ifelse( a > b, "up", "down" ) )
res$dir.AAb_ND  <- direction( res$p.AAb_ND, res$tmean.AAb, res$tmean.ND )
res$dir.T1D_ND  <- direction( res$p.T1D_ND, res$tmean.T1D, res$tmean.ND )
res$dir.T1D_AAb <- direction( res$p.T1D_AAb, res$tmean.T1D, res$tmean.AAb )

utils::write.csv( res, file.path( cfg$compare.dir, cfg$published.tests ), row.names = FALSE )
for ( pool in unique( res$tissue ) )
    message( sprintf( "%s: %d populations, %d with p <= 0.05 in a contrast, %d with p < 0.01", pool,
                      sum( res$tissue == pool ), sum( res$sig.05[ res$tissue == pool ] ),
                      sum( res$fig2a.filter[ res$tissue == pool ] ) ) )
