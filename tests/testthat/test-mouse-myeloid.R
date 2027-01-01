# Order and cuts of the mouse NK cell, monocyte and plasmacytoid dendritic cell gates.

channel.map <- function( markers ) stats::setNames( as.list( markers ), markers )
built <- function( types, markers ) {
    map <- channel.map( markers )
    plan <- plan.populations( types, map, species = "mouse" )
    list( plan = plan, model = suppressMessages( build.gating.model( plan, map, species = "mouse" ) ) )
}
markers.of <- function( plan, type ) plan$gate_markers[ plan$cell_type %in% type ]
parent.of <- function( plan, type ) {
    steps <- strsplit( plan$path[ plan$cell_type %in% type ], " > ", fixed = TRUE )[[ 1L ]]
    steps[ length( steps ) - 1L ]
}
lineage <- c( "CD45", "CD3", "CD19", "CD11b" )

test_that( "NK cells are gated on cells without CD64 or F4/80, as the panel has them", {
    for ( marker in c( "CD64", "F4/80" ) ) {
        plan <- built( "NK", c( lineage, "NK1.1", marker ) )$plan
        expect_equal( parent.of( plan, "NK" ), "Macrophage marker low" )
        expect_equal( markers.of( plan, "Macrophage marker low" ), paste0( marker, "-" ) )
    }
    plan <- built( "NK", c( lineage, "NK1.1" ) )$plan
    expect_false( "Macrophage marker low" %in% plan$cell_type )
    expect_equal( parent.of( plan, "NK" ), "Non-T non-B" )
} )

test_that( "eosinophils are kept out of NK cells and monocytes where Siglec F is stained", {
    plan <- built( c( "NK", "Monocyte" ), c( lineage, "NK1.1", "CD64", "Gr-1", "Ly6C", "Siglec F" ) )$plan
    expect_match( markers.of( plan, "NK" ), "Siglec F-", fixed = TRUE )
    expect_match( markers.of( plan, "Monocyte" ), "Siglec F-", fixed = TRUE )
} )

test_that( "Gr-1 intermediate monocytes are not gated as neutrophils", {
    map <- channel.map( c( lineage, "Gr-1", "Ly6C" ) )
    set.seed( 1 )
    n <- c( 3000, 3000, 2000, 1000, 1500 )
    means <- rbind( CD45 = rep( .7, 5 ), CD3 = c( .7, .2, .2, .2, .2 ), CD19 = c( .2, .7, .2, .2, .2 ), CD11b = c( .2, .2, .65, .6, .6 ),
                    `Gr-1` = c( .2, .2, .62, .38, .2 ), Ly6C = c( .2, .2, .25, .6, .15 ) )
    x <- sapply( rownames( means ), function( m ) rnorm( sum( n ), rep( means[ m, ], n ), 0.035 ) )
    model <- built( c( "Monocyte", "Neutrophil" ), colnames( x ) )$model
    events <- unlist( unname( suppressMessages( backgate( model, x ) )$result$events ), recursive = FALSE )
    monocytes <- which( rep( 1:5, n ) == 4L )
    expect_gt( mean( monocytes %in% events$Monocyte ), 0.9 )
    expect_lt( mean( monocytes %in% events$Neutrophil ), 0.05 )
} )

test_that( "plasmacytoid dendritic cells are gated before the other dendritic cells", {
    plan <- built( c( "pDC", "DC" ), c( lineage, "CD64", "F4/80", "CD11c", "MHCII", "PDCA-1" ) )$plan
    expect_equal( parent.of( plan, "pDC" ), "Non-macrophage" )
    expect_equal( markers.of( plan, "pDC" ), "PDCA-1+" )
    plan <- built( c( "pDC", "DC" ), c( lineage, "CD64", "F4/80", "CD11c", "MHCII", "PDCA-1", "B220" ) )$plan
    expect_equal( markers.of( plan, "pDC" ), "PDCA-1+" )
    plan <- built( c( "pDC", "DC" ), c( lineage, "CD64", "F4/80", "CD11c", "MHCII", "B220" ) )$plan
    expect_equal( markers.of( plan, "pDC" ), "CD11c+;B220+" )
} )
