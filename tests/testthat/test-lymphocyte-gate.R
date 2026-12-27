markers <- c( "FSC-A", "FSC-H", "SSC-A", "viability", "CD45", "CD3", "CD19", "CD4", "CD8", "CD11b" )
map <- stats::setNames( as.list( markers ), markers )

test_that( "mouse T cells are gated by their markers and then on scatter", {
    plan <- plan.populations( c( "CD4", "B cell" ), map, species = "mouse" )
    at <- which( plan$cell_type %in% "T cell" )
    expect_equal( plan$gate_markers[ at ], "scatter:lymphocytes" )
    expect_match( plan$path[ at ], "CD3+CD19- > T cell", fixed = TRUE )
    expect_match( plan$path[ plan$cell_type %in% "CD4" ], "T cell > CD4", fixed = TRUE )
    expect_no_match( plan$path[ plan$cell_type %in% "B cell" ], "CD3+CD19-", fixed = TRUE )

    m <- suppressMessages( build.gating.model( plan, map, species = "mouse" ) )
    by.name <- gates.by.name( m$gate.definitions )
    gate <- by.name[[ "T cell" ]]
    expect_equal( gate$algorithm, "lymphocytes" )
    expect_equal( c( gate$gate.marker.x, gate$gate.marker.y ), c( "FSC-A", "SSC-A" ) )
    expect_equal( gate$parent.popul, "CD3+CD19-" )
    expect_true( all( c( "CD3+CD19-", "B cell" ) %in% names( by.name[[ gate$parent.gate ]]$populations ) ) )
    expect_false( any( c( "viability", "cd45" ) %in% names( gate$gate.param$landmarks ) ) )
} )

test_that( "the scatter step is left out for human panels and without scatter", {
    expect_false( any( plan.populations( "CD4", map )$gate_markers %in% "scatter:lymphocytes" ) )
    bare <- map[ !grepl( "SC-", markers ) ]
    expect_false( any( plan.populations( "CD4", bare, species = "mouse" )$gate_markers %in% "scatter:lymphocytes" ) )
} )

test_that( "the limit lies between the T cells and larger cells, also where those are the majority", {
    set.seed( 1 )
    small <- cbind( `FSC-A` = stats::rnorm( 1000, 0.3, 0.03 ), `SSC-A` = stats::rnorm( 1000, 0.18, 0.03 ) )
    large <- cbind( `FSC-A` = stats::rnorm( 3000, 0.5, 0.1 ), `SSC-A` = stats::rnorm( 3000, 0.7, 0.1 ) )
    gate <- list( gate.name = "T cell", gate.type = "free", algorithm = "lymphocytes", gate.marker.x = "FSC-A", gate.marker.y = "SSC-A",
                  populations = list( `T cell` = list( label = "T cell" ) ) )
    ctx <- gate.context()
    e <- calculate.gate( rbind( small, large ), gate, ctx )[[ 1L ]]
    limit <- max( e$boundary[ , 2L ] )
    expect_gt( limit, 0.26 )
    expect_lt( limit, 0.36 )
    expect_match( ctx$notes, "all cells of the gate" )
    expect_gt( mean( inside.polygon( small[ , 1L ], small[ , 2L ], e$boundary ) ), 0.97 )
    expect_length( calculate.gate( small[ 1:3, ], gate, gate.context() ), 0L )
} )
