panel <- c( `FSC-A` = "FSC-A", `FSC-H` = "FSC-H", `SSC-A` = "SSC-A", d1 = "Viability", d2 = "CD3", d3 = "CD19",
            d4 = "CD4", d5 = "CD8", d6 = "CD45RA", d7 = "CCR7", d8 = "HLA-DR" )

test_that( "database populations and one's own make one plan and one model", {
    plan <- plan.add.populations( NULL, gateable.populations( panel )$cell_type, panel )
    expect_true( all( c( "T cell", "B cell", "CD8 Tconv EM" ) %in% plan$population ) )
    expect_identical( plan.add.populations( plan, "T cell", panel )$path, plan$path )
    cd8 <- plan$path[ plan$cell_type %in% "CD8" ]
    signs <- marker.signs( positive = "HLA-DR", negative = "CCR7" )
    expect_equal( signs, "HLA-DR+;CCR7-" )
    plan <- plan.add.own( plan, "Activated", cd8, signs )
    expect_equal( plan$path[ plan$population == "Activated" ], paste( cd8, "Activated", sep = " > " ) )
    model <- suppressMessages( build.gating.model( plan, panel ) )
    done <- attr( model, "plan" )
    key <- done$gate[ done$population == "Activated" ]
    expect_false( is.na( key ) )
    expect_true( key %in% population.keys( model$gate.definitions ) )
} )

test_that( "a plan stays in tree order and loses whole branches", {
    plan <- plan.add.populations( NULL, c( "CD4", "B cell", "CD8" ), panel )
    plan <- plan.add.own( plan, "Mine", plan$path[ plan$population == "CD4" ], "CCR7+" )
    expect_equal( which( plan$population == "Mine" ), which( plan$population == "CD4" ) + 1L )
    left <- plan.remove( plan, plan$path[ plan$population == "T cell" ] )
    expect_false( any( c( "T cell", "CD4", "CD8", "Mine" ) %in% left$population ) )
    expect_true( "B cell" %in% left$population )
} )

test_that( "names, parents and markers are checked", {
    plan <- plan.add.populations( NULL, "T cell", panel )
    expect_error( plan.add.own( plan, "a/b", "", "CD4+" ), "without" )
    expect_error( plan.add.own( plan, "x", "Nowhere", "CD4+" ), "not in the plan" )
    plan <- plan.add.own( plan, "x", "", "CD4+" )
    expect_error( plan.add.own( plan, "x", "", "CD8+" ), "already" )
    expect_error( marker.signs(), "at least one" )
    expect_error( marker.signs( "CD4", "CD4" ), "twice" )
} )
