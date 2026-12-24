
if (!testthat::is_testing()) source(testthat::test_path("setup.R"))

test_that("Module: spatial inputs", {

  ## Run simInit and spades ----

  # Set up project
  simInitInput <- setupProjectTest(
    projectName = "spatialInputs",
    times       = list(start = 2025, end = 2025),

    # Set study area
    masterRaster = terra::rast(
      crs        = "EPSG:3979",
      extent     = c(xmin = -687700, xmax = -685200, ymin = 712000, ymax = 714500),
      resolution = 100,
      vals       = 1
    ),

    params = list(CBM_dataPrep = list(saveRasters = TRUE)), ##########################

    # Set spatial inputs
    ageLocator = sf::st_read(file.path(test_path("testdata"), "spatialInputs", "cohortAges.geojson"), quiet = TRUE),
    cohortLocators = list(
      species = sf::st_read(file.path(test_path("testdata"), "spatialInputs", "cohortSpecies.geojson"), quiet = TRUE),
      slope   = terra::rast(
        crs        = "EPSG:3347",
        extent     = c(xmin = 5319000, xmax = 5321750, ymin = 2179500, ymax = 2182250),
        resolution = 250,
        vals       = c(rep(30L, 11 * 5), rep(60L, 11 * 6))
      )
    )
  )

  # Run simInit
  simTestInit <- SpaDES.core::simInit2(simInitInput)
  expect_s4_class(simTestInit, "simList")

  # Run spades
  simTest <- SpaDES.core::spades(simTestInit)
  expect_s4_class(simTest, "simList")


  ## Check output 'standDT' ----

  expect_true(!is.null(simTest$standDT))
  expect_true(inherits(simTest$standDT, "data.table"))

  for (colName in c("pixelIndex", "area", "admin_abbrev", "admin_name", "eco_id")){
    expect_true(colName %in% names(simTest$standDT))
    expect_true(all(!is.na(simTest$standDT[[colName]])))
  }
  expect_identical(data.table::key(simTest$standDT), "pixelIndex")

  expect_equal(nrow(simTest$standDT), 531)
  expect_in(simTest$standDT$area,         100 * 100)
  expect_in(simTest$standDT$admin_name,   "Saskatchewan")
  expect_in(simTest$standDT$admin_abbrev, "SK")
  expect_in(simTest$standDT$eco_id,       9)


  ## Check output 'cohortDT' ----

  expect_true(!is.null(simTest$cohortDT))
  expect_true(inherits(simTest$cohortDT, "data.table"))

  for (colName in c("cohortID", "pixelIndex", "age", "species", "slope")){
    expect_true(colName %in% names(simTest$cohortDT))
    expect_true(all(!is.na(simTest$cohortDT[[colName]])))
  }
  expect_identical(data.table::key(simTest$cohortDT), "cohortID")

  expect_equal(nrow(simTest$cohortDT), nrow(simTest$standDT))
  expect_equal(simTest$cohortDT$cohortID,   simTest$standDT$pixelIndex)
  expect_equal(simTest$cohortDT$pixelIndex, simTest$standDT$pixelIndex)

  expect_equal(
    simTest$cohortDT[, .N, by = c("age", "species", "slope")],
    data.table::fread(file.path(test_path("testdata"), "spatialInputs", "validCohortGroups.csv"),
                      stringsAsFactors = TRUE),
    tolerance = 10, scale = 0,
    check.attributes = FALSE
  )
})

