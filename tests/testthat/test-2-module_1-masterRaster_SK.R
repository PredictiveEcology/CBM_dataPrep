
if (!testthat::is_testing()) source(testthat::test_path("setup.R"))

test_that("Module: masterRaster in SK with NA pixels", {

  ## Run simInit and spades ----

  nPixels <- 250
  pixelIndex <- sort(sample(1:625, nPixels, replace = FALSE))

  # Set up project
  simInitInput <- setupProjectTest(
    projectName = "SK-small",
    times       = list(start = 2025, end = 2025),

    # Set study area
    masterRaster = {
      mr <- terra::rast(
        crs        = "EPSG:3979",
        extent     = c(xmin = -687700, xmax = -685200, ymin = 712000, ymax = 714500),
        resolution = 100
      )
      terra::set.values(mr, pixelIndex, 1)
      mr
    }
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

  expect_equal(nrow(simTest$standDT), nPixels)
  expect_equal(simTest$standDT$pixelIndex, pixelIndex)
  expect_in(simTest$standDT$area,              100 * 100)
  expect_in(simTest$standDT$admin_abbrev,      "SK")
  expect_in(simTest$standDT$admin_name,        "Saskatchewan")
  #expect_in(simTest$standDT$admin_boundary_id, 9) # Excluded from result
  expect_in(simTest$standDT$eco_id,           9)
  #expect_in(simTest$standDT$spatial_unit_id,   28) # Excluded from result


  ## Check output 'cohortDT' ----

  expect_true(!is.null(simTest$cohortDT))
  expect_true(inherits(simTest$cohortDT, "data.table"))

  for (colName in c("cohortID", "pixelIndex")){
    expect_true(colName %in% names(simTest$cohortDT))
    expect_true(all(!is.na(simTest$cohortDT[[colName]])))
  }

  expect_identical(data.table::key(simTest$cohortDT), "cohortID")

  expect_equal(nrow(simTest$cohortDT), nPixels)
  expect_equal(simTest$cohortDT$pixelIndex, pixelIndex)
  expect_equal(simTest$cohortDT$cohortID, simTest$cohortDT$pixelIndex)

})


