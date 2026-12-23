
if (!testthat::is_testing()) source(testthat::test_path("setup.R"))

test_that("Module: RIA with prioritized disturbances", {

  ## Test: multiple disturbances, no priority ----

  # Set up project
  simInitInput <- setupProjectTest(
    projectName = "RIA-disturbancePriority-absent",
    times       = list(start = 2020, end = 2020),

    # Set study area
    masterRaster = terra::rast(
      crs        = "EPSG:3979",
      extent     = c(xmin = -1653000, xmax = -1553000, ymin = 1180000, ymax = 1280000),
      resolution = 250,
      vals       = 1
    ),

    # Set cohorts: all cohorts age 10
    ageLocator = 10,
    ageDataYear = 2020,

    # Set disturbances
    disturbanceMeta = rbind(
      data.table::data.table(eventID = 1, name = "Clearcut harvesting without salvage"),
      data.table::data.table(eventID = 2, name = "Wildfire")
    ),
    disturbanceEvents = rbind(
      data.table::data.table(year = 2020, eventID = 1, pixelIndex = 1),
      data.table::data.table(year = 2020, eventID = 2, pixelIndex = 1)
    )
  )

  expect_error(SpaDES.core::simInitAndSpades2(simInitInput), "priority")


  ## Test: multiple disturbances, incomplete priority ----

  # Set up project
  simInitInput <- setupProjectTest(
    projectName = "RIA-disturbancePriority-incomplete",
    times       = list(start = 2020, end = 2020),

    # Set study area
    masterRaster = terra::rast(
      crs        = "EPSG:3979",
      extent     = c(xmin = -1653000, xmax = -1553000, ymin = 1180000, ymax = 1280000),
      resolution = 250,
      vals       = 1
    ),

    # Set cohorts: all cohorts age 10
    ageLocator = 10,
    ageDataYear = 2020,

    # Set disturbances
    disturbanceMeta = rbind(
      data.table::data.table(eventID = 1, name = "Clearcut harvesting without salvage", priority = NA),
      data.table::data.table(eventID = 2, name = "Wildfire", priority = 1)
    ),
    disturbanceEvents = rbind(
      data.table::data.table(year = 2020, eventID = 1, pixelIndex = 1),
      data.table::data.table(year = 2020, eventID = 2, pixelIndex = 1)
    )
  )

  expect_error(SpaDES.core::simInitAndSpades2(simInitInput), "priority")


  ## Test: multiple disturbances with priority ----

  # Set up project
  simInitInput <- setupProjectTest(
    projectName = "RIA-disturbancePriority",
    times       = list(start = 2020, end = 2021),

    # Set study area
    masterRaster = terra::rast(
      crs        = "EPSG:3979",
      extent     = c(xmin = -1653000, xmax = -1553000, ymin = 1180000, ymax = 1280000),
      resolution = 250,
      vals       = 1
    ),

    # Set disturbances
    disturbanceMeta = rbind(
      data.table::data.table(eventID = 1, name = "Clearcut harvesting without salvage", priority = 2),
      data.table::data.table(eventID = 2, name = "Wildfire", priority = 1)
    ),
    disturbanceEvents = rbind(
      data.table::data.table(year = 2020, eventID = 2, pixelIndex = 1),
      data.table::data.table(year = 2020, eventID = 1, pixelIndex = 1),
      data.table::data.table(year = 2021, eventID = 1, pixelIndex = 1)
    )
  )

  # Run simInit
  simTestInit <- SpaDES.core::simInit2(simInitInput)
  expect_s4_class(simTestInit, "simList")

  # Run spades
  simTest <- SpaDES.core::spades(simTestInit)
  expect_s4_class(simTest, "simList")

  # Check outputs
  ## In year 2000 only the priority 1 "Wildfire" event should remain for pixel 1
  ## In year 2001 the single priority 2 "Clearcut harvesting without salvage" event remains
  expect_equal(
    simTest$disturbanceEvents[order(year)],
    rbind(
      data.table::data.table(year = 2020, eventID = 2, pixelIndex = 1),
      data.table::data.table(year = 2021, eventID = 1, pixelIndex = 1)
    )
  )
})


