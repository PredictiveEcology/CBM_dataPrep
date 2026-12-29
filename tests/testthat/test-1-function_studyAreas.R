
if (!testthat::is_testing()) source(testthat::test_path("setup.R"))

testInputs <- expand.grid(list(
  studyAreaAdmin = list(
    NULL,
    "Saskatchewan", "saskatchewan", "SK",
    c("Saskatchewan", "Alberta")
  ),
  studyAreaEco = list(
    NULL,
    "Boreal Shield", "boreal shield",
    c("Boreal Shield", "Boreal Plain"),
    6, c(6, 9)
  )
))

for (i in 1:nrow(testInputs)){

  inputs <- lapply(testInputs[i,], unlist)

  test_that(paste0("studyAreas: ", paste(
    sapply(names(inputs), function(arg) paste0(arg, " = ", paste(inputs[arg], collapse = ", "))),
    collapse = "; ")), {

      studyArea <- expect_no_warning(studyAreas(
        dataPath       = file.path(normalizePath(test_path("../.."), winslash = "/"), "data"),
        studyAreaAdmin = inputs$studyAreaAdmin,
        studyAreaEco   = inputs$studyAreaEco
      ))
      expect_identical(names(sf::st_drop_geometry(studyArea)), c("admin_name", "admin_abbrev", "eco_id", "eco_name"))
      expect_all_true(sf::st_agr(studyArea) == "constant")

      studyAreaBuffer <- expect_no_warning(studyAreas(
        dataPath       = file.path(normalizePath(test_path("../.."), winslash = "/"), "data"),
        studyAreaAdmin = inputs$studyAreaAdmin,
        studyAreaEco   = inputs$studyAreaEco,
        buffer         = 100
      ))
      expect_identical(names(sf::st_drop_geometry(studyAreaBuffer)), c("admin_name", "admin_abbrev", "eco_id", "eco_name"))
      expect_all_true(sf::st_agr(studyAreaBuffer) == "constant")

      expect_gt(
        as.numeric(sum(sf::st_area(studyAreaBuffer))),
        as.numeric(sum(sf::st_area(studyArea)))
      )
  })
}

