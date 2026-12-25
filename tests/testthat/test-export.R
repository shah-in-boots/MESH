test_that("a map is exported as openCARP reads it", {
  mesh <- mesh_import(write_fake_carto(withr::local_tempdir()),
                      file.path(withr::local_tempdir(), "case.cmesh"))
  dir <- withr::local_tempdir()
  files <- mesh_export_opencarp(mesh, dir = dir)
  expect_true(all(file.exists(files)))
  at <- function(name) file.path(dir, paste0("1-LV.", name))

  truth <- fake_shell()
  expect_equal(readLines(at("pts"))[1], "6")
  pts <- as.matrix(read.table(at("pts"), skip = 1))
  expect_equal(unname(pts), truth$vertices * 1000)
  elem <- read.table(at("elem"), skip = 1)
  expect_equal(unique(elem$V1), "Tr")
  expect_equal(unname(as.matrix(elem[2:4])), truth$faces - 1)
  expect_equal(scan(at("bipolar_voltage.dat"), quiet = TRUE),
               ifelse(is.na(truth$bipolar), NaN, truth$bipolar))
  expect_equal(scan(at("points.study_time.dat"), quiet = TRUE), c(0, 10, 20))
  units <- jsonlite::read_json(at("units.json"))
  expect_equal(units$coordinates, "um")
  expect_equal(units$bipolar_voltage, "mV")

  igb <- at("points.map_bi.igb")
  header <- readBin(igb, "raw", 1024)
  expect_equal(which(header == as.raw(12)), 1024L)
  expect_match(rawToChar(header[1:80]), "x:3 y:1 z:1 t:2500 type:float")
  connection <- file(igb, "rb")
  withr::defer(close(connection))
  readBin(connection, "raw", 1024)
  values <- matrix(readBin(connection, "double", 1e5, size = 4), nrow = 3)
  expect_equal(dim(values), c(3, 2500))
  expect_equal(values[2, ], point_samples(mesh, NULL, "p2", "MAP BI"),
               tolerance = 1e-6)
})
