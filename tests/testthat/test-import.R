test_that("a CARTO export becomes a valid bundle", {
  for (version in c("4.0", "4.1")) {
    root <- write_fake_carto(withr::local_tempdir(), version)
    dest <- file.path(withr::local_tempdir(), "case.cmesh")
    expect_equal(mesh_detect_format(root), "carto")
    mesh <- mesh_import(root, dest)
    expect_length(common_mesh_problems(dest), 0)

    shell <- mesh_shell(mesh)
    truth <- fake_shell()
    # the deleted vertex and the hidden triangle are gone
    expect_equal(shell$vertices, truth$vertices)
    expect_equal(shell$faces, truth$faces, ignore_attr = TRUE)
    expect_equal(shell$fields$bipolar_voltage, truth$bipolar)
    expect_equal(shell$fields$lat, truth$lat)

    expect_equal(shell$points$vendor_point_id, c("P11", "P12", "P13"))
    expect_equal(shell$points$nearest_vertex, 1:3)
    expect_equal(shell$points$surface_distance, rep(1, 3))
    expect_equal(shell$points$bipolar_voltage, c(0.5, 1, 1.5))
    # LAT is relative to the reference; outside the window there is none
    expect_equal(shell$points$lat, c(10, 20, NA))
    expect_equal(shell$lesions$average_force, 12)

    # samples survive exactly, on the channels the point was mapped with
    counts <- fake_counts(length(fake_carto_channels), 2)
    column <- function(name) counts[, match(name, fake_carto_channels)] * 0.003
    expect_equal(point_samples(mesh, NULL, "p2", "MAP BI"), column("20A_1-2"))
    expect_equal(point_samples(mesh, NULL, "p2", "MAP UNI2"), column("20A_2"))
    expect_equal(point_samples(mesh, NULL, "p2", "REF"), column("CS1-CS2"))
    expect_equal(point_samples(mesh, NULL, "p2", "V6"), column("V6"))
  }
})

test_that("the vendor's study name is not carried into the bundle", {
  root <- write_fake_carto(withr::local_tempdir())
  dest <- file.path(withr::local_tempdir(), "case.cmesh")
  mesh <- mesh_import(root, dest)
  files <- list.files(dest, recursive = TRUE, full.names = TRUE)
  found <- vapply(files, function(file) {
    any(grepl("FAKE STUDY", readLines(file, warn = FALSE, skipNul = TRUE),
              useBytes = TRUE))
  }, NA)
  expect_false(any(found))
  expect_equal(mesh@manifest$deidentification_status, "unknown")
})

test_that("a zipped export is read the same way", {
  skip_if(!nzchar(Sys.which("zip")))
  root <- write_fake_carto(withr::local_tempdir())
  archive <- file.path(withr::local_tempdir(), "export.zip")
  withr::with_dir(root, utils::zip(archive, ".", flags = "-rq", zip = "zip"))
  mesh <- mesh_import(archive, file.path(withr::local_tempdir(), "z.cmesh"))
  expect_equal(nrow(mesh_shell(mesh)$points), 3)
})

test_that("an EnSite Precision export becomes a valid bundle", {
  root <- write_fake_precision(withr::local_tempdir())
  dest <- file.path(withr::local_tempdir(), "case.cmesh")
  expect_equal(mesh_detect_format(root), "ensite")
  mesh <- mesh_import(root, dest)
  expect_length(common_mesh_problems(dest), 0)
  expect_equal(mesh@map_index$name, "LV VT")
  shell <- mesh_shell(mesh)
  expect_equal(shell$vertices, fake_shell()$vertices)
  expect_equal(shell$faces, fake_shell()$faces, ignore_attr = TRUE)
  # the unmapped vertex has no voltage, rather than its placeholder zero
  expect_equal(shell$fields$bipolar_voltage, fake_shell()$bipolar)
  expect_equal(shell$points$lat, c(10, 20, 30, 40))
  # reference at 100.2 s of a window that is 0.5 s long and ends at 100.4 s
  expect_equal(shell$points$reference_sample, rep(30, 4))
  expect_equal(point_samples(mesh, NULL, "p3", "MAP BI"),
               3 * sin(seq_len(50) / 5), tolerance = 2e-3)
  expect_equal(point_samples(mesh, NULL, "p4", "REF"),
               8 * sin(seq_len(50) / 5), tolerance = 2e-3)
})

test_that("an EnSite X export becomes a valid bundle", {
  root <- write_fake_ensite_x(withr::local_tempdir())
  dest <- file.path(withr::local_tempdir(), "case.cmesh")
  expect_equal(mesh_detect_format(root), "ensite")
  mesh <- mesh_import(root, dest)
  expect_length(common_mesh_problems(dest), 0)
  shell <- mesh_shell(mesh)
  expect_equal(shell$points$lat, c(1, 2, 3))
  expect_equal(shell$points$force, c(NA, 12, 13))
  expect_equal(mesh_recordings(mesh)$sample_rate, 2000)
  expect_equal(point_samples(mesh, NULL, "p1", "MAP BI"),
               sin(seq_len(40) / 4), tolerance = 2e-3)
  expect_equal(point_samples(mesh, NULL, "p2", "MAP UNI1"),
               4 * sin(seq_len(40) / 4), tolerance = 2e-3)
  # points 1 and 2 share a freeze group, so they share a reference
  expect_equal(point_samples(mesh, NULL, "p1", "REF"),
               point_samples(mesh, NULL, "p2", "REF"))
  expect_equal(point_samples(mesh, NULL, "p3", "REF"),
               6 * sin(seq_len(40) / 4), tolerance = 2e-3)
})

test_that("the tables of one EnSite X map become one map", {
  root <- write_fake_ensite_x3(withr::local_tempdir())
  mesh <- mesh_import(root, file.path(withr::local_tempdir(), "case.cmesh"))
  expect_equal(mesh@map_index$name, "LV")
  shell <- mesh_shell(mesh)
  # from the mapped copy of the shell; scar keeps its value, unsampled does not
  expect_equal(shell$fields$bipolar_voltage, fake_shell()$bipolar)
  expect_equal(shell$points$lat, c(-1, -2, -3))
  expect_equal(shell$points$bipolar_voltage, c(0.5, 1, 1.5))
  expect_equal(shell$points$cfe_mean, c(30, NA, 40))
  # the ticks are 5 ms, or 10 samples, early
  expect_equal(shell$points$reference_sample, rep(30, 3))
  expect_equal(shell$points$lat_sample, c(28, 26, 24))
  expect_equal(point_samples(mesh, NULL, "p2", "MAP BI"),
               2 * sin(seq_len(40) / 4), tolerance = 2e-3)
})

test_that("an import never replaces something that is not a bundle", {
  root <- write_fake_carto(withr::local_tempdir())
  dest <- file.path(withr::local_tempdir(), "mine.cmesh")
  dir.create(dest)
  writeLines("keep me", file.path(dest, "notes.txt"))
  expect_error(mesh_import(root, dest, overwrite = TRUE), "not a mesh bundle")
  expect_true(file.exists(file.path(dest, "notes.txt")))

  other <- file.path(dirname(dest), "case.cmesh")
  mesh_import(root, other, signals = FALSE)
  expect_error(mesh_import(root, other), "overwrite")
  expect_null(mesh_recordings(CommonMesh(other)))
})

test_that("a folder that is not an export is refused", {
  root <- withr::local_tempdir()
  expect_true(is.na(mesh_detect_format(root)))
  expect_error(mesh_import(root, file.path(root, "x.cmesh")), "does not hold")
})
