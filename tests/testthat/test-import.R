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

test_that("points taken from one moment share one stored recording", {
  # the second and third points are one moment, exported in full twice
  root <- write_fake_carto(withr::local_tempdir(), points = 4L,
                           moment = c(3, 1, 1, 2))
  dest <- file.path(withr::local_tempdir(), "case.cmesh")
  mesh <- mesh_import(root, dest)
  expect_length(list.files(file.path(dest, "signals"), "\\.dat$"), 3)
  points <- mesh_shell(mesh)$points
  # study time starts at the first recording, and they are numbered in order
  expect_equal(points$recording_id, c("r3", "r1", "r1", "r2"))
  expect_equal(points$study_time, c(20, 0, 0, 10))
  expect_equal(point_samples(mesh, NULL, "p3", "II"),
               point_samples(mesh, NULL, "p2", "II"))
  # the site began 60 s after the study clock read 5000 s
  expect_equal(mesh_shell(mesh)$lesions$study_time, 50)
  clocks <- mesh_collect(mesh, "clocks")
  expect_equal(clocks$source_origin, 5010)
  # times are kept without the signals too
  bare <- mesh_import(root, file.path(dirname(dest), "bare.cmesh"), signals = FALSE)
  expect_equal(mesh_shell(bare)$points$study_time, c(20, 0, 0, 10))
  expect_null(mesh_recordings(bare))
})

test_that("chamber and rhythm come from a clear map name or from the user", {
  expect_equal(.mesh_name_context("1-LV PVC"), list(chamber = "LV", rhythm = "PVC"))
  expect_equal(.mesh_name_context("2-RV sinus at apex")$rhythm, NA_character_)
  expect_equal(.mesh_name_context("LA to RA")$chamber, NA_character_)
  expect_equal(.mesh_name_context("RELVAX SR2")$chamber, NA_character_)
  mesh <- mesh_import(write_fake_carto(withr::local_tempdir()),
                      file.path(withr::local_tempdir(), "case.cmesh"))
  expect_equal(mesh@map_index$chamber, "LV")
  expect_equal(mesh@map_index$chamber_source, "map name")
  mesh <- mesh_describe_map(mesh, rhythm = "PVC")
  expect_equal(mesh@map_index$rhythm, "PVC")
  expect_equal(mesh@map_index$rhythm_source, "user")
  expect_equal(mesh@map_index$chamber, "LV")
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
  expect_equal(mesh_recordings(mesh)$points$sample_rate, rep(2000, 3))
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
  # one freeze group is one recording, and equal names stay apart in it
  expect_equal(shell$points$recording_id, rep("r1", 3))
  channels <- mesh_recordings(mesh)$channels
  expect_equal(nrow(channels), 6)
  expect_false(anyDuplicated(channels$channel) > 0)
  expect_equal(mesh_collect(mesh, "clocks")$source_origin, 1700000099.985)
  bare <- mesh_import(root, file.path(withr::local_tempdir(), "bare.cmesh"),
                      signals = FALSE)
  expect_equal(mesh_collect(bare, "clocks")$source_origin, 1700000099.985)
  # a trace that was cut short keeps its samples and does not lose the next
  expect_equal(point_samples(mesh, NULL, "p2", "MAP BI")[1:35],
               2 * sin(seq_len(35) / 4), tolerance = 2e-3)
  expect_equal(point_samples(mesh, NULL, "p2", "MAP BI")[36:40], rep(0, 5))
  expect_equal(point_samples(mesh, NULL, "p3", "MAP UNI1"),
               2.1 * sin(seq_len(40) / 4), tolerance = 2e-3)
})

test_that("EnSite's choice of points and its rules are kept", {
  mesh <- mesh_import(
    write_fake_ensite_x3(withr::local_tempdir()),
    file.path(withr::local_tempdir(), "case.cmesh"), signals = FALSE
  )
  expect_length(common_mesh_problems(mesh@path), 0)
  shell <- mesh_shell(mesh)
  points <- shell$points
  expect_equal(nrow(points), 3)
  expect_equal(points$vendor_displayed, rep(TRUE, 3))
  expect_equal(points$vendor_used, c(TRUE, FALSE, FALSE))
  expect_equal(points$vendor_starred, rep(FALSE, 3))
  # outside the shell is positive, inside is negative
  expect_equal(points$signed_distance, c(1, 9, -2), tolerance = 1e-6)
  expect_equal(points$projection_distance, c(1, 9, 2), tolerance = 1e-6)

  filters <- shell$filters
  expect_equal(
    filters$filter_id,
    c("interior_projection_distance", "exterior_projection_distance",
      "interpolation_distance", "score", "cl_tolerance", "distance",
      "enhanced_noise_rejection")
  )
  expect_equal(filters$value, c(6, 7, 8, 90, 150, 1, NA))
  expect_equal(filters$units, c("mm", "mm", "mm", "", "ms", "mm", ""))
  expect_equal(filters$active, c(TRUE, TRUE, TRUE, TRUE, TRUE, FALSE, TRUE))
  expect_equal(filters$stage, rep(c("map", "collection"), c(3, 4)))
})

test_that("an export without a choice of points gets no such columns", {
  mesh <- mesh_import(
    write_fake_carto(withr::local_tempdir()),
    file.path(withr::local_tempdir(), "case.cmesh"), signals = FALSE
  )
  shell <- mesh_shell(mesh)
  expect_false("vendor_used" %in% names(shell$points))
  # its points are measured against the shell instead
  expect_equal(shell$points$distance_source, rep("computed", 3))
  expect_true(all(shell$points$projection_distance <=
                    shell$points$surface_distance + 1e-9))
  expect_null(shell$filters)

  # EnSite Precision gives the flags but no normal, so the side is computed
  mesh <- mesh_import(
    write_fake_precision(withr::local_tempdir()),
    file.path(withr::local_tempdir(), "case.cmesh"), signals = FALSE
  )
  points <- mesh_shell(mesh)$points
  expect_true(all(points$vendor_used))
  expect_equal(points$projection_distance, rep(0, 4))
  expect_equal(points$distance_source, rep("computed", 4))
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

test_that("vertices piled on one position become one", {
  vertices <- rbind(c(0, 0, 0), c(1, 0, 0), c(0, 1, 0), c(0, 0, 0), c(0, 0, 0),
                    c(0, 0, 1))
  # one good triangle, one of no size, and one that hangs on a copy
  faces <- rbind(c(1, 2, 3), c(1, 4, 5), c(5, 3, 6))
  welded <- .mesh_weld(vertices, faces, data.frame(lat = c(7, 1, 2, 7, 7, 3)))
  expect_equal(welded$vertices, vertices[c(1, 2, 3, 6), ])
  expect_equal(welded$faces, rbind(c(1, 2, 3), c(1, 3, 4)))
  expect_equal(welded$fields$lat, c(7, 1, 2, 3))
})
