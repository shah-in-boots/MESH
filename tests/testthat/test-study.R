test_that("EnSite exports of one procedure join one study", {
  first <- write_fake_ensite_x3(withr::local_tempdir())
  dest <- file.path(withr::local_tempdir(), "case.cmesh")
  mesh <- mesh_import(first, dest)

  # the lesions came in an export of their own, with the bare surface
  mesh <- mesh_add(mesh, write_fake_ensite_lesions(withr::local_tempdir()))
  expect_equal(nrow(mesh@map_index), 1)
  lesions <- mesh_shell(mesh)$lesions
  expect_equal(lesions$kind, c("placed", "automatic"))
  # exported at 22:15:00.5; made at 21:15:10, 3590.5 s earlier
  expect_equal(lesions$study_time, 1700000110 - 1700000099.985 + c(0, 290),
               tolerance = 1e-6)
  expect_equal(lesions$x, c(1.5, 4))

  # a second map, ten minutes later on the same clock
  later <- write_fake_ensite_x3(withr::local_tempdir(), study_seconds = 600)
  for (file in list.files(later, "\\.csv$", recursive = TRUE, full.names = TRUE)) {
    writeLines(sub("Map name:,LV", "Map name:,LV PVC", readLines(file)), file)
  }
  mesh <- mesh_add(mesh, later)
  expect_equal(mesh@map_index$map_id, c("LV", "LV-PVC"))
  expect_equal(mesh@map_index$rhythm, c(NA, "PVC"))
  expect_equal(mesh_shell(mesh, "LV-PVC")$points$study_time, rep(600, 3))
  expect_equal(mesh_recordings(mesh, "LV-PVC")$points$recording_id, rep("r2", 3))
  expect_equal(nrow(mesh_collect(mesh, "clocks")), 1)
  expect_equal(nrow(mesh_collect(mesh, "imports")), 3)
  expect_length(common_mesh_problems(dest), 0)

  # nothing is added twice, and another day is another procedure
  before <- tools::md5sum(list.files(dest, recursive = TRUE, full.names = TRUE))
  expect_error(mesh_add(mesh, later), "nothing")
  other <- write_fake_ensite_x3(withr::local_tempdir(), study_seconds = 3 * 86400)
  expect_error(mesh_add(mesh, other), "days apart")
  after <- tools::md5sum(list.files(dest, recursive = TRUE, full.names = TRUE))
  expect_identical(before, after)
})

test_that("an export of another system keeps its own clock until it is placed", {
  mesh <- mesh_import(write_fake_carto(withr::local_tempdir()),
                      file.path(withr::local_tempdir(), "case.cmesh"))
  mesh <- mesh_add(mesh, write_fake_ensite_x3(withr::local_tempdir()))
  expect_equal(mesh@coordinate_frames$coordinate_frame_id, c("native", "native-2"))
  expect_true(all(is.na(mesh_shell(mesh, "LV")$points$study_time)))
  # CARTO's ablation is not in EnSite's coordinates
  expect_null(mesh_shell(mesh, "LV")$lesions)
  mesh <- mesh_set_clock(mesh, "clock-2", study_origin = 120)
  expect_equal(mesh_shell(mesh, "LV")$points$study_time, rep(120, 3))
})

test_that("a failed addition leaves the study as it was", {
  dest <- file.path(withr::local_tempdir(), "case.cmesh")
  mesh <- mesh_import(write_fake_carto(withr::local_tempdir()), dest)
  # something is in the way of the second system's first recording
  writeLines("in the way", file.path(dest, "signals", "r4.dat"))
  files <- list.files(dest, recursive = TRUE, all.files = TRUE, full.names = TRUE)
  before <- tools::md5sum(files)
  expect_error(
    mesh_add(mesh, write_fake_ensite_x3(withr::local_tempdir())), "Could not move"
  )
  expect_setequal(
    list.files(dest, recursive = TRUE, all.files = TRUE, full.names = TRUE), files
  )
  expect_equal(nrow(mesh_refresh(mesh)@map_index), 1)
  expect_length(common_mesh_problems(dest), 0)
})

test_that("clocks are related by the matches that agree", {
  map <- c(0, 40, 200, 900, 1500, 2100, 2500, 3000)
  # 12 parts per million fast; two matches are a beat out, one is nowhere near
  study <- -3465.8 + map * (1 + 1.2e-5)
  wrong <- study
  wrong[c(2, 5, 6)] <- wrong[c(2, 5, 6)] + c(0.81, -0.79, 500)
  fit <- mesh_fit_clock(map, wrong)
  expect_equal(which(!fit$used), c(2, 5, 6))
  expect_equal(fit$origin, -3465.8, tolerance = 1e-9)
  expect_equal(fit$rate, 1 + 1.2e-5, tolerance = 1e-9)
  expect_error(mesh_fit_clock(1:5, c(1, 9, 40, 80, 200)), "Fewer than three")
  expect_error(
    mesh_fit_clock(1:6, 1:6 + c(0, 0, 0, 5, 5, 5)), "equally well"
  )
})

test_that("the EP system's clock can be added and read", {
  mesh <- mesh_import(write_fake_carto(withr::local_tempdir()),
                      file.path(withr::local_tempdir(), "case.cmesh"))
  mesh <- mesh_align_clock(mesh, "ep", clock_time = c(100, 110, 120),
                           study_time = c(0, 10, 20), system = "LabSystem Pro")
  expect_equal(mesh_convert_time(mesh, 5, to = "ep"), 105)
  expect_equal(mesh_convert_time(mesh, 105, from = "ep", to = "clock-1"), 5)
  clocks <- mesh_collect(mesh, "clocks")
  expect_equal(clocks$system, c("CARTO 3", "LabSystem Pro"))
  expect_equal(clocks$n_matches[[2]], 3)
  expect_error(mesh_convert_time(mesh, 1, to = "none"), "no clock")
})
