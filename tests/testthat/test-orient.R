test_that("an orientation is set, read, kept on re-import and forgotten", {
  dir <- withr::local_tempdir()
  export <- file.path(dir, "export")
  dir.create(export)
  write_fake_carto(export)
  bundle <- file.path(dir, "case.cmesh")
  case <- mesh_import(export, bundle)
  map_id <- case@map_index$map_id[[1L]]
  # CARTO does not say
  expect_null(mesh_shell(case, map_id)$orientation)
  turn <- rbind(c(0, 1, 0), c(0, 0, 1), c(1, 0, 0))
  mesh_orient(case, turn, map_id)
  expect_equal(mesh_shell(case, map_id)$orientation,
               list(directions = turn, source = "user"))
  case <- mesh_import(export, bundle, overwrite = TRUE)
  expect_equal(mesh_shell(case, map_id)$orientation$directions, turn)
  mesh_orient(case, NULL, map_id)
  expect_null(mesh_shell(case, map_id)$orientation)
  # a mirror would swap left and right
  expect_error(mesh_orient(case, diag(c(-1, 1, 1)), map_id), "right angles")
  expect_error(mesh_orient(case, matrix(1, 3, 3), map_id), "right angles")
})

test_that("an EnSite export says which way the patient lies", {
  dir <- withr::local_tempdir()
  export <- file.path(dir, "export")
  dir.create(export)
  write_fake_precision(export)
  mesh <- mesh_import(export, file.path(dir, "case.cmesh"))
  map_id <- mesh@map_index$map_id[[1L]]
  expect_equal(
    mesh_shell(mesh, map_id)$orientation,
    list(directions = rbind(c(0, 1, 0), c(0, 0, 1), c(1, 0, 0)), source = "vendor")
  )
})

test_that("a turn printed with few decimals is made exact", {
  turn <- rbind(c(0.932, 0.289, 0.218), c(-0.109, -0.352, 0.930),
                c(0.345, -0.891, -0.296))
  exact <- .mesh_as_rotation(turn)
  expect_equal(tcrossprod(exact), diag(3))
  expect_lt(max(abs(exact - turn)), 0.001)
})
