# A flat sheet of 11 by 11 vertices, 1 mm apart
sheet <- function(n = 11L) {
  at <- expand.grid(x = seq_len(n) - 1, y = seq_len(n) - 1)
  id <- function(i, j) (j - 1L) * n + i
  k <- expand.grid(i = seq_len(n - 1L), j = seq_len(n - 1L))
  list(
    position = cbind(at$x, at$y, 0),
    faces = rbind(
      cbind(id(k$i, k$j), id(k$i + 1L, k$j), id(k$i, k$j + 1L)),
      cbind(id(k$i + 1L, k$j), id(k$i + 1L, k$j + 1L), id(k$i, k$j + 1L))
    )
  )
}

test_that("a ring runs along the shell through its places and closes", {
  s <- sheet()
  corner <- function(x, y) y * 11 + x + 1
  stops <- c(corner(1, 1), corner(9, 1), corner(9, 9), corner(1, 9))
  ring <- .mesh_ring(s$position, s$faces, stops)
  expect_true(all(stops %in% ring))
  expect_equal(length(ring), 32)
  expect_false(anyDuplicated(ring) > 0)
  step <- s$position[ring, ] - s$position[c(ring[-1], ring[[1]]), ]
  # straight sides, so each step is one edge of 1 mm
  expect_equal(sqrt(rowSums(step^2)), rep(1, 32))
  # a place given twice in a row, or again at the end, changes nothing
  expect_equal(.mesh_ring(s$position, s$faces, stops[c(1, 1:4, 1)]), ring)

  apart <- rbind(s$position, s$position + 100)
  faces <- rbind(s$faces, s$faces + 121)
  expect_error(.mesh_ring(apart, faces, c(1, 50, 200)), "separate pieces")
})

test_that("labels are saved, read, removed and kept on importing again", {
  root <- write_fake_carto(withr::local_tempdir())
  dest <- file.path(withr::local_tempdir(), "case.cmesh")
  mesh <- mesh_import(root, dest, signals = FALSE)
  expect_length(mesh_shell(mesh)$labels, 0)
  expect_equal(mesh_label(mesh, " Apex ", "spot", 3), "l1")
  expect_equal(mesh_label(mesh, "Mitral annulus", "ring", c(1, 3, 2, 4)), "l2")
  expect_equal(mesh_label(mesh, "Septum", "region", c(1, 3, 5)), "l3")
  expect_length(common_mesh_problems(dest), 0)

  shell <- mesh_shell(CommonMesh(dest))
  expect_equal(vapply(shell$labels, `[[`, "", "name"),
               c("Apex", "Mitral annulus", "Septum"))
  expect_equal(shell$labels[[1]]$positions, shell$vertices[3, , drop = FALSE])
  expect_true(is.na(shell$labels[[1]]$size))
  # an octahedron of 30 mm: four edges round, and one triangle
  side <- sqrt(sum((shell$vertices[1, ] - shell$vertices[3, ])^2))
  expect_equal(shell$labels[[2]]$size, 4 * side)
  expect_equal(shell$labels[[3]]$size, sqrt(3) / 4 * side^2)

  expect_error(mesh_label(mesh, "", "spot", 1), "1 to 80")
  expect_error(mesh_label(mesh, "x", "spot", 99), "rows of")
  expect_error(mesh_label(mesh, "x", "ring", c(1, 2)), "three places")
  mesh_unlabel(mesh, "l1")
  mesh <- mesh_import(root, dest, signals = FALSE, overwrite = TRUE)
  kept <- mesh_shell(mesh)$labels
  expect_equal(vapply(kept, `[[`, "", "label_id"), c("l2", "l3"))
  expect_equal(kept[[1]]$vertices, shell$labels[[2]]$vertices)
  mesh_unlabel(mesh, c("l2", "l3"))
  expect_length(mesh_shell(mesh)$labels, 0)
  expect_length(common_mesh_problems(dest), 0)
})

test_that("labels can be read without the rest of the map", {
  dir <- withr::local_tempdir()
  export <- file.path(dir, "export")
  dir.create(export)
  write_fake_carto(export)
  case <- mesh_import(export, file.path(dir, "case.cmesh"))
  map_id <- case@map_index$map_id[[1L]]
  expect_equal(mesh_labels(case, map_id), list())
  mesh_label(case, "Mitral annulus", "ring", 1:3, map_id = map_id)
  expect_equal(mesh_labels(case, map_id), mesh_shell(case, map_id)$labels)
})
