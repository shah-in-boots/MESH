# A closed box, 20 mm a side, its faces wound outwards
box_shell <- function(points, filters = NULL) {
  v <- as.matrix(expand.grid(x = c(0, 20), y = c(0, 20), z = c(0, 20)))
  f <- rbind(c(1, 3, 2), c(2, 3, 4), c(5, 6, 7), c(6, 8, 7), c(1, 2, 5),
             c(2, 6, 5), c(3, 7, 4), c(4, 7, 8), c(1, 5, 3), c(3, 5, 7),
             c(2, 4, 6), c(4, 8, 6))
  list(vertices = unname(v), faces = f, points = points, filters = filters,
       fields = data.frame(bipolar_voltage = rep(1, 8)))
}

test_that("a distance is measured to the triangles, with its side", {
  box <- box_shell(NULL)
  # in the middle of a side, far from every vertex; then an edge and a corner
  p <- rbind(c(10, 9, 3), c(10, 9, -3), c(10, -3, -4), c(-2, -3, -6),
             c(10, 10, 10), c(NA, 1, 1))
  found <- .mesh_shell_distance(p, box$vertices, box$faces)
  expect_equal(found$distance, c(3, 3, 5, 7, 10, NA))
  expect_equal(found$inside, c(TRUE, FALSE, FALSE, FALSE, TRUE, NA))
  expect_equal(found$surface[1, ], c(10, 9, 0))
  expect_equal(found$surface[4, ], c(0, 0, 0))
  # the side does not depend on which way the triangles are wound
  turned <- .mesh_shell_distance(p, box$vertices, box$faces[, 3:1])
  expect_equal(turned$inside, found$inside)
})

test_that("points are accepted by distance on either side", {
  shell <- box_shell(data.frame(
    x = 1:5 * 3, y = 0, z = 0, signed_distance = c(-8, -4, 0, 4, 8)
  ))
  # without a recorded choice every point counts
  expect_equal(mesh_accept_points(shell), rep(TRUE, 5))
  expect_equal(mesh_accept_points(shell, inside = 5),
               c(FALSE, TRUE, TRUE, TRUE, TRUE))
  expect_equal(mesh_accept_points(shell, inside = 5, outside = 1),
               c(FALSE, TRUE, TRUE, FALSE, FALSE))
  expect_error(mesh_accept_points(shell, inside = -1), "0 mm or more")
})

test_that("the vendor's limits give the vendor's choice", {
  filters <- data.frame(
    filter_id = c("interior_projection_distance",
                  "exterior_projection_distance", "interpolation_distance"),
    value = c(7, 6, 5), active = TRUE
  )
  shell <- box_shell(data.frame(
    x = c(0, 0.5, 10, 10.4, 15), y = 0, z = 0,
    signed_distance = c(1, 1, -9, -9, 2),
    vendor_displayed = c(TRUE, TRUE, TRUE, TRUE, FALSE),
    vendor_used = c(TRUE, FALSE, FALSE, FALSE, FALSE)
  ), filters)
  expect_equal(mesh_point_limits(shell),
               c(inside = 7, outside = 6, interpolation = 5))
  expect_equal(mesh_accept_points(shell), shell$points$vendor_used)
  # a wider limit lets one of the two far ones in, and no old duplicate
  expect_equal(mesh_accept_points(shell, inside = 10),
               c(TRUE, FALSE, TRUE, FALSE, FALSE))
  expect_equal(mesh_accept_points(shell, inside = 10, spacing = 0),
               c(TRUE, TRUE, TRUE, TRUE, FALSE))
  expect_equal(mesh_accept_points(shell, inside = 10, spacing = 11),
               c(TRUE, FALSE, FALSE, FALSE, FALSE))
})

test_that("a shell takes its colour from the accepted points only", {
  shell <- box_shell(data.frame(
    x = c(0, 20, 0), y = 0, z = 0, bipolar_voltage = c(1, 3, 9)
  ))
  colored <- mesh_color_shell(shell, c(TRUE, TRUE, FALSE), distance = 5)
  expect_equal(colored$bipolar_voltage, c(1, 3, rep(NA, 6)))
  # between two points the value lies between theirs
  wide <- mesh_color_shell(shell, c(TRUE, TRUE, FALSE), distance = 100)
  expect_true(all(wide$bipolar_voltage >= 1 & wide$bipolar_voltage <= 3))
  none <- mesh_color_shell(shell, rep(FALSE, 3))
  expect_true(all(is.na(none$bipolar_voltage)))
  expect_error(mesh_color_shell(shell, TRUE), "every point")
})

test_that("a decision by hand wins and is kept", {
  root <- write_fake_ensite_x3(withr::local_tempdir())
  dest <- file.path(withr::local_tempdir(), "case.cmesh")
  mesh <- mesh_import(root, dest, signals = FALSE)
  expect_equal(mesh_accept_points(mesh_shell(mesh)), c(TRUE, FALSE, FALSE))
  mesh <- mesh_decide_points(mesh, "p1", "reject")
  mesh <- mesh_decide_points(mesh, "p2", "accept")
  expect_length(common_mesh_problems(dest), 0)
  shell <- mesh_shell(CommonMesh(dest))
  expect_equal(shell$points$decision, c("reject", "accept", NA))
  expect_equal(mesh_accept_points(shell), c(FALSE, TRUE, FALSE))
  # even with no room at all, and with any spacing
  expect_equal(mesh_accept_points(shell, 0, 0), c(FALSE, TRUE, FALSE))
  expect_equal(mesh_accept_points(shell, 9, 9, spacing = 500),
               c(FALSE, TRUE, FALSE))
  # the vendor's own choice is still there
  expect_equal(shell$points$vendor_used, c(TRUE, FALSE, FALSE))
  expect_error(mesh_decide_points(mesh, "p99", "accept"), "no point p99")

  # importing again keeps what a person said, on points and on the map
  mesh <- mesh_describe_map(mesh, rhythm = "VT")
  mesh <- mesh_import(root, dest, signals = FALSE, overwrite = TRUE)
  expect_equal(mesh_shell(mesh)$points$decision, c("reject", "accept", NA))
  expect_equal(mesh@map_index$rhythm, "VT")
  mesh <- mesh_decide_points(mesh, c("p1", "p2"), "clear")
  expect_equal(mesh_accept_points(mesh_shell(mesh)), c(TRUE, FALSE, FALSE))
})

test_that("what was cut from a CARTO shell is kept beside it", {
  mesh <- mesh_import(
    write_fake_carto(withr::local_tempdir()),
    file.path(withr::local_tempdir(), "case.cmesh"), signals = FALSE
  )
  expect_length(common_mesh_problems(mesh@path), 0)
  shell <- mesh_shell(mesh)
  expect_equal(nrow(shell$faces), 8)
  expect_equal(nrow(shell$cut$faces), 1)
  corners <- shell$cut$vertices[shell$cut$faces[1, ], ]
  expect_equal(corners, unname(rbind(c(99, 99, 99), fake_shell()$vertices[1:2, ])))
})
