make_minimal_case <- function(root = tempfile(fileext = ".eam")) {
  case_path <- file.path(root)
  map_path <- file.path(case_path, "maps", "la_baseline")

  dir.create(file.path(map_path, "geometry"), recursive = TRUE)
  dir.create(file.path(map_path, "points"), recursive = TRUE)

  jsonlite::write_json(
    list(
      format = "EAM-BUNDLE",
      format_version = "0.1.0",
      case_id = "case_001",
      created = "2026-07-05T00:00:00Z",
      deidentified = TRUE,
      source_systems = list("CARTO"),
      maps = list(
        list(
          map_id = "la_baseline",
          name = "LA Baseline",
          path = "maps/la_baseline",
          system = "CARTO",
          chamber = "LA"
        )
      )
    ),
    file.path(case_path, "manifest.json"),
    auto_unbox = TRUE,
    pretty = TRUE
  )

  arrow::write_parquet(
    data.frame(
      map_id = "la_baseline",
      name = "LA Baseline",
      path = "maps/la_baseline",
      system = "CARTO",
      chamber = "LA",
      n_points = 2L,
      n_vertices = 3L,
      n_faces = 1L
    ),
    file.path(case_path, "maps.parquet")
  )

  arrow::write_parquet(
    data.frame(
      frame_id = "native_vendor",
      name = "Native vendor coordinates",
      units = "mm",
      transform_type = "identity"
    ),
    file.path(case_path, "coordinate_frames.parquet")
  )

  jsonlite::write_json(
    list(
      format = "EAM-MAP",
      format_version = "0.1.0",
      map_id = "la_baseline",
      name = "LA Baseline",
      system = "CARTO",
      chamber = "LA",
      coordinate_frame_id = "native_vendor",
      index = list(
        n_points = 2L,
        n_vertices = 3L,
        n_faces = 1L,
        has_signals = FALSE,
        has_ablation = FALSE
      )
    ),
    file.path(map_path, "map.json"),
    auto_unbox = TRUE,
    pretty = TRUE
  )

  arrow::write_parquet(
    data.frame(
      vertex_id = c("v1", "v2", "v3"),
      map_id = "la_baseline",
      x = c(0, 1, 0),
      y = c(0, 0, 1),
      z = c(0, 0, 0),
      coordinate_frame_id = "native_vendor"
    ),
    file.path(map_path, "geometry", "vertices.parquet")
  )

  arrow::write_parquet(
    data.frame(
      face_id = "f1",
      map_id = "la_baseline",
      v1 = "v1",
      v2 = "v2",
      v3 = "v3"
    ),
    file.path(map_path, "geometry", "faces.parquet")
  )

  arrow::write_parquet(
    data.frame(
      point_id = c("p1", "p2"),
      vendor_point_id = c("carto_1", "carto_2"),
      map_id = "la_baseline",
      x = c(0.1, 0.2),
      y = c(0.1, 0.2),
      z = c(0, 0),
      coordinate_frame_id = "native_vendor"
    ),
    file.path(map_path, "points", "mapping_points.parquet")
  )

  case_path
}

test_that("open_case constructs a disk-backed S7 case with map children", {
  path <- make_minimal_case()

  case <- open_case(path)
  map <- case_map(case, "la_baseline")

  expect_true(is_mapping_case(case))
  expect_true(is_electroanatomical_map(map))
  expect_equal(case_id(case), "case_001")
  expect_equal(map_ids(case), "la_baseline")
  expect_equal(map_name(map), "LA Baseline")
  expect_equal(map_chamber(map), "LA")
  expect_equal(case_path(map), case_path(case))
})

test_that("quick validation catches missing required map files", {
  path <- make_minimal_case()
  unlink(file.path(path, "maps", "la_baseline", "points", "mapping_points.parquet"))

  expect_error(
    open_case(path),
    "mapping_points[.]parquet",
    fixed = FALSE
  )
})

test_that("map paths in maps.parquet must remain inside the case root", {
  path <- make_minimal_case()

  arrow::write_parquet(
    data.frame(
      map_id = "la_baseline",
      name = "LA Baseline",
      path = normalizePath(file.path(path, "maps", "la_baseline"), winslash = "/"),
      system = "CARTO",
      chamber = "LA"
    ),
    file.path(path, "maps.parquet")
  )

  expect_error(open_case(path), "must be relative")
})

test_that("S7 validators run when properties are modified", {
  path <- make_minimal_case()
  map <- case_map(open_case(path), "la_baseline")

  expect_error(
    map@map_id <- "different_id",
    "@map_id must match map.json",
    fixed = TRUE
  )
})

test_that("strict validation checks required Parquet schemas", {
  path <- make_minimal_case()
  case <- open_case(path)

  expect_invisible(validate_case(case, level = "strict"))

  arrow::write_parquet(
    data.frame(
      point_id = "p1",
      map_id = "la_baseline",
      x = 0,
      y = 0,
      z = 0,
      coordinate_frame_id = "native_vendor"
    ),
    file.path(path, "maps", "la_baseline", "points", "mapping_points.parquet")
  )

  case <- open_case(path)
  expect_error(validate_case(case, level = "strict"), "vendor_point_id")
})
