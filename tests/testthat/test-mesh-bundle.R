make_common_mesh_fixture <- function(
    root = tempfile("study-", fileext = ".mesh")
) {
  map_id <- "map-1"
  map_root <- file.path(root, "maps", map_id)
  dir.create(file.path(map_root, "geometry"), recursive = TRUE)
  dir.create(file.path(map_root, "points"), recursive = TRUE)

  jsonlite::write_json(
    list(
      format_version = "0.1.0",
      case_id = "case-1",
      deidentification_status = "unknown"
    ),
    file.path(root, "manifest.json"),
    auto_unbox = TRUE
  )
  jsonlite::write_json(
    list(map_id = map_id),
    file.path(map_root, "map.json"),
    auto_unbox = TRUE
  )

  arrow::write_parquet(
    data.frame(
      map_id = map_id,
      relative_path = paste0("maps/", map_id),
      system = "synthetic"
    ),
    file.path(root, "maps.parquet")
  )
  arrow::write_parquet(
    data.frame(coordinate_frame_id = "native", units = "mm"),
    file.path(root, "coordinate_frames.parquet")
  )
  arrow::write_parquet(
    data.frame(
      vertex_id = c("v1", "v2", "v3"),
      map_id = map_id,
      coordinate_frame_id = "native",
      x = c(0, 1, 0),
      y = c(0, 0, 1),
      z = c(0, 0, 0)
    ),
    file.path(map_root, "geometry", "vertices.parquet")
  )
  arrow::write_parquet(
    data.frame(
      face_id = "f1",
      map_id = map_id,
      vertex_id_1 = "v1",
      vertex_id_2 = "v2",
      vertex_id_3 = "v3"
    ),
    file.path(map_root, "geometry", "faces.parquet")
  )
  arrow::write_parquet(
    data.frame(
      point_id = "p1",
      map_id = map_id,
      coordinate_frame_id = "native",
      x = 0.25,
      y = 0.25,
      z = 0
    ),
    file.path(map_root, "points", "mapping_points.parquet")
  )

  root
}

test_that("CommonMesh validates a minimal bundle", {
  path <- make_common_mesh_fixture()

  expect_length(common_mesh_problems(path), 0)
  bundle <- CommonMesh(path)

  expect_true(S7::S7_inherits(bundle, CommonMesh))
  expect_identical(bundle@path, normalizePath(path, winslash = "/"))
  expect_identical(bundle@validation, "full")
  expect_identical(bundle@manifest$case_id, "case-1")
  expect_identical(bundle@map_index$map_id, "map-1")
  expect_identical(
    bundle@coordinate_frames$coordinate_frame_id,
    "native"
  )
})

test_that("MappingCase contains lightweight map objects", {
  path <- make_common_mesh_fixture()
  case <- MappingCase(path)
  map <- case@maps[["map-1"]]

  expect_true(S7::S7_inherits(case, MappingCase))
  expect_identical(case@case_id, "case-1")
  expect_length(case@maps, 1)
  expect_true(S7::S7_inherits(map, ElectroAnatomicalMap))
  expect_identical(map@map_id, "map-1")
  expect_identical(map@metadata$map$map_id, "map-1")
  expect_identical(
    map@common_mesh@path,
    case@common_mesh@path
  )
})

test_that("map objects provide an implicit map query scope", {
  path <- make_common_mesh_fixture()
  map <- MappingCase(path)@maps[["map-1"]]

  vertices <- mesh_collect(
    map,
    "vertices",
    columns = "vertex_id",
    n = NULL
  )

  expect_identical(vertices$vertex_id, c("v1", "v2", "v3"))
  expect_error(
    mesh_table_path(map, "vertices", map_id = "another-map"),
    "conflicts"
  )

  measurements <- data.frame(
    point_id = "p1",
    measurement_name = "bipolar_voltage",
    value = 1.2
  )
  map <- mesh_write_table(
    map,
    "point_measurements",
    measurements
  )
  expect_true(S7::S7_inherits(map, ElectroAnatomicalMap))
  expect_equal(
    mesh_collect(map, "point_measurements", n = NULL),
    measurements
  )
})

test_that("CommonMesh accepts the recommended cmesh suffix", {
  path <- make_common_mesh_fixture(
    tempfile("study-", fileext = ".cmesh")
  )

  expect_length(common_mesh_problems(path), 0)
  expect_true(S7::S7_inherits(CommonMesh(path), CommonMesh))
})

test_that("CommonMesh reports missing required content", {
  path <- tempfile("empty-", fileext = ".mesh")
  dir.create(path)

  problems <- common_mesh_problems(path)

  expect_true(any(grepl("manifest.json", problems, fixed = TRUE)))
  expect_true(any(grepl("maps.parquet", problems, fixed = TRUE)))
  expect_error(CommonMesh(path), "Missing required path")
})

test_that("full validation checks triangle references", {
  path <- make_common_mesh_fixture()
  face_path <- file.path(path, "maps", "map-1", "geometry", "faces.parquet")
  faces <- arrow::read_parquet(face_path)
  faces$vertex_id_3 <- "not-a-vertex"
  arrow::write_parquet(faces, face_path)

  expect_length(common_mesh_problems(path, "structure"), 0)
  expect_true(any(grepl(
    "unknown vertex_id",
    common_mesh_problems(path, "full"),
    fixed = TRUE
  )))
  expect_error(CommonMesh(path), "unknown vertex_id")
})

test_that("manifest deidentification state is explicit", {
  path <- make_common_mesh_fixture()
  manifest_path <- file.path(path, "manifest.json")
  manifest <- jsonlite::read_json(manifest_path, simplifyVector = TRUE)
  manifest$deidentification_status <- "yes"
  jsonlite::write_json(manifest, manifest_path, auto_unbox = TRUE)

  expect_true(any(grepl(
    "deidentification_status",
    common_mesh_problems(path),
    fixed = TRUE
  )))
})

test_that("changing a CommonMesh path revalidates the object", {
  path <- make_common_mesh_fixture()
  bundle <- CommonMesh(path)

  expect_error(bundle@path <- tempdir(), "must end in `.cmesh` or `.mesh`")
})

test_that("optional signal tables and samples are validated", {
  path <- make_common_mesh_fixture()
  signal_root <- file.path(path, "maps", "map-1", "signals")
  sample_root <- file.path(signal_root, "samples", "signal_kind=bipolar_egm")
  dir.create(sample_root, recursive = TRUE)

  arrow::write_parquet(
    data.frame(
      trace_id = "trace-1",
      point_id = "p1",
      signal_kind = "bipolar_egm",
      channel = "M1-M2",
      sample_rate = 1000,
      units = "mV"
    ),
    file.path(signal_root, "traces.parquet")
  )
  arrow::write_parquet(
    data.frame(
      trace_id = "trace-1",
      sample_index = 0:2,
      value = c(0, 0.5, 0)
    ),
    file.path(sample_root, "part-0.parquet")
  )

  expect_length(common_mesh_problems(path), 0)

  samples <- arrow::read_parquet(file.path(sample_root, "part-0.parquet"))
  samples$trace_id <- "unknown-trace"
  arrow::write_parquet(samples, file.path(sample_root, "part-0.parquet"))

  expect_true(any(grepl(
    "unknown trace_id",
    common_mesh_problems(path),
    fixed = TRUE
  )))
})

test_that("large tables stay lazy until collection", {
  path <- make_common_mesh_fixture()
  bundle <- CommonMesh(path)

  vertex_path <- mesh_table_path(bundle, "vertices")
  dataset <- mesh_dataset(bundle, "vertices")

  expect_true(file.exists(vertex_path))
  expect_s3_class(dataset, "Dataset")

  preview <- mesh_collect(
    bundle,
    "vertices",
    columns = c("vertex_id", "x"),
    n = 2
  )
  expect_identical(names(preview), c("vertex_id", "x"))
  expect_equal(nrow(preview), 2)

  summary <- dataset |>
    dplyr::filter(x >= 0) |>
    dplyr::summarise(n = dplyr::n()) |>
    dplyr::collect()
  expect_equal(summary$n, 3)
})

test_that("table writes validate and refresh the mirror", {
  path <- make_common_mesh_fixture()
  bundle <- CommonMesh(path)

  measurements <- data.frame(
    point_id = "p1",
    measurement_name = "bipolar_voltage",
    value = 1.2
  )
  bundle <- mesh_write_table(
    bundle,
    "point_measurements",
    measurements
  )

  expect_true(S7::S7_inherits(bundle, CommonMesh))
  expect_equal(
    mesh_collect(bundle, "point_measurements", n = NULL),
    measurements
  )

  bad <- data.frame(annotation = 1)
  expect_error(
    mesh_write_table(bundle, "point_annotations", bad),
    "missing column"
  )
  expect_false(file.exists(mesh_table_path(
    bundle,
    "point_annotations",
    must_exist = FALSE
  )))
})

test_that("partitioned signal samples support lazy queries", {
  path <- make_common_mesh_fixture()
  bundle <- CommonMesh(path)

  traces <- data.frame(
    trace_id = "trace-1",
    point_id = "p1",
    signal_kind = "bipolar_egm",
    channel = "M1-M2",
    sample_rate = 1000,
    units = "mV"
  )
  bundle <- mesh_write_table(bundle, "traces", traces)

  samples <- data.frame(
    trace_id = "trace-1",
    signal_kind = "bipolar_egm",
    sample_index = 0:2,
    value = c(0, 0.5, 0)
  )
  bundle <- mesh_write_samples(bundle, samples)

  result <- mesh_dataset(bundle, "signal_samples") |>
    dplyr::filter(trace_id == "trace-1") |>
    dplyr::summarise(max_value = max(value)) |>
    dplyr::collect()

  expect_equal(result$max_value, 0.5)
})
