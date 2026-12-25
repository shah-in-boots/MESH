#' Read a map's surface and points into R
#'
#' A whole surface is small enough to hold in memory, unlike the recordings, so
#' this is the reader a viewer or an analysis starts from.
#'
#' @param x A [CommonMesh()], [MappingCase()], or [ElectroAnatomicalMap()].
#' @param map_id Map identifier. May be omitted for a single-map bundle.
#' @return A list with `vertices` (a matrix in mm), `faces` (a matrix of
#'   1-based rows of `vertices`), `fields` (one row per vertex, one column per
#'   value, such as `bipolar_voltage` in mV or `lat` in ms), `points` (one row
#'   per mapping point, with its annotations and measurements), and `lesions`
#'   (or `NULL`).
#' @export
mesh_shell <- function(x, map_id = NULL) {
  read <- function(table) {
    path <- mesh_table_path(x, table, map_id = map_id, must_exist = FALSE)
    if (file.exists(path)) as.data.frame(arrow::read_parquet(path)) else NULL
  }
  vertices <- read("vertices")
  faces <- read("faces")
  row_of <- function(id) match(id, vertices$vertex_id)

  fields <- data.frame(row.names = seq_len(nrow(vertices)))
  long <- read("surface_fields")
  for (id in unique(long$field_id)) {
    rows <- long$field_id == id
    fields[[id]] <- NA_real_
    fields[[id]][row_of(long$vertex_id[rows])] <- long$value[rows]
  }

  points <- read("mapping_points")
  points$nearest_vertex <- row_of(points$nearest_vertex_id)
  annotations <- read("point_annotations")
  if (!is.null(annotations)) {
    extra <- setdiff(names(annotations), "point_id")
    points[extra] <- annotations[
      match(points$point_id, annotations$point_id), extra
    ]
  }
  measured <- read("point_measurements")
  for (name in unique(measured$measurement_name)) {
    rows <- measured[measured$measurement_name == name, ]
    points[[name]] <- rows$value[match(points$point_id, rows$point_id)]
  }

  list(
    vertices = unname(as.matrix(vertices[c("x", "y", "z")])),
    faces = cbind(
      row_of(faces$vertex_id_1), row_of(faces$vertex_id_2),
      row_of(faces$vertex_id_3)
    ),
    fields = fields,
    points = points,
    lesions = read("lesions")
  )
}

#' Find a map's recordings
#'
#' The recordings of a map are one WFDB record. This gives its path, which any
#' WFDB reader can open, and where in it each mapping point lies.
#'
#' @inheritParams mesh_shell
#' @return `NULL` when the map holds no recordings, otherwise a list with
#'   `path` (the `.hea` file), `sample_rate`, `points` (one row per point with
#'   `point_id`, 0-based `start_sample`, and `n_samples`), and `traces`, the
#'   complete trace table with the vendor's channel names.
#' @export
mesh_recordings <- function(x, map_id = NULL) {
  path <- mesh_table_path(x, "traces", map_id = map_id, must_exist = FALSE)
  header <- file.path(dirname(path), "points.hea")
  if (!file.exists(path) || !file.exists(header)) {
    return(NULL)
  }
  traces <- as.data.frame(arrow::read_parquet(path))
  points <- traces[
    !duplicated(traces$point_id), c("point_id", "start_sample", "n_samples")
  ]
  rownames(points) <- NULL
  list(
    path = header, sample_rate = traces$sample_rate[[1]],
    points = points, traces = traces
  )
}
