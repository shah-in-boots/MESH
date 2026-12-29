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
#'   per mapping point, with its annotations, its measurements, and the
#'   `study_time` in seconds at which its recording began), `lesions` (or
#'   `NULL`), those of the study that lie in the map's coordinates,
#'   `filters` (or `NULL`), the rules by which the vendor chose its points, and
#'   `labels`, a list with one entry per [mesh_label()]: its `label_id`,
#'   `name`, `kind`, `vertices` (rows), `positions`, and `size`, the length of a
#'   ring in mm or the area of a region in square mm, and `orientation` (or
#'   `NULL`), with `directions`, whose rows are the patient's left, head and
#'   front in the map's axes, and `source`, `"vendor"` or `"user"` (see
#'   [mesh_orient()]).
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
  decisions <- read("point_decisions")
  if (!is.null(decisions)) {
    points$decision <- decisions$decision[
      match(points$point_id, decisions$point_id)
    ]
  }
  measured <- read("point_measurements")
  for (name in unique(measured$measurement_name)) {
    rows <- measured[measured$measurement_name == name, ]
    points[[name]] <- rows$value[match(points$point_id, rows$point_id)]
  }

  filters <- read("point_filters")

  study <- function(table) {
    path <- mesh_table_path(
      .mesh_context(x)$common_mesh, table, must_exist = FALSE
    )
    if (file.exists(path)) as.data.frame(arrow::read_parquet(path)) else NULL
  }
  clocks <- study("clocks")
  recordings <- study("recordings")
  if (!is.null(points$recording_id) && !is.null(recordings)) {
    points$study_time <- .mesh_study_time(recordings, clocks)[
      match(points$recording_id, recordings$recording_id)
    ]
  }
  lesions <- study("lesions")
  if (!is.null(lesions$coordinate_frame_id)) {
    lesions <- lesions[
      lesions$coordinate_frame_id == vertices$coordinate_frame_id[[1]], ]
    lesions$study_time <- .mesh_study_time(lesions, clocks)
    rownames(lesions) <- NULL
  }

  positions <- unname(as.matrix(vertices[c("x", "y", "z")]))
  corners <- cbind(
    row_of(faces$vertex_id_1), row_of(faces$vertex_id_2),
    row_of(faces$vertex_id_3)
  )
  list(
    vertices = positions,
    faces = corners,
    fields = fields,
    points = points,
    lesions = if (NROW(lesions)) lesions,
    filters = filters,
    labels = .mesh_shell_labels(
      read("labels"), read("label_points"), vertices$vertex_id, positions,
      corners
    ),
    orientation = .mesh_orientation(read("orientation"))
  )
}

.mesh_study_time <- function(data, clocks) {
  row <- match(data$clock_id, clocks$clock_id)
  clocks$study_origin[row] + clocks$rate[row] * data$clock_time
}

#' Find a map's recordings
#'
#' Each recording is a WFDB record, which any WFDB reader can open. Several
#' points can share one. This gives, for each mapping point, the record it was
#' taken from and the channels it was measured on.
#'
#' @inheritParams mesh_shell
#' @return `NULL` when the map holds no recordings, otherwise a list with
#'   - `points`: one row per point that has a recording, with `point_id`,
#'     `recording_id`, `path` (the `.hea` file), `sample_rate`, `n_samples`,
#'     and `study_time`, the second at which the recording began;
#'   - `traces`: one row per point and role (`MAP BI`, `MAP UNI1`, `MAP UNI2`,
#'     `REF`), with the `channel` of the record that played it;
#'   - `channels`: every channel of those recordings and its `signal_kind`.
#' @export
mesh_recordings <- function(x, map_id = NULL) {
  bundle <- .mesh_context(x)$common_mesh
  path <- mesh_table_path(bundle, "recordings", must_exist = FALSE)
  traces <- mesh_table_path(x, "traces", map_id = map_id, must_exist = FALSE)
  if (!file.exists(path) || !file.exists(traces)) {
    return(NULL)
  }
  recordings <- as.data.frame(arrow::read_parquet(path))
  recordings$study_time <- .mesh_study_time(
    recordings, as.data.frame(arrow::read_parquet(mesh_table_path(bundle, "clocks")))
  )
  points <- as.data.frame(arrow::read_parquet(
    mesh_table_path(x, "mapping_points", map_id = map_id)
  ))
  row <- match(points$recording_id, recordings$recording_id)
  kept <- !is.na(recordings$relative_path[row])
  row <- row[kept]
  points <- data.frame(
    point_id = points$point_id[kept],
    recording_id = recordings$recording_id[row],
    path = file.path(bundle@path, recordings$relative_path[row]),
    recordings[row, c("sample_rate", "n_samples", "study_time")],
    row.names = NULL
  )
  channels <- as.data.frame(arrow::read_parquet(
    mesh_table_path(bundle, "channels")
  ))
  list(
    points = points,
    traces = as.data.frame(arrow::read_parquet(traces)),
    channels = channels[channels$recording_id %in% points$recording_id, ]
  )
}

# The samples of one record written by MESH, in mV
.mesh_read_record <- function(path) {
  header <- readLines(path, warn = FALSE)
  names <- sub("^\\S+ 16 \\S+ 16 0 0 0 0 ", "", header[-1])
  file <- sub("\\.hea$", ".dat", path)
  counts <- readBin(file, "integer", n = file.size(file) / 2, size = 2L,
                    endian = "little")
  samples <- matrix(counts, ncol = length(names), byrow = TRUE)
  dimnames(samples) <- list(NULL, names)
  samples / .mesh_signal_gain
}
