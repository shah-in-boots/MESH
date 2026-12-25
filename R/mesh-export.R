#' Export a map for openCARP
#'
#' Writes the files that openCARP and meshalyzer read. They are made from the
#' bundle and can be made again at any time, so nothing is ever read back from
#' them.
#'
#' For a map called `LV`:
#' - `LV.pts` and `LV.elem`: the surface, as triangles. Coordinates are in
#'   micrometres, as openCARP expects, and node numbers start at 0. Every
#'   element has region 1.
#' - `LV.<field>.dat`: one value per vertex, in the units listed in
#'   `LV.units.json`.
#' - `LV.points.pts`, with `LV.points.<value>.dat`: the mapping points.
#' - `LV.points.<role>.igb`: the electrograms of the mapping points, in mV, one
#'   node per point and one frame per sample. Each point starts at its own
#'   `study_time`, written as `LV.points.study_time.dat`.
#' - `LV.lesions.pts`: ablation sites.
#'
#' A value that is missing is written as `NaN`. The surface is a shell, not a
#' tissue volume, and has no fibre directions, so a simulation needs a mesh
#' built from it first.
#'
#' @inheritParams mesh_shell
#' @param dir Folder to write to. Defaults to the map's `exports/opencarp`
#'   folder in the bundle.
#' @param signals Whether to write the electrograms.
#' @return The paths written, invisibly.
#' @export
mesh_export_opencarp <- function(x, map_id = NULL, dir = NULL, signals = TRUE) {
  context <- .mesh_context(x, map_id)
  id <- .mesh_resolve_map_id(context$common_mesh, context$map_id)
  dir <- dir %||% file.path(
    context$common_mesh@path, "maps", id, "exports", "opencarp"
  )
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  shell <- mesh_shell(context$common_mesh, id)
  written <- character()
  target <- function(...) {
    file <- file.path(dir, paste(c(id, ...), collapse = "."))
    written <<- c(written, file)
    file
  }
  units <- list(coordinates = "um")

  .mesh_write_pts(shell$vertices, target("pts"))
  writeLines(
    c(nrow(shell$faces), sprintf(
      "Tr %d %d %d 1",
      shell$faces[, 1] - 1L, shell$faces[, 2] - 1L, shell$faces[, 3] - 1L
    )),
    target("elem")
  )
  said <- mesh_table_path(context$common_mesh, "surface_fields", id, FALSE)
  if (file.exists(said)) {
    said <- unique(as.data.frame(arrow::read_parquet(
      said, col_select = c("field_id", "units")
    )))
    units[said$field_id] <- said$units
  }
  for (field in names(shell$fields)) {
    .mesh_write_dat(shell$fields[[field]], target(field, "dat"))
  }

  points <- shell$points
  if (nrow(points)) {
    .mesh_write_pts(as.matrix(points[c("x", "y", "z")]), target("points", "pts"))
    said <- mesh_table_path(context$common_mesh, "point_measurements", id, FALSE)
    said <- if (file.exists(said)) unique(as.data.frame(arrow::read_parquet(
      said, col_select = c("measurement_name", "units")
    )))
    units[paste0("points.", said$measurement_name)] <- said$units
    values <- said$measurement_name
    if (any(!is.na(points$study_time))) {
      values <- c(values, "study_time")
      units[["points.study_time"]] <- "s"
    }
    for (value in values) {
      .mesh_write_dat(points[[value]], target("points", value, "dat"))
    }
  }
  recordings <- if (signals) mesh_recordings(context$common_mesh, id)
  if (!is.null(recordings)) {
    blocks <- .mesh_point_traces(recordings, points$point_id)
    for (role in names(blocks$samples)) {
      name <- paste0("points.", tolower(gsub(" ", "_", role)))
      .mesh_write_igb(blocks$samples[[role]], blocks$rate, target(name, "igb"))
      units[[name]] <- "mV"
    }
  }
  if (!is.null(shell$lesions)) {
    .mesh_write_pts(
      as.matrix(shell$lesions[c("x", "y", "z")]), target("lesions", "pts")
    )
  }
  jsonlite::write_json(units, target("units", "json"), auto_unbox = TRUE,
                       pretty = TRUE)
  invisible(written)
}

# One matrix per role, samples by points, NaN where a point has none. An IGB
# file has one rate and one length, so shorter recordings end in NaN.
.mesh_point_traces <- function(recordings, point_ids) {
  points <- recordings$points
  rate <- unique(points$sample_rate)
  if (length(rate) != 1L) {
    stop("The points of this map were sampled at different rates.",
         call. = FALSE)
  }
  traces <- recordings$traces
  roles <- unique(traces$role)
  samples <- lapply(roles, function(role) {
    matrix(NaN, max(points$n_samples), length(point_ids))
  })
  names(samples) <- roles
  traces$recording_id <- points$recording_id[match(traces$point_id, points$point_id)]
  for (id in unique(points$recording_id)) {
    record <- .mesh_read_record(points$path[[match(id, points$recording_id)]])
    own <- traces[traces$recording_id %in% id, ]
    for (role in unique(own$role)) {
      rows <- own[own$role == role, ]
      samples[[role]][
        seq_len(nrow(record)), match(rows$point_id, point_ids)
      ] <- record[, match(rows$channel, colnames(record))]
    }
  }
  list(rate = rate, samples = samples)
}

.mesh_write_pts <- function(points, file) {
  writeLines(c(nrow(points), sprintf(
    "%.3f %.3f %.3f", points[, 1] * 1000, points[, 2] * 1000, points[, 3] * 1000
  )), file)
}

.mesh_write_dat <- function(values, file) {
  text <- sprintf("%.10g", values)
  text[is.na(values)] <- "NaN"
  writeLines(text, file)
}

# IGB: a text header padded to 1024 bytes and closed by a form feed, then the
# values, all nodes of the first frame first
.mesh_write_igb <- function(samples, rate, file) {
  n <- nrow(samples)
  step <- 1000 / rate
  header <- paste0(
    sprintf("x:%d y:1 z:1 t:%d type:float systeme:little_endian", ncol(samples), n),
    "\r\n",
    sprintf("org_t:0 dim_t:%.10g inc_t:%.10g facteur:1 zero:0", (n - 1) * step, step),
    "\r\n",
    "unites_t:ms unites:mV\r\n"
  )
  # padding goes in lines, since some readers limit a line to 80 characters
  while (nchar(header) < 1021L) {
    room <- min(70L, 1021L - nchar(header))
    header <- paste0(header, strrep(" ", room), "\r\n")
  }
  header <- paste0(header, strrep(" ", 1023L - nchar(header)), "\f")
  connection <- file(file, "wb")
  on.exit(close(connection))
  writeChar(header, connection, eos = NULL)
  writeBin(as.double(t(samples)), connection, size = 4L, endian = "little")
}
