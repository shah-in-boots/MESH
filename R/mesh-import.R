#' Import a mapping study into a CommonMesh bundle
#'
#' Reads a vendor export and writes a `.cmesh` bundle. The vendor files are
#' only read, never changed, and the bundle does not need them afterwards.
#'
#' @section Supported sources:
#' - `"carto"`: a CARTO 3 study export (study XML, `*.mesh`, `*_car.txt`, and
#'   one point XML and ECG text file per mapping point).
#' - `"ensite"`: an EnSite Precision export (`DxLandmarkGeo.xml` with
#'   `DxL_*.csv`) or an EnSite X export (`*Model*.xml` with `Map_*.csv` and
#'   `Wave_*.csv`).
#' - `"argo"`: one patient folder of the public ARGO dataset on PhysioNet
#'   (CARTO 3 maps, with signals in WFDB). Needs the EGM package.
#'
#' Rhythmia is not supported yet.
#'
#' @section Signals:
#' The recordings of one map are stored end to end in one 16-bit WFDB record,
#' `signals/points.hea` and `signals/points.dat`. The `traces` table says at
#' which sample each mapping point starts. Channels are stored by role, because
#' the mapping electrode pair changes from point to point: `MAP BI`, `MAP UNI1`,
#' `MAP UNI2`, `REF`, then the surface leads and the coronary sinus. The
#' vendor's own channel name is kept in `traces`.
#'
#' @section Privacy:
#' A vendor export can carry a patient name in its study name and file names.
#' The study name is not copied. Map names are copied, and the manifest
#' reports the de-identification status as `"unknown"` for vendor exports.
#'
#' @param path Folder, or `.zip` archive, holding one study export.
#' @param dest Bundle to create; its name must end in `.cmesh` or `.mesh`.
#' @param format Source format. `"auto"` asks [mesh_detect_format()].
#' @param maps Optional names of the maps to import. Defaults to all of them.
#' @param signals Import the recordings as well as the geometry and points.
#' @param case_id Identifier for the case. Defaults to the name of `dest`.
#' @param overwrite Replace an existing bundle at `dest`.
#' @param progress Optional function called with a message at each step.
#' @return A [CommonMesh()] handle on the new bundle.
#' @export
mesh_import <- function(
    path,
    dest,
    format = c("auto", "carto", "ensite", "argo"),
    maps = NULL,
    signals = TRUE,
    case_id = NULL,
    overwrite = FALSE,
    progress = NULL
) {
  format <- match.arg(format)
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) {
    stop("`path` must be one existing folder or .zip archive.", call. = FALSE)
  }
  if (!grepl("\\.c?mesh$", dest)) {
    stop("`dest` must end in `.cmesh` or `.mesh`.", call. = FALSE)
  }
  if (file.exists(dest) && !isTRUE(overwrite)) {
    stop("`dest` exists; set `overwrite = TRUE` to replace it.", call. = FALSE)
  }
  # Only ever replace something that is itself a bundle
  if (file.exists(dest) && !file.exists(file.path(dest, "manifest.json"))) {
    stop("`dest` exists and is not a mesh bundle; it was left alone.",
         call. = FALSE)
  }
  say <- if (is.null(progress)) function(...) invisible() else {
    function(...) progress(paste0(...))
  }

  root <- path
  if (!dir.exists(path)) {
    root <- tempfile("mesh-unzip-")
    dir.create(root)
    on.exit(unlink(root, recursive = TRUE), add = TRUE)
    say("Unpacking ", basename(path))
    utils::unzip(path, exdir = root)
  }
  found <- .mesh_find_export(root)
  if (format != "auto" && !identical(found$format, format)) {
    stop(sprintf("No %s export was found in `path`.", format), call. = FALSE)
  }
  if (is.na(found$format)) {
    stop("`path` does not hold a mapping export mesh can read.", call. = FALSE)
  }

  study <- switch(
    found$format,
    carto = .mesh_read_carto(found$root, maps, signals, say),
    ensite = .mesh_read_ensite(found$root, maps, signals, say),
    argo = .mesh_read_argo(found$root, maps, signals, say)
  )
  if (!length(study$maps)) {
    stop("The export holds no map with a surface.", call. = FALSE)
  }

  # Built beside the target, so a failed import leaves nothing half written
  dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
  building <- file.path(
    dirname(dest),
    paste0(".", basename(tempfile("mesh-import-")), ".cmesh")
  )
  on.exit(unlink(building, recursive = TRUE), add = TRUE)
  .mesh_write_study(
    study,
    building,
    case_id = case_id %||% sub("\\.c?mesh$", "", basename(dest)),
    source = basename(path),
    say = say
  )
  CommonMesh(building, validation = "full")

  if (file.exists(dest)) {
    unlink(dest, recursive = TRUE)
  }
  if (!file.rename(building, dest)) {
    stop("Could not move the finished bundle to `dest`.", call. = FALSE)
  }
  CommonMesh(dest, validation = "structure")
}

#' Tell which mapping system a folder came from
#'
#' Looks at file names, and reads only the first line of candidate files.
#'
#' @param path A folder.
#' @return `"carto"`, `"ensite"`, `"argo"`, or `NA` when nothing is recognised.
#' @export
mesh_detect_format <- function(path) {
  files <- list.files(path)
  if (all(c("XYZmesh.txt", "ConnectivityList.txt") %in% files)) {
    return("argo")
  }
  if (!is.na(.mesh_carto_study_xml(path, files))) {
    return("carto")
  }
  # EnSite geometry sits beside, or one level above, its CSV files
  xml <- grep("(Landmark|Model).*\\.xml$", files, value = TRUE)
  for (file in xml) {
    top <- readLines(file.path(path, file), n = 20L, warn = FALSE)
    if (any(grepl("<DIF", top, fixed = TRUE))) {
      return("ensite")
    }
  }
  NA_character_
}

# The export may sit a few folders below what the user pointed at
.mesh_find_export <- function(path, depth = 3L) {
  format <- mesh_detect_format(path)
  if (!is.na(format) || depth == 0L) {
    return(list(root = path, format = format))
  }
  for (folder in list.dirs(path, recursive = FALSE)) {
    found <- .mesh_find_export(folder, depth - 1L)
    if (!is.na(found$format)) {
      return(found)
    }
  }
  list(root = path, format = NA_character_)
}


# writer ----------------------------------------------------------------
#
# Every importer returns list(system, deidentification, maps), and each map is
#   name        display name
#   vertices    n x 3 matrix
#   faces       n x 3 matrix, 1-based rows of `vertices`
#   fields      data frame, one column per value on the vertices
#   units       named character, units of `fields` and `measurements`
#   points      data frame: vendor_id, x, y, z and optional columns
#   annotations data frame, one row per point (or NULL)
#   measurements data frame, one column per value, one row per point (or NULL)
#   lesions     data frame with x, y, z (or NULL)
#   signals     NULL, or list(rate, channels, read) where read(i) gives point
#               i's samples in mV as a matrix with one column per channel and
#               an attribute `source` naming the vendor's channels

.mesh_write_study <- function(study, path, case_id, source, say) {
  dir.create(path, recursive = TRUE)
  ids <- .mesh_safe_ids(vapply(study$maps, `[[`, "", "name"))
  frame <- "native"

  index <- lapply(seq_along(study$maps), function(i) {
    map <- study$maps[[i]]
    say("Writing map ", map$name)
    .mesh_write_map(map, ids[[i]], file.path(path, "maps", ids[[i]]), frame, say)
    data.frame(
      map_id = ids[[i]],
      name = map$name,
      relative_path = file.path("maps", ids[[i]]),
      system = study$system,
      n_vertices = nrow(map$vertices),
      n_faces = nrow(map$faces),
      n_points = nrow(map$points),
      has_signals = !is.null(map$signals)
    )
  })
  arrow::write_parquet(do.call(rbind, index), file.path(path, "maps.parquet"))
  arrow::write_parquet(
    data.frame(coordinate_frame_id = frame, units = "mm"),
    file.path(path, "coordinate_frames.parquet")
  )
  dir.create(file.path(path, "provenance"))
  arrow::write_parquet(
    data.frame(
      import_id = "import-1",
      system = study$system,
      source = source,
      importer = paste("MESH", utils::packageVersion("MESH")),
      imported_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    ),
    file.path(path, "provenance", "imports.parquet")
  )
  jsonlite::write_json(
    list(
      format_version = "0.1.0",
      case_id = case_id,
      deidentification_status = study$deidentification
    ),
    file.path(path, "manifest.json"),
    auto_unbox = TRUE,
    pretty = TRUE
  )
}

.mesh_write_map <- function(map, map_id, path, frame, say) {
  put <- function(data, ...) {
    file <- file.path(path, ...)
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    arrow::write_parquet(data, file)
  }
  vertex <- sprintf("v%d", seq_len(nrow(map$vertices)))
  put(
    data.frame(
      vertex_id = vertex, map_id = map_id, coordinate_frame_id = frame,
      x = map$vertices[, 1], y = map$vertices[, 2], z = map$vertices[, 3]
    ),
    "geometry", "vertices.parquet"
  )
  put(
    data.frame(
      face_id = sprintf("f%d", seq_len(nrow(map$faces))), map_id = map_id,
      vertex_id_1 = vertex[map$faces[, 1]],
      vertex_id_2 = vertex[map$faces[, 2]],
      vertex_id_3 = vertex[map$faces[, 3]]
    ),
    "geometry", "faces.parquet"
  )
  if (length(map$fields)) {
    put(
      data.frame(
        field_id = rep(names(map$fields), each = length(vertex)),
        vertex_id = rep(vertex, times = length(map$fields)),
        value = as.double(unlist(map$fields, use.names = FALSE)),
        units = rep(unname(map$units[names(map$fields)]), each = length(vertex))
      ),
      "fields", "surface_fields.parquet"
    )
  }

  points <- map$points
  count <- nrow(points)
  point <- sprintf("p%d", seq_len(count))
  nearest <- .mesh_nearest_vertex(
    as.matrix(points[c("x", "y", "z")]), map$vertices
  )
  put(
    data.frame(
      point_id = point,
      map_id = rep(map_id, count),
      coordinate_frame_id = rep(frame, count),
      vendor_point_id = as.character(points$vendor_id),
      x = as.double(points$x), y = as.double(points$y), z = as.double(points$z),
      nearest_vertex_id = vertex[nearest$vertex],
      surface_distance = nearest$distance
    ),
    "points", "mapping_points.parquet"
  )
  if (!is.null(map$annotations)) {
    put(cbind(point_id = point, map$annotations),
        "points", "point_annotations.parquet")
  }
  if (length(map$measurements)) {
    put(
      data.frame(
        point_id = rep(point, times = length(map$measurements)),
        measurement_name = rep(names(map$measurements), each = count),
        value = as.double(unlist(map$measurements, use.names = FALSE)),
        units = rep(unname(map$units[names(map$measurements)]), each = count)
      ),
      "points", "point_measurements.parquet"
    )
  }
  if (!is.null(map$lesions) && nrow(map$lesions)) {
    put(
      cbind(
        lesion_id = sprintf("l%d", seq_len(nrow(map$lesions))),
        map$lesions
      ),
      "ablation", "lesions.parquet"
    )
  }
  if (!is.null(map$signals)) {
    say("Writing ", count, " recordings for ", map$name)
    put(
      .mesh_write_record(map$signals, point, file.path(path, "signals")),
      "signals", "traces.parquet"
    )
  }
  jsonlite::write_json(
    list(map_id = map_id, name = map$name),
    file.path(path, "map.json"),
    auto_unbox = TRUE, pretty = TRUE
  )
}

# One interleaved 16-bit WFDB record for the whole map, one point at a time, so
# memory holds a single recording. CARTO counts are 0.003 mV each, which this
# gain reproduces exactly; it reaches +/- 98 mV.
.mesh_signal_gain <- 1000 / 3

.mesh_write_record <- function(signals, point, dir) {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  connection <- file(file.path(dir, "points.dat"), "wb")
  on.exit(close(connection), add = TRUE)
  channels <- signals$channels
  kinds <- .mesh_signal_kind(channels)
  start <- 0
  clipped <- 0L

  traces <- lapply(seq_along(point), function(i) {
    samples <- signals$read(i)
    if (is.null(samples) || !nrow(samples)) {
      return(NULL)
    }
    counts <- round(samples * .mesh_signal_gain)
    counts[is.na(counts)] <- 0
    over <- abs(counts) > 32767
    if (any(over)) {
      clipped <<- clipped + sum(over)
      counts[over] <- sign(counts[over]) * 32767
    }
    writeBin(as.integer(t(counts)), connection, size = 2L, endian = "little")
    source <- attr(samples, "source")
    present <- !is.na(source)
    row <- data.frame(
      trace_id = paste(point[[i]], channels[present], sep = ":"),
      point_id = point[[i]],
      signal_kind = kinds[present],
      channel = source[present],
      record_channel = channels[present],
      sample_rate = signals$rate,
      units = "mV",
      start_sample = start,
      n_samples = nrow(samples)
    )
    start <<- start + nrow(samples)
    row
  })
  traces <- do.call(rbind, traces)
  if (is.null(traces)) {
    stop("No recording could be read for this map.", call. = FALSE)
  }
  if (clipped) {
    warning(clipped, " samples were beyond +/- 98 mV and were clipped.",
            call. = FALSE)
  }
  writeLines(
    c(
      sprintf("points %d %s %.0f", length(channels),
              format(signals$rate, digits = 12), start),
      sprintf("points.dat 16 333.333333333(0)/mV 16 0 0 0 0 %s", channels)
    ),
    file.path(dir, "points.hea")
  )
  traces
}

.mesh_surface_leads <- c("I", "II", "III", "aVR", "aVL", "aVF", paste0("V", 1:6))

.mesh_signal_kind <- function(channel) {
  ifelse(channel %in% .mesh_surface_leads, "surface_ecg",
         ifelse(grepl("^MAP UNI", channel), "unipolar_egm",
                ifelse(grepl("^MAP", channel), "bipolar_egm", "reference_egm")))
}

# Folder-safe and unique, but still readable
.mesh_safe_ids <- function(names) {
  ids <- gsub("[^A-Za-z0-9_-]+", "-", names)
  ids <- gsub("^-+|-+$", "", ids)
  ids[!nzchar(ids)] <- "map"
  make.unique(ids, sep = "-")
}

.mesh_nearest_vertex <- function(points, vertices) {
  columns <- t(vertices)
  found <- vapply(seq_len(nrow(points)), function(i) {
    if (anyNA(points[i, ])) {
      return(c(NA_real_, NA_real_))
    }
    squared <- colSums((columns - points[i, ])^2)
    nearest <- which.min(squared)
    c(nearest, sqrt(squared[[nearest]]))
  }, numeric(2))
  list(vertex = as.integer(found[1, ]), distance = as.double(found[2, ]))
}

# Drop vertices no face uses and renumber the faces to match
.mesh_compact <- function(vertices, faces, fields) {
  used <- sort(unique(as.vector(faces)))
  renumber <- integer(nrow(vertices))
  renumber[used] <- seq_along(used)
  list(
    vertices = vertices[used, , drop = FALSE],
    faces = matrix(renumber[faces], ncol = 3L),
    fields = fields[used, , drop = FALSE]
  )
}

.mesh_parse_matrix <- function(lines, columns) {
  values <- scan(text = lines, quiet = TRUE)
  if (length(values) %% length(lines) != 0L) {
    stop("A numeric block has rows of different lengths.", call. = FALSE)
  }
  values <- matrix(values, nrow = length(lines), byrow = TRUE)
  if (ncol(values) < columns) {
    stop("A numeric block has too few columns.", call. = FALSE)
  }
  values
}

`%||%` <- function(x, y) if (is.null(x)) y else x
