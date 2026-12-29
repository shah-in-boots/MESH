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
#' @section What is stored:
#' A study is one patient's procedure. It holds maps, and each map has its own
#' chamber, rhythm, surface, and points. What the systems record is kept once,
#' at study level, because one recording often gives several points and can
#' serve more than one map:
#' - `recordings`: one row per moment recorded, with the time it began. Its
#'   channels are one 16-bit WFDB record, `signals/r1.hea` and `signals/r1.dat`,
#'   under the vendor's own channel names.
#' - `mapping_points`: each point names the recording it was taken from.
#' - `traces`: the part each channel played for a point, because the mapping
#'   electrode pair changes from point to point: `MAP BI`, `MAP UNI1`,
#'   `MAP UNI2`, `REF`. Surface leads belong to the recording as a whole.
#' - `clocks`: how each system's time relates to study time, which starts at
#'   zero with the first recording. See [mesh_set_clock()].
#'
#' Further exports of the same procedure join the study with [mesh_add()].
#'
#' @section Chamber and rhythm:
#' No supported export states them. They are taken from the map's name when it
#' holds one clear abbreviation (such as `LV` or `PVC`), and are otherwise
#' missing. Set or correct them with [mesh_describe_map()].
#'
#' @section Privacy:
#' A vendor export can carry a patient name in its study name and file names.
#' The study name is not copied. Map names are copied, and the manifest
#' reports the de-identification status as `"unknown"` for vendor exports.
#' Times are stored from the first recording. The system's own time at that
#' moment, which for EnSite is a calendar date, is kept only in
#' `clocks$source_origin`; set it to `NA` before sharing a bundle.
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

  export <- .mesh_open_export(path, format, maps, signals, say)
  on.exit(unlink(export$temporary, recursive = TRUE), add = TRUE)
  if (!length(export$study$maps)) {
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
    export$study,
    building,
    case_id = case_id %||% sub("\\.c?mesh$", "", basename(dest)),
    source = basename(path),
    say = say
  )
  CommonMesh(building, validation = "full")
  if (file.exists(dest)) {
    .mesh_carry_decisions(dest, building, say)
  }

  if (file.exists(dest)) {
    unlink(dest, recursive = TRUE)
  }
  if (!file.rename(building, dest)) {
    stop("Could not move the finished bundle to `dest`.", call. = FALSE)
  }
  CommonMesh(dest, validation = "structure")
}

# Importing again must not lose what a person decided in the bundle it replaces.
# Points are known again by their map and the vendor's own identifier, labels
# by their place.
.mesh_carry_decisions <- function(old, new, say) {
  known <- as.data.frame(arrow::read_parquet(file.path(old, "maps.parquet")))
  index <- as.data.frame(arrow::read_parquet(file.path(new, "maps.parquet")))
  for (name in c("chamber", "rhythm")) {
    source <- paste0(name, "_source")
    said <- known[known[[source]] %in% "user", ]
    row <- match(said$map_id, index$map_id)
    said <- said[!is.na(row), ]
    row <- row[!is.na(row)]
    index[[name]][row] <- said[[name]]
    index[[source]][row] <- rep("user", length(row))
  }
  arrow::write_parquet(index, file.path(new, "maps.parquet"))

  lost <- c(points = 0L, labels = 0L)
  # a map's own folder under either bundle; the file need not be there
  read <- function(bundle, map, table) {
    path <- file.path(bundle, "maps", map, .mesh_map_table_paths[[table]])
    if (file.exists(path)) as.data.frame(arrow::read_parquet(path))
  }
  write <- function(data, map, table) {
    arrow::write_parquet(
      data, file.path(new, "maps", map, .mesh_map_table_paths[[table]])
    )
  }
  for (map in known$map_id) {
    before <- read(old, map, "mapping_points")
    decided <- read(old, map, "point_decisions")
    if (is.null(decided) && !is.null(before$decision)) {
      # format 0.3.2 kept decisions among the points
      decided <- before[!is.na(before$decision), c("point_id", "decision")]
    }
    labels <- read(old, map, "labels")
    if (!map %in% index$map_id) {
      lost <- lost + c(NROW(decided), NROW(labels))
      next
    }
    if (NROW(decided)) {
      after <- read(new, map, "mapping_points")
      vendor <- before$vendor_point_id[match(decided$point_id, before$point_id)]
      decided$point_id <- after$point_id[match(vendor, after$vendor_point_id)]
      lost[["points"]] <- lost[["points"]] + sum(is.na(decided$point_id))
      decided <- decided[!is.na(decided$point_id), ]
      if (nrow(decided)) write(decided, map, "point_decisions")
    }
    turned <- read(old, map, "orientation")
    if ("user" %in% turned$source) write(turned, map, "orientation")
    if (NROW(labels)) {
      # a label is where it was put, on whatever vertex is there now
      places <- read(old, map, "label_points")
      shell <- read(new, map, "vertices")
      near <- .mesh_nearest_vertex(
        unname(as.matrix(places[c("x", "y", "z")])),
        unname(as.matrix(shell[c("x", "y", "z")]))
      )
      places$vertex_id <- shell$vertex_id[near$vertex]
      moved <- unique(places$label_id[near$distance > 1])
      lost[["labels"]] <- lost[["labels"]] + length(moved)
      labels <- labels[!labels$label_id %in% moved, ]
      places <- places[!places$label_id %in% moved, ]
      if (nrow(labels)) {
        write(labels, map, "labels")
        write(places, map, "label_points")
      }
    }
  }
  if (any(lost > 0L)) {
    warning(lost[["points"]], " decisions on points and ", lost[["labels"]],
            " labels no longer fit the new import and were dropped.",
            call. = FALSE)
  }
}

# Unpacks an archive if need be, finds the export in it, and reads all but the
# samples. `temporary` must outlive the study, which reads samples from there.
.mesh_open_export <- function(path, format, maps, signals, say) {
  root <- path
  temporary <- character()
  if (!dir.exists(path)) {
    root <- temporary <- tempfile("mesh-unzip-")
    dir.create(root)
    say("Unpacking ", basename(path))
  }
  done <- FALSE
  on.exit(if (!done) unlink(temporary, recursive = TRUE))
  if (length(temporary)) {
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
  done <- TRUE
  list(study = study, temporary = temporary)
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
# Every importer returns
#   system, deidentification
#   recordings  NULL, or list(time, rate, read). `time` holds one start per
#               recording, in seconds on the system's own clock (NA if the
#               export does not say); read(k) gives the samples of recording k
#               in mV as a matrix whose column names are the vendor's channel
#               names, and `read` is NULL when signals were not asked for
#   lesions     NULL, or data frame: x, y, z, and optionally kind, time (on
#               the same clock), and further numbers
#   maps        a list, and each map is
#     name        display name
#     vertices    n x 3 matrix
#     faces       n x 3 matrix, 1-based rows of `vertices`
#     fields      data frame, one column per value on the vertices
#     units       named character, units of `fields` and `measurements`
#     points      data frame: vendor_id, x, y, z, recording (which of
#                 `recordings`, or NA)
#     traces      NULL, or data frame: point (row of `points`), role, channel
#     annotations data frame, one row per point (or NULL)
#     measurements data frame, one column per value, one row per point (or NULL)

.mesh_format_version <- "0.3.4"

# What a new study starts from. mesh_add() starts from what is already there.
.mesh_first_import <- list(
  import = 1L, map_ids = character(), recordings = 0L, lesions = 0L,
  clocks = 0L, clock = NULL, place = TRUE, frame = "native"
)

.mesh_write_study <- function(study, path, case_id, source, say,
                              from = .mesh_first_import) {
  put <- function(data, ...) {
    file <- file.path(path, ...)
    dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
    arrow::write_parquet(data, file)
  }
  dir.create(path, recursive = TRUE)
  import <- sprintf("import-%d", from$import)
  ids <- .mesh_safe_ids(vapply(study$maps, `[[`, "", "name"), from$map_ids)
  frame <- from$frame

  # Study time is counted from the first recording of the first import
  clock <- from$clock %||% .mesh_new_clock(
    sprintf("clock-%d", from$clocks + 1L), study$system,
    study$recordings$time %||% study$lesions$time, place = from$place
  )
  put(clock, "clocks.parquet")

  recording_ids <- sprintf(
    "r%d", from$recordings + seq_along(study$recordings$time)
  )
  if (length(recording_ids)) {
    written <- .mesh_write_recordings(
      study, recording_ids, file.path(path, "signals"), say
    )
    put(
      data.frame(
        recording_id = recording_ids,
        clock_id = clock$clock_id,
        clock_time = study$recordings$time - clock$source_origin,
        sample_rate = as.double(study$recordings$rate),
        n_samples = written$n_samples,
        relative_path = ifelse(
          is.na(written$n_samples), NA_character_,
          paste0("signals/", recording_ids, ".hea")
        )
      ),
      "signals", "recordings.parquet"
    )
    if (!is.null(written$channels)) {
      put(written$channels, "signals", "channels.parquet")
    }
  }

  index <- lapply(seq_along(study$maps), function(i) {
    map <- study$maps[[i]]
    say("Writing map ", map$name)
    recorded <- map$points$recording
    has_signals <- length(recording_ids) > 0L &&
      any(!is.na(written$n_samples[recorded]))
    .mesh_write_map(
      map, ids[[i]], file.path(path, "maps", ids[[i]]), frame, recording_ids,
      if (has_signals) !is.na(written$n_samples), study$recordings$rate
    )
    context <- .mesh_name_context(map$name)
    data.frame(
      map_id = ids[[i]],
      name = map$name,
      relative_path = file.path("maps", ids[[i]]),
      system = study$system,
      import_id = import,
      chamber = context$chamber,
      chamber_source = if (is.na(context$chamber)) NA_character_ else "map name",
      rhythm = context$rhythm,
      rhythm_source = if (is.na(context$rhythm)) NA_character_ else "map name",
      n_vertices = nrow(map$vertices),
      n_faces = nrow(map$faces),
      n_points = nrow(map$points),
      has_signals = has_signals
    )
  })
  if (length(index)) {
    put(do.call(rbind, index), "maps.parquet")
  }
  if (!is.null(study$lesions) && nrow(study$lesions)) {
    lesions <- study$lesions
    time <- lesions$time %||% rep(NA_real_, nrow(lesions))
    lesions$time <- NULL
    put(
      cbind(
        lesion_id = sprintf("l%d", from$lesions + seq_len(nrow(lesions))),
        import_id = import,
        coordinate_frame_id = frame,
        clock_id = clock$clock_id,
        clock_time = time - clock$source_origin,
        lesions
      ),
      "ablation", "lesions.parquet"
    )
  }
  put(
    data.frame(coordinate_frame_id = frame, units = "mm"),
    "coordinate_frames.parquet"
  )
  put(
    data.frame(
      import_id = import,
      system = study$system,
      source = source,
      importer = paste("MESH", utils::packageVersion("MESH")),
      imported_at = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC")
    ),
    "provenance", "imports.parquet"
  )
  jsonlite::write_json(
    list(
      format_version = .mesh_format_version,
      case_id = case_id,
      deidentification_status = study$deidentification
    ),
    file.path(path, "manifest.json"),
    auto_unbox = TRUE,
    pretty = TRUE
  )
}

.mesh_write_map <- function(map, map_id, path, frame, recording_ids, readable,
                            rate) {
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
  if (!is.null(map$orientation)) {
    put(.mesh_orientation_table(map$orientation, "vendor"),
        "geometry", "orientation.parquet")
  }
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
  recorded <- points$recording %||% rep(NA_integer_, count)
  nearest <- .mesh_nearest_vertex(
    as.matrix(points[c("x", "y", "z")]), map$vertices
  )
  mapping <- data.frame(
    point_id = point,
    map_id = rep(map_id, count),
    coordinate_frame_id = rep(frame, count),
    vendor_point_id = as.character(points$vendor_id),
    recording_id = as.character(recording_ids[recorded]),
    x = as.double(points$x), y = as.double(points$y), z = as.double(points$z),
    nearest_vertex_id = vertex[nearest$vertex],
    surface_distance = nearest$distance
  )
  projection <- .mesh_complete_projection(
    map$projection, as.matrix(points[c("x", "y", "z")]), map$vertices, map$faces
  )
  mapping <- cbind(mapping, projection)
  put(mapping, "points", "mapping_points.parquet")
  if (NROW(map$filters)) {
    put(map$filters, "points", "point_filters.parquet")
  }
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
  traces <- map$traces
  if (!is.null(readable) && !is.null(traces)) {
    traces <- traces[readable[recorded[traces$point]] %in% TRUE, ]
    put(
      data.frame(
        trace_id = paste(point[traces$point], traces$role, sep = ":"),
        point_id = point[traces$point],
        role = traces$role,
        signal_kind = .mesh_signal_kind(traces$role),
        channel = traces$channel,
        sample_rate = rep(as.double(rate), nrow(traces)),
        units = rep("mV", nrow(traces))
      ),
      "signals", "traces.parquet"
    )
  }
  jsonlite::write_json(
    list(map_id = map_id, name = map$name),
    file.path(path, "map.json"),
    auto_unbox = TRUE, pretty = TRUE
  )
}

# One interleaved 16-bit WFDB record per recording, read and written one at a
# time, so memory holds a single one. CARTO counts are 0.003 mV each, which
# this gain reproduces exactly; it reaches +/- 98 mV.
.mesh_signal_gain <- 1000 / 3

.mesh_write_recordings <- function(study, ids, dir, say) {
  recordings <- study$recordings
  n_samples <- rep(NA_real_, length(ids))
  if (is.null(recordings$read)) {
    return(list(n_samples = n_samples, channels = NULL))
  }
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  say("Writing ", length(ids), " recordings")

  # What a channel was used for decides its kind; one channel can have been
  # the mapping pair of one point and the reference of another
  used <- do.call(rbind, lapply(study$maps, function(map) {
    if (is.null(map$traces)) return(NULL)
    data.frame(
      recording = map$points$recording[map$traces$point],
      channel = map$traces$channel, role = map$traces$role
    )
  }))
  used <- unique(used[order(!grepl("^MAP", used$role)), ])
  used <- split(used[c("channel", "role")], used$recording)

  clipped <- 0
  channels <- vector("list", length(ids))
  for (k in seq_along(ids)) {
    samples <- recordings$read(k)
    if (is.null(samples) || !nrow(samples)) {
      next
    }
    counts <- round(samples * .mesh_signal_gain)
    counts[is.na(counts)] <- 0
    over <- abs(counts) > 32767
    if (any(over)) {
      clipped <- clipped + sum(over)
      counts[over] <- sign(counts[over]) * 32767
    }
    names <- colnames(samples)
    connection <- file(file.path(dir, paste0(ids[[k]], ".dat")), "wb")
    writeBin(as.integer(t(counts)), connection, size = 2L, endian = "little")
    close(connection)
    writeLines(
      c(
        sprintf("%s %d %s %d", ids[[k]], length(names),
                format(recordings$rate, digits = 12), nrow(samples)),
        sprintf("%s.dat 16 333.333333333(0)/mV 16 0 0 0 0 %s", ids[[k]], names)
      ),
      file.path(dir, paste0(ids[[k]], ".hea"))
    )
    n_samples[[k]] <- nrow(samples)
    role <- used[[as.character(k)]]
    role <- role$role[match(names, role$channel)]
    kind <- .mesh_signal_kind(ifelse(is.na(role), names, role))
    kind[names %in% .mesh_surface_leads] <- "surface_ecg"
    channels[[k]] <- data.frame(
      recording_id = ids[[k]], channel = names, signal_kind = kind
    )
  }
  if (all(is.na(n_samples))) {
    stop("None of the recordings could be read.", call. = FALSE)
  }
  if (clipped) {
    warning(clipped, " samples were beyond +/- 98 mV and were clipped.",
            call. = FALSE)
  }
  list(n_samples = n_samples, channels = do.call(rbind, channels))
}

.mesh_surface_leads <- c("I", "II", "III", "aVR", "aVL", "aVF", paste0("V", 1:6))

.mesh_signal_kind <- function(channel) {
  ifelse(channel %in% .mesh_surface_leads, "surface_ecg",
         ifelse(grepl("^MAP UNI", channel), "unipolar_egm",
                ifelse(grepl("^MAP", channel), "bipolar_egm", "reference_egm")))
}

# Names the traces of points that share recordings. The same electrodes appear
# once per point that used them, and are stored once; vendors also give the
# bipole and unipole files of one point the same trace names, and those must
# not be merged.
#   recording, trace  one per row of `values`
#   wave              the file or block the row came from, to tell names apart
.mesh_name_traces <- function(recording, trace, wave, values) {
  values[is.na(values)] <- 0
  # two sums with unrelated weights stand for the whole row
  step <- seq_len(ncol(values))
  print <- paste(values %*% sin(step), values %*% cos(step * sqrt(2)))
  same <- paste(recording, trace, print, sep = "\r")
  first <- !duplicated(same)
  name <- trace[first]
  owner <- recording[first]
  shared <- function() {
    key <- paste(owner, name, sep = "\r")
    key %in% key[duplicated(key)]
  }
  clash <- shared()
  name[clash] <- paste(name[clash], wave[first][clash])
  if (any(shared())) {
    name <- stats::ave(name, owner, FUN = function(x) make.unique(x, sep = " "))
  }
  list(channel = name[match(same, same[first])], first = first)
}

# Chamber and rhythm, when a map's name says so in one clear abbreviation
.mesh_name_context <- function(name) {
  only <- function(pattern, fold, ignore) {
    pattern <- sprintf("(?<![A-Za-z])(%s)(?![A-Za-z])", pattern)
    found <- regmatches(
      name, gregexpr(pattern, name, perl = TRUE, ignore.case = ignore)
    )[[1]]
    found <- unique(fold(toupper(found)))
    if (length(found) == 1L) found else NA_character_
  }
  list(
    chamber = only("LVOT|RVOT|LV|RV|LA|RA|CS|AO|AORTA|PA|EPI", function(x) {
      x[x == "AO"] <- "AORTA"
      x
    }, TRUE),
    # AT is also a word, so rhythms count only in capitals
    rhythm = only("NSR|SR|SINUS|PVC|PAC|VT|AFL|AF|AT|PACED|PACING", function(x) {
      x[x %in% c("NSR", "SINUS")] <- "SR"
      x[x == "PACING"] <- "PACED"
      x
    }, FALSE)
  )
}

# Folder-safe and unique, but still readable
.mesh_safe_ids <- function(names, taken = character()) {
  ids <- gsub("[^A-Za-z0-9_-]+", "-", names)
  ids <- gsub("^-+|-+$", "", ids)
  ids[!nzchar(ids)] <- "map"
  utils::tail(make.unique(c(taken, ids), sep = "-"), length(ids))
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

# Where the vendor put each point on the shell, and whether it used the point.
# `position`, `surface` and `normal` are matrices with one row per point. The
# distance is negative inside the shell and positive outside it, and its sign
# is known only where there is an outward normal.
.mesh_projection <- function(position, surface, normal, displayed, used,
                             starred) {
  away <- position - surface
  side <- sign(rowSums(away * normal))
  distance <- sqrt(rowSums(away^2))
  flag <- function(x) ifelse(is.na(x), NA, x != 0)
  projection <- data.frame(
    surface_x = surface[, 1], surface_y = surface[, 2],
    surface_z = surface[, 3],
    normal_x = normal[, 1], normal_y = normal[, 2], normal_z = normal[, 3],
    projection_distance = distance,
    signed_distance = ifelse(side == 0, 1, side) * distance,
    vendor_displayed = flag(displayed),
    vendor_used = flag(used),
    vendor_starred = flag(starred)
  )
  # a software version that exports none of this leaves no empty columns
  known <- !vapply(projection, function(column) all(is.na(column)), NA)
  if (any(known)) projection[known]
}

# Measure on the shell itself what the vendor did not say, so that a distance
# means the same in every map. `distance_source` tells whose it is.
.mesh_complete_projection <- function(projection, position, vertices, faces) {
  count <- nrow(position)
  if (is.null(projection)) {
    projection <- data.frame(row.names = seq_len(count))
  }
  if (!is.null(projection$signed_distance)) {
    projection$distance_source <- rep("vendor", count)
    return(projection)
  }
  found <- .mesh_shell_distance(unname(position), vertices, faces)
  if (is.null(projection$projection_distance)) {
    projection[c("surface_x", "surface_y", "surface_z")] <-
      as.data.frame(found$surface)
    projection$projection_distance <- found$distance
  }
  projection$signed_distance <-
    ifelse(found$inside, -1, 1) * projection$projection_distance
  projection$distance_source <- rep("computed", count)
  projection
}

# Some CARTO surfaces list thousands of vertices at one position, joined by
# triangles of no size. One vertex per position is kept, with the values of the
# first, and the triangles that shrink to a line or a dot go.
.mesh_weld <- function(vertices, faces, fields) {
  key <- paste(vertices[, 1], vertices[, 2], vertices[, 3])
  faces[] <- match(key, key)[faces]
  flat <- faces[, 1] == faces[, 2] | faces[, 2] == faces[, 3] |
    faces[, 3] == faces[, 1]
  .mesh_compact(vertices, faces[!flat, , drop = FALSE], fields)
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
