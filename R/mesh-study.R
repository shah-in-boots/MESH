# What belongs to a study as a whole: joining exports, naming what each map
# is, and the clocks.

#' Add another export of the same procedure to a study
#'
#' CARTO exports a whole study at once. EnSite exports one map, or one set of
#' lesions, at a time. This joins such exports into one bundle.
#'
#' Two exports from the same mapping system in the same procedure share its
#' clock and its coordinates, so a new map lies beside the old ones and falls
#' at the right moment without any alignment. That is assumed when the system
#' is the same, and refused when the two are more than a day apart, because
#' then they are probably not the same procedure. MESH cannot check that both
#' come from the same patient.
#'
#' A map that is already in the study, and a bare copy of a surface that is
#' already there, are left out.
#'
#' @param x A [CommonMesh()] or [MappingCase()].
#' @inheritParams mesh_import
#' @param same_system Whether the export shares the clock and coordinates of
#'   what is in the study. Defaults to whether the study already holds an
#'   export of that system. If not shared, the export gets a coordinate frame
#'   and a clock of its own; place the clock with [mesh_set_clock()] or
#'   [mesh_align_clock()].
#' @return `x`, refreshed.
#' @export
mesh_add <- function(
    x,
    path,
    format = c("auto", "carto", "ensite", "argo"),
    maps = NULL,
    signals = TRUE,
    same_system = NULL,
    progress = NULL
) {
  format <- match.arg(format)
  bundle <- .mesh_context(x)$common_mesh
  root <- bundle@path
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) {
    stop("`path` must be one existing folder or .zip archive.", call. = FALSE)
  }
  if (!file.exists(file.path(root, "clocks.parquet"))) {
    stop("This bundle has no clocks; import the study again first.",
         call. = FALSE)
  }
  say <- if (is.null(progress)) function(...) invisible() else {
    function(...) progress(paste0(...))
  }
  export <- .mesh_open_export(path, format, maps, signals, say)
  on.exit(unlink(export$temporary, recursive = TRUE), add = TRUE)
  study <- export$study

  table <- function(name) {
    file <- file.path(root, .mesh_study_table_paths[[name]])
    if (file.exists(file)) as.data.frame(arrow::read_parquet(file)) else NULL
  }
  index <- table("maps")
  clocks <- table("clocks")
  own <- clocks[clocks$system == study$system, ]
  same_system <- same_system %||% (nrow(own) > 0L)
  if (same_system && !nrow(own)) {
    stop("The study holds no ", study$system, " export to share a clock with.",
         call. = FALSE)
  }
  last <- function(ids) {
    max(0L, suppressWarnings(as.integer(sub("^\\D+", "", ids))), na.rm = TRUE)
  }
  from <- list(
    import = nrow(table("imports")) + 1L,
    map_ids = index$map_id,
    recordings = last(table("recordings")$recording_id),
    lesions = last(table("lesions")$lesion_id),
    clocks = last(clocks$clock_id),
    clock = NULL,
    place = !any(!is.na(clocks$study_origin)),
    frame = sprintf("native-%d", nrow(table("imports")) + 1L)
  )
  if (same_system) {
    from$clock <- own[1L, ]
    time <- c(study$recordings$time, study$lesions$time)
    apart <- suppressWarnings(min(abs(time - own$source_origin[[1L]]), na.rm = TRUE))
    if (is.finite(apart) && apart > 86400) {
      stop("The two exports are ", round(apart / 86400), " days apart, so they ",
           "are not from the same procedure.", call. = FALSE)
    }
    first <- match(study$system, index$system)
    from$frame <- mesh_collect(
      bundle, "vertices", index$map_id[[first]], "coordinate_frame_id", n = 1L
    )[[1]]
    known <- vapply(study$maps, .mesh_already_there, NA, bundle, index)
    study$maps <- study$maps[!known]
  }
  if (!length(study$maps) && !NROW(study$lesions)) {
    stop("The export holds nothing that is not in the study already.",
         call. = FALSE)
  }

  building <- file.path(root, basename(tempfile(".mesh-add-")))
  on.exit(unlink(building, recursive = TRUE), add = TRUE)
  # recordings only matter for maps that are being added
  if (!length(study$maps)) study$recordings <- NULL
  .mesh_write_study(
    study, building, case_id = bundle@manifest$case_id,
    source = basename(path), say = say, from = from
  )
  .mesh_merge_study(root, building)
  .mesh_rebuild_like(CommonMesh(root, validation = "structure"), x)
}

# The same map exported again, or the bare surface that EnSite puts beside
# lesions and labels
.mesh_already_there <- function(map, bundle, index) {
  points <- nrow(map$points)
  same <- index$n_vertices == nrow(map$vertices) & index$n_faces == nrow(map$faces)
  if (points) {
    same <- same & index$name == map$name & index$n_points == points
  }
  for (id in index$map_id[same %in% TRUE]) {
    there <- mesh_collect(bundle, "vertices", id, c("x", "y", "z"), n = NULL)
    if (isTRUE(all.equal(unname(as.matrix(there)), unname(map$vertices)))) {
      return(TRUE)
    }
  }
  FALSE
}

# Files first and indexes last, so the study never points at what is not
# there; if anything fails, the indexes go back and the files go away.
.mesh_merge_study <- function(root, building) {
  tables <- c(
    "clocks", "coordinate_frames", "recordings", "channels", "lesions",
    "imports", "maps"
  )
  paths <- .mesh_study_table_paths[tables]
  paths <- paths[file.exists(file.path(building, paths))]
  before <- lapply(file.path(root, paths), function(file) {
    if (file.exists(file)) as.data.frame(arrow::read_parquet(file)) else NULL
  })

  files <- list.files(building, recursive = TRUE)
  files <- files[grepl("^(maps|signals)/", files) & !files %in% paths]
  moved <- character()
  done <- FALSE
  on.exit(if (!done) {
    unlink(file.path(root, moved))
    unlink(file.path(root, unique(sub("^(maps/[^/]+)/.*", "\\1",
                                      grep("^maps/", moved, value = TRUE)))),
           recursive = TRUE)
    for (i in seq_along(paths)) {
      file <- file.path(root, paths[[i]])
      if (is.null(before[[i]])) unlink(file) else {
        arrow::write_parquet(before[[i]], file)
      }
    }
  })
  for (file in files) {
    target <- file.path(root, file)
    dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
    if (file.exists(target) || !file.rename(file.path(building, file), target)) {
      stop("Could not move `", file, "` into the study.", call. = FALSE)
    }
    moved <- c(moved, file)
  }
  for (i in seq_along(paths)) {
    new <- as.data.frame(arrow::read_parquet(file.path(building, paths[[i]])))
    # a shared clock or coordinate frame is there already
    if (names(paths)[[i]] %in% c("clocks", "coordinate_frames")) {
      new <- new[!new[[1]] %in% before[[i]][[1]], ]
    }
    both <- data.table::rbindlist(list(before[[i]], new), fill = TRUE)
    target <- file.path(root, paths[[i]])
    dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
    arrow::write_parquet(as.data.frame(both), target)
  }
  problems <- .mesh_bundle_problems(root, "full")
  if (length(problems)) {
    stop(paste(c("The export does not fit the study:", problems),
               collapse = "\n- "), call. = FALSE)
  }
  done <- TRUE
}

#' Say which chamber and rhythm a map is of
#'
#' A study is one patient with several maps, mostly of one chamber and often in
#' different rhythms. Vendors do not export either, so an import can only guess
#' them from the map's name. This sets or corrects them.
#'
#' @param x A [CommonMesh()], [MappingCase()], or [ElectroAnatomicalMap()].
#' @param map_id Map identifier. May be omitted for a single-map bundle.
#' @param chamber,rhythm Text such as `"LV"` and `"PVC"`, or `NA` for unknown.
#'   Leave out what should stay as it is.
#' @return `x`, refreshed.
#' @export
mesh_describe_map <- function(x, map_id = NULL, chamber = NULL, rhythm = NULL) {
  context <- .mesh_context(x, map_id)
  id <- .mesh_resolve_map_id(context$common_mesh, context$map_id)
  index <- context$common_mesh@map_index
  row <- match(id, index$map_id)
  said <- list(chamber = chamber, rhythm = rhythm)
  for (name in names(said)) {
    value <- said[[name]]
    if (is.null(value)) next
    if (length(value) != 1L || !(is.na(value) || is.character(value))) {
      stop("`", name, "` must be one text or NA.", call. = FALSE)
    }
    source <- paste0(name, "_source")
    if (is.null(index[[name]])) index[[name]] <- NA_character_
    if (is.null(index[[source]])) index[[source]] <- NA_character_
    index[[name]][[row]] <- as.character(value)
    index[[source]][[row]] <- if (is.na(value)) NA_character_ else "user"
  }
  bundle <- mesh_write_table(
    context$common_mesh, "maps", index, overwrite = TRUE
  )
  .mesh_rebuild_like(bundle, x)
}


# clocks ----------------------------------------------------------------
#
# Every time in a bundle is `clock_time`: seconds since the origin of the clock
# it was read from. One row of `clocks` turns it into study time:
#
#   study_time = study_origin + rate * clock_time
#
# `source_origin` is what the system's own clock read at clock_time 0. Only
# joining a further export needs it, so it can be blanked before sharing.

.mesh_new_clock <- function(id, system, time, place) {
  known <- !all(is.na(time))
  data.frame(
    clock_id = id,
    system = system,
    source_origin = if (known) min(time, na.rm = TRUE) else NA_real_,
    study_origin = if (known && place) 0 else NA_real_,
    rate = 1,
    method = if (known && place) "first" else NA_character_,
    residual = NA_real_,
    n_matches = NA_integer_
  )
}

#' Put a system's clock on study time
#'
#' Each system in the lab keeps its own time. A study keeps what each one said
#' and, in the `clocks` table, how to turn it into study time:
#' `study_time = study_origin + rate * clock_time`. Nothing recorded is changed
#' when a clock is corrected.
#'
#' The clock can be one that came with an import, or a new one for a system
#' that is not in the bundle, such as the EP recording system. For a recording
#' `clock_time` is then best counted in seconds from its first sample.
#'
#' `mesh_set_clock()` states the relation. `mesh_align_clock()` works it out
#' from moments seen on both clocks, using [mesh_fit_clock()].
#'
#' @param x A [CommonMesh()] or [MappingCase()].
#' @param clock_id Identifier of the clock, new or existing.
#' @param study_origin Study time, in seconds, at which `clock_time` is 0.
#' @param rate Study seconds per second of this clock.
#' @param system What keeps this clock, for a new one.
#' @param method How the relation was found.
#' @param residual Typical error in seconds, if known.
#' @param n_matches Number of moments it rests on, if any.
#' @return `x`, refreshed.
#' @export
mesh_set_clock <- function(
    x,
    clock_id,
    study_origin,
    rate = 1,
    system = clock_id,
    method = "by hand",
    residual = NA_real_,
    n_matches = NA_integer_
) {
  if (!.mesh_scalar_string(clock_id)) {
    stop("`clock_id` must be one non-empty string.", call. = FALSE)
  }
  number <- function(v) is.numeric(v) && length(v) == 1L && is.finite(v)
  if (!number(study_origin) || !number(rate) || rate <= 0) {
    stop("`study_origin` and `rate` must be numbers, and `rate` above zero.",
         call. = FALSE)
  }
  path <- mesh_table_path(x, "clocks", must_exist = FALSE)
  clocks <- if (file.exists(path)) as.data.frame(arrow::read_parquet(path))
  row <- match(clock_id, clocks$clock_id)
  if (is.na(row)) {
    clocks <- rbind(clocks, .mesh_new_clock(clock_id, system, NA_real_, FALSE))
    row <- nrow(clocks)
  }
  clocks$study_origin[[row]] <- study_origin
  clocks$rate[[row]] <- rate
  clocks$method[[row]] <- method
  clocks$residual[[row]] <- residual
  clocks$n_matches[[row]] <- as.integer(n_matches)
  mesh_write_table(x, "clocks", clocks, overwrite = TRUE)
}

#' @rdname mesh_set_clock
#' @param clock_time,study_time The same moments on this clock and on study
#'   time, in seconds.
#' @param tolerance Passed to [mesh_fit_clock()].
#' @export
mesh_align_clock <- function(
    x,
    clock_id,
    clock_time,
    study_time,
    tolerance = 0.03,
    system = clock_id,
    method = "matched moments"
) {
  fit <- mesh_fit_clock(clock_time, study_time, tolerance)
  mesh_set_clock(
    x, clock_id, study_origin = fit$origin, rate = fit$rate, system = system,
    method = method, residual = fit$residual, n_matches = sum(fit$used)
  )
}

#' Work out how two clocks relate
#'
#' Takes moments that were each matched on their own, for instance by sliding
#' the ECG of a mapping point along an EP recording. Some of those matches are
#' wrong: in a regular rhythm the next beat looks the same. True matches agree
#' on one offset between the clocks and wrong ones scatter, so the offset that
#' most matches share is taken and the rest are set aside. Drift is estimated
#' when the matches span five minutes or more.
#'
#' @param from,to The same moments on the two clocks, in seconds.
#' @param tolerance How far a match may be from the shared offset, in seconds.
#' @return A list with `origin` and `rate`, so that
#'   `to = origin + rate * from`; `used`, which matches agree; `residual`, their
#'   standard deviation in seconds; and `runner_up`, how many matches agree on
#'   the next best offset. An error if fewer than three agree, or if another
#'   offset does as well.
#' @export
mesh_fit_clock <- function(from, to, tolerance = 0.03) {
  if (!is.numeric(from) || !is.numeric(to) || length(from) != length(to)) {
    stop("`from` and `to` must be numbers of the same length.", call. = FALSE)
  }
  usable <- is.finite(from) & is.finite(to)
  offset <- to - from
  # clocks drift against each other by some parts in 100,000
  agrees <- function(with) {
    gap <- abs(offset - offset[[with]])
    usable & gap <= tolerance + 5e-5 * abs(from - from[[with]])
  }
  support <- vapply(seq_along(from), function(i) {
    if (usable[[i]]) sum(agrees(i)) else 0L
  }, 0L)
  if (!length(support) || max(support) < 3L) {
    stop("Fewer than three moments agree on how the clocks relate.",
         call. = FALSE)
  }
  used <- agrees(which.max(support))
  elsewhere <- usable & !used
  runner_up <- if (any(elsewhere)) max(support[elsewhere]) else 0L
  if (runner_up >= sum(used)) {
    stop("Two different offsets explain the matches equally well.",
         call. = FALSE)
  }
  middle <- mean(from[used])
  slope <- 0
  if (diff(range(from[used])) >= 300) {
    slope <- unname(stats::coef(
      stats::lm(offset[used] ~ I(from[used] - middle))
    )[[2]])
  }
  origin <- mean(offset[used]) - slope * middle
  error <- offset[used] - origin - slope * from[used]
  list(
    origin = origin, rate = 1 + slope, used = used,
    residual = stats::sd(error), runner_up = runner_up
  )
}

#' Read a time on another clock
#'
#' @param x A [CommonMesh()] or [MappingCase()].
#' @param time Times in seconds.
#' @param from,to Clock identifiers, or `"study"` for study time.
#' @return The same moments on clock `to`; `NA` where a clock has not been
#'   placed.
#' @export
mesh_convert_time <- function(x, time, from = "study", to = "study") {
  clocks <- as.data.frame(arrow::read_parquet(mesh_table_path(x, "clocks")))
  relation <- function(id) {
    if (identical(id, "study")) {
      return(c(0, 1))
    }
    row <- match(id, clocks$clock_id)
    if (is.na(row)) {
      stop("The study has no clock `", id, "`.", call. = FALSE)
    }
    c(clocks$study_origin[[row]], clocks$rate[[row]])
  }
  from <- relation(from)
  to <- relation(to)
  (from[[1]] + from[[2]] * time - to[[1]]) / to[[2]]
}
