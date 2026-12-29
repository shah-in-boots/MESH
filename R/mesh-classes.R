#' A validated CommonMesh disk bundle
#'
#' `CommonMesh` is a lightweight S7 handle to a `.cmesh` or `.mesh` directory.
#' The data
#' remain on disk. The object caches only the manifest, map index, and
#' coordinate-frame index in memory. Constructing the object validates the
#' bundle's required JSON and Parquet files; full validation also checks
#' identifiers and references between tables.
#'
#' @param path A path to a `.cmesh` or `.mesh` directory.
#' @param validation Validation level. `"structure"` checks required paths,
#'   JSON fields, and Parquet columns. `"full"` additionally checks primary
#'   keys, map paths, map IDs, coordinate-frame references, and triangle vertex
#'   references.
#'
#' @section Required layout:
#' ```text
#' study.mesh/
#'   manifest.json
#'   maps.parquet
#'   coordinate_frames.parquet
#'   clocks.parquet                 (optional)
#'   signals/recordings.parquet     (optional)
#'   ablation/lesions.parquet       (optional)
#'   maps/
#'     {map_id}/
#'       map.json
#'       geometry/vertices.parquet
#'       geometry/faces.parquet
#'       points/mapping_points.parquet
#' ```
#'
#' A bundle is one patient's study. What belongs to the procedure as a whole
#' (recordings, clocks, ablation) is at the top, and what belongs to one map is
#' in that map's folder.
#'
#' Optional reserved tables are validated when present. Signal sample Parquet
#' files require `trace_id`, `sample_index`, and `value` columns.
#'
#' @section Minimum required fields:
#' - `manifest.json`: `format_version`, `case_id`, and
#'   `deidentification_status`.
#' - `maps.parquet`: `map_id`, `relative_path`, and `system`.
#' - `coordinate_frames.parquet`: `coordinate_frame_id` and `units`.
#' - `vertices.parquet`: `vertex_id`, `map_id`, `coordinate_frame_id`, `x`,
#'   `y`, and `z`.
#' - `faces.parquet`: `face_id`, `map_id`, and three character vertex
#'   references: `vertex_id_1`, `vertex_id_2`, and `vertex_id_3`.
#' - `mapping_points.parquet`: `point_id`, `map_id`, `coordinate_frame_id`,
#'   `x`, `y`, and `z`.
#'
#' @section Interactive mirror:
#' - In memory: `manifest`, `maps`, and `coordinate_frames` properties.
#' - On disk: geometry, points, signals, fields, and ablation tables.
#' - Lazy access: [mesh_dataset()] plus Arrow-supported `dplyr` verbs.
#' - Bounded access: [mesh_collect()] for small previews.
#' - Validated writes: [mesh_write_table()] and [mesh_write_samples()].
#'
#' @return A `CommonMesh` S7 object.
#' @export
CommonMesh <- new_class(
  "CommonMesh",
  properties = list(
    path = class_character,
    validation = class_character,
    manifest = class_list,
    map_index = class_data.frame,
    coordinate_frames = class_data.frame
  ),
  constructor = function(path, validation = c("full", "structure")) {
    validation <- match.arg(validation)

    # One bundle root per object
    if (!is.character(path) || length(path) != 1L || is.na(path)) {
      stop("`path` must be one non-missing character string.", call. = FALSE)
    }

    path <- normalizePath(path, winslash = "/", mustWork = FALSE)

    # Disk validation before metadata caching
    problems <- .mesh_bundle_problems(path, validation)
    if (length(problems)) {
      stop(
        paste(
          c("Invalid `.mesh` bundle:", paste0("- ", problems)),
          collapse = "\n"
        ),
        call. = FALSE
      )
    }

    # Small interactive mirror in memory
    summaries <- .mesh_load_summaries(path)
    new_object(
      S7_object(),
      path = path,
      validation = validation,
      manifest = summaries$manifest,
      map_index = summaries$maps,
      coordinate_frames = summaries$coordinate_frames
    )
  },
  validator = function(self) {
    # Recheck disk after property changes
    problems <- .mesh_bundle_problems(self@path, self@validation)
    if (length(problems)) {
      return(problems)
    }

    # Cached indexes remain read-only mirrors
    summaries <- .mesh_load_summaries(self@path)
    cache_problems <- character()
    if (!identical(self@manifest, summaries$manifest)) {
      cache_problems <- c(
        cache_problems,
        "@manifest must match manifest.json; use mesh_refresh()."
      )
    }
    if (!identical(self@map_index, summaries$maps)) {
      cache_problems <- c(
        cache_problems,
        "@map_index must match maps.parquet; use mesh_refresh()."
      )
    }
    if (!identical(self@coordinate_frames, summaries$coordinate_frames)) {
      cache_problems <- c(
        cache_problems,
        paste0(
          "@coordinate_frames must match coordinate_frames.parquet; ",
          "use mesh_refresh()."
        )
      )
    }
    cache_problems
  }
)

#' One electroanatomical map in a CommonMesh bundle
#'
#' Lightweight map view. Large tables remain on disk.
#'
#' @param common_mesh A [CommonMesh()] object.
#' @param map_id One identifier from `common_mesh@map_index`.
#' @return An `ElectroAnatomicalMap` S7 object.
#' @export
ElectroAnatomicalMap <- new_class(
  "ElectroAnatomicalMap",
  properties = list(
    common_mesh = CommonMesh,
    map_id = class_character,
    metadata = class_list
  ),
  constructor = function(common_mesh, map_id) {
    # Validated storage handle
    .mesh_assert_common_mesh(common_mesh)
    map_id <- .mesh_resolve_map_id(common_mesh, map_id)

    # Small map metadata only
    metadata <- .mesh_load_map_metadata(common_mesh, map_id)
    new_object(
      S7_object(),
      common_mesh = common_mesh,
      map_id = map_id,
      metadata = metadata
    )
  },
  validator = function(self) {
    # Map identity must remain in the bundle index
    ids <- self@common_mesh@map_index$map_id
    problems <- character()
    if (!self@map_id %in% ids) {
      problems <- c(problems, "@map_id is absent from the map index.")
    }
    expected <- .mesh_load_map_metadata(
      self@common_mesh,
      self@map_id
    )
    if (!identical(self@metadata, expected)) {
      problems <- c(
        problems,
        "@metadata must match disk metadata; use mesh_refresh()."
      )
    }
    problems
  }
)

#' One clinical mapping case
#'
#' Case-level metadata plus lightweight map objects. All large data remain in
#' the shared [CommonMesh()] bundle.
#'
#' @param common_mesh A [CommonMesh()] object or bundle path.
#' @param validation Validation used when `common_mesh` is a path.
#' @return A `MappingCase` S7 object.
#' @export
MappingCase <- new_class(
  "MappingCase",
  properties = list(
    common_mesh = CommonMesh,
    case_id = class_character,
    metadata = class_list,
    maps = class_list
  ),
  constructor = function(
      common_mesh,
      validation = c("full", "structure")
  ) {
    # Path convenience for end users
    if (is.character(common_mesh)) {
      common_mesh <- CommonMesh(common_mesh, validation = validation)
    }
    .mesh_assert_common_mesh(common_mesh)

    # Map handles share one disk adapter
    maps <- lapply(
      common_mesh@map_index$map_id,
      function(map_id) ElectroAnatomicalMap(common_mesh, map_id)
    )
    names(maps) <- common_mesh@map_index$map_id

    new_object(
      S7_object(),
      common_mesh = common_mesh,
      case_id = common_mesh@manifest$case_id,
      metadata = common_mesh@manifest,
      maps = maps
    )
  },
  validator = function(self) {
    # Case mirror derived from one CommonMesh
    problems <- character()
    if (!identical(self@case_id, self@common_mesh@manifest$case_id)) {
      problems <- c(problems, "@case_id must match manifest.json.")
    }
    if (!identical(self@metadata, self@common_mesh@manifest)) {
      problems <- c(problems, "@metadata must match manifest.json.")
    }
    valid_maps <- vapply(
      self@maps,
      S7::S7_inherits,
      logical(1),
      class = ElectroAnatomicalMap
    )
    if (!all(valid_maps)) {
      return(c(problems, "@maps must contain ElectroAnatomicalMap objects."))
    }
    same_storage <- vapply(
      self@maps,
      function(map) identical(
        map@common_mesh@path,
        self@common_mesh@path
      ),
      logical(1)
    )
    if (!all(same_storage)) {
      problems <- c(problems, "@maps must share the case CommonMesh.")
    }
    map_ids <- vapply(
      self@maps,
      function(map) map@map_id,
      character(1)
    )
    indexed_ids <- self@common_mesh@map_index$map_id
    if (!identical(unname(map_ids), indexed_ids)) {
      problems <- c(problems, "@maps must match the CommonMesh map index.")
    }
    problems
  }
)

#' Report problems in a `.mesh` bundle
#'
#' Unlike [CommonMesh()], this function does not error for an invalid or
#' incomplete bundle. It is intended for conversion pipelines and diagnostics.
#'
#' @inheritParams CommonMesh
#' @return A character vector. An empty vector means the bundle is valid at the
#'   requested level.
#' @export
common_mesh_problems <- function(
    path,
    validation = c("full", "structure")
) {
  validation <- match.arg(validation)

  if (!is.character(path) || length(path) != 1L || is.na(path)) {
    return("`path` must be one non-missing character string.")
  }

  path <- normalizePath(path, winslash = "/", mustWork = FALSE)
  .mesh_bundle_problems(path, validation)
}

#' Refresh the in-memory bundle mirror
#'
#' Revalidates the bundle and reloads its small metadata indexes. Use after
#' files are changed outside the package.
#'
#' @param x A [CommonMesh()], [MappingCase()], or
#'   [ElectroAnatomicalMap()] object.
#' @return A refreshed object of the same class.
#' @export
mesh_refresh <- function(x) {
  context <- .mesh_context(x)
  refreshed <- CommonMesh(
    context$common_mesh@path,
    validation = context$common_mesh@validation
  )
  .mesh_rebuild_like(x, refreshed)
}

#' Resolve a canonical table path
#'
#' @param x A [CommonMesh()], [MappingCase()], or
#'   [ElectroAnatomicalMap()] object.
#' @param table Canonical table name. See Details.
#' @param map_id Map identifier for a per-map table. May be omitted for a
#'   single-map bundle.
#' @param must_exist Require the resolved file or directory to exist.
#'
#' @details
#' Study tables: `maps`, `coordinate_frames`, `clocks`, `recordings`,
#' `channels`, `lesions`, `lesion_timeseries`, `rf_indices`, `ablation_grid`,
#' `imports`, and `checksums`.
#'
#' Per-map tables: `vertices`, `faces`, `normals`, `boundaries`, `labels`,
#' `label_points`, `orientation`, `mapping_points`, `point_decisions`, `point_filters`,
#' `point_annotations`,
#' `point_measurements`,
#' `electrode_positions`, `traces`, `signal_samples`, `surface_fields`,
#' `point_fields`, and `interpolation_provenance`.
#'
#' @return An absolute path.
#' @export
mesh_table_path <- function(
    x,
    table,
    map_id = NULL,
    must_exist = TRUE
) {
  context <- .mesh_context(x, map_id)
  common_mesh <- context$common_mesh
  map_id <- context$map_id

  # One table name per lookup
  if (!is.character(table) || length(table) != 1L || is.na(table)) {
    stop("`table` must be one non-missing string.", call. = FALSE)
  }

  if (table %in% names(.mesh_study_table_paths)) {
    if (!is.null(map_id)) {
      stop("`map_id` is not used for study tables.", call. = FALSE)
    }
    path <- file.path(
      common_mesh@path,
      .mesh_study_table_paths[[table]]
    )
  } else if (table %in% names(.mesh_map_table_paths)) {
    map_id <- .mesh_resolve_map_id(common_mesh, map_id)
    path <- file.path(
      common_mesh@path,
      "maps",
      map_id,
      .mesh_map_table_paths[[table]]
    )
  } else {
    choices <- c(
      names(.mesh_study_table_paths),
      names(.mesh_map_table_paths)
    )
    stop(
      sprintf(
        "Unknown table `%s`. Choose from: %s.",
        table,
        paste(choices, collapse = ", ")
      ),
      call. = FALSE
    )
  }

  # Missing optional tables fail only when requested
  if (must_exist && !file.exists(path) && !dir.exists(path)) {
    stop(sprintf("Table path does not exist: %s", path), call. = FALSE)
  }
  normalizePath(path, winslash = "/", mustWork = FALSE)
}

#' Open a `.mesh` table as a lazy Arrow Dataset
#'
#' No table rows are copied into R. Use `dplyr` verbs to build a lazy query,
#' then call `dplyr::collect()` only after filtering or summarizing.
#'
#' @inheritParams mesh_table_path
#' @return An Arrow `Dataset`.
#' @export
mesh_dataset <- function(x, table, map_id = NULL) {
  path <- mesh_table_path(x, table, map_id = map_id)

  # Parquet scan deferred until query execution
  arrow::open_dataset(path, format = "parquet")
}

#' Collect a bounded table preview
#'
#' Convenience reader for small summaries and previews. The default row cap
#' prevents accidental collection of a complete large table.
#'
#' @inheritParams mesh_table_path
#' @param columns Optional character vector of columns to collect.
#' @param n Maximum rows to collect. Use `NULL` only for a known-small result.
#' @return A data frame.
#' @export
mesh_collect <- function(
    x,
    table,
    map_id = NULL,
    columns = NULL,
    n = 1000L
) {
  dataset <- mesh_dataset(x, table, map_id = map_id)

  # Column pruning before disk reads
  if (!is.null(columns)) {
    if (!is.character(columns) || anyNA(columns)) {
      stop("`columns` must be a character vector.", call. = FALSE)
    }
    missing <- setdiff(columns, dataset$schema$names)
    if (length(missing)) {
      stop(
        sprintf("Unknown column `%s`.", missing),
        call. = FALSE
      )
    }
    dataset <- dplyr::select(dataset, dplyr::all_of(columns))
  }

  # Explicit opt-in for complete collection
  if (!is.null(n)) {
    if (!is.numeric(n) ||
        length(n) != 1L ||
        is.na(n) ||
        n < 0 ||
        n %% 1 != 0) {
      stop("`n` must be one non-negative number or NULL.", call. = FALSE)
    }
    dataset <- utils::head(dataset, as.integer(n))
  }

  as.data.frame(dplyr::collect(dataset))
}

#' Write one canonical Parquet table
#'
#' Writes to a temporary file, validates the replacement, then swaps it into
#' the bundle. Invalid writes are rolled back. Reassign the returned object to
#' refresh cached summary indexes.
#'
#' @inheritParams mesh_table_path
#' @param data A data frame, Arrow `RecordBatch`, or Arrow `Table`.
#' @param overwrite Replace an existing table.
#' @param compression Parquet compression codec.
#' @param chunk_size Rows per Parquet row group.
#' @return A refreshed object of the same class.
#' @export
mesh_write_table <- function(
    x,
    table,
    data,
    map_id = NULL,
    overwrite = FALSE,
    compression = "snappy",
    chunk_size = NULL
) {
  context <- .mesh_context(x, map_id)
  common_mesh <- context$common_mesh
  map_id <- context$map_id
  if (identical(table, "signal_samples")) {
    stop(
      "Use mesh_write_samples() for partitioned signal data.",
      call. = FALSE
    )
  }

  target <- mesh_table_path(
    x,
    table,
    map_id = map_id,
    must_exist = FALSE
  )
  if (file.exists(target) && !isTRUE(overwrite)) {
    stop("Table exists; set `overwrite = TRUE` to replace it.", call. = FALSE)
  }

  # Same-volume temporary file for atomic rename
  dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(
    pattern = ".mesh-write-",
    tmpdir = dirname(target),
    fileext = ".parquet"
  )
  on.exit(unlink(temporary, force = TRUE), add = TRUE)

  arrow::write_parquet(
    data,
    temporary,
    chunk_size = chunk_size,
    compression = compression
  )

  # Schema gate before touching current data
  required <- .mesh_table_required_columns(table)
  result <- .mesh_read_parquet(temporary, required, table)
  if (length(result$problems)) {
    stop(result$problems, call. = FALSE)
  }

  .mesh_swap_and_validate(
    x = common_mesh,
    target = target,
    replacement = temporary
  ) |>
    .mesh_rebuild_like(x = x)
}

#' Write partitioned signal samples
#'
#' Streams a data frame, Arrow Dataset, Table, RecordBatch, or lazy Arrow
#' query into partitioned Parquet files.
#'
#' @param x A [CommonMesh()], [MappingCase()], or
#'   [ElectroAnatomicalMap()] object.
#' @param data Data accepted by [arrow::write_dataset()].
#' @param map_id Target map identifier.
#' @param partitioning Columns used for Hive-style partitions.
#' @param overwrite Replace the complete signal-sample dataset.
#' @param max_rows_per_file Maximum rows per Parquet file; zero uses Arrow's
#'   default.
#' @return A refreshed object of the same class.
#' @export
mesh_write_samples <- function(
    x,
    data,
    map_id = NULL,
    partitioning = "signal_kind",
    overwrite = FALSE,
    max_rows_per_file = 0L
) {
  context <- .mesh_context(x, map_id)
  common_mesh <- context$common_mesh
  map_id <- context$map_id
  target <- mesh_table_path(
    x,
    "signal_samples",
    map_id = map_id,
    must_exist = FALSE
  )
  if ((file.exists(target) || dir.exists(target)) && !isTRUE(overwrite)) {
    stop(
      "Signal samples exist; set `overwrite = TRUE` to replace them.",
      call. = FALSE
    )
  }

  # Temporary dataset for streaming writes
  dir.create(dirname(target), recursive = TRUE, showWarnings = FALSE)
  temporary <- tempfile(
    pattern = ".mesh-samples-",
    tmpdir = dirname(target)
  )
  on.exit(unlink(temporary, recursive = TRUE, force = TRUE), add = TRUE)

  if (!is.numeric(max_rows_per_file) ||
      length(max_rows_per_file) != 1L ||
      is.na(max_rows_per_file) ||
      max_rows_per_file < 0 ||
      max_rows_per_file %% 1 != 0) {
    stop("`max_rows_per_file` must be one non-negative integer.",
         call. = FALSE)
  }

  # Arrow default when no file-size cap requested
  write_args <- list(
    dataset = data,
    path = temporary,
    format = "parquet",
    partitioning = partitioning,
    existing_data_behavior = "error"
  )
  if (!identical(max_rows_per_file, 0L)) {
    write_args$max_rows_per_file <- max_rows_per_file
  }
  do.call(arrow::write_dataset, write_args)

  # Every partition uses the sample schema
  files <- list.files(
    temporary,
    pattern = "\\.parquet$",
    recursive = TRUE,
    full.names = TRUE
  )
  if (!length(files)) {
    stop("Signal sample write produced no Parquet files.", call. = FALSE)
  }
  for (file in files) {
    result <- .mesh_read_parquet(
      file,
      c("trace_id", "sample_index", "value"),
      basename(file)
    )
    if (length(result$problems)) {
      stop(result$problems, call. = FALSE)
    }
  }

  .mesh_swap_and_validate(
    x = common_mesh,
    target = target,
    replacement = temporary
  ) |>
    .mesh_rebuild_like(x = x)
}

# Canonical study-level table names
.mesh_study_table_paths <- c(
  maps = "maps.parquet",
  coordinate_frames = "coordinate_frames.parquet",
  clocks = "clocks.parquet",
  recordings = "signals/recordings.parquet",
  channels = "signals/channels.parquet",
  lesions = "ablation/lesions.parquet",
  lesion_timeseries = "ablation/lesion_timeseries.parquet",
  rf_indices = "ablation/rf_indices.parquet",
  ablation_grid = "ablation/grid.parquet",
  imports = "provenance/imports.parquet",
  checksums = "provenance/checksums.parquet"
)

# Canonical per-map table names
.mesh_map_table_paths <- c(
  vertices = "geometry/vertices.parquet",
  faces = "geometry/faces.parquet",
  normals = "geometry/normals.parquet",
  boundaries = "geometry/boundaries.parquet",
  labels = "geometry/labels.parquet",
  label_points = "geometry/label_points.parquet",
  orientation = "geometry/orientation.parquet",
  mapping_points = "points/mapping_points.parquet",
  point_decisions = "points/point_decisions.parquet",
  point_filters = "points/point_filters.parquet",
  point_annotations = "points/point_annotations.parquet",
  point_measurements = "points/point_measurements.parquet",
  electrode_positions = "points/electrode_positions.parquet",
  traces = "signals/traces.parquet",
  signal_samples = "signals/samples",
  surface_fields = "fields/surface_fields.parquet",
  point_fields = "fields/point_fields.parquet",
  interpolation_provenance = "fields/interpolation_provenance.parquet"
)

# Minimum study table schemas
.mesh_required_tables <- list(
  "maps.parquet" = c("map_id", "relative_path", "system"),
  "coordinate_frames.parquet" = c("coordinate_frame_id", "units")
)

# Minimum map table schemas
.mesh_required_map_tables <- list(
  "geometry/vertices.parquet" = c(
    "vertex_id", "map_id", "coordinate_frame_id", "x", "y", "z"
  ),
  "geometry/faces.parquet" = c(
    "face_id", "map_id", "vertex_id_1", "vertex_id_2", "vertex_id_3"
  ),
  "points/mapping_points.parquet" = c(
    "point_id", "map_id", "coordinate_frame_id", "x", "y", "z"
  )
)

# Optional study table schemas
.mesh_optional_tables <- list(
  "provenance/imports.parquet" = c("import_id"),
  "provenance/checksums.parquet" = c("path", "algorithm", "checksum"),
  "clocks.parquet" = c(
    "clock_id", "system", "source_origin", "study_origin", "rate"
  ),
  "signals/recordings.parquet" = c(
    "recording_id", "clock_id", "clock_time", "sample_rate", "n_samples",
    "relative_path"
  ),
  "signals/channels.parquet" = c("recording_id", "channel", "signal_kind"),
  "ablation/lesions.parquet" = c("lesion_id"),
  "ablation/lesion_timeseries.parquet" = c("lesion_id", "time"),
  "ablation/rf_indices.parquet" = c("lesion_id"),
  "ablation/grid.parquet" = c("lesion_id")
)

# Optional map table schemas
.mesh_optional_map_tables <- list(
  "geometry/normals.parquet" = character(),
  "geometry/boundaries.parquet" = c("boundary_id"),
  "geometry/labels.parquet" = c("label_id", "name", "kind"),
  "geometry/label_points.parquet" = c(
    "label_id", "position", "vertex_id", "x", "y", "z"
  ),
  "geometry/orientation.parquet" = c("direction", "x", "y", "z", "source"),
  "points/point_decisions.parquet" = c("point_id", "decision"),
  "points/point_filters.parquet" = c("filter_id", "value", "active"),
  "points/point_annotations.parquet" = c("point_id"),
  "points/point_measurements.parquet" = c("point_id", "measurement_name"),
  "points/electrode_positions.parquet" = c("point_id"),
  "signals/traces.parquet" = c(
    "trace_id", "point_id", "signal_kind", "channel", "sample_rate", "units"
  ),
  "fields/surface_fields.parquet" = c("field_id"),
  "fields/point_fields.parquet" = c("field_id", "point_id"),
  "fields/interpolation_provenance.parquet" = c("field_id")
)

.mesh_load_summaries <- function(path) {
  # Small indexes held in memory
  list(
    manifest = jsonlite::read_json(
      file.path(path, "manifest.json"),
      simplifyVector = TRUE
    ),
    maps = as.data.frame(arrow::read_parquet(
      file.path(path, "maps.parquet")
    )),
    coordinate_frames = as.data.frame(arrow::read_parquet(
      file.path(path, "coordinate_frames.parquet")
    ))
  )
}

.mesh_assert_common_mesh <- function(x) {
  # Clear failure for non-bundle inputs
  if (!S7::S7_inherits(x, CommonMesh)) {
    stop("`x` must be a CommonMesh object.", call. = FALSE)
  }
  invisible(x)
}

.mesh_context <- function(x, map_id = NULL) {
  # Common disk handle for every public object
  if (S7::S7_inherits(x, CommonMesh)) {
    return(list(common_mesh = x, map_id = map_id))
  }
  if (S7::S7_inherits(x, MappingCase)) {
    return(list(common_mesh = x@common_mesh, map_id = map_id))
  }
  if (S7::S7_inherits(x, ElectroAnatomicalMap)) {
    if (!is.null(map_id) && !identical(map_id, x@map_id)) {
      stop("`map_id` conflicts with the map object.", call. = FALSE)
    }
    return(list(common_mesh = x@common_mesh, map_id = x@map_id))
  }
  stop(
    paste0(
      "`x` must be a CommonMesh, MappingCase, or ",
      "ElectroAnatomicalMap object."
    ),
    call. = FALSE
  )
}

.mesh_rebuild_like <- function(common_mesh, x) {
  # Preserve the caller's abstraction after refresh
  if (S7::S7_inherits(x, MappingCase)) {
    return(MappingCase(common_mesh))
  }
  if (S7::S7_inherits(x, ElectroAnatomicalMap)) {
    return(ElectroAnatomicalMap(common_mesh, x@map_id))
  }
  common_mesh
}

.mesh_load_map_metadata <- function(common_mesh, map_id) {
  # Small row and JSON metadata only
  index <- common_mesh@map_index
  row <- index[index$map_id == map_id, , drop = FALSE]
  map_json <- jsonlite::read_json(
    file.path(common_mesh@path, "maps", map_id, "map.json"),
    simplifyVector = TRUE
  )
  list(index = as.list(row[1, , drop = FALSE]), map = map_json)
}

.mesh_resolve_map_id <- function(x, map_id) {
  ids <- x@map_index$map_id

  # Single-map convenience
  if (is.null(map_id) && length(ids) == 1L) {
    return(ids[[1]])
  }
  if (!is.character(map_id) || length(map_id) != 1L || is.na(map_id)) {
    stop("`map_id` is required for a multi-map bundle.", call. = FALSE)
  }
  if (!map_id %in% ids) {
    stop(sprintf("Unknown map_id `%s`.", map_id), call. = FALSE)
  }
  map_id
}

.mesh_table_required_columns <- function(table) {
  # Logical names mapped back to schema entries
  path <- c(.mesh_study_table_paths, .mesh_map_table_paths)[[table]]
  if (is.null(path)) {
    return(character())
  }
  if (identical(table, "signal_samples")) {
    return(c("trace_id", "sample_index", "value"))
  }
  c(
    .mesh_required_tables[[path]],
    .mesh_required_map_tables[[path]],
    .mesh_optional_tables[[path]],
    .mesh_optional_map_tables[[path]]
  )
}

.mesh_bundle_problems <- function(path, validation) {
  # Accumulated structural and relational failures
  problems <- character()

  if (length(path) != 1L || is.na(path) || !nzchar(path)) {
    return("@path must be one non-empty path.")
  }
  if (length(validation) != 1L ||
      is.na(validation) ||
      !validation %in% c("full", "structure")) {
    return("@validation must be `full` or `structure`.")
  }
  if (!dir.exists(path)) {
    return(sprintf("@path is not an existing directory: %s", path))
  }
  suffix <- "\\.(cmesh|mesh)$"
  if (!grepl(suffix, basename(path), ignore.case = TRUE)) {
    problems <- c(
      problems,
      "@path directory name must end in `.cmesh` or `.mesh`."
    )
  }

  # Required bundle entry points
  required_paths <- c(
    "manifest.json",
    names(.mesh_required_tables),
    "maps"
  )
  for (relative_path in required_paths) {
    full_path <- file.path(path, relative_path)
    exists <- if (relative_path == "maps") {
      dir.exists(full_path)
    } else {
      file.exists(full_path)
    }
    if (!exists) {
      problems <- c(
        problems,
        sprintf("Missing required path `%s`.", relative_path)
      )
    }
  }

  # Small JSON metadata
  manifest <- NULL
  manifest_path <- file.path(path, "manifest.json")
  if (file.exists(manifest_path)) {
    result <- .mesh_read_json(manifest_path, "manifest.json")
    problems <- c(problems, result$problems)
    manifest <- result$data
    if (!is.null(manifest)) {
      problems <- c(problems, .mesh_validate_manifest(manifest))
    }
  }

  # Small study indexes
  tables <- list()
  for (relative_path in names(.mesh_required_tables)) {
    full_path <- file.path(path, relative_path)
    if (!file.exists(full_path)) {
      next
    }
    result <- .mesh_read_parquet(
      full_path,
      .mesh_required_tables[[relative_path]],
      relative_path
    )
    problems <- c(problems, result$problems)
    tables[[relative_path]] <- result$data
  }

  # Optional study tables when present
  optional <- list()
  for (relative_path in names(.mesh_optional_tables)) {
    full_path <- file.path(path, relative_path)
    if (!file.exists(full_path)) {
      next
    }
    result <- .mesh_read_parquet(
      full_path,
      .mesh_optional_tables[[relative_path]],
      relative_path
    )
    problems <- c(problems, result$problems)
    optional[[relative_path]] <- result$data
  }
  if (validation == "full") {
    problems <- c(
      problems,
      .mesh_validate_recordings(optional, path),
      .mesh_validate_lesions(optional)
    )
  }

  # Optional metadata and stored schemas
  problems <- c(
    problems,
    .mesh_validate_optional_json(
      file.path(path, "source", "source_manifest.json"),
      path
    ),
    .mesh_validate_schema_json(file.path(path, "schema"), path)
  )

  maps <- tables[["maps.parquet"]]
  frames <- tables[["coordinate_frames.parquet"]]

  # Study index keys
  if (!is.null(maps)) {
    problems <- c(
      problems,
      .mesh_validate_id(maps$map_id, "maps.parquet$map_id")
    )
    if (!nrow(maps)) {
      problems <- c(problems, "maps.parquet must contain at least one map.")
    }
  }
  if (!is.null(frames)) {
    problems <- c(
      problems,
      .mesh_validate_id(
        frames$coordinate_frame_id,
        "coordinate_frames.parquet$coordinate_frame_id"
      )
    )
    if (!nrow(frames)) {
      problems <- c(
        problems,
        "coordinate_frames.parquet must contain at least one coordinate frame."
      )
    }
  }

  if (!is.null(maps) && all(c("map_id", "relative_path") %in% names(maps))) {
    # Per-map validation from the map index
    for (i in seq_len(nrow(maps))) {
      map_id <- maps$map_id[[i]]
      relative_path <- maps$relative_path[[i]]
      if (!.mesh_scalar_string(map_id)) {
        next
      }
      if (!.mesh_safe_component(map_id)) {
        problems <- c(
          problems,
          sprintf("maps.parquet contains unsafe map_id `%s`.", map_id)
        )
        next
      }

      expected_path <- paste0("maps/", map_id)
      bad_path <- !.mesh_scalar_string(relative_path) ||
        relative_path != expected_path
      if (bad_path) {
        problems <- c(
          problems,
          sprintf(
            "Map `%s` must have relative_path `%s` in maps.parquet.",
            map_id,
            expected_path
          )
        )
      }

      map_result <- .mesh_validate_map(
        root = path,
        map_id = map_id,
        coordinate_frame_ids = if (is.null(frames)) {
          character()
        } else {
          frames$coordinate_frame_id
        },
        validation = validation
      )
      if (validation == "full") {
        map_result <- c(map_result, .mesh_validate_point_recordings(
          path, map_id, optional[["signals/recordings.parquet"]]$recording_id
        ))
      }
      problems <- c(problems, map_result)
    }
  }

  unique(problems)
}

.mesh_validate_manifest <- function(manifest) {
  # Minimal portable study identity
  problems <- character()
  required <- c("format_version", "case_id", "deidentification_status")
  missing <- setdiff(required, names(manifest))
  if (length(missing)) {
    problems <- c(
      problems,
      sprintf("manifest.json is missing field `%s`.", missing)
    )
  }

  for (field in intersect(c("format_version", "case_id"), names(manifest))) {
    if (!.mesh_scalar_string(manifest[[field]])) {
      problems <- c(
        problems,
        sprintf(
          "manifest.json field `%s` must be one non-empty string.",
          field
        )
      )
    }
  }

  if ("deidentification_status" %in% names(manifest)) {
    allowed <- c(
      "unknown",
      "not_deidentified",
      "partially_deidentified",
      "deidentified"
    )
    value <- manifest$deidentification_status
    if (!.mesh_scalar_string(value) || !value %in% allowed) {
      problems <- c(
        problems,
        paste0(
          "manifest.json field `deidentification_status` must be one of: ",
          paste(allowed, collapse = ", "),
          "."
        )
      )
    }
  }
  problems
}

.mesh_validate_map <- function(
    root,
    map_id,
    coordinate_frame_ids,
    validation
) {
  # One validation scope per map directory
  map_root <- file.path(root, "maps", map_id)
  problems <- character()

  if (!dir.exists(map_root)) {
    return(sprintf("Missing map directory `maps/%s`.", map_id))
  }

  # Required map entry points
  required_paths <- c("map.json", names(.mesh_required_map_tables))
  for (relative_path in required_paths) {
    if (!file.exists(file.path(map_root, relative_path))) {
      problems <- c(
        problems,
        sprintf("Map `%s` is missing `%s`.", map_id, relative_path)
      )
    }
  }

  # Local map identity
  map_json_path <- file.path(map_root, "map.json")
  if (file.exists(map_json_path)) {
    result <- .mesh_read_json(
      map_json_path,
      paste0("maps/", map_id, "/map.json")
    )
    problems <- c(problems, result$problems)
    if (!is.null(result$data)) {
      if (!"map_id" %in% names(result$data)) {
        problems <- c(
          problems,
          sprintf("Map `%s` map.json is missing `map_id`.", map_id)
        )
      } else if (!identical(result$data$map_id, map_id)) {
        problems <- c(
          problems,
          sprintf("Map `%s` map.json has a non-matching `map_id`.", map_id)
        )
      }
    }
  }

  # Required map tables
  tables <- list()
  for (relative_path in names(.mesh_required_map_tables)) {
    full_path <- file.path(map_root, relative_path)
    if (!file.exists(full_path)) {
      next
    }
    label <- paste0("maps/", map_id, "/", relative_path)
    result <- .mesh_read_parquet(
      full_path,
      .mesh_required_map_tables[[relative_path]],
      label
    )
    problems <- c(problems, result$problems)
    tables[[relative_path]] <- result$data
  }

  # Optional map tables
  optional <- list()
  for (relative_path in names(.mesh_optional_map_tables)) {
    full_path <- file.path(map_root, relative_path)
    if (!file.exists(full_path)) {
      next
    }
    label <- paste0("maps/", map_id, "/", relative_path)
    result <- .mesh_read_parquet(
      full_path,
      .mesh_optional_map_tables[[relative_path]],
      label
    )
    problems <- c(problems, result$problems)
    optional[[relative_path]] <- result$data
  }

  # Partitioned signal samples
  sample_files <- list.files(
    file.path(map_root, "signals", "samples"),
    pattern = "\\.parquet$",
    recursive = TRUE,
    full.names = TRUE
  )
  sample_tables <- list()
  for (sample_file in sample_files) {
    label <- .mesh_relative_path(sample_file, root)
    result <- .mesh_read_parquet(
      sample_file,
      c("trace_id", "sample_index", "value"),
      label
    )
    problems <- c(problems, result$problems)
    sample_tables[[label]] <- result$data
  }

  # Core geometry and point tables
  vertices <- tables[["geometry/vertices.parquet"]]
  faces <- tables[["geometry/faces.parquet"]]
  points <- tables[["points/mapping_points.parquet"]]

  if (!is.null(vertices)) {
    problems <- c(
      problems,
      .mesh_validate_id(
        vertices$vertex_id,
        paste0("Map `", map_id, "` vertex_id")
      ),
      .mesh_validate_map_column(vertices$map_id, map_id, "vertices.parquet"),
      .mesh_validate_xyz(vertices, map_id, "vertices.parquet")
    )
  }
  if (!is.null(faces)) {
    problems <- c(
      problems,
      .mesh_validate_id(faces$face_id, paste0("Map `", map_id, "` face_id")),
      .mesh_validate_map_column(faces$map_id, map_id, "faces.parquet"),
      .mesh_validate_face_columns(faces, map_id)
    )
  }
  if (!is.null(points)) {
    problems <- c(
      problems,
      .mesh_validate_id(
        points$point_id,
        paste0("Map `", map_id, "` point_id")
      ),
      .mesh_validate_map_column(
        points$map_id,
        map_id,
        "mapping_points.parquet"
      ),
      .mesh_validate_xyz(points, map_id, "mapping_points.parquet")
    )
  }

  # Cross-table references only at full depth
  if (validation == "full") {
    problems <- c(
      problems,
      .mesh_validate_frames(
        vertices,
        coordinate_frame_ids,
        map_id,
        "vertices.parquet"
      ),
      .mesh_validate_frames(
        points,
        coordinate_frame_ids,
        map_id,
        "mapping_points.parquet"
      ),
      .mesh_validate_faces(faces, vertices, map_id),
      .mesh_validate_optional_references(optional, points, map_id),
      .mesh_validate_signal_samples(optional, sample_tables, map_id)
    )
  }

  problems
}

.mesh_read_json <- function(path, label) {
  # Parse failures returned as validation problems
  tryCatch(
    {
      value <- jsonlite::fromJSON(path, simplifyVector = FALSE)
      if (!is.list(value) || is.null(names(value))) {
        return(list(
          data = NULL,
          problems = sprintf("`%s` must contain a JSON object.", label)
        ))
      }
      list(data = value, problems = character())
    },
    error = function(error) {
      list(
        data = NULL,
        problems = sprintf(
          "Cannot parse JSON `%s`: %s",
          label,
          conditionMessage(error)
        )
      )
    }
  )
}

.mesh_read_parquet <- function(path, required_columns, label) {
  # Schema first; selected columns second
  tryCatch(
    {
      schema <- arrow::read_parquet(path, as_data_frame = FALSE)$schema
      missing <- setdiff(required_columns, schema$names)
      if (length(missing)) {
        return(list(
          data = NULL,
          problems = sprintf("`%s` is missing column `%s`.", label, missing)
        ))
      }

      columns <- unique(required_columns)
      data <- if (length(columns)) {
        as.data.frame(arrow::read_parquet(
          path,
          col_select = match(columns, schema$names),
          as_data_frame = TRUE
        ))
      } else {
        table <- arrow::read_parquet(path, as_data_frame = FALSE)
        data.frame(.rows = table$num_rows)
      }
      list(data = data, problems = character())
    },
    error = function(error) {
      list(
        data = NULL,
        problems = sprintf(
          "Cannot read Parquet `%s`: %s",
          label,
          conditionMessage(error)
        )
      )
    }
  )
}

.mesh_validate_id <- function(values, label) {
  # Stable IDs across row ordering
  if (is.null(values)) {
    return(character())
  }
  problems <- character()
  if (!is.character(values)) {
    problems <- c(problems, sprintf("%s must be character.", label))
  }
  missing <- is.na(values) | !nzchar(as.character(values))
  if (any(missing)) {
    problems <- c(
      problems,
      sprintf("%s contains missing or empty IDs.", label)
    )
  }
  if (anyDuplicated(values)) {
    problems <- c(problems, sprintf("%s must be unique.", label))
  }
  problems
}

.mesh_validate_map_column <- function(values, map_id, table) {
  if (is.null(values)) {
    return(character())
  }
  if (any(is.na(values) | values != map_id)) {
    sprintf("Map `%s` `%s` contains a non-matching map_id.", map_id, table)
  } else {
    character()
  }
}

.mesh_validate_xyz <- function(data, map_id, table) {
  if (is.null(data)) {
    return(character())
  }
  bad <- vapply(data[c("x", "y", "z")], function(x) !is.numeric(x), logical(1))
  if (any(bad)) {
    sprintf(
      "Map `%s` `%s` coordinate columns must be numeric: %s.",
      map_id,
      table,
      paste(names(bad)[bad], collapse = ", ")
    )
  } else {
    character()
  }
}

.mesh_validate_frames <- function(data, frame_ids, map_id, table) {
  if (is.null(data) || !length(frame_ids)) {
    return(character())
  }
  used_ids <- unique(stats::na.omit(data$coordinate_frame_id))
  missing <- setdiff(used_ids, frame_ids)
  if (length(missing)) {
    sprintf(
      "Map `%s` `%s` references unknown coordinate_frame_id `%s`.",
      map_id,
      table,
      missing
    )
  } else {
    character()
  }
}

.mesh_validate_faces <- function(faces, vertices, map_id) {
  # Triangle references within one map
  if (is.null(faces) || is.null(vertices)) {
    return(character())
  }
  references <- unique(unlist(
    faces[c("vertex_id_1", "vertex_id_2", "vertex_id_3")],
    use.names = FALSE
  ))
  missing <- setdiff(stats::na.omit(references), vertices$vertex_id)
  if (length(missing)) {
    sprintf(
      "Map `%s` faces reference unknown vertex_id `%s`.",
      map_id,
      missing
    )
  } else {
    character()
  }
}

.mesh_validate_face_columns <- function(faces, map_id) {
  if (is.null(faces)) {
    return(character())
  }
  columns <- c("vertex_id_1", "vertex_id_2", "vertex_id_3")
  problems <- character()
  if (any(!vapply(faces[columns], is.character, logical(1)))) {
    problems <- c(
      problems,
      sprintf("Map `%s` face vertex IDs must be character.", map_id)
    )
  }
  has_missing <- vapply(
    faces[columns],
    function(x) any(is.na(x) | !nzchar(as.character(x))),
    logical(1)
  )
  if (any(has_missing)) {
    problems <- c(
      problems,
      sprintf("Map `%s` faces contain missing or empty vertex IDs.", map_id)
    )
  }
  problems
}

.mesh_validate_optional_references <- function(optional, points, map_id) {
  # Point foreign keys from optional domains
  if (is.null(points)) {
    return(character())
  }
  problems <- character()
  point_tables <- c(
    "points/point_annotations.parquet",
    "points/point_measurements.parquet",
    "points/electrode_positions.parquet",
    "signals/traces.parquet",
    "fields/point_fields.parquet"
  )
  for (table in intersect(point_tables, names(optional))) {
    data <- optional[[table]]
    if (is.null(data) || !"point_id" %in% names(data)) {
      next
    }
    ids <- stats::na.omit(data$point_id)
    missing <- setdiff(unique(ids), points$point_id)
    if (length(missing)) {
      problems <- c(
        problems,
        sprintf(
          "Map `%s` `%s` references unknown point_id `%s`.",
          map_id,
          table,
          missing
        )
      )
    }
  }
  problems
}

.mesh_validate_signal_samples <- function(optional, samples, map_id) {
  # Sample partitions linked to trace metadata
  traces <- optional[["signals/traces.parquet"]]
  if (!length(samples) && is.null(traces)) {
    return(character())
  }
  if (length(samples) && is.null(traces)) {
    return(sprintf(
      "Map `%s` has signal sample files but no signals/traces.parquet.",
      map_id
    ))
  }
  if (!length(samples)) {
    return(.mesh_validate_id(
      traces$trace_id,
      paste0("Map `", map_id, "` traces.parquet$trace_id")
    ))
  }
  problems <- .mesh_validate_id(
    traces$trace_id,
    paste0("Map `", map_id, "` traces.parquet$trace_id")
  )
  for (label in names(samples)) {
    data <- samples[[label]]
    if (is.null(data)) {
      next
    }
    missing <- setdiff(unique(stats::na.omit(data$trace_id)), traces$trace_id)
    if (length(missing)) {
      problems <- c(
        problems,
        sprintf("`%s` references unknown trace_id `%s`.", label, missing)
      )
    }
    if (!is.numeric(data$sample_index) || !is.numeric(data$value)) {
      problems <- c(
        problems,
        sprintf("`%s` sample_index and value columns must be numeric.", label)
      )
    }
  }
  problems
}

.mesh_validate_recordings <- function(optional, root) {
  # Recordings linked to a clock, and their files present
  clocks <- optional[["clocks.parquet"]]
  recordings <- optional[["signals/recordings.parquet"]]
  problems <- character()
  if (!is.null(clocks)) {
    problems <- .mesh_validate_id(clocks$clock_id, "clocks.parquet$clock_id")
  }
  if (is.null(recordings)) {
    return(problems)
  }
  problems <- c(problems, .mesh_validate_id(
    recordings$recording_id, "recordings.parquet$recording_id"
  ))
  missing <- setdiff(stats::na.omit(recordings$clock_id), clocks$clock_id)
  if (length(missing)) {
    problems <- c(problems, sprintf(
      "`recordings.parquet` references unknown clock_id `%s`.", missing
    ))
  }
  files <- stats::na.omit(recordings$relative_path)
  files <- files[!file.exists(file.path(root, files))]
  if (length(files)) {
    problems <- c(problems, sprintf("Missing recording `%s`.", files))
  }
  channels <- optional[["signals/channels.parquet"]]
  missing <- setdiff(channels$recording_id, recordings$recording_id)
  if (length(missing)) {
    problems <- c(problems, sprintf(
      "`channels.parquet` references unknown recording_id `%s`.", missing
    ))
  }
  problems
}

.mesh_validate_point_recordings <- function(root, map_id, recording_ids) {
  # recording_id is an optional column, so it is read on its own
  file <- file.path(root, "maps", map_id, "points", "mapping_points.parquet")
  if (!file.exists(file)) {
    return(character())
  }
  schema <- arrow::read_parquet(file, as_data_frame = FALSE)$schema
  if (!"recording_id" %in% schema$names) {
    return(character())
  }
  used <- arrow::read_parquet(file, col_select = "recording_id")[[1]]
  missing <- setdiff(stats::na.omit(used), recording_ids)
  if (length(missing)) {
    sprintf("Map `%s` points reference unknown recording_id `%s`.",
            map_id, missing)
  } else {
    character()
  }
}

.mesh_validate_lesions <- function(optional) {
  # Ablation detail linked to lesion summaries
  lesions <- optional[["ablation/lesions.parquet"]]
  if (is.null(lesions)) {
    return(character())
  }
  problems <- .mesh_validate_id(
    lesions$lesion_id, "lesions.parquet$lesion_id"
  )
  for (table in c(
    "ablation/lesion_timeseries.parquet",
    "ablation/rf_indices.parquet",
    "ablation/grid.parquet"
  )) {
    data <- optional[[table]]
    if (is.null(data)) {
      next
    }
    used_ids <- unique(stats::na.omit(data$lesion_id))
    missing <- setdiff(used_ids, lesions$lesion_id)
    if (length(missing)) {
      problems <- c(
        problems,
        sprintf("`%s` references unknown lesion_id `%s`.", table, missing)
      )
    }
  }
  problems
}

.mesh_validate_optional_json <- function(path, root) {
  if (!file.exists(path)) {
    return(character())
  }
  .mesh_read_json(path, .mesh_relative_path(path, root))$problems
}

.mesh_validate_schema_json <- function(path, root) {
  if (!dir.exists(path)) {
    return(character())
  }
  files <- list.files(
    path,
    pattern = "\\.json$",
    recursive = TRUE,
    full.names = TRUE
  )
  unlist(lapply(files, function(file) {
    .mesh_read_json(file, .mesh_relative_path(file, root))$problems
  }), use.names = FALSE)
}

.mesh_swap_and_validate <- function(x, target, replacement) {
  # Backup beside target for same-volume rollback
  target_exists <- file.exists(target) || dir.exists(target)
  backup <- tempfile(
    pattern = ".mesh-backup-",
    tmpdir = dirname(target)
  )

  if (target_exists && !file.rename(target, backup)) {
    stop("Unable to create a backup before writing.", call. = FALSE)
  }

  # Restore current data on any later failure
  rollback <- function() {
    if (file.exists(target) || dir.exists(target)) {
      unlink(target, recursive = TRUE, force = TRUE)
    }
    if (target_exists && (file.exists(backup) || dir.exists(backup))) {
      file.rename(backup, target)
    }
  }

  if (!file.rename(replacement, target)) {
    rollback()
    stop("Unable to move replacement data into the bundle.", call. = FALSE)
  }

  # Whole-bundle validation after replacement
  problems <- .mesh_bundle_problems(x@path, x@validation)
  if (length(problems)) {
    rollback()
    stop(
      paste(
        c("Write would invalidate the `.mesh` bundle:",
          paste0("- ", problems)),
        collapse = "\n"
      ),
      call. = FALSE
    )
  }

  # Backup no longer needed after validation
  if (target_exists) {
    unlink(backup, recursive = TRUE, force = TRUE)
  }
  CommonMesh(x@path, validation = x@validation)
}

.mesh_relative_path <- function(path, root) {
  prefix <- paste0(normalizePath(root, winslash = "/", mustWork = TRUE), "/")
  full_path <- normalizePath(path, winslash = "/", mustWork = TRUE)
  if (startsWith(full_path, prefix)) {
    substring(full_path, nchar(prefix) + 1L)
  } else {
    full_path
  }
}

.mesh_scalar_string <- function(x) {
  is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
}

.mesh_safe_component <- function(x) {
  .mesh_scalar_string(x) &&
    !x %in% c(".", "..") &&
    !grepl("[/\\\\]", x)
}
