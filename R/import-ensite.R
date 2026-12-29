# EnSite exports, both generations. As for CARTO, the layout follows the format
# notes and readers of pyCEPS.
#
# Precision:  DxLandmarkGeo.xml + DxL_1.csv, DxL_2.csv, ... (points in columns)
# EnSite X:   *Model*.xml + Map_*.csv (points in rows) + Wave_*.csv (traces in
#             rows)

.mesh_read_ensite <- function(root, maps, signals, say) {
  files <- list.files(root, recursive = TRUE)
  geometry <- grep("(^|/)[^/]*(Landmark|Model)[^/]*\\.xml$", files, value = TRUE)
  say("Reading the EnSite surface")
  shell <- NULL
  # An export can hold the same shell twice, once plain and once carrying the
  # map; prefer the one with values on it, and Precision's landmark file
  for (file in geometry[order(!grepl("Landmark", geometry))]) {
    candidate <- .mesh_read_ensite_geometry(file.path(root, file))
    if (is.null(shell) || length(candidate$fields)) shell <- candidate
    if (length(shell$fields)) break
  }
  if (is.null(shell)) {
    return(list(system = "EnSite", deidentification = "unknown", maps = list()))
  }

  dxl <- grep("(^|/)DxL[^/]*\\.csv$", files, value = TRUE)
  read <- if (length(dxl)) {
    number <- as.integer(sub(".*?([0-9]+)\\.csv$", "\\1", dxl))
    list(.mesh_ensite_dxl(file.path(root, dxl[order(number)]), signals, say))
  } else {
    tables <- grep("(^|/)[^/]*Map_[^/]*\\.csv$", files, value = TRUE)
    waves <- grep("(^|/)[^/]*Wave_[^/]*\\.csv$", files, value = TRUE)
    # One map is exported as several tables, one per value (LAT, P-P, ...)
    heads <- lapply(file.path(root, tables), .mesh_ensite_x_header)
    owner <- paste(dirname(tables), vapply(heads, `[[`, "", "name"), sep = "\r")
    lapply(unname(split(tables, factor(owner, unique(owner)))), function(own) {
      # waves belong to the map they were exported beside
      beside <- waves[dirname(waves) == dirname(own[[1]])]
      .mesh_ensite_x(
        file.path(root, own), file.path(root, beside), signals, say
      )
    })
  }
  if (!length(read)) {
    read <- list(list(
      name = "surface", units = character(),
      points = data.frame(
        vendor_id = character(), x = double(), y = double(), z = double()
      )
    ))
  }
  if (!is.null(maps)) {
    read <- Filter(function(map) map$name %in% maps, read)
  }
  recordings <- .mesh_ensite_recordings(read)
  list(
    system = "EnSite",
    deidentification = "unknown",
    maps = lapply(recordings$maps, function(map) {
      map$units <- c(map$units, shell$units)
      map$units <- map$units[!duplicated(names(map$units))]
      c(map, shell[c("vertices", "faces", "fields")],
        list(orientation = shell$orientation))
    }),
    recordings = recordings$recordings,
    lesions = .mesh_ensite_lesions(root, files)
  )
}

# Each map brings recordings of its own; number them through the study. A map
# carries them as `recorded`: list(time, rate, read) as in the writer's note.
.mesh_ensite_recordings <- function(maps) {
  recorded <- lapply(maps, `[[`, "recorded")
  maps <- lapply(maps, function(map) map[names(map) != "recorded"])
  count <- vapply(recorded, function(r) length(r$time), 0L)
  if (!sum(count)) {
    return(list(maps = maps, recordings = NULL))
  }
  rate <- unique(unlist(lapply(recorded, `[[`, "rate")))
  rate <- rate[!is.na(rate)]
  if (length(rate) > 1L) {
    stop("The maps of this export were sampled at different rates; ",
         "import them one at a time with `maps`.", call. = FALSE)
  }
  before <- cumsum(count) - count
  for (m in seq_along(maps)) {
    if (count[[m]]) {
      maps[[m]]$points$recording <- maps[[m]]$points$recording + before[[m]]
    }
  }
  owner <- rep(seq_along(maps), count)
  readable <- any(!vapply(recorded, function(r) is.null(r$read), NA))
  list(maps = maps, recordings = list(
    time = unlist(lapply(recorded, `[[`, "time")),
    rate = if (length(rate)) rate else NA_real_,
    read = if (readable) function(k) {
      read <- recorded[[owner[[k]]]]$read
      if (is.null(read)) NULL else read(k - before[[owner[[k]]]])
    }
  ))
}

# Lesions the operator placed (Lesions.csv) and those the system marked by
# itself (AutoMarkSummaryList.csv). Both give the time of day only.
.mesh_ensite_lesions <- function(root, files) {
  find <- function(name) {
    at <- files[basename(files) == name]
    if (length(at)) file.path(root, at[[1]]) else NA_character_
  }
  read <- function(file, first) {
    if (is.na(file)) {
      return(NULL)
    }
    lines <- readLines(file, warn = FALSE, encoding = "bytes")
    lines <- sub("\r$", "", lines, useBytes = TRUE)
    head <- grep(paste0("^\\s*", first, "\\s*,"), lines, useBytes = TRUE)
    if (!length(head)) {
      return(NULL)
    }
    names <- .mesh_ensite_x_names(lines[[head[[1]]]])
    rows <- strsplit(lines[-seq_len(head[[1]])], ",", fixed = TRUE)
    rows <- rows[lengths(rows) >= 10L]
    if (!length(rows)) {
      return(NULL)
    }
    data <- as.data.frame(t(vapply(
      rows, `[`, character(length(names)), seq_along(names)
    )))
    stats::setNames(data, names)
  }
  number <- function(data, name) {
    if (name %in% names(data)) {
      suppressWarnings(as.double(data[[name]]))
    } else {
      rep(NA_real_, nrow(data))
    }
  }
  placed <- read(find("Lesions.csv"), "Text")
  marked <- read(find("AutoMarkSummaryList.csv"), "RF Episode")
  if (is.null(placed) && is.null(marked)) {
    return(NULL)
  }
  clock <- .mesh_ensite_time_of_day(root, files)
  out <- rbind(
    if (!is.null(placed)) data.frame(
      x = number(placed, "x"), y = number(placed, "y"), z = number(placed, "z"),
      kind = "placed", time = clock(placed[["Timestamp"]]),
      duration = NA_real_, average_force = NA_real_, max_power = NA_real_
    ),
    if (!is.null(marked)) data.frame(
      x = number(marked, "X"), y = number(marked, "Y"), z = number(marked, "Z"),
      kind = "automatic", time = clock(marked[["Start Time"]]),
      duration = number(marked, "Duration"),
      average_force = number(marked, "Avg Contact Force (g)"),
      # the list gives the average power only
      max_power = NA_real_
    )
  )
  # moves from one lesion to the next are listed too, without a position
  out <- out[!is.na(out$x) & !is.na(out$y) & !is.na(out$z), ]
  out <- Filter(function(v) !all(is.na(v)), out)
  if (nrow(out)) out else NULL
}

# Some files of an export say in their heads both the time of day it was made
# and the absolute time in seconds. That is what places a lesion's time of day.
.mesh_ensite_time_of_day <- function(root, files) {
  seconds <- function(text) {
    text <- as.character(text)
    pattern <- "^.*?([0-9]+):([0-9]+):([0-9.]+).*$"
    out <- rep(NA_real_, length(text))
    ok <- grepl(pattern, text, perl = TRUE)
    part <- function(i) {
      as.double(sub(pattern, paste0("\\", i), text[ok], perl = TRUE))
    }
    out[ok] <- 3600 * part(1) + 60 * part(2) + part(3)
    out
  }
  for (file in grep("\\.csv$", files, value = TRUE)) {
    top <- readLines(file.path(root, file), n = 40L, warn = FALSE,
                     encoding = "bytes")
    said <- grep("^Export End Time", top, value = TRUE, useBytes = TRUE)
    said <- sub("^[^)]*\\)", "", said, useBytes = TRUE)
    said <- trimws(gsub("^\\s*:|\r$", "", said, useBytes = TRUE))
    day <- seconds(grep("^[0-9]+:[0-9]+:", said, value = TRUE, useBytes = TRUE))
    absolute <- grep("^[0-9]{9,}[ ,.]+[0-9]+$", said, value = TRUE, useBytes = TRUE)
    if (length(day) && length(absolute)) {
      absolute <- as.double(strsplit(absolute[[1]], "[ ,.]+")[[1]])
      made <- absolute[[1]] + absolute[[2]] / 1e6
      # a lesion was made in the day before the export
      return(function(text) made - (day[[1]] - seconds(text)) %% 86400)
    }
  }
  function(text) rep(NA_real_, length(text))
}

.mesh_read_ensite_geometry <- function(file) {
  document <- xml2::read_xml(file)
  volumes <- xml2::xml_find_all(document, ".//DIFBody/Volumes/Volume")
  if (!length(volumes)) {
    return(NULL)
  }
  if (length(volumes) > 1L) {
    warning("The geometry holds ", length(volumes),
            " volumes; only the first was imported.", call. = FALSE)
  }
  volume <- volumes[[1]]
  block <- function(node) {
    lines <- strsplit(xml2::xml_text(node), "\r?\n")[[1]]
    .mesh_parse_matrix(lines[grepl("[0-9]", lines)], 1L)
  }
  vertices <- xml2::xml_find_first(volume, "./Vertices")
  polygons <- xml2::xml_find_first(volume, "./Polygons")
  if (inherits(vertices, "xml_missing") || inherits(polygons, "xml_missing")) {
    return(NULL)
  }
  vertices <- block(vertices)
  polygons <- block(polygons)

  # What a Map_data block holds is only said in the comment before it
  fields <- data.frame(row.names = seq_len(nrow(vertices)))
  units <- character()
  children <- xml2::xml_contents(volume)
  for (i in which(xml2::xml_name(children) == "Map_data")) {
    before <- xml2::xml_text(children[seq_len(i - 1L)])
    said <- grep("Data values at each vertex", before, value = TRUE)
    about <- tolower(if (length(said)) said[[length(said)]] else "")
    name <- if (grepl("lat|isochron|activation", about)) {
      "lat"
    } else if (grepl("volt|p-p", about)) {
      "bipolar_voltage"
    } else {
      paste0("map_data_", i)
    }
    values <- block(children[[i]])[, 1]
    if (length(values) == nrow(vertices)) {
      fields[[name]] <- values
      units[[name]] <- switch(name, lat = "ms", bipolar_voltage = "mV", "")
    }
  }
  # Vertices without a real value carry a placeholder in Map_data
  status <- xml2::xml_find_first(volume, "./Map_status")
  if (!inherits(status, "xml_missing")) {
    status <- block(status)[, 1]
    if (length(status) == nrow(vertices)) {
      legend <- xml2::xml_text(children[xml2::xml_name(children) == "comment"])
      legend <- grep("Map_status for each vertex", legend, value = TRUE)
      unmapped <- .mesh_ensite_unmapped(legend)
      fields[status %in% unmapped, ] <- NA
    }
  }
  shell <- .mesh_compact(
    vertices[, 1:3, drop = FALSE], polygons[, 1:3, drop = FALSE], fields
  )
  c(shell, list(units = units, orientation = .mesh_ensite_orientation(volume)))
}

# An export with map values carries the matrix that takes the model's axes to
# left, head and front, column by column. Its rows are therefore those three
# directions in the model's axes. The offset only centres the display.
.mesh_ensite_orientation <- function(volume) {
  node <- xml2::xml_find_first(volume, "./AP_MapViewMatrix")
  if (inherits(node, "xml_missing")) return(NULL)
  numbers <- suppressWarnings(
    as.double(strsplit(trimws(xml2::xml_text(node)), "\\s+")[[1]])
  )
  if (length(numbers) != 16L) return(NULL)
  .mesh_as_rotation(matrix(numbers, 4L)[1:3, 1:3])
}

.mesh_ensite_unmapped <- function(legend) {
  if (!length(legend)) {
    return(numeric())
  }
  entries <- strsplit(sub(".*vertex:", "", legend[[1]]), ",")[[1]]
  entries <- entries[grepl("unmapped|unsampled|unused|no data|not mapped|invalid",
                           entries, ignore.case = TRUE)]
  suppressWarnings(as.double(trimws(sub("=.*", "", entries))))
}


# Precision -------------------------------------------------------------

.mesh_ensite_dxl <- function(files, signals, say) {
  parts <- lapply(files, function(file) {
    say("Reading ", basename(file))
    .mesh_read_dxl(file, signals)
  })
  table <- do.call(rbind, lapply(parts, `[[`, "points"))
  rate <- parts[[1]]$rate
  number <- function(name) {
    if (name %in% names(table)) {
      suppressWarnings(as.double(table[[name]]))
    } else {
      rep(NA_real_, nrow(table))
    }
  }
  # Times are absolute seconds; the export window ends at `end time`
  window <- rep(vapply(parts, `[[`, 0, "seconds"),
                vapply(parts, function(p) nrow(p$points), 0L))
  reference <- (window - (number("end time") - number("ref LAT"))) * rate
  local <- (window - (number("end time") - number("rov LAT"))) * rate

  # Points whose windows end at the same time share a recording
  start <- number("end time") - window
  key <- ifelse(is.na(start), paste("point", seq_along(start)), start)
  first <- !duplicated(key)
  recording <- match(key, key[first])
  recorded <- list(time = start[first], rate = rate, read = NULL)

  traces <- NULL
  if (signals) {
    blocks <- c("rov", "ref", "spare1", "spare2", "spare3")
    roles <- c("MAP BI", "REF", "SPARE1", "SPARE2", "SPARE3")
    has <- vapply(blocks, function(block) {
      all(vapply(parts, function(p) !is.null(p$traces[[block]]), NA))
    }, NA)
    if (any(has)) {
      values <- do.call(rbind, lapply(blocks[has], function(block) {
        t(do.call(cbind, lapply(parts, function(p) p$traces[[block]]$values)))
      }))
      names <- unlist(lapply(blocks[has], function(block) {
        unlist(lapply(parts, function(p) p$traces[[block]]$names))
      }))
      count <- nrow(table)
      stored <- .mesh_store_traces(
        recording = rep(recording, sum(has)), trace = names,
        wave = rep(blocks[has], each = count), values = values
      )
      traces <- data.frame(
        point = rep(seq_len(count), sum(has)),
        role = rep(roles[has], each = count), channel = stored$channel
      )
      recorded$read <- stored$read
    }
  }
  list(
    name = parts[[1]]$name,
    units = c(bipolar_voltage = "mV", lat = "ms"),
    points = data.frame(
      vendor_id = as.character(table[["pt number"]]),
      x = number("roving x"), y = number("roving y"), z = number("roving z"),
      recording = recording
    ),
    projection = .mesh_projection(
      position = cbind(number("roving x"), number("roving y"),
                       number("roving z")),
      surface = cbind(number("surfPt x"), number("surfPt y"),
                      number("surfPt z")),
      normal = matrix(NA_real_, nrow(table), 3L),
      displayed = number("displayed"), used = number("utilized"),
      starred = rep(NA_real_, nrow(table))
    ),
    traces = traces,
    annotations = data.frame(reference_sample = reference, lat_sample = local),
    measurements = data.frame(
      bipolar_voltage = number("peak2peak"),
      lat = (local - reference) / rate * 1000
    ),
    recorded = recorded
  )
}

.mesh_read_dxl <- function(file, signals) {
  lines <- readLines(file, warn = FALSE, encoding = "bytes")
  lines <- sub("\r$", "", lines, useBytes = TRUE)
  key <- sub("[:,].*", "", lines, useBytes = TRUE)
  value <- function(name) {
    at <- which(key == name)
    if (!length(at)) {
      stop("`", basename(file), "` has no line `", name, "`.", call. = FALSE)
    }
    as.double(strsplit(lines[[at[[1]]]], ",", fixed = TRUE)[[1]][[2]])
  }
  split <- function(line) strsplit(line, ",", fixed = TRUE)[[1]]

  first <- which(key == "pt number")[[1]]
  last <- which(key == "Seg data len")[[1]] - 1L
  rows <- lines[first:last]
  rows <- lapply(rows[nzchar(rows)], split)
  count <- length(rows[[1]]) - 1L
  points <- as.data.frame(
    lapply(rows, function(row) c(row, rep("", count))[seq_len(count) + 1L])
  )
  names(points) <- sub(":$", "", vapply(rows, `[[`, "", 1L))

  name <- grep("This is file [0-9]+ of [0-9]+ for map", lines, value = TRUE)
  rate <- value("Sample rate")
  seconds <- value("Exported seconds")
  traces <- list()
  if (signals) {
    n <- ceiling(rate * seconds)
    for (trace in c("rov", "ref", "spare1", "spare2", "spare3")) {
      at <- which(key == paste(trace, "trace"))
      if (!length(at)) next
      block <- lines[at[[1]] + seq_len(n)]
      values <- as.matrix(data.table::fread(
        text = sub("^[^,]*,", "", block), header = FALSE, fill = TRUE
      ))
      traces[[trace]] <- list(
        names = trimws(split(lines[[at[[1]]]])[seq_len(count) + 1L]),
        values = unname(values[, seq_len(count), drop = FALSE])
      )
    }
  }
  list(
    name = if (length(name)) trimws(sub("^[^,]*,", "", name[[1]])) else "map",
    rate = rate, seconds = seconds, points = points, traces = traces
  )
}


# EnSite X --------------------------------------------------------------

.mesh_ensite_x_header <- function(file) {
  top <- readLines(file, n = 60L, warn = FALSE, encoding = "bytes")
  value <- function(pattern) {
    line <- grep(pattern, top, value = TRUE, useBytes = TRUE)
    if (!length(line)) {
      return(NA_character_)
    }
    trimws(strsplit(line[[1]], ",", fixed = TRUE)[[1]][2])
  }
  list(
    name = value("^\\s*Map name\\s*:"),
    type = value("^\\s*Map type\\s*:"),
    wave = value("^\\s*Wave name\\s*:"),
    rate = as.double(value("^\\s*Sample rate\\s*:")),
    start = as.integer(value("Data starts in row")),
    rows = as.integer(value("#\\s*(mapping pts|freeze groups)\\s*:")),
    samples = as.integer(value("Waveform samples exported\\s*:")),
    filters = .mesh_ensite_x_filters(top)
  )
}

# The rules that decided which points the map uses. The distances were applied
# to the finished map; the AutoMap criteria while points were collected.
.mesh_ensite_x_filters <- function(top) {
  cells <- strsplit(top, ",", fixed = TRUE)
  key <- vapply(cells, function(x) trimws(c(x, "")[[1]]), "")
  # the rows of a block follow its title: names, values, and maybe switches
  block <- function(title) {
    at <- grep(title, key, ignore.case = TRUE, useBytes = TRUE)
    if (!length(at)) {
      return(NULL)
    }
    row <- function(name) {
      found <- which(key == name & seq_along(key) > at[[1]] &
                       seq_along(key) <= at[[1]] + 3L)
      if (length(found)) trimws(cells[[found[[1]]]][-1])
    }
    name <- row("param:")
    if (!length(name)) {
      return(NULL)
    }
    pad <- function(x) c(x, rep(NA_character_, length(name)))[seq_along(name)]
    unit <- ifelse(grepl("\\(.*\\)$", name),
                   sub(".*\\((.*)\\)$", "\\1", name), "")
    unit[unit == "msec"] <- "ms"
    data.frame(
      vendor_name = name,
      value = suppressWarnings(as.double(pad(row("value:")))),
      units = unit,
      active = pad(row("active:")) == "1"
    )
  }
  id <- function(name) {
    name <- tolower(sub("\\s*\\(.*\\)$", "", name))
    gsub("^_+|_+$", "", gsub("[^a-z0-9]+", "_", name))
  }
  map <- block("^# map params")
  if (!is.null(map)) {
    map <- map[grepl("Dist \\(mm\\)$", map$vendor_name), ]
    map$filter_id <- sub("_dist$", "_distance", id(map$vendor_name))
    map$active <- rep(TRUE, nrow(map))
    map$stage <- rep("map", nrow(map))
  }
  automap <- block("^# automap params")
  if (!is.null(automap)) {
    automap$filter_id <- id(automap$vendor_name)
    automap$stage <- rep("collection", nrow(automap))
    # a switch without a number
    bare <- automap$units == "no value"
    automap$value[bare] <- NA
    automap$units[bare] <- ""
  }
  filters <- rbind(map, automap)
  if (NROW(filters)) {
    rownames(filters) <- NULL
    filters[c("filter_id", "stage", "value", "units", "active", "vendor_name")]
  }
}

.mesh_ensite_x_names <- function(line) {
  trimws(strsplit(line, ",", fixed = TRUE)[[1]])
}

# Rows of a map table differ in length, because a point has as many `Rov Tick`
# columns as it has ticks. fread cannot be relied on for that, so each row is
# cut or padded to the named columns.
.mesh_ensite_x_table <- function(file, header) {
  lines <- readLines(file, n = header$start + header$rows, warn = FALSE,
                     encoding = "bytes")
  names <- .mesh_ensite_x_names(lines[[header$start]])
  rows <- strsplit(lines[-seq_len(header$start)], ",", fixed = TRUE)
  rows <- vapply(rows, `[`, character(length(names)), seq_along(names))
  data <- as.data.frame(t(rows))
  names(data) <- names
  utils::type.convert(data, as.is = TRUE, na.strings = c("NA", ""))
}

# Rows of a wave file may be longer than the names, and a trace that was cut
# short has fewer samples. Without `fill`, fread stops at the first such row.
.mesh_ensite_x_wave <- function(file, header) {
  names <- readLines(file, n = header$start, warn = FALSE, encoding = "bytes")
  names <- .mesh_ensite_x_names(names[[header$start]])
  data <- data.table::fread(
    file, skip = header$start, nrows = header$rows, header = FALSE, sep = ",",
    fill = TRUE, showProgress = FALSE, data.table = FALSE
  )
  if (!is.na(header$rows) && nrow(data) < header$rows) {
    warning(basename(file), " should hold ", header$rows, " traces, but only ",
            nrow(data), " could be read.", call. = FALSE)
  }
  shared <- min(length(names), ncol(data))
  data <- data[seq_len(shared)]
  names(data) <- names[seq_len(shared)]
  data
}

# Newer software writes one table per value: the value's column, then a column
# of the same name ending in "valid". What each is called in the bundle:
.mesh_ensite_x_values <- data.frame(
  vendor = c("P-P", "LAT", "Peak Neg", "PeakFrequency", "CFE mean",
             "CFE StdDev", "Fractionation (CFE count)", "Score"),
  name = c("bipolar_voltage", "lat", "peak_negative", "peak_frequency",
           "cfe_mean", "cfe_stddev", "fractionation", "score"),
  units = c("mV", "ms", "mV", "Hz", "ms", "ms", "count", "")
)

.mesh_ensite_x_metric <- function(data, type) {
  flag <- grep(".+ valid$", names(data), value = TRUE)
  vendor <- sub(" valid$", "", flag)
  flag <- flag[vendor %in% names(data)]
  if (!length(flag)) {
    return(NULL)
  }
  vendor <- sub(" valid$", "", flag[[1]])
  values <- suppressWarnings(as.double(data[[vendor]]))
  # a value that is not valid carries a placeholder
  values[!data[[flag[[1]]]] %in% 1] <- NA
  known <- match(vendor, .mesh_ensite_x_values$vendor)
  name <- if (is.na(known)) {
    gsub("^_+|_+$", "", gsub("[^a-z0-9]+", "_", tolower(vendor)))
  } else {
    .mesh_ensite_x_values$name[[known]]
  }
  units <- if (is.na(known)) "" else .mesh_ensite_x_values$units[[known]]
  # the same value can be exported for the unipoles too
  if (grepl("_uni", type %||% "")) {
    name <- if (vendor == "P-P") "unipolar_voltage" else paste0(name, "_unipolar")
  }
  list(name = name, units = units, point = data[["(Point #)"]], values = values)
}

.mesh_ensite_x <- function(tables, waves, signals, say) {
  read <- lapply(tables, function(table) {
    header <- .mesh_ensite_x_header(table)
    say("Reading ", basename(table))
    data <- .mesh_ensite_x_table(table, header)
    list(header = header, data = data,
         metric = .mesh_ensite_x_metric(data, header$type))
  })
  # The points are the same in every table, but `Rov Tick` marks what that
  # table's value was measured on, so activation comes from the LAT table
  value <- vapply(read, function(r) r$metric$name %||% "", "")
  main <- read[[order(match(value, c("lat", "bipolar_voltage")))[[1]]]]
  header <- main$header
  data <- main$data
  metrics <- Filter(Negate(is.null), lapply(read, `[[`, "metric"))
  number <- function(name) {
    if (name %in% names(data)) {
      suppressWarnings(as.double(data[[name]]))
    } else {
      rep(NA_real_, nrow(data))
    }
  }

  # The points of one freeze group were taken from the same moment
  group <- data[["Freeze Grp #"]] %||% data[["(Point #)"]]
  recording <- match(group, unique(group))
  start <- rep(NA_real_, length(unique(group)))

  rate <- NA_real_
  heads <- lapply(waves, .mesh_ensite_x_header)
  rates <- vapply(heads, `[[`, 0, "rate")
  usable <- vapply(heads, function(h) isTRUE(h$samples > 0L), NA) &
    !is.na(rates)
  if (any(usable)) {
    rate <- rates[usable][[1]]
    usable <- usable & rates == rate
  }
  read_wave <- NULL
  traces <- NULL
  if (signals && any(usable)) {
    say("Reading ", sum(usable), " waveform files")
    names <- vapply(heads[usable], `[[`, "", "wave")
    roles <- .mesh_ensite_roles(names)
    loaded <- lapply(seq_along(names), function(k) {
      head <- heads[usable][[k]]
      wave <- .mesh_ensite_x_wave(waves[usable][[k]], head)
      # reference traces are shared by a freeze group, the rest are per point
      by <- if (grepl("ref", names[[k]])) "Freeze Grp #" else "(Point #)"
      row <- match(data[[by]], wave[[by]])
      point <- which(!is.na(row))
      row <- row[point]
      list(
        point = point, role = rep(roles[[k]], length(point)),
        wave = rep(names[[k]], length(point)),
        trace = as.character(wave[["Trace"]])[row],
        start = (wave[["startTime (abs)"]] %||% rep(NA_real_, nrow(wave)))[row],
        values = as.matrix(wave[as.character(seq_len(head$samples) - 1L)])[
          row, , drop = FALSE
        ]
      )
    })
    length <- max(vapply(loaded, function(w) ncol(w$values), 0L))
    values <- do.call(rbind, lapply(loaded, function(w) {
      short <- length - ncol(w$values)
      unname(cbind(w$values, matrix(NA_real_, nrow(w$values), short)))
    }))
    column <- function(name) unlist(lapply(loaded, `[[`, name))
    point <- column("point")
    stored <- .mesh_store_traces(
      recording[point], column("trace"), column("wave"), values,
      count = length(start)
    )
    traces <- data.frame(
      point = point, role = column("role"), channel = stored$channel
    )
    read_wave <- stored$read
    begins <- as.double(column("start"))
    start <- begins[match(seq_along(start), ifelse(
      is.na(begins), NA_integer_, recording[point]
    ))]
  }
  shift <- round(rate * number("adjTime (ms)") / 1000)
  reference <- number("Ref Tick") - shift
  local <- number("Rov Tick 1") - shift
  # Waves that were not read leave the time of the reference to count back from
  one <- match(seq_along(start), recording)
  counted <- number("refTime (abs)")[one] - reference[one] / rate
  start[is.na(start)] <- counted[is.na(start)]
  measurements <- data.frame(
    bipolar_voltage = number("pp_Valong"),
    unipolar_voltage = number("pp_Vmax"),
    lat = (local - reference) / rate * 1000,
    force = number("force (g)")
  )
  units <- c(
    bipolar_voltage = "mV", unipolar_voltage = "mV", lat = "ms", force = "g"
  )
  for (metric in metrics) {
    measurements[[metric$name]] <-
      metric$values[match(data[["(Point #)"]], metric$point)]
    units[[metric$name]] <- metric$units
  }
  # not every software version exports every value
  measurements <- Filter(function(v) !all(is.na(v)), measurements)
  list(
    name = if (is.na(header$name)) "map" else header$name,
    units = units,
    points = data.frame(
      vendor_id = as.character(data[["(Point #)"]]),
      x = number("roving x"), y = number("roving y"), z = number("roving z"),
      recording = recording
    ),
    projection = .mesh_projection(
      position = cbind(number("roving x"), number("roving y"),
                       number("roving z")),
      surface = cbind(number("surface x"), number("surface y"),
                      number("surface z")),
      normal = cbind(number("normal x"), number("normal y"),
                     number("normal z")),
      displayed = number("displayed"), used = number("utilized"),
      starred = number("gold-starred")
    ),
    filters = header$filters,
    traces = traces,
    annotations = data.frame(
      reference_sample = reference,
      lat_sample = local,
      woi_start = number("left curtain (ms)"),
      woi_end = number("right curtain (ms)")
    ),
    measurements = measurements,
    recorded = list(time = start, rate = rate, read = read_wave)
  )
}

# "rov"/"bi*" waves are the mapping bipoles, "uni*" the unipoles, "ref*" the
# reference; anything else keeps the vendor's name
.mesh_ensite_roles <- function(waves) {
  roles <- waves
  number <- function(at, stem) {
    if (sum(at) == 1L) stem else paste0(stem, seq_len(sum(at)))
  }
  uni <- grepl("uni", waves)
  ref <- !uni & grepl("ref", waves)
  bi <- !uni & !ref & grepl("rov|bi", waves)
  roles[uni] <- paste0("MAP UNI", seq_len(sum(uni)))
  roles[bi] <- number(bi, "MAP BI")
  roles[ref] <- number(ref, "REF")
  roles
}

# Traces held in memory, one per row of `values`, as recordings to be written:
# each distinct trace once, under a name that is unique within its recording
.mesh_store_traces <- function(recording, trace, wave, values,
                               count = max(recording)) {
  named <- .mesh_name_traces(recording, trace, wave, values)
  rows <- split(
    which(named$first), factor(recording[named$first], seq_len(count))
  )
  list(
    channel = named$channel,
    read = function(k) {
      row <- rows[[k]]
      if (!length(row)) {
        return(NULL)
      }
      samples <- t(values[row, , drop = FALSE])
      dimnames(samples) <- list(NULL, named$channel[row])
      samples
    }
  )
}
