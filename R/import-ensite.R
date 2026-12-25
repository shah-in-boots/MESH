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
  list(
    system = "EnSite",
    deidentification = "unknown",
    maps = lapply(read, function(map) {
      map$units <- c(map$units, shell$units)
      map$units <- map$units[!duplicated(names(map$units))]
      c(map, shell[c("vertices", "faces", "fields")])
    })
  )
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
  c(shell, list(units = units))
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

  recordings <- NULL
  if (signals) {
    traces <- c("rov", "ref", "spare1", "spare2", "spare3")
    roles <- c("MAP BI", "REF", "SPARE1", "SPARE2", "SPARE3")
    columns <- lapply(traces, function(trace) {
      do.call(cbind, lapply(parts, function(p) p$traces[[trace]]$values))
    })
    names <- lapply(traces, function(trace) {
      unlist(lapply(parts, function(p) p$traces[[trace]]$names))
    })
    kept <- !vapply(columns, is.null, NA)
    columns <- columns[kept]
    names <- names[kept]
    recordings <- list(
      rate = rate,
      channels = roles[kept],
      read = function(i) {
        structure(
          vapply(columns, function(m) m[, i], double(nrow(columns[[1]]))),
          source = vapply(names, `[[`, "", i)
        )
      }
    )
  }
  list(
    name = parts[[1]]$name,
    units = c(bipolar_voltage = "mV", lat = "ms"),
    points = data.frame(
      vendor_id = as.character(table[["pt number"]]),
      x = number("roving x"), y = number("roving y"), z = number("roving z")
    ),
    annotations = data.frame(reference_sample = reference, lat_sample = local),
    measurements = data.frame(
      bipolar_voltage = number("peak2peak"),
      lat = (local - reference) / rate * 1000
    ),
    signals = recordings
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
    samples = as.integer(value("Waveform samples exported\\s*:"))
  )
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

# Rows of a wave file are all equally long, and may be longer than the names
.mesh_ensite_x_wave <- function(file, header) {
  names <- readLines(file, n = header$start, warn = FALSE, encoding = "bytes")
  names <- .mesh_ensite_x_names(names[[header$start]])
  data <- data.table::fread(
    file, skip = header$start, nrows = header$rows, header = FALSE, sep = ",",
    showProgress = FALSE, data.table = FALSE
  )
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

  recordings <- NULL
  rate <- NA_real_
  heads <- lapply(waves, .mesh_ensite_x_header)
  rates <- vapply(heads, `[[`, 0, "rate")
  usable <- vapply(heads, function(h) isTRUE(h$samples > 0L), NA) &
    !is.na(rates)
  if (any(usable)) {
    rate <- rates[usable][[1]]
    usable <- usable & rates == rate
  }
  if (signals && any(usable)) {
    say("Reading ", sum(usable), " waveform files")
    loaded <- lapply(which(usable), function(k) {
      wave <- .mesh_ensite_x_wave(waves[[k]], heads[[k]])
      # reference traces are shared by a freeze group, the rest are per point
      by <- if (grepl("ref", heads[[k]]$wave)) "Freeze Grp #" else "(Point #)"
      samples <- as.character(seq_len(heads[[k]]$samples) - 1L)
      list(
        row = match(data[[by]], wave[[by]]),
        trace = as.character(wave[["Trace"]]),
        values = as.matrix(wave[samples])
      )
    })
    names <- vapply(heads[usable], `[[`, "", "wave")
    roles <- .mesh_ensite_roles(names)
    length <- max(vapply(loaded, function(w) ncol(w$values), 0L))
    recordings <- list(
      rate = rate,
      channels = roles,
      read = function(i) {
        source <- vapply(loaded, function(w) w$trace[w$row[[i]]], "")
        samples <- vapply(loaded, function(w) {
          got <- if (is.na(w$row[[i]])) double() else w$values[w$row[[i]], ]
          c(got, rep(NA_real_, length - length(got)))
        }, double(length))
        structure(unname(samples), source = unname(source))
      }
    )
  }

  shift <- round(rate * number("adjTime (ms)") / 1000)
  reference <- number("Ref Tick") - shift
  local <- number("Rov Tick 1") - shift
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
      x = number("roving x"), y = number("roving y"), z = number("roving z")
    ),
    annotations = data.frame(
      reference_sample = reference,
      lat_sample = local,
      woi_start = number("left curtain (ms)"),
      woi_end = number("right curtain (ms)")
    ),
    measurements = measurements,
    signals = recordings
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
