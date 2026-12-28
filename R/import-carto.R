# CARTO 3 study export. The layout was worked out from the format notes and
# readers of pyCEPS (https://github.com/medunigraz/pyCEPS), and the importer is
# tested against files that pyCEPS itself reads.
#
#   <study>.xml                              maps, tags, point positions
#   <mesh>.mesh                              surface with colours per vertex
#   <map>_car.txt                            one line per point
#   <map>_Points_Export.xml                  point id to point file
#   <map>_<point>_Point_Export.xml           annotations, voltages, ECG file
#   <map>_<point>_ECG_Export.txt             2500 samples at 1 kHz, all channels
#   VisiTagExport/Sites.txt                  ablation sites
#   VisiTagExport/AblationSites.txt          when each site began

.mesh_carto_rate <- 1000

.mesh_carto_study_xml <- function(root, files = list.files(root)) {
  candidates <- grep("\\.xml$", files, value = TRUE)
  candidates <- candidates[!grepl("Export", candidates)]
  for (file in candidates) {
    top <- readLines(file.path(root, file), n = 2L, warn = FALSE)
    if (any(grepl("<Study name=", top, fixed = TRUE, useBytes = TRUE))) {
      return(file)
    }
  }
  NA_character_
}

.mesh_read_carto <- function(root, maps, signals, say) {
  study <- xml2::read_xml(file.path(root, .mesh_carto_study_xml(root)))
  nodes <- xml2::xml_find_all(study, ".//Maps/Map")
  names <- xml2::xml_attr(nodes, "Name")
  if (!is.null(maps)) {
    unknown <- setdiff(maps, names)
    if (length(unknown)) {
      stop("The study has no map called: ", paste(unknown, collapse = ", "),
           call. = FALSE)
    }
    nodes <- nodes[names %in% maps]
  }
  read <- lapply(nodes, function(node) {
    name <- xml2::xml_attr(node, "Name")
    file <- .mesh_carto_mesh_file(root, node, name)
    if (is.na(file)) {
      say("Skipping ", name, ": it has no surface")
      return(NULL)
    }
    say("Reading map ", name)
    shell <- .mesh_read_carto_mesh(file)
    if (is.null(shell)) {
      say("Skipping ", name, ": its surface is empty")
      return(NULL)
    }
    c(
      list(name = name), shell,
      .mesh_carto_points(root, node, name)
    )
  })
  read <- Filter(Negate(is.null), read)
  say("Finding which points share a recording")
  read <- .mesh_carto_recordings(root, read, signals)
  list(
    system = "CARTO 3",
    deidentification = "unknown",
    maps = read$maps,
    recordings = read$recordings,
    lesions = .mesh_carto_sites(root)
  )
}

.mesh_carto_mesh_file <- function(root, node, name) {
  named <- xml2::xml_attr(node, "FileNames")
  candidates <- c(
    if (!is.na(named)) named,
    paste0(name, ".mesh")
  )
  candidates <- file.path(root, candidates)
  candidates <- candidates[file.exists(candidates) & !dir.exists(candidates)]
  if (length(candidates)) candidates[[1]] else NA_character_
}

.mesh_read_carto_mesh <- function(file) {
  # cp1252 text; only the numbers matter, so bytes are enough
  lines <- readLines(file, warn = FALSE, encoding = "bytes")
  lines <- sub("\r$", "", lines, useBytes = TRUE)
  heads <- grep("^\\[.*\\]", lines, useBytes = TRUE)
  section <- function(name) {
    at <- which(startsWith(lines[heads], paste0("[", name, "]")))
    if (!length(at)) {
      return(NULL)
    }
    from <- heads[[at[[1]]]] + 1L
    to <- c(heads, length(lines) + 1L)[[at[[1]] + 1L]] - 1L
    if (to < from) {
      return(NULL)
    }
    block <- lines[from:to]
    rows <- grepl("^\\s*[0-9]+\\s*=", block, useBytes = TRUE)
    list(
      header = block[startsWith(block, ";")],
      data = sub("^\\s*[0-9]+\\s*=", "", block[rows], useBytes = TRUE)
    )
  }

  vertices <- section("VerticesSection")
  triangles <- section("TrianglesSection")
  if (!length(vertices$data) || !length(triangles$data)) {
    return(NULL)
  }
  vertices <- .mesh_parse_matrix(vertices$data, 3L)
  triangles <- .mesh_parse_matrix(triangles$data, 3L)

  # Groups below zero are parts of the shell a person hid or deleted
  cut <- NULL
  if (ncol(triangles) >= 7L) {
    whole <- triangles
    visible <- triangles[, 7] >= 0
    if (any(visible)) {
      triangles <- triangles[visible, , drop = FALSE]
    } else {
      visible <- triangles[, 7] != -1000000
      triangles <- triangles[visible, , drop = FALSE]
    }
    if (any(!visible)) {
      cut <- .mesh_weld(
        vertices[, 1:3, drop = FALSE],
        whole[!visible, 1:3, drop = FALSE] + 1L,
        data.frame(row.names = seq_len(nrow(vertices)))
      )
      if (!nrow(cut$faces)) cut <- NULL
    }
  }
  if (!nrow(triangles)) {
    return(NULL)
  }

  fields <- data.frame(row.names = seq_len(nrow(vertices)))
  colors <- section("VerticesColorsSection")
  if (length(colors$data) == nrow(vertices)) {
    values <- .mesh_parse_matrix(colors$data, 1L)
    # -10000 is the vendor's "no value here"
    values[values <= -10000] <- NA
    header <- colors$header[length(colors$header)]
    header <- strsplit(trimws(gsub("[;]|\\[|\\]", " ", header)), "\\s+")[[1]]
    wanted <- c(
      Unipolar = "unipolar_voltage", Bipolar = "bipolar_voltage",
      LAT = "lat", Impedance = "impedance", Force = "force"
    )
    for (column in names(wanted)) {
      at <- match(column, header)
      if (!is.na(at) && at <= ncol(values)) {
        fields[[wanted[[column]]]] <- values[, at]
      }
    }
  }
  shell <- .mesh_weld(
    vertices[, 1:3, drop = FALSE], triangles[, 1:3, drop = FALSE] + 1L, fields
  )
  shell$cut <- cut
  shell
}

.mesh_carto_points <- function(root, node, name) {
  units <- c(
    bipolar_voltage = "mV", unipolar_voltage = "mV", lat = "ms",
    impedance = "ohm", force = "g"
  )
  in_study <- xml2::xml_find_all(node, "./CartoPoints/Point")
  ids <- xml2::xml_attr(in_study, "Id")
  position <- strsplit(trimws(xml2::xml_attr(in_study, "Position3D")), "\\s+")
  position <- matrix(
    as.double(unlist(position)), ncol = 3L, byrow = TRUE
  )

  export <- file.path(root, paste0(name, "_Points_Export.xml"))
  files <- rep(NA_character_, length(ids))
  if (file.exists(export)) {
    listed <- xml2::xml_find_all(xml2::read_xml(export), ".//Point")
    files <- xml2::xml_attr(listed, "File_Name")[
      match(ids, xml2::xml_attr(listed, "ID"))
    ]
  }
  details <- lapply(files, function(file) .mesh_carto_point(root, file))
  column <- function(field, type) {
    vapply(details, function(d) as.vector(d[[field]], class(type)), type)
  }
  reference <- column("reference", NA_real_)
  map_annotation <- column("map", NA_real_)
  lat <- map_annotation - reference
  woi_start <- column("woi_start", NA_real_)
  woi_end <- column("woi_end", NA_real_)
  # An annotation outside the window of interest is how CARTO says "no LAT"
  lat[!is.na(woi_start) & (lat < woi_start | lat > woi_end)] <- NA

  list(
    units = units,
    points = data.frame(
      vendor_id = if (length(ids)) paste0("P", ids) else character(),
      x = position[, 1], y = position[, 2], z = position[, 3]
    ),
    annotations = data.frame(
      reference_sample = reference,
      lat_sample = map_annotation,
      woi_start = woi_start,
      woi_end = woi_end
    ),
    measurements = data.frame(
      bipolar_voltage = column("bipolar", NA_real_),
      unipolar_voltage = column("unipolar", NA_real_),
      lat = lat
    ),
    details = details
  )
}

.mesh_carto_point <- function(root, file) {
  empty <- list(
    reference = NA_real_, map = NA_real_, woi_start = NA_real_,
    woi_end = NA_real_, bipolar = NA_real_, unipolar = NA_real_,
    ecg = NA_character_, bi = NA_character_, uni = NA_character_,
    ref = NA_character_, start = NA_real_
  )
  if (is.na(file) || !file.exists(file.path(root, file))) {
    return(empty)
  }
  point <- xml2::read_xml(file.path(root, file))
  get <- function(path, attribute) {
    xml2::xml_attr(xml2::xml_find_first(point, path), attribute)
  }
  number <- function(...) suppressWarnings(as.double(get(...)))
  list(
    reference = number("./Annotations", "Reference_Annotation"),
    map = number("./Annotations", "Map_Annotation"),
    woi_start = number("./WOI", "From"),
    woi_end = number("./WOI", "To"),
    bipolar = number("./Voltages", "Bipolar"),
    unipolar = number("./Voltages", "Unipolar"),
    ecg = get("./ECG", "FileName"),
    # Export 4.1 names the channels here; 4.0 names them in the ECG file
    bi = get("./ECG", "BipolarMappingChannel"),
    uni = get("./ECG", "UnipolarMappingChannel"),
    ref = get("./ECG", "ReferenceChannel"),
    # one clock runs through the whole study
    start = number("./Annotations", "StartTime") / 1000
  )
}

.mesh_carto_ecg_header <- function(file) {
  top <- readLines(file, n = 12L, warn = FALSE, encoding = "bytes")
  top <- sub("\r$", "", top, useBytes = TRUE)
  gain <- grep("^raw", top, ignore.case = TRUE, useBytes = TRUE)
  names_line <- grep("\\([0-9]+\\)", top, useBytes = TRUE)
  if (!length(gain) || !length(names_line)) {
    return(NULL)
  }
  names_line <- names_line[[1]]
  raw <- strsplit(trimws(top[[names_line]]), "\\)\\s*", useBytes = TRUE)[[1]]
  channel_line <- grep("Mapping Channel=", top, value = TRUE, useBytes = TRUE)
  named <- function(token) {
    if (!length(channel_line)) {
      return(NA_character_)
    }
    pattern <- paste0(".*", token, " Channel=\\s*(\\S+).*")
    if (grepl(pattern, channel_line[[1]], ignore.case = TRUE, useBytes = TRUE)) {
      sub(pattern, "\\1", channel_line[[1]], ignore.case = TRUE, useBytes = TRUE)
    } else {
      NA_character_
    }
  }
  list(
    gain = as.double(sub(".*=", "", top[[gain[[1]]]], useBytes = TRUE)),
    skip = names_line,
    channels = trimws(sub("\\([0-9]+$", "", raw, useBytes = TRUE)),
    begins = top[-seq_len(names_line)],
    bi = named("Bipolar Mapping"),
    uni = named("Unipolar Mapping"),
    ref = named("Reference")
  )
}

# Points taken from one moment, by several electrodes or for several maps, each
# come with a full copy of the same ECG file. A moment is told by its start
# time, and by the first samples in case a system wrote no usable time.
.mesh_carto_recordings <- function(root, maps, signals) {
  count <- vapply(maps, function(map) nrow(map$points), 0L)
  details <- unlist(lapply(maps, `[[`, "details"), recursive = FALSE)
  maps <- lapply(maps, function(map) map[names(map) != "details"])
  files <- file.path(root, vapply(details, `[[`, "", "ecg"))
  heads <- lapply(files, function(file) {
    if (file.exists(file)) .mesh_carto_ecg_header(file)
  })
  usable <- which(!vapply(heads, is.null, NA))
  if (!length(usable)) {
    return(list(maps = maps, recordings = NULL))
  }
  start <- vapply(details, `[[`, 0, "start")
  key <- vapply(usable, function(i) {
    paste(c(start[[i]], heads[[i]]$channels, heads[[i]]$begins), collapse = "\r")
  }, "")
  recording <- rep(NA_integer_, length(details))
  recording[usable] <- match(key, unique(key))
  first <- usable[!duplicated(key)]

  # The electrodes each point was mapped with
  roles <- c("MAP BI", "MAP UNI1", "MAP UNI2", "REF")
  traces <- do.call(rbind, lapply(usable, function(i) {
    pick <- function(field) {
      named <- details[[i]][[field]]
      if (is.na(named)) heads[[i]][[field]] else named
    }
    bi <- pick("bi")
    channel <- c(bi, .mesh_carto_unipoles(bi, pick("uni")), pick("ref"))
    here <- channel %in% heads[[i]]$channels
    data.frame(
      point = rep(i, sum(here)), role = roles[here], channel = channel[here]
    )
  }))
  used <- split(traces$channel, recording[traces$point])

  # in time order, whatever order the maps came in
  order <- order(start[first])
  recording <- match(recording, order)
  used <- used[as.character(order)]
  first <- first[order]

  last <- cumsum(count)
  for (m in seq_along(maps)) {
    rows <- last[[m]] - count[[m]] + seq_len(count[[m]])
    maps[[m]]$points$recording <- recording[rows]
    if (signals) {
      own <- traces[traces$point %in% rows, ]
      own$point <- match(own$point, rows)
      maps[[m]]$traces <- own
    }
  }
  list(
    maps = maps,
    recordings = list(
      time = start[first],
      rate = .mesh_carto_rate,
      read = if (signals) function(k) {
        header <- heads[[first[[k]]]]
        # The coronary sinus is what an EP study also records
        sinus <- grep("^CS.*-", header$channels, value = TRUE)
        wanted <- unique(c(used[[k]], .mesh_surface_leads, sinus))
        at <- match(wanted, header$channels)
        wanted <- wanted[!is.na(at)]
        at <- at[!is.na(at)]
        data <- as.matrix(data.table::fread(
          files[[first[[k]]]], skip = header$skip, header = FALSE,
          select = sort(at), showProgress = FALSE
        ))
        data <- data[, order(order(at)), drop = FALSE] * header$gain
        dimnames(data) <- list(NULL, wanted)
        data
      }
    )
  )
}

# "20A_9-10" is the pair of "20A_9" and "20A_10"; "M1-M2" of "M1" and "M2"
.mesh_carto_unipoles <- function(bipole, unipole) {
  if (is.na(bipole) || !grepl("-", bipole)) {
    return(c(unipole, NA_character_))
  }
  ends <- strsplit(bipole, "-", fixed = TRUE)[[1]]
  if (grepl("_", ends[[1]]) && !grepl("_", ends[[2]])) {
    ends[[2]] <- paste0(sub("_[^_]*$", "_", ends[[1]]), ends[[2]])
  }
  if (is.na(unipole)) {
    unipole <- ends[[1]]
  }
  c(unipole, if (unipole == ends[[1]]) ends[[2]] else ends[[1]])
}

.mesh_carto_sites <- function(root) {
  file <- file.path(root, "VisiTagExport", "Sites.txt")
  if (!file.exists(file)) {
    return(NULL)
  }
  sites <- tryCatch(
    utils::read.table(file, header = TRUE, fill = TRUE, check.names = FALSE),
    error = function(e) NULL
  )
  if (is.null(sites) || !nrow(sites) || !all(c("X", "Y", "Z") %in% names(sites))) {
    return(NULL)
  }
  out <- data.frame(x = sites$X, y = sites$Y, z = sites$Z)
  keep <- c(
    DurationTime = "duration", AverageForce = "average_force",
    MaxPower = "max_power", FTI = "fti", RFIndex = "rf_index"
  )
  for (column in intersect(names(keep), names(sites))) {
    out[[keep[[column]]]] <- as.double(sites[[column]])
  }
  # When each site began is in a file of its own, on the clock of the points
  key <- c("Session", "ChannelID", "SiteIndex")
  file <- file.path(root, "VisiTagExport", "AblationSites.txt")
  if (file.exists(file) && all(key %in% names(sites))) {
    times <- tryCatch(
      utils::read.table(file, header = TRUE, fill = TRUE, check.names = FALSE),
      error = function(e) NULL
    )
    if (all(c(key, "FirstPosTimeStamp") %in% names(times))) {
      at <- match(do.call(paste, sites[key]), do.call(paste, times[key]))
      out$time <- as.double(times$FirstPosTimeStamp[at]) / 1000
    }
  }
  out
}
