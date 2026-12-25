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
  sites <- .mesh_carto_sites(root)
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
      .mesh_carto_points(root, node, name, signals),
      list(lesions = sites)
    )
  })
  list(
    system = "CARTO 3",
    deidentification = "unknown",
    maps = Filter(Negate(is.null), read)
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

  # Groups below zero are hidden or deleted parts of the shell
  if (ncol(triangles) >= 7L) {
    visible <- triangles[, 7] >= 0
    if (any(visible)) {
      triangles <- triangles[visible, , drop = FALSE]
    } else {
      triangles <- triangles[triangles[, 7] != -1000000, , drop = FALSE]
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
  .mesh_compact(
    vertices[, 1:3, drop = FALSE], triangles[, 1:3, drop = FALSE] + 1L, fields
  )
}

.mesh_carto_points <- function(root, node, name, signals) {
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
    signals = if (signals) .mesh_carto_signals(root, details)
  )
}

.mesh_carto_point <- function(root, file) {
  empty <- list(
    reference = NA_real_, map = NA_real_, woi_start = NA_real_,
    woi_end = NA_real_, bipolar = NA_real_, unipolar = NA_real_,
    ecg = NA_character_, bi = NA_character_, uni = NA_character_,
    ref = NA_character_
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
    ref = get("./ECG", "ReferenceChannel")
  )
}

.mesh_carto_ecg_header <- function(file) {
  top <- readLines(file, n = 6L, warn = FALSE, encoding = "bytes")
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
    bi = named("Bipolar Mapping"),
    uni = named("Unipolar Mapping"),
    ref = named("Reference")
  )
}

.mesh_carto_signals <- function(root, details) {
  files <- vapply(details, `[[`, "", "ecg")
  paths <- file.path(root, files)
  usable <- which(!is.na(files) & file.exists(paths))
  if (!length(usable)) {
    return(NULL)
  }
  first <- .mesh_carto_ecg_header(paths[[usable[[1]]]])
  if (is.null(first)) {
    return(NULL)
  }
  # The coronary sinus is in every file and is what an EP study also records
  sinus <- grep("^CS.*-", first$channels, value = TRUE)
  roles <- c("MAP BI", "MAP UNI1", "MAP UNI2", "REF", .mesh_surface_leads, sinus)

  list(
    rate = .mesh_carto_rate,
    channels = roles,
    read = function(i) {
      if (!i %in% usable) {
        return(NULL)
      }
      header <- .mesh_carto_ecg_header(paths[[i]])
      if (is.null(header)) {
        return(NULL)
      }
      pick <- function(field) {
        named <- details[[i]][[field]]
        if (is.na(named)) header[[field]] else named
      }
      bi <- pick("bi")
      uni <- .mesh_carto_unipoles(bi, pick("uni"))
      source <- c(bi, uni, pick("ref"), .mesh_surface_leads, sinus)
      at <- match(source, header$channels)
      data <- as.matrix(data.table::fread(
        paths[[i]], skip = header$skip, header = FALSE,
        select = sort(unique(at[!is.na(at)])), showProgress = FALSE
      ))
      columns <- match(at, sort(unique(at[!is.na(at)])))
      out <- matrix(NA_real_, nrow(data), length(roles))
      out[, !is.na(at)] <- data[, columns[!is.na(at)]] * header$gain
      source[is.na(at)] <- NA
      structure(out, source = source)
    }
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
  out
}
