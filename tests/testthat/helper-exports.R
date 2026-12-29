# Small made-up vendor exports. The geometry is an octahedron and the signals
# are sine waves, so every value a test expects can be worked out by hand.

fake_shell <- function() {
  list(
    vertices = 20 * rbind(
      c(1, 0, 0), c(-1, 0, 0), c(0, 1, 0), c(0, -1, 0), c(0, 0, 1), c(0, 0, -1)
    ),
    faces = rbind(
      c(1, 3, 5), c(3, 2, 5), c(2, 4, 5), c(4, 1, 5),
      c(3, 1, 6), c(2, 3, 6), c(4, 2, 6), c(1, 4, 6)
    ),
    bipolar = c(0.2, 0.6, 1.4, 2.5, 4, NA),
    lat = c(-40, -20, 0, 20, 40, NA)
  )
}

fake_counts <- function(channels, point, n = 2500L) {
  vapply(seq_len(channels), function(k) {
    as.integer(round(100 * k * sin(2 * pi * seq_len(n) * (point + 1) / n)))
  }, integer(n))
}

crlf <- function(lines, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  connection <- file(file, "wb")
  on.exit(close(connection))
  writeLines(lines, connection, sep = "\r\n")
}

fake_carto_channels <- c(
  "M1", "M2", "M1-M2", "20A_1", "20A_2", "20A_1-2", "CS1", "CS2", "CS1-CS2",
  "I", "II", "III", "aVR", "aVL", "aVF", paste0("V", 1:6)
)

# `moment` says which moment each point was taken from; points of one moment
# carry the same recording, as real exports do
write_fake_carto <- function(root, version = "4.0", points = 3L,
                             moment = seq_len(points)) {
  shell <- fake_shell()
  # one deleted vertex and one hidden triangle, both of which must go
  vertices <- rbind(shell$vertices, c(99, 99, 99))
  group <- c(rep(0, 6), -1000000)
  faces <- rbind(shell$faces - 1, c(6, 0, 1))
  face_group <- c(rep(0, 8), -1000000)
  value <- function(x) ifelse(is.na(x), -10000, x)
  blank <- rep(-10000, 7)

  crlf(c(
    "#TriangulatedMeshVersion2.0", "[GeneralAttributes]",
    "MeshID = 1", "NumVertex = 7", "NumTriangle = 9", "",
    "[VerticesSection]",
    ";        X  Y  Z  NormalX  NormalY  NormalZ  GroupID", "",
    sprintf("%d = %.3f %.3f %.3f 0 0 1 %d", 0:6,
            vertices[, 1], vertices[, 2], vertices[, 3], as.integer(group)), "",
    "[TrianglesSection]",
    ";        Vertex0  Vertex1  Vertex2  NormalX  NormalY  NormalZ  GroupID", "",
    sprintf("%d = %d %d %d 0 0 1 %d", 0:8, as.integer(faces[, 1]),
            as.integer(faces[, 2]), as.integer(faces[, 3]),
            as.integer(face_group)), "",
    "[VerticesColorsSection]",
    paste(";        Unipolar Bipolar LAT Impedance A1 A2 A2-A1 SCI ICL ACL",
          "Force Paso"), "",
    sprintf("%d = %.3f %.3f %.3f %s", 0:6, value(c(2 * shell$bipolar, NA)),
            value(c(shell$bipolar, NA)), value(c(shell$lat, NA)),
            paste(rep("-10000", 9), collapse = " ")), "",
    "[VerticesAttributesSection]",
    ";  Scar  EML  ExtEML  SCAR",
    sprintf("%d = 0 0 0 0", 0:6), ""
  ), file.path(root, "1-LV.mesh"))

  ids <- 10L + seq_len(points)
  at <- shell$vertices[seq_len(points), , drop = FALSE] * 1.05
  crlf(c(
    '<Study name="FAKE STUDY NAME">',
    '<Units Distance="mm" Angle="degrees" />',
    '<Maps Count="1"><TagsTable Count="0"></TagsTable>',
    '<Map Index="0" Name="1-LV" FileNames="1-LV.mesh">',
    sprintf('<CartoPoints Count="%d">', points),
    sprintf('<Point Id="%d" Position3D="%.4f %.4f %.4f"></Point>',
            ids, at[, 1], at[, 2], at[, 3]),
    "</CartoPoints></Map></Maps></Study>"
  ), file.path(root, "Study 1.xml"))
  crlf(c(
    '<Mapping_Points Map_Name="1-LV">',
    sprintf('<Point ID="%d" File_Name="1-LV_P%d_Point_Export.xml" />', ids, ids),
    "</Mapping_Points>"
  ), file.path(root, "1-LV_Points_Export.xml"))

  for (i in seq_len(points)) {
    named <- if (version == "4.1") {
      paste('BipolarMappingChannel="20A_1-2" UnipolarMappingChannel="20A_1"',
            'ReferenceChannel="CS1-CS2"')
    } else {
      ""
    }
    # the last point's LAT lies outside its window of interest
    lat <- if (i == points) 2400L else 2000L + 10L * i
    crlf(c(
      sprintf('<Point ID="%d">', ids[[i]]),
      sprintf(paste('<Annotations StartTime="%d" Reference_Annotation="2000"',
                    'Map_Annotation="%d" />'), 5000000L + 10000L * moment[[i]], lat),
      '<WOI From="-100" To="120" />',
      sprintf('<Voltages Unipolar="%.2f" Bipolar="%.2f" />', 5 + i, i / 2),
      '<Impedances Number="0" />',
      sprintf('<ECG FileName="1-LV_P%d_ECG_Export.txt" %s />', ids[[i]], named),
      "</Point>"
    ), file.path(root, sprintf("1-LV_P%d_Point_Export.xml", ids[[i]])))
    counts <- fake_counts(length(fake_carto_channels), moment[[i]])
    crlf(c(
      paste0("ECG_Export_", version),
      "Raw ECG to MV (gain) = 0.003000",
      if (version == "4.0") paste(
        "Unipolar Mapping Channel=20A_1 Bipolar Mapping Channel=20A_1-2",
        "Reference Channel=CS1-CS2"
      ),
      paste0(sprintf("%s(%d)", fake_carto_channels,
                     seq_along(fake_carto_channels)), collapse = "    "),
      apply(counts, 1, function(row) paste(sprintf("%8d", row), collapse = ""))
    ), file.path(root, sprintf("1-LV_P%d_ECG_Export.txt", ids[[i]])))
  }
  crlf(c(
    "Session ChannelID SiteIndex X Y Z DurationTime AverageForce MaxPower FTI",
    "1 1 1 1.5 2.5 3.5 30.0 12.0 35 360"
  ), file.path(root, "VisiTagExport", "Sites.txt"))
  crlf(c(
    "Session ChannelID SiteIndex FirstPosTimeStamp LastPosTimeStamp",
    "1 1 1 5060000 5090000"
  ), file.path(root, "VisiTagExport", "AblationSites.txt"))
  invisible(root)
}

fake_ensite_geometry <- function(file) {
  shell <- fake_shell()
  rows <- function(m) apply(m, 1, paste, collapse = " ")
  status <- as.integer(!is.na(shell$bipolar))
  crlf(c(
    '<?xml version="1.0" encoding="UTF-8"?>', "<DIF>",
    "<DIFHeader><Version>SJM_DIF_5.0</Version></DIFHeader>",
    '<DIFBody><Volumes number="1"><Volume name="LV" color="0">',
    "<!-- Exported from study FAKE -->",
    # column by column: left is y, the head is z, the front is x
    "<AP_MapViewMatrix> 0 0 1 0 1 0 0 0 0 1 0 0 70 40 -100 1 </AP_MapViewMatrix>",
    '<Vertices number="6">', rows(shell$vertices), "</Vertices>",
    '<Normals number="6">', rows(shell$vertices / 20), "</Normals>",
    '<Polygons number="8">', rows(shell$faces), "</Polygons>",
    "<!-- Data values at each vertex of DxL map P-P Voltage -->",
    '<Map_data number="6">',
    ifelse(is.na(shell$bipolar), 0, shell$bipolar), "</Map_data>",
    "<!-- Map_status for each vertex: 0 = unmapped, 1 = good -->",
    '<Map_status number="6">', status, "</Map_status>",
    "</Volume></Volumes><Labels></Labels>",
    "<ObjectMap><Rotation>0 0 0</Rotation></ObjectMap></DIFBody></DIF>"
  ), file)
}

write_fake_precision <- function(root) {
  fake_ensite_geometry(file.path(root, "DxLandmarkGeo.xml"))
  rate <- 100
  n <- 50L
  at <- fake_shell()$vertices * 1.05
  row <- function(name, values) paste0(name, ",", paste(values, collapse = ","))
  # two points in each of two files
  for (k in 1:2) {
    i <- 2L * k - 1:0
    trace <- function(name, scale) {
      values <- vapply(i, function(p) scale * p * sin(seq_len(n) / 5), double(n))
      c(row(paste(name, "trace:"), paste(name, i)),
        paste0(",", apply(round(values, 4), 1, paste, collapse = ",")))
    }
    lines <- c(
      "St. Jude Medical. File Revision : 5.0", "Export Data Element : DxL",
      "Total number of data points (columns):,2",
      sprintf("This is file %d of 2 for map,LV VT", k), "Begin data",
      row("pt number:", i), row("roving x:", at[i, 1]),
      row("roving y:", at[i, 2]), row("roving z:", at[i, 3]),
      row("surfPt x:", at[i, 1]), row("surfPt y:", at[i, 2]),
      row("surfPt z:", at[i, 3]),
      row("ref LAT:", c(100.2, 100.2)), row("rov LAT:", 100.2 + i / 100),
      row("peak2peak:", i / 2), row("peak neg:", -i / 4),
      row("end time:", c(100.4, 100.4)), row("utilized:", c(1, 1)),
      row("displayed:", c(1, 1)), row("CFE mean:", c(0, 0)),
      row("CFE stddev:", c(0, 0)), row("rov detect:", c("dVdt", "dVdt")),
      row("rov param:", c(0, 0)), row("ref detect:", c("dVdt", "dVdt")),
      row("ref param:", c(0, 0)),
      "Seg data len:,0.5", "Exported seconds:,0.5", "Sample rate:,100",
      "CFE P-P sensitivity (mv),0.1", "CFE Width (ms),10",
      "CFE Refractory (ms),30",
      trace("rov", 1), trace("ref", 2), trace("spare1", 3),
      trace("spare2", 4), trace("spare3", 5),
      "FFT spectrum is available for FFT maps only",
      row("CFE detection rov trace:", paste("rov", i)),
      row("CFE detection count", c(1, 1)),
      "CFE detection sample index", ",1,1", ",2,2", "EOF"
    )
    # this vendor's files end lines with a bare newline
    writeLines(lines, file.path(root, sprintf("DxL_%d.csv", k)), sep = "\n")
  }
  invisible(root)
}

write_fake_ensite_x <- function(root) {
  fake_ensite_geometry(file.path(root, "ModelGroups.xml"))
  at <- fake_shell()$vertices * 1.05
  n <- 40L
  head <- function(extra) {
    lines <- c("File Version : 10.0", "Export from Study : FAKE",
               "Map name:,LV", extra)
    c(lines, sprintf("Data starts in row,%d", length(lines) + 2L))
  }
  columns <- c(
    "(Point #)", "Freeze Grp #", "Electrodes", "utilized", "displayed",
    "roving x", "roving y", "roving z", "surface x", "surface y", "surface z",
    "adjTime (ms)", "Ref Tick", "# rov ticks", "Rov Tick 1",
    "left curtain (ms)", "right curtain (ms)", "pp_Vmax", "pp_Valong",
    "force (g)", "Uni_AlongX", "Uni_AlongY", "Uni_AlongZ"
  )
  body <- vapply(1:3, function(i) paste(c(
    i, if (i < 3) 1 else 2, "A1-A2", 1, 1, at[i, ], at[i, ], 0, 20, 1,
    20 + 2 * i, -50, 50, i + 1, i / 2, if (i == 1) "invalid" else 10 + i,
    at[i, ]
  ), collapse = ","), "")
  crlf(c(head(c("Map type:,Voltage", "# mapping pts:,3,")),
         paste(columns, collapse = ","), body),
       file.path(root, "Contact_Mapping", "Map_LV.csv"))
  wave <- function(name, rows, scale) {
    samples <- vapply(seq_len(rows), function(i) paste(c(
      # written out of order, as a reader must match on the ids
      rev(seq_len(rows))[[i]], rev(seq_len(rows))[[i]], paste0(name, " trace"),
      round(scale * rev(seq_len(rows))[[i]] * sin(seq_len(n) / 4), 4)
    ), collapse = ","), "")
    crlf(c(head(c(paste0("Wave name:,", name), "Sample rate:,2000,",
                  sprintf("# mapping pts:,%d,", rows),
                  sprintf("Waveform samples exported:,%d", n))),
           paste(c("(Point #)", "Freeze Grp #", "Trace", seq_len(n) - 1L),
                 collapse = ","), samples),
         file.path(root, "Contact_Mapping", sprintf("Wave_%s.csv", name)))
  }
  wave("rov", 3L, 1)
  wave("uni_along", 3L, 2)
  wave("ref", 2L, 3)
  invisible(root)
}

# The layout software 3.1 writes: a plain and a mapped copy of the shell, one
# table per value for the same map, and references exported without samples
write_fake_ensite_x3 <- function(root, study_seconds = 0) {
  mapped <- file.path(root, "Contact_Mapping_Model.xml")
  fake_ensite_geometry(mapped)
  lines <- sub("\r$", "", readLines(mapped))
  drop <- grep("Map_data|Map_status|Data values", lines)
  plain <- lines[-seq(min(drop), max(drop))]
  crlf(plain, file.path(root, "Model_Groups.xml"))
  at <- grep("<Map_status number", lines)
  lines <- sub("vertex: .* -->",
               "vertex: 0=good, 1=scar (lowV_id), 2=unsampled (beyond InterpDist) -->",
               lines)
  lines[at + 1:6] <- ifelse(is.na(fake_shell()$bipolar), 2, c(1, 0, 0, 0, 0, 0))
  crlf(lines, mapped)

  where <- fake_shell()$vertices * 1.05
  head <- function(extra) {
    lines <- c("Export from Study : FAKE", "Map name:,LV", extra)
    c(lines, sprintf("Data starts in row,%d", length(lines) + 2L))
  }
  # ticks: how many each point has, so rows differ in length
  table <- function(type, metric, values, valid = c(1, 1, 1),
                    ticks = c(1, 1, 1)) {
    # as written by the software: the second point is 9 mm outside, and the
    # third is 2 mm inside but a duplicate
    normal <- where / sqrt(rowSums(where^2))
    surface <- where[1:3, ] - normal[1:3, ] * c(1, 9, -2)
    columns <- c(
      "Rov trace", "Electrodes", "Channels", "Freeze Grp #", "(Point #)",
      "roving x", "roving y", "roving z", "surface x", "surface y",
      "surface z", "normal x", "normal y", "normal z", "displayed",
      "utilized", "gold-starred", metric, paste(metric, "valid"),
      "refTime (abs)", "adjTime (ms)", "left curtain (ms)",
      "right curtain (ms)", "force (g)", "Ref Tick", "# rov ticks",
      "Rov Tick 1", "..."
    )
    body <- vapply(1:3, function(i) paste(c(
      "A1-A2", "A1-A2", "1-2", 1, i, where[i, ], surface[i, ], normal[i, ],
      1, as.integer(i == 1), 0, values[[i]], valid[[i]],
      sprintf("%.3f", 1700000100 + study_seconds), -5, -200, 0, "invalid", 20, ticks[[i]],
      if (metric == "LAT") 20 - 2 * i else rep(5, ticks[[i]]), ""
    ), collapse = ","), "")
    rules <- c(
      "# map params:,4",
      paste0("param:,Interior Projection Dist (mm),Exterior Projection Dist ",
             "(mm),Interpolation Dist (mm),Rov alg for activation detection"),
      "value:,6,7,8,Abs Peak",
      paste0("# Automap params:,4,(stored only when the map was completed; ",
             "could have been changed midstream)"),
      paste0("param:,Score,CL Tolerance (msec),Distance (mm),Enhanced Noise ",
             "Rejection (no value)"),
      "value:,90,150,1,0", "active:,1,1,0,1"
    )
    crlf(c(head(c(paste0("Map type:,", type), "# mapping pts:,3", rules)),
           paste(columns, collapse = ","), body, "EOF"),
         file.path(root, "Contact_Mapping", sprintf("Map_%s.csv", type)))
  }
  table("CFEmean_bi", "CFE mean", c(30, 500, 40), c(1, 0, 1), c(1, 0, 4))
  table("LAT_bi", "LAT", c(-1, -2, -3))
  table("PP_bi", "P-P", c(0.5, 1, 1.5))
  wave <- function(file, name, samples, scale = 1) {
    body <- vapply(1:3, function(i) paste(c(
      "A1-A2", 1, i, sprintf("%.3f", 1700000099.985 + study_seconds), 100, round(scale * i * sin(seq_len(samples) / 4), 4), ""
    ), collapse = ","), "")
    # the second trace was cut short, which must not end the reading
    if (samples) body[[2]] <- sub("(,[^,]*){6}$", "", body[[2]])
    crlf(c(head(c(paste0("Wave name:,", name), "Sample rate:,2000.00",
                  "# mapping pts:,3",
                  sprintf("Waveform samples exported:,%d", samples))),
           paste(c("Trace", "Freeze Grp #", "(Point #)", "startTime (abs)",
                   "rovTime (wave samples)", seq_len(samples) - 1L),
                 collapse = ","), body, "EOF"),
         file.path(root, "Contact_Mapping", file))
  }
  wave("Wave_rov.csv", "rov", 40L)
  wave("Wave_uni_distal.csv", "uni_corner", 40L, 0.7)
  wave("Wave_refs.csv", "refs", 0L)
  invisible(root)
}

# What EnSite X exports beside a map: the bare surface, the lesions, and no map.
# The export was made at 22:15:00 local time, absolute second 1700003700.
write_fake_ensite_lesions <- function(root) {
  write_fake_ensite_x3(root)
  unlink(file.path(root, c("Contact_Mapping", "Contact_Mapping_Model.xml")),
         recursive = TRUE)
  crlf(c(
    "Export End Time (h:m:s.msec): 22:15:00.500",
    "Export End Time (secs usecs): 1700003700 500000",
    "Number of samples,0"
  ), file.path(root, "ECG_Waveforms_Raw.csv"))
  crlf(c(
    "Export Start Time (secs usecs): n/a", "Text : label", "",
    paste0("Text,Type,Surface,x,y,z,xt,yt,zt,xw,yw,zw,Proj Distance,Display,",
           "Visible,R,G,B,Diameter,Timestamp,Annotation,"),
    "1,3DP,LV,1.5,2.5,3.5,1,2,3,1,2,3,0.5,1,1,9,9,9,4.0,21:15:10.000,"
  ), file.path(root, "Lesions.csv"))
  crlf(c(
    "# of lesions,1", "",
    paste0("RF Episode,Lesion ID,Date,Start Time,End Time,Duration,",
           "Is Transition,X,Y,Z,Energy,Avg Power,Avg Contact Force (g)"),
    "1,1,2023-11-14,21:20:00.000,21:20:30.000,30,0,4,5,6,900,30,11",
    "1,2,2023-11-14,21:20:30.000,21:20:31.000,1,1,NaN,NaN,NaN,30,30,2"
  ), file.path(root, "AutoMarkSummaryList.csv"))
  invisible(root)
}

# What one point was recorded on, by role or by surface lead
point_samples <- function(x, map, point, channel) {
  recordings <- mesh_recordings(x, map)
  traces <- recordings$traces
  at <- traces$point_id == point & traces$role == channel
  if (any(at)) channel <- traces$channel[at]
  record <- recordings$points$path[recordings$points$point_id == point]
  unname(.mesh_read_record(record)[, channel])
}
