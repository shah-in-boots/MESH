# MESH

Maps of Electroanatomical Shells

MESH reads the exports of 3D mapping systems (CARTO 3, EnSite Precision,
EnSite X) into one vendor-neutral study on disk: one patient, several maps, the
recordings they were made from, and a common time.

```r
library(MESH)

# CARTO exports a whole study
study <- mesh_import("carto-export.zip", "case.cmesh")

# EnSite exports a map, or lesions, at a time
study <- mesh_import("ensite-map", "case.cmesh")
study <- mesh_add(study, "ensite-lesions")

study@map_index
study <- mesh_describe_map(study, "LV", rhythm = "PVC")

shell <- mesh_shell(study, "LV")             # surface, points, lesions
recordings <- mesh_recordings(study, "LV")   # WFDB records and channels

# Put the EP recording system on the same time, from moments seen on both
study <- mesh_align_clock(study, "ep", clock_time, study_time)

mesh_export_opencarp(study, "LV", "opencarp")
```

The format is described in [blueprint.md](blueprint.md).
