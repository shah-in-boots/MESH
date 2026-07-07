# mesh Blueprint

## Purpose

mesh should store electroanatomical mapping data as vendor-agnostic,
disk-backed case bundles. R objects should remain lightweight handles to
validated files on disk, not in-memory containers for full maps, meshes, or
signal matrices.

The initial design target is a prescribed folder structure that can be read and
written efficiently from R using Arrow/Parquet, JSON metadata, and optional
query/cache layers. Vendor importers can be added later; the canonical bundle
should preserve the common information needed across CARTO, EnSite Precision,
Rhythmia, Velocity, OpenEP, and PyCEPS-style workflows.

## Source Basis

This draft is based on the shared model implied by:

- OpenEP MATLAB: a cross-platform EAM format with parsing modules that convert
  proprietary systems into the OpenEP data format, and analysis modules for
  activation, voltage, ablation, and geometry.
  <https://openep.io/>
- OpenEP MATLAB data reference: `userdata` with system provenance, electrical
  point data, annotations, scalar signal properties, voltages, impedance,
  surface geometry, surface maps, and RF/ablation structures.
  <https://openep.io/data/>
- OpenEP-Py: a `Case` containing 3D surface data, scalar fields, electrograms,
  and ablation data, with explicit `Fields`, `Electric`, `Electrogram`,
  `Impedance`, `ElectricSurface`, `Annotations`, and `Ablation` classes.
  <https://openep-py.readthedocs.io/en/latest/api/data_structures/case.html>
- PyCEPS: an importer/converter for CARTO3 and EnSite Precision that can save a
  reduced `.pyceps` study, visualize maps, and export mesh, point data, point
  EGMs, point ECGs, map ECGs, surface maps, and lesions.
  <https://github.com/medunigraz/pyCEPS>
- PyCEPS internals: `EPStudy`, `EPMap`, `EPPoint`, and `Surface` separate study
  metadata, mapping procedures, recording points, anatomical shells, surface
  labels/maps, body-surface ECG, and lesion data.
  <https://github.com/medunigraz/pyCEPS/blob/main/pyceps/study.py>
  <https://github.com/medunigraz/pyCEPS/blob/main/pyceps/datatypes/surface.py>

## Common Domain Objects

The canonical bundle should represent these concepts independently of source
vendor:

- Case or study: one clinical/procedural export, possibly containing multiple
  maps.
- Map or mapping procedure: one chamber/rhythm/acquisition context with its own
  anatomy, points, signals, fields, and ablation data.
- Coordinate frames: native vendor coordinates plus optional registered or
  normalized coordinate systems.
- Geometry: anatomical shell vertices, faces, normals, labels, boundaries, and
  mesh-level metadata.
- Mapping points: recorded point identifiers, coordinates, projected surface
  coordinates, status/validity, tags, names, catheter/electrode references, and
  acquisition metadata.
- Electrical signals: bipolar EGMs, unipolar EGMs, reference signals, surface
  ECGs, optional body-surface ECGs, gains, channel names, sample frequency, and
  time axes.
- Annotations: window of interest, reference annotation, local activation time,
  activation validity, and any derived timing markers.
- Scalar measurements: bipolar voltage, unipolar voltage, impedance, force,
  LAT, vendor signal properties, and custom derived values.
- Surface maps: scalar or categorical values defined on mesh vertices or cells,
  including activation, voltage, impedance, force, labels, and interpolation
  provenance.
- Ablation and lesions: RF tags, lesion points, time series for power,
  temperature, force, impedance, impedance drop, RF indices, and optional grid
  data.
- Provenance: source system, source export version, importer version, conversion
  settings, de-identification status, checksums, and retained source paths or
  source archive hashes.

## Necessary And Potential File Types

This section is the current guide for the file types mesh should support in a
vendor-agnostic bundle. "Canonical" means mesh should read and write it as part
of the durable bundle contract. "Optional" means useful for performance,
interoperability, or debugging, but not the primary truth.

| File type | Status | Role in mesh bundles |
| --- | --- | --- |
| `*.json` | Canonical | Small metadata and manifests: bundle version, case metadata, map metadata, coordinate-frame definitions, schema version, de-identification flags, import provenance, checksum manifests, and references to partitioned datasets. JSON is easy to validate, diff, and read before loading any large data. |
| `*.parquet` | Canonical | Columnar tabular data: map index, coordinate frames, vertices, faces, mapping points, annotations, point measurements, electrode/channel index tables, signal trace indexes, surface maps, lesion summaries, and ablation time-series tables. Parquet is the default storage format for out-of-memory R workflows through Arrow and DuckDB. |
| Arrow dataset directories | Canonical pattern | Large logical tables should be stored as directories of partitioned Parquet files, not necessarily one monolithic file. Likely partitions: `map_id`, `signal_kind`, `channel_id`, `point_id` batches, or acquisition blocks. |
| `*.arrow` / `*.feather` | Potential canonical for signals | Arrow IPC/Feather can be faster for repeated local reads of dense signal chunks. Use only where Parquet row-group access is too slow or awkward for EGM/ECG matrices. If adopted, keep a Parquet trace index as the discoverable table of contents. |
| `*.duckdb` | Optional cache/index | A local DuckDB database can accelerate joins and ad hoc queries across Parquet datasets. It should be rebuildable from canonical JSON/Parquet/Arrow files and should not be the only copy of any data. |
| `*.xml` | Optional interchange/provenance | Useful for compatibility with PyCEPS-style serialized study data or vendor exports that are XML-like. XML should not be the preferred mesh canonical format unless preserving an original vendor or tool artifact. |
| `*.vtk` / `*.vtp` | Optional export | Geometry and surface-map interchange for visualization tools. VTK files should be generated from canonical geometry and field tables, not treated as the only source of mesh truth. |
| `*.pts`, `*.elem`, `*.dat`, `*.igb` | Optional export | openCARP-compatible outputs used by PyCEPS. Store under `exports/opencarp/` when generated. They are important interoperability targets but should be reproducible from canonical bundle files. |
| `*.csv` / `*.tsv` | Optional debug/import | Acceptable for human inspection, test fixtures, and simple vendor importer staging. Avoid using delimited text as the canonical representation for large numeric arrays, meshes, or signals. |
| `*.zip` or vendor folders | Optional quarantined source | Original proprietary exports may be referenced or retained under `source/` when allowed. The canonical bundle must not require the proprietary archive to be present for normal reading. |
| `*.rds`, `*.rda`, `*.RData` | Avoid as canonical | Useful only for temporary R-specific caches. These formats are not language-neutral and should not define the vendor-agnostic storage contract. |
| `*.mat`, vendor binaries | Avoid as canonical | Import targets only. Preserve as source provenance if legally and practically appropriate, but convert to mesh canonical files for analysis. |

## Proposed Bundle Layout

The exact schemas will evolve, but the folder boundaries should remain stable:

```text
case.mesh/
  manifest.json
  maps.parquet
  coordinate_frames.parquet
  provenance/
    imports.parquet
    checksums.parquet
  schema/
    bundle.schema.json
    parquet_schemas.json
  maps/
    {map_id}/
      map.json
      geometry/
        vertices.parquet
        faces.parquet
        normals.parquet
        boundaries.parquet
        labels.parquet
      points/
        mapping_points.parquet
        point_annotations.parquet
        point_measurements.parquet
        electrode_positions.parquet
      signals/
        traces.parquet
        samples/
          signal_kind={bipolar_egm|unipolar_egm|reference_egm|surface_ecg|body_surface_ecg}/
            part-*.parquet
      fields/
        surface_fields.parquet
        point_fields.parquet
        interpolation_provenance.parquet
      ablation/
        lesions.parquet
        lesion_timeseries.parquet
        rf_indices.parquet
        grid.parquet
      exports/
        vtk/
        opencarp/
  source/
    source_manifest.json
```

Required at the first usable bundle version:

- `manifest.json`
- `maps.parquet`
- `coordinate_frames.parquet`
- `maps/{map_id}/map.json`
- `maps/{map_id}/geometry/vertices.parquet`
- `maps/{map_id}/geometry/faces.parquet`
- `maps/{map_id}/points/mapping_points.parquet`

Everything else can be optional but should have a reserved location now so
future importers do not invent incompatible paths.

## Canonical Table Groups

Use stable identifiers rather than row order whenever possible.

- `maps.parquet`: `map_id`, display name, relative path, source system, chamber,
  rhythm/context, point/mesh counts, and availability flags.
- `coordinate_frames.parquet`: frame ID, units, handedness if known, parent
  frame, transform type, and transform parameters or JSON reference.
- `vertices.parquet`: `vertex_id`, `map_id`, `x`, `y`, `z`,
  `coordinate_frame_id`, and optional vendor/native index.
- `faces.parquet`: `face_id`, `map_id`, vertex references, face/cell labels,
  and optional region ID.
- `mapping_points.parquet`: `point_id`, `vendor_point_id`, names/tags,
  recording coordinates, projected surface coordinates, nearest vertex, point
  status, validity, catheter/electrode metadata, and coordinate frame.
- `point_annotations.parquet`: point-level WOI, reference annotation, LAT, sample
  indices, and annotation provenance.
- `point_measurements.parquet`: long-form scalar point data with
  `measurement_name`, value, units, source, and derivation status.
- `traces.parquet`: one row per signal trace or trace chunk with point ID,
  signal kind, channel/electrode names, sample rate, sample count, units, gain,
  chunk path, row-group/chunk offsets, and time reference.
- `surface_fields.parquet`: long-form or partitioned scalar/categorical maps on
  `vertex_id` or `face_id`, including values, units, location, and derivation.
- `lesions.parquet`: lesion/tag IDs, coordinates, timing, summary RF metrics,
  and source module.
- `lesion_timeseries.parquet`: time-indexed power, impedance, temperature,
  force, angle, and RF-index values.

## Design Rules

- Store the canonical bundle as files and directories, not a single opaque
  database.
- Keep paths in manifests relative to the case root.
- Make optional files discoverable through JSON/Parquet indexes before reading
  bulk data.
- Preserve vendor-native IDs and coordinate frames even after deriving normalized
  fields.
- Represent sparse or variable-length measurements in long tables instead of
  widening schemas for every vendor-specific metric.
- Keep generated exports and caches rebuildable from canonical data.
- Treat source vendor archives as provenance, not as runtime dependencies.
- Make de-identification state explicit in `manifest.json` and provenance
  tables.
