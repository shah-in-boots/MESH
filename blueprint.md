# MESH Blueprint

## Purpose

MESH should store electroanatomical mapping data as vendor-agnostic,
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

- Case or study: one patient's procedure. It holds several maps, mostly of one
  chamber and in different rhythms, and can be put together from several
  exports: CARTO exports a whole study, EnSite one map or one set of lesions at
  a time.
- Map: one chamber and rhythm, with its own anatomy, points, and fields.
- Recording: one moment, with the signals of all its channels, stored once.
  Several points, also of different maps, can be taken from one recording.
- Clock: the time each system keeps, and how it relates to study time.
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

This section is the current guide for the file types MESH should support in a
vendor-agnostic bundle. "Canonical" means MESH should read and write it as part
of the durable bundle contract. "Optional" means useful for performance,
interoperability, or debugging, but not the primary truth.

| File type | Status | Role in MESH bundles |
| --- | --- | --- |
| `*.json` | Canonical | Small metadata and manifests: bundle version, case metadata, map metadata, coordinate-frame definitions, schema version, de-identification flags, import provenance, checksum manifests, and references to partitioned datasets. JSON is easy to validate, diff, and read before loading any large data. |
| `*.parquet` | Canonical | Columnar tabular data: map index, coordinate frames, vertices, faces, mapping points, annotations, point measurements, electrode/channel index tables, signal trace indexes, surface maps, lesion summaries, and ablation time-series tables. Parquet is the default storage format for out-of-memory R workflows through Arrow and DuckDB. |
| Arrow dataset directories | Canonical pattern | Large logical tables should be stored as directories of partitioned Parquet files, not necessarily one monolithic file. Likely partitions: `map_id`, `signal_kind`, `channel_id`, `point_id` batches, or acquisition blocks. |
| `*.arrow` / `*.feather` | Potential canonical for signals | Arrow IPC/Feather can be faster for repeated local reads of dense signal chunks. Use only where Parquet row-group access is too slow or awkward for EGM/ECG matrices. If adopted, keep a Parquet trace index as the discoverable table of contents. |
| `*.duckdb` | Optional cache/index | A local DuckDB database can accelerate joins and ad hoc queries across Parquet datasets. It should be rebuildable from canonical JSON/Parquet/Arrow files and should not be the only copy of any data. |
| `*.xml` | Optional interchange/provenance | Useful for compatibility with PyCEPS-style serialized study data or vendor exports that are XML-like. XML should not be the preferred MESH canonical format unless preserving an original vendor or tool artifact. |
| `*.vtk` / `*.vtp` | Optional export | Geometry and surface-map interchange for visualization tools. VTK files should be generated from canonical geometry and field tables, not treated as the only source of MESH truth. |
| `*.pts`, `*.elem`, `*.dat`, `*.igb` | Optional export | openCARP-compatible outputs used by PyCEPS. Store under `exports/opencarp/` when generated. They are important interoperability targets but should be reproducible from canonical bundle files. |
| `*.csv` / `*.tsv` | Optional debug/import | Acceptable for human inspection, test fixtures, and simple vendor importer staging. Avoid using delimited text as the canonical representation for large numeric arrays, meshes, or signals. |
| `*.zip` or vendor folders | Optional quarantined source | Original proprietary exports may be referenced or retained under `source/` when allowed. The canonical bundle must not require the proprietary archive to be present for normal reading. |
| `*.rds`, `*.rda`, `*.RData` | Avoid as canonical | Useful only for temporary R-specific caches. These formats are not language-neutral and should not define the vendor-agnostic storage contract. |
| `*.mat`, vendor binaries | Avoid as canonical | Import targets only. Preserve as source provenance if legally and practically appropriate, but convert to MESH canonical files for analysis. |

## Proposed Bundle Layout

The exact schemas will evolve, but the folder boundaries should remain stable:

```text
case.mesh/
  manifest.json
  maps.parquet
  coordinate_frames.parquet
  clocks.parquet
  signals/
    recordings.parquet
    channels.parquet
    r1.hea, r1.dat, ...
  ablation/
    lesions.parquet
    lesion_timeseries.parquet
    rf_indices.parquet
    grid.parquet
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
        orientation.parquet
      points/
        mapping_points.parquet
        point_filters.parquet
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

## Study, Recordings, And Time

This part was settled after going through real exports.

- A mapping system records one moment and takes several points from it: the
  electrode pairs of one catheter, or the same beat used in two maps. CARTO then
  exports the same signals once per point. MESH keeps one WFDB record per
  moment, under the vendor's channel names, and each point names its recording.
  `traces.parquet` says which channel was the point's bipole, its unipoles, and
  its reference.
- Systems do not share a clock. Every time in a bundle is `clock_time`, seconds
  since the origin of the clock it was read from, and `clocks.parquet` turns it
  into study time: `study_time = study_origin + rate * clock_time`. Correcting a
  clock changes one row and no data. The row also says how the relation was
  found and how large its error is.
- Study time starts at zero with the first recording imported. What the vendor's
  clock read at that moment is kept in `source_origin` alone, which may be a
  calendar date. It is needed only to add a further export, and can be blanked.
- Ablation belongs to the study, since a lesion is seen by every map made after
  it. Each lesion names its coordinate frame and its clock.
- Chamber and rhythm belong to the map. No export states them, so
  `maps.parquet` also says whether they came from the map's name or the user.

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
- `mapping_points.parquet`: `point_id`, `vendor_point_id`, `recording_id`, names/tags,
  recording coordinates, projected surface coordinates, nearest vertex, point
  status, validity, catheter/electrode metadata, and coordinate frame.
  EnSite also gives the position projected on the shell (`surface_*`), the
  outward normal, `signed_distance` in mm (negative inside, positive outside),
  and its own decisions: `vendor_displayed`, `vendor_used`, `vendor_starred`.
  A CARTO export records no such decision, so its points have none of these
  three. Where a vendor gives no projection, MESH measures it on the triangles;
  `distance_source` is `vendor` or `computed`.
- `point_decisions.parquet` (optional): `point_id` and a person's `decision`,
  `accept` or `reject`. It wins over the vendor's choice and every limit.
- `labels.parquet`, `label_points.parquet` (optional): parts of the heart named
  by a person. `kind` is `spot`, `ring`, or `region`; the points are its
  vertices in order, with their positions.
- `orientation.parquet` (optional): the patient's left, head and front in the
  map's axes, one row each, with `source` `vendor` or `user`. Coordinates stay
  as exported. EnSite states it (`AP_MapViewMatrix`); CARTO does not.
- What a person adds is kept in such small tables, never written into what was
  imported, and survives importing again.
- `point_filters.parquet`: one row per rule that chose the map's points, with
  its value, units, and whether it was active. `stage` is `map` for the
  distances applied to the finished map and `collection` for the criteria
  applied while points were taken.
- `point_annotations.parquet`: point-level WOI, reference annotation, LAT, sample
  indices, and annotation provenance.
- `point_measurements.parquet`: long-form scalar point data with
  `measurement_name`, value, units, source, and derivation status.
- `clocks.parquet`: clock ID, system, `source_origin`, `study_origin`, `rate`,
  method, residual in seconds, and number of matched moments.
- `recordings.parquet`: recording ID, clock ID, `clock_time` of the first
  sample, sample rate, sample count, and path of the WFDB header.
- `channels.parquet`: recording ID, channel name, and signal kind.
- `traces.parquet`: one row per point and role (`MAP BI`, `MAP UNI1`,
  `MAP UNI2`, `REF`), with the channel of the point's recording that played it.
  Bundles without recordings can keep samples in `signals/samples/` instead.
- `surface_fields.parquet`: long-form or partitioned scalar/categorical maps on
  `vertex_id` or `face_id`, including values, units, location, and derivation.
- `lesions.parquet`: lesion/tag IDs, coordinates, timing, summary RF metrics,
  and source module.
- `lesion_timeseries.parquet`: time-indexed power, impedance, temperature,
  force, angle, and RF-index values.

## Exports

Exporters read the bundle only, never a vendor file.

- openCARP (`mesh_export_opencarp()`): surface, fields, points, electrograms,
  and lesion positions. Coordinates become micrometres. It has no place for
  clocks, chamber, or rhythm.
- VTK and OpenEP: not written yet. OpenEP describes one map per dataset, so a
  study becomes one file per map.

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
