# ADR 001 — Simulation discovery and organization

**Accepted on December 22, 2026**

Related issues include [#184](https://github.com/BranniganLab/density_threshold_affinity/issues/184)
and [#355](https://github.com/BranniganLab/density_threshold_affinity/issues/355).

## Context

The original approach to #184 indexed precomputed count files by leaflet and
file type. As binning and leaflet assignment move into Python, users can
choose multiple analyses for the same coordinates. They need to find and
organize simulations before choosing which lipids, beads, or leaflets to analyze.

## Decision

Discovery produces one record per independently analyzable simulation.
A single record may reference several files.

| Object | Responsibility |
| --- | --- |
| `SimulationRecord` | Describe one simulation, its files, their contents, and named metadata supplied by the user. |
| `ReplicaSet` | Group simulations the user identifies as independent replicas of the same system under the same intended conditions. |
| `SimulationManifest` | Maintain a searchable, persistent inventory of records and preserve their replica relationships. |

A record can stand alone. Filtering a manifest selects records without
declaring them replicas. Users explicitly assign replica membership because
matching metadata alone cannot establish independence or scientific intent.

Conceptually, `Site` and `SymmetricSite` operate on one `SimulationRecord`.
`SiteAcrossReplicas` operates on a `ReplicaSet`. A comparison across
conditions keeps the replica sets separate.

## Scientific example

A study of three ELIC structures with four replicas each has twelve records
and three replica sets in one manifest. The study compares the results for
the three sets. Pooling all twelve simulations as replicas would mix
differences between structures with variation within each structure.

Even after alignment to a common reference, landmarks can shift between
structures. That displacement may be scientifically meaningful. DTA should
expose differences in metadata so users can judge comparability. It should
check technical requirements when an analysis is requested.

## Consequences

- Discovery should report incomplete or unreadable datasets and avoid loading
  coordinate trajectories into memory.
- Named metadata fields let users describe conditions and preparation without
  assigning meanings to numbered string or integer fields.
- Trajectory preparation and coordinate export remain separate from the
  inventory. The data model stays independent of the export format, GUI
  framework, and analysis method.

## Implementation order

1. Implement `SimulationRecord` and `ReplicaSet` with synthetic test data.
2. Implement manifest management, filtering, and persistence.
3. Once the export format stabilizes, implement file discovery, association
   of related files, and automatic metadata extraction.

## Deferred decisions

The export format, handling of segmented trajectories, metadata schema,
serialization format, GUI file picker, and possible `AnalysisConfig` and
`Project` abstractions remain open.
