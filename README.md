# Building Footprint Matching

A Python implementation of many-to-many building footprint matching between OpenStreetMap (OSM) and Microsoft building footprints.

The project is based on Naumann, Bonerath and Haunert, *Scalable Many-to-Many Building Footprint Matching*, published in *Information Fusion* (2025).

## 1. Overview

The objective is to identify corresponding buildings in two datasets, including many-to-many relationships. For example, one building in one dataset may correspond to several buildings in the other dataset.

The pipeline has four main stages:

1. **Intersection graph:** Identify groups of OSM and Microsoft buildings whose geometries intersect.
2. **Hierarchy construction:** Build a hierarchy of geometries for each dataset within each relevant group.
3. **Candidate generation:** Compare nodes from the two hierarchies and retain sufficiently similar pairs.
4. **Matching:** Select compatible candidate pairs using the tree-constrained matching algorithm.

Connected components of the intersection graph are processed independently. This decomposes the overall problem into smaller matching problems.

## 2. Requirements and installation

### Requirements

- Python 3.14.7 was used for development and testing.
- pip
- The packages listed in `requirements.txt`

### Installation

Run the following commands from the repository root in PowerShell:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -r requirements.txt
```

## 3. Input data and configuration

### Full input datasets

By default, the pipeline expects these prepared GeoJSON files:

```text
data/
|-- berlin_osm_exact.geojson
`-- berlin_microsoft_exact.geojson
```

The full input datasets are not included in the repository. They must be obtained and prepared separately.

Both input files must have a defined coordinate reference system and valid, non-empty geometries. The pipeline validates the input data and reprojects it to the configured metric CRS before performing spatial calculations.

### Sample datasets

Small sample extracts are provided in `building_footprint_sample/`:

```text
building_footprint_sample/
|-- berlin_osm_sample.geojson
|-- berlin_microsoft_sample.geojson
|-- SAMPLE_README.txt
`-- CDLA-Permissive-2.0.txt
```

The samples contain 59 OSM features and 30 Microsoft features. Both use EPSG:4326. They were selected using the same bounding box and feature-intersection rule; original geometries and properties were preserved rather than clipping geometries to the bounding box.

See `building_footprint_sample/SAMPLE_README.txt` for the selection details, data sources, attribution and licence information.

The sample files are not the pipeline's default input files and do not reproduce the full Berlin experiment. To run the pipeline with the samples, place copies in `data/` using the default filenames shown above. Keep the original sample files unchanged.

The OSM-derived data is subject to the Open Database License (ODbL). The Microsoft sample is distributed under the Community Data License Agreement - Permissive, Version 2.0 (CDLA-Permissive-2.0). These dataset licences do not apply to the project's source code.

### Configuration

Default settings are defined in `src/config.py`.

| Setting | Default |
|---|---|
| OSM input | `data/berlin_osm_exact.geojson` |
| Microsoft input | `data/berlin_microsoft_exact.geojson` |
| Metric CRS | `EPSG:25833` |
| Output CRS | `EPSG:4326` |
| Matching threshold (`lambda`) | `0.3` |
| Output directory | `outputs/` |

The matching threshold controls candidate generation: a pair is retained only when its intersection-over-union (IoU) is strictly greater than this value.

## 4. Algorithm workflow

### 4.1 Intersection graph and connected components

The pipeline constructs a bipartite graph:

- Each OSM building is represented by an OSM node.
- Each Microsoft building is represented by a Microsoft node.
- An edge connects two nodes when their building geometries intersect.

The graph is decomposed into connected components. Components containing buildings from both datasets are processed further. Isolated buildings and components without cross-dataset intersections are not matched.

### 4.2 Inclusion graphs and hierarchy construction

For each component containing intersecting buildings from both datasets, the pipeline constructs a directed inclusion graph.

For intersecting geometries A and B, the directed weight from A to B is:

\[
w(A,B)=\frac{\operatorname{Area}(A\cap B)}
{\operatorname{Area}(A)}
\]

The reverse weight is calculated independently using the area of B as the denominator.

Each vertex receives a score equal to the sum of its two largest incoming edge weights. Vertices with fewer than two incoming edges receive a score of zero.

The hierarchy builder repeatedly selects an eligible vertex with at least two predecessors and merges its two highest-weight predecessor geometries. The merged geometry becomes a new parent node. The process is repeated until one root remains for each dataset.

Original building geometries are the leaves of their respective hierarchy trees; merged geometries form internal nodes. Deterministic tie-breaking is used when selecting among candidates with equal scores.

### 4.3 Candidate generation

Candidate matches are generated by comparing nodes from the OSM hierarchy with nodes from the Microsoft hierarchy. Both original leaf nodes and merged internal nodes can be candidates.

Similarity is measured using intersection-over-union:

\[
\operatorname{IoU}(A,B)=
\frac{\operatorname{Area}(A\cap B)}
{\operatorname{Area}(A\cup B)}
\]

For matching threshold `lambda`, a candidate is retained only if:

\[
\operatorname{IoU}(A,B)>\lambda
\]

Its weight is:

\[
w(A,B)=\operatorname{IoU}(A,B)-\lambda
\]

### 4.4 Fractional LP and matching

The candidate matching problem is formulated as a tree-constrained maximum-weight matching problem.

The fractional LP relaxation maximizes the sum of candidate weights. Its variables are bounded between zero and one. For each original building leaf in each hierarchy tree, a path constraint limits the total selected candidate value along the leaf's hierarchy membership path to at most one. These constraints prevent an original building from being represented in more than one selected matching group on the same dataset side.

The LP is solved using SciPy's `linprog` with the `highs-ds` method.

The production pipeline then calls the Canzar threshold-3 local-ratio matching algorithm through `canzar_matching_3_approx()`. The implementation uses the fractional solution and the algorithm's update procedure to select a compatible matching.

The paper states a theoretical 3-approximation guarantee under its assumptions. The pipeline uses the threshold-3 procedure; however, this project has not yet independently established that the implementation satisfies every assumption required for that guarantee. The approximation factor is not a measure of matching accuracy on the Berlin data.

### 4.5 Default algorithm parameters

| Parameter | Value |
|---|---|
| Matching threshold (`lambda`) | `0.3` |
| Canzar local-ratio threshold | `3.0` |
| Theoretical approximation factor | `3.0` (paper's stated guarantee; implementation verification pending) |
| LP solver | SciPy `highs-ds` |
| Metric CRS | `EPSG:25833` |
| Output CRS | `EPSG:4326` |

## 5. Running the pipeline

From the repository root, run:

```powershell
python -m src.pipeline
```

The pipeline:

1. Loads and validates both input datasets.
2. Builds the intersection graph and identifies connected components.
3. Constructs inclusion graphs and hierarchy trees for relevant components.
4. Generates candidate matching edges.
5. Solves the fractional LP and runs the matching algorithm.
6. Exports the matching results, matched building geometries and run summary.

Generated files are written to `outputs/`.

## 6. Output files

### `matches.csv`

Contains one row for each selected matching group.

| Field | Description |
|---|---|
| `match_id` | Identifier of the selected matching group |
| `component_id` | Identifier of the processed intersection component |
| `candidate_edge_id` | Identifier of the selected candidate edge |
| `osm_node` | OSM hierarchy node represented in the match |
| `microsoft_node` | Microsoft hierarchy node represented in the match |
| `osm_building_ids` | JSON-encoded list of original OSM building row indices |
| `microsoft_building_ids` | JSON-encoded list of original Microsoft building row indices |
| `osm_building_count` | Number of original OSM buildings represented |
| `microsoft_building_count` | Number of original Microsoft buildings represented |
| `iou` | Intersection-over-union of the selected hierarchy-node pair |
| `weight` | Candidate weight, calculated as `iou - lambda` |

Building identifiers in these outputs are positional row indices in the loaded GeoDataFrames. They are not necessarily official identifiers from the source datasets.

### `matched_buildings.geojson`

Contains the original geometries of all buildings represented in selected matching groups. It exports individual source building geometries, not the merged hierarchy geometries.

Each feature includes:

- `match_id`
- `component_id`
- `dataset`
- `building_id`
- `counterpart_ids`

The `counterpart_ids` property contains a JSON-encoded list of the original building row indices represented on the opposite dataset side. Geometries are exported in the configured output CRS, `EPSG:4326`.

### `run_summary.json`

Contains:

- Input dataset feature counts
- Intersection graph statistics
- Component and matching statistics
- Per-component hierarchy and candidate statistics
- Algorithm parameters
- Execution timings
- Output file paths

## 7. Berlin experiment

The full prepared Berlin datasets were processed with the default matching threshold of `0.3`.

| Measure | Result |
|---|---:|
| OSM buildings | 1,996 |
| Microsoft buildings | 524 |
| Total input buildings | 2,520 |
| Intersection graph edges | 1,614 |
| Connected components | 910 |
| Components containing both datasets | 397 |
| Components with candidate edges | 375 |
| Components without candidate edges | 22 |
| Candidate matching edges | 1,190 |
| Selected matching groups | 390 |
| Original OSM buildings represented | 1,475 |
| Original Microsoft buildings represented | 407 |
| Original building geometries exported | 1,882 |

A selected matching group can represent multiple original buildings on either side because matching is performed between hierarchy nodes, which may represent merged geometries.

For this Berlin experiment, all 375 components containing candidate edges produced integral LP solutions, and the selected edges coincided with the positive LP support. This is an observation for this dataset and configuration; it is not a general property or guarantee of the LP relaxation.

These results describe the experiment's processing and matching output. They do not establish matching accuracy because no independent ground-truth matching dataset was used.

## 8. Tests

Run the test suite from the repository root:

```powershell
python -m pytest -v
```

The tests cover input validation, coordinate reference systems, graph construction, hierarchy construction, candidate generation, LP constraints and feasibility, matching behavior, and synthetic edge cases.

## 9. Limitations

- The reported experiment uses prepared Berlin datasets. Performance and behavior on other geographic areas and source datasets have not been established by this experiment.
- No independent ground truth is available, so precision, recall and overall matching accuracy cannot be reported.
- The integral LP solutions observed in the Berlin experiment do not imply that the LP relaxation is always integral.
- The sample datasets are small extracts for inspection and experimentation; they are not a substitute for the full input datasets used in the reported experiment.

## 10. Reference

Naumann, A., Bonerath, A., & Haunert, J.-H. (2025). Scalable many-to-many building footprint matching. *Information Fusion, 124*, 103360. https://doi.org/10.1016/j.inffus.2025.103360
