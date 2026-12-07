# Building Footprint Matching

A modular Python implementation of many-to-many building footprint matching between OpenStreetMap (OSM) and Microsoft building footprint datasets.

Based on *Scalable Many-to-Many Building Footprint Matching*, by Naumann, Bonerath and Haunert, published in *Information Fusion* (2025).

## 1. Overview

The implementation has three main stages:

1. **Component decomposition:** Build a bipartite intersection graph and identify independent connected components.
2. **Hierarchy construction:** Build informed binary trees for both datasets in each matched component.
3. **Tree-constrained matching:** Generate candidate matches and apply the Canzar threshold-3 local-ratio algorithm.

Processing components independently reduces the size of the matching problems.

## 2. Installation and input data

### Requirements

- Python 3.14.7 (tested)
- pip

### Installation

Run these commands from the repository root in PowerShell:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install --upgrade pip
pip install -r requirements.txt
```

### Input data

Place the two prepared GeoJSON datasets in the `data/` directory:

```text
data/
├── berlin_osm_exact.geojson
└── berlin_microsoft_exact.geojson
```

These files are not included in the repository. The `data/` directory is excluded from Git, so the datasets must be obtained and prepared separately.

Both datasets must have a defined CRS and valid, non-empty geometries. Zero-area geometries are rejected when the input CRS is projected. The pipeline validates the inputs and reprojects both datasets to the configured projected metric CRS.

### Configuration

Default settings are defined in `src/config.py`:

| Setting | Default |
|---|---|
| OSM input | `data/berlin_osm_exact.geojson` |
| Microsoft input | `data/berlin_microsoft_exact.geojson` |
| Metric CRS | EPSG:25833 |
| Output CRS | EPSG:4326 |
| Matching threshold (λ) | 0.3 |
| Output directory | `outputs/` |

The required Python packages are listed in `requirements.txt`.

## 3. Algorithm workflow

### 3.1 Intersection graph and components

The implementation constructs a bipartite graph:

- Each OSM building is represented by a node.
- Each Microsoft building is represented by a node.
- An edge connects two nodes when their geometries intersect.

Only connected components containing buildings from both datasets are processed. Isolated buildings are retained in graph statistics but are not matched.

### 3.2 Hierarchy construction

For each matched component, a directed inclusion graph is built. Every intersecting cross-dataset pair has edges in both directions.

The directed weight from building A to building B is:

\( w(A,B)=\frac{\operatorname{Area}(A\cap B)}{\operatorname{Area}(A)} \)

The reverse edge is calculated independently using the area of B.

Each vertex score is the sum of its two largest incoming edge weights. Its score is zero if it has fewer than two incoming edges.

The hierarchy builder selects a vertex with at least two predecessors, chooses its two strongest incoming predecessors from the same dataset, and merges their geometries into a new parent. The children are replaced by the parent in the active inclusion graph, and vertex scores are updated.

The process continues until one root remains for each dataset. Original buildings are the leaves; aggregated geometries are internal nodes.

Equal scores are resolved deterministically. This tie-breaking is an implementation choice, not a rule specified by the paper.

### 3.3 Candidate generation and matching

Candidate edges are generated between OSM and Microsoft hierarchy nodes, including leaves and internal nodes.

For two geometries A and B, intersection over union (IoU) is:

\( IoU(A,B)=\frac{\operatorname{Area}(A\cap B)}{\operatorname{Area}(A\cup B)} \)

The candidate weight is:

\( w(u,v)=IoU(u,v)-\lambda \)

Only candidates satisfying \(IoU(u,v)>\lambda\) are retained.

Matching constraints are based on the leaf-to-root paths in both hierarchy trees. They prevent an original building from being represented in more than one selected matching group.

The production matcher uses a fractional linear programming relaxation, conflict sets derived from hierarchy relationships, and the Canzar threshold-3 local-ratio procedure implemented in `canzar_matching_3_approx()`.

The production pipeline does not use the experimental MWIS fallback.

### 3.4 Default parameters

| Parameter | Default |
|---|---:|
| Matching threshold (\(\lambda\)) | 0.3 |
| Canzar local-ratio threshold | 3.0 |
| Theoretical approximation factor | 3.0 |
| LP solver | SciPy HiGHS dual simplex (`highs-ds`) |
| Metric CRS | EPSG:25833 |
| Output CRS | EPSG:4326 |

The approximation factor is a theoretical guarantee of the threshold-3 procedure under its algorithmic assumptions. It is not a measured matching-accuracy score.

## 4. Running the pipeline

From the repository root, run:

```powershell
python -m src.pipeline
```

The pipeline loads and preprocesses the datasets, constructs the intersection graph, processes matched components, builds hierarchies, generates candidates, runs the matcher, and exports the results.

The main output files are written to `outputs/`.

### `matches.csv`

Contains one row per selected matching group. Important fields include:

| Field | Description |
|---|---|
| `match_id` | Unique selected match identifier |
| `component_id` | Processed connected component |
| `candidate_edge_id` | Candidate edge identifier |
| `osm_node`, `microsoft_node` | Matched hierarchy nodes |
| `osm_building_ids`, `microsoft_building_ids` | Original building row indices represented |
| `osm_building_count`, `microsoft_building_count` | Number of original buildings represented on each side |
| `iou` | Intersection over union |
| `weight` | Matching weight |

Building identifiers are positional row indices in the loaded GeoDataFrames. They are not necessarily official identifiers from the source datasets.

### `matched_buildings.geojson`

Contains the original geometries of buildings represented in selected matches. Each feature includes the match and component identifiers, dataset, building row index, and counterpart identifiers.

Original geometries are retained individually rather than replaced by the union geometries of hierarchy nodes. The output uses EPSG:4326.

### `run_summary.json`

Contains input counts, graph and component statistics, matching results, per-component hierarchy statistics, execution times, algorithm parameters, and output paths.

## 5. Berlin dataset experiment

The experiment uses the prepared Berlin datasets with a matching threshold of \(\lambda=0.3\).

| Result | Count |
|---|---:|
| OSM buildings | 1,996 |
| Microsoft buildings | 524 |
| Total buildings | 2,520 |
| Matched connected components | 397 |
| Components with candidate edges | 375 |
| Components without candidate edges | 22 |
| Candidate matching edges | 1,190 |
| Selected matching groups | 390 |
| Original OSM buildings represented | 1,475 |
| Original Microsoft buildings represented | 407 |
| Exported original building geometries | 1,882 |

The 390 selected groups represent 1,475 OSM buildings and 407 Microsoft buildings. A selected hierarchy-node pair can represent multiple original buildings on either side.

All 375 components containing candidate edges produced integral LP solutions in this experiment. The selected edges coincided with the positive support of those LP solutions.

This LP integrality result is specific to the prepared Berlin datasets and configured parameters. It is not a general property of the LP relaxation.

The pipeline checks that original buildings are not represented in multiple selected matches. It does not perform a separate final pairwise conflict-validation check.

To reproduce the experiment, run `python -m src.pipeline` from the repository root.

## 6. Tests and limitations

Run the test suite from the repository root:

```powershell
python -m pytest -v
```

The tests cover:

- Input validation and coordinate reference systems.
- Intersection and inclusion graph construction.
- Hierarchy scoring, merging, and tree validity.
- Candidate generation and IoU thresholds.
- Fractional LP constraints and feasibility.
- Canzar matching and BFS updates.
- Synthetic edge cases, including the Lemma 4 diagnostic.

Latest test result: **39 tests passed.**

### Implementation limitations

- The paper-style reconstruction of the separate 2-approximation MWIS fallback has a reproducible feasibility issue in the Lemma 4 diagnostic. The production pipeline does not use this fallback.
- A separate support-partition fallback is experimental; its general feasibility and approximation guarantees have not been established.
- No independent ground-truth correspondence dataset is currently used. Precision, recall, and matching accuracy against reference correspondences have therefore not been established.
- The integral LP solutions observed in the Berlin experiment are not a general guarantee.
- Input datasets and generated outputs are excluded from Git.
