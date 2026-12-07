# Building Footprint Matching

A Python implementation of many-to-many building footprint matching between OpenStreetMap (OSM) and Microsoft building footprint datasets.

The project is based on *Scalable Many-to-Many Building Footprint Matching* by Naumann, Bonerath and Haunert, published in *Information Fusion* (2025).

## 1. Project overview

The goal is to identify matching buildings between OSM and Microsoft datasets, including cases where one building in one dataset corresponds to several buildings in the other.

The implementation consists of three main stages:

1. **Component decomposition:** Build an intersection graph and identify independent groups of intersecting buildings.
2. **Hierarchy construction:** Build a hierarchy of building geometries for each matched group.
3. **Matching:** Generate candidate matches and select compatible matches using the Canzar threshold-3 local-ratio algorithm.

Processing connected components independently reduces the size of the matching problems.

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

These files are not included in the repository and must be obtained and prepared separately.

Both datasets must have a defined coordinate reference system (CRS) and valid, non-empty geometries. The pipeline validates the input data and reprojects both datasets to the configured metric CRS.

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

### 3.1 Intersection graph and connected components

The implementation constructs a bipartite graph:

- Each OSM building is represented by a node.
- Each Microsoft building is represented by a node.
- An edge connects two nodes when their geometries intersect.

The graph is divided into connected components. Only components containing buildings from both datasets are processed. Isolated buildings are retained in the graph statistics but are not matched.

### 3.2 Hierarchy construction

For each matched component, a directed inclusion graph is built. Every intersecting cross-dataset pair has edges in both directions.

The directed weight from building A to building B is calculated as:

\[
w(A,B)=\frac{\operatorname{Area}(A\cap B)}{\operatorname{Area}(A)}
\]

The reverse edge is calculated independently using the area of B.

Each vertex receives a score based on its two largest incoming edge weights. The hierarchy builder uses these scores to select merge candidates and combines two predecessor geometries into a new parent.

This process creates a hierarchy for each dataset. Original buildings form the leaves, while aggregated geometries form the internal nodes.

Equal scores are resolved deterministically. This tie-breaking is an implementation choice.

### 3.3 Candidate generation and matching

Candidate matches are generated between OSM and Microsoft hierarchy nodes, including leaves and internal nodes.

Similarity is measured using intersection over union (IoU):

\[
IoU(A,B)=\frac{\operatorname{Area}(A\cap B)}
{\operatorname{Area}(A\cup B)}
\]

The candidate weight is:

\[
w(u,v)=IoU(u,v)-\lambda
\]

Only candidates satisfying \(IoU(u,v)>\lambda\) are retained.

Matching constraints are based on the paths from the leaves to the roots of both hierarchy trees. These constraints prevent an original building from being represented in more than one selected matching group.

The production matcher uses a fractional linear programming relaxation, conflict sets derived from the hierarchy relationships, and the Canzar threshold-3 local-ratio procedure.

### 3.4 Default algorithm parameters

| Parameter | Default |
|---|---:|
| Matching threshold (\(\lambda\)) | 0.3 |
| Canzar local-ratio threshold | 3.0 |
| Theoretical approximation factor | 3.0 |
| LP solver | SciPy HiGHS dual simplex (`highs-ds`) |
| Metric CRS | EPSG:25833 |
| Output CRS | EPSG:4326 |

The approximation factor is a theoretical guarantee under the algorithm's assumptions. It is not a measure of matching accuracy.

## 4. Running the pipeline

From the repository root, run:

```powershell
python -m src.pipeline
```

The pipeline:

1. Loads and validates the input datasets.
2. Builds the intersection graph.
3. Identifies connected components.
4. Constructs building hierarchies for matched components.
5. Generates candidate matches.
6. Runs the matching algorithm.
7. Exports the results to the `outputs/` directory.

### Output files

**`matches.csv`**

Contains one row per selected matching group. Important fields include:

| Field | Description |
|---|---|
| `match_id` | Selected match identifier |
| `component_id` | Processed connected component |
| `candidate_edge_id` | Candidate edge identifier |
| `osm_node`, `microsoft_node` | Matched hierarchy nodes |
| `osm_building_ids`, `microsoft_building_ids` | Original building row indices represented |
| `osm_building_count`, `microsoft_building_count` | Number of original buildings represented on each side |
| `iou` | Intersection over union |
| `weight` | Matching weight |

Building identifiers are positional row indices in the loaded GeoDataFrames. They are not necessarily official identifiers from the source datasets.

**`matched_buildings.geojson`**

Contains the original geometries of buildings represented in selected matches. Each feature includes match and component identifiers, dataset name, building row index, and counterpart identifiers.

Original building geometries are retained individually rather than replaced by the union geometries of hierarchy nodes. The output uses EPSG:4326.

**`run_summary.json`**

Contains input counts, graph and component statistics, matching results, per-component hierarchy statistics, execution times, algorithm parameters, and output paths.

## 5. Berlin dataset experiment

The implementation was evaluated using the prepared Berlin datasets with a matching threshold of \(\lambda=0.3\).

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

The 390 selected matching groups represent 1,475 OSM buildings and 407 Microsoft buildings. A selected hierarchy-node pair can represent multiple original buildings on either side.

All 375 components containing candidate edges produced integral LP solutions in this experiment. The selected edges coincided with the positive support of those LP solutions.

This result applies only to the prepared Berlin datasets and the selected experimental parameters. It is not a general guarantee of the LP relaxation.

## 6. Tests and limitations

### Running the tests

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
- Synthetic edge cases.

Latest test result: **39 tests passed.**

### Limitations

- The implementation and evaluation have been carried out using the prepared Berlin datasets only. The pipeline has not yet been tested in other geographical areas.
- No independent ground-truth correspondences were available. Therefore, matching accuracy, precision, and recall could not be evaluated.
- The integral LP solutions observed in the Berlin experiment are specific to this dataset and configuration; they are not a general guarantee.
- Input datasets and generated output files are not included in the repository.