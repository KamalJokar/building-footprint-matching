# Building Footprint Matching

A modular Python implementation of scalable many-to-many building footprint matching between OpenStreetMap (OSM) and Microsoft building footprint datasets.

The project implements a three-phase workflow:

1. **Intersection graph construction** — identify spatially connected groups of buildings from both datasets.
2. **Hierarchical tree construction** — construct a hierarchy for each dataset using an informed merging procedure.
3. **Tree-constrained matching** — generate candidate matches and apply the Canzar local-ratio algorithm using a fractional linear programming relaxation.

The implementation is based on the research paper:

*Scalable Many-to-Many Building Footprint Matching*

Naumann, Bonerath and Haunert, *Information Fusion*, 2025.

---

## 1. Project structure

```text
building-footprint-matching/
│
├── data/
│   ├── berlin_osm_exact.geojson
│   ├── berlin_microsoft_exact.geojson
│   ├── berlin_microsoft_tile.csv.gz
│   └── germany_microsoft_raw.csv.gz
│
├── notebooks/
│   ├── 01_download_datasets.ipynb
│   └── Phases.ipynb
│
├── outputs/
│   ├── matches.csv
│   ├── matched_buildings.geojson
│   └── run_summary.json
│
├── src/
│   ├── __init__.py
│   ├── config.py
│   ├── data_loader.py
│   ├── preprocessing.py
│   ├── intersection_graph.py
│   ├── inclusion_graph.py
│   ├── hierarchy_builder.py
│   ├── candidate_graph.py
│   ├── tree_constraints.py
│   ├── fractional_lp.py
│   ├── conflict_graph.py
│   ├── canzar.py
│   ├── tree_matching.py
│   ├── evaluation.py
│   └── pipeline.py
│
├── tests/
│   ├── test_core.py
│   └── test_canzar_mwis_counterexample.py
│
├── requirements.txt
├── README.md
└── .gitignore
```

**Note:** The `data/` and `outputs/` directories are excluded from Git. Input datasets must be prepared locally before running the pipeline. Output files are generated automatically.

---

## 2. Installation and requirements

The project uses Python and the following main libraries:

- GeoPandas
- Shapely
- NetworkX
- NumPy
- SciPy
- Pandas
- Pyogrio

Additional dependencies used for data preparation and notebooks are listed in `requirements.txt`.

Install the dependencies from the repository root:

```powershell
pip install -r requirements.txt
```

The prepared input datasets are expected at:

```text
data/berlin_osm_exact.geojson
data/berlin_microsoft_exact.geojson
```

The default input paths, coordinate reference systems, bounding box, and matching threshold are defined in `src/config.py`.

---

## 3. Algorithm workflow

### Phase 0 — Intersection graph construction

The input building geometries are loaded and reprojected into a common metric coordinate reference system.

The intersection graph is a bipartite graph:

- OSM buildings form one node set.
- Microsoft buildings form the other node set.
- An edge connects two buildings when their geometries intersect.

Connected components identify groups of spatially related buildings.

Only components containing buildings from both datasets are processed for matching. Buildings that do not intersect any building from the other dataset remain isolated and are not included in the matching procedure.

### Phase 1 — Hierarchical tree construction

For each matched component, a directed inclusion graph is constructed.

Directed edge weights represent the proportion of the source building's area covered by the intersecting building from the other dataset:

\[
w(A,B)=\frac{\operatorname{Area}(A\cap B)}
{\operatorname{Area}(A)}
\]

The reverse direction is calculated independently using the target building's area.

Vertex scores are calculated from the two largest incoming edge weights. If fewer than two incoming edges exist, the score is zero.

The hierarchy builder repeatedly selects a vertex based on its score and identifies its two strongest incoming predecessors. These predecessors must belong to the same dataset.

The two predecessors are merged into a new parent node whose geometry is the union of the child geometries. The children are replaced by the parent in the active inclusion graph, and the vertex scores are updated.

The process continues until one root remains for each dataset.

The result is two hierarchy trees representing the original building footprints at different levels of aggregation.

**Tie-breaking:** The implementation uses deterministic tie-breaking when vertex scores are equal. This is an engineering choice and is not presented as an additional rule specified by the research paper.

### Phase 2 — Tree-constrained matching

Candidate matching edges are generated between every OSM hierarchy node and every Microsoft hierarchy node. This includes both original building nodes (leaves) and aggregated internal nodes.

For two geometries \(A\) and \(B\), intersection over union (IoU) is:

\[
IoU(A,B)=
\frac{\operatorname{Area}(A\cap B)}
{\operatorname{Area}(A\cup B)}
\]

The matching weight is:

\[
w(u,v)=IoU(u,v)-\lambda
\]

Only candidates satisfying the strict condition

\[
IoU(u,v)>\lambda
\]

are retained.

The matching problem is constrained by the hierarchy trees. For each original building, the implementation considers its leaf-to-root path. At most one selected candidate edge may use a hierarchy node on that path, ensuring that an original building is not represented in multiple selected matches.

The implementation uses:

1. A fractional linear programming relaxation with one constraint for each original building's path in each hierarchy.
2. Conflict sets derived from hierarchy relationships and candidate edges.
3. The recursive Canzar local-ratio procedure, which uses these conflict sets to construct an approximate tree-constrained matching.

The default parameters are:

| Parameter | Default |
|---|---:|
| Matching threshold \(\lambda\) | 0.3 |
| Canzar local-ratio threshold | 2.0 |
| Theoretical approximation factor (paper) | 2.0 |
| LP solver | SciPy HiGHS dual simplex (`highs-ds`) |
| Metric CRS | EPSG:25833 |
| Output CRS | EPSG:4326 |

---

## 4. Run the complete pipeline

From the repository root, execute:

```powershell
python -m src.pipeline
```

The pipeline performs the following operations:

1. Loads and preprocesses both datasets.
2. Constructs the intersection graph.
3. Identifies matched connected components.
4. Builds inclusion graphs and hierarchy trees.
5. Generates candidate matching edges.
6. Solves the fractional LP relaxation and runs Canzar matching.
7. Checks that original buildings are not represented in multiple selected matches.
8. Exports the matching results and run statistics.

A successful execution displays a summary similar to:

```text
BUILDING FOOTPRINT MATCHING COMPLETED
-------------------------------------
OSM buildings: 1996
Microsoft buildings: 524
Matched components: 397
Candidate edges: 1190
Selected matches: 390
```

The exact results depend on the input datasets and configured parameters.

---

## 5. Output files

The pipeline creates three output files in the `outputs/` directory.

### `matches.csv`

Contains one row per selected matching group.

Important fields include:

| Field | Description |
|---|---|
| `match_id` | Unique identifier for the selected match |
| `component_id` | Connected component processed |
| `candidate_edge_id` | Candidate edge identifier |
| `osm_node` | Matched OSM hierarchy node |
| `microsoft_node` | Matched Microsoft hierarchy node |
| `osm_building_ids` | Original OSM building row indices |
| `microsoft_building_ids` | Original Microsoft building row indices |
| `osm_building_count` | Number of original OSM buildings represented |
| `microsoft_building_count` | Number of original Microsoft buildings represented |
| `iou` | Intersection over union |
| `weight` | Matching weight |

The building identifiers in this output refer to positional row indices in the loaded GeoDataFrames. They should not be interpreted as official source-dataset identifiers unless explicitly mapped to such attributes.

### `matched_buildings.geojson`

Contains the original geometries of buildings represented in selected matches.

Each feature includes:

- `match_id`
- `component_id`
- `dataset`
- `building_id`
- `counterpart_ids`

The output uses EPSG:4326.

Original building geometries are retained individually rather than replaced by the union geometry of their hierarchy nodes. This allows the selected many-to-many relationships to be inspected spatially.

### `run_summary.json`

Contains:

- Input dataset counts.
- Intersection graph statistics.
- Matched component counts.
- Candidate and selected match counts.
- Number of represented original buildings.
- Per-component hierarchy statistics.
- Stage execution times.
- Output file paths and algorithm parameters.

---

## 6. Run tests

Execute the complete test suite from the repository root:

```powershell
python -m pytest -v
```

The tests cover:

1. Vertex scoring.
2. Hierarchy merging.
3. Agreement with the first eight notebook merges.
4. Fractional LP solution.
5. Conflict-set symmetry.
6. Canzar matching on a synthetic fractional example.
7. The public tree-constrained matching interface.
8. Handling of empty candidate sets.
9. Directed inclusion weights using source geometry area.
10. Candidate threshold validation.
11. Completed hierarchy tree validity.
12. A dedicated synthetic diagnostic reproducing the paper's Lemma 4 construction and examining MWIS reconstruction feasibility.

The hierarchy validation test builds the hierarchies for the largest matched component in the Berlin dataset and checks that the completed OSM and Microsoft hierarchies have:

- Exactly one root each.
- Exactly one parent for every non-root node.
- Connected and acyclic graph structures.
- The expected tree relationship between nodes and edges.

The synthetic fractional example is important because the current Berlin experiment produces integral LP solutions and therefore does not exercise the fractional branch of the Canzar procedure.

The current test suite contains 22 tests.

The dedicated Lemma 4 test is a diagnostic, not a correctness test. It reproduces the paper's construction, reaches the MWIS base case, and detects selected edges that conflict across the two trees. It currently passes because it confirms that this discrepancy is reproduced; it does not validate the feasibility of the MWIS reconstruction.

---

## 7. Berlin dataset experiment

The current experiment uses the prepared Berlin building datasets.

| Dataset | Number of buildings |
|---|---:|
| OSM | 1,996 |
| Microsoft | 524 |
| **Total** | **2,520** |

The experiment uses the configured matching threshold:

\[
\lambda=0.3
\]

### Experiment results

| Result | Count |
|---|---:|
| Matched connected components | 397 |
| Components with candidate edges | 375 |
| Components without candidate edges | 22 |
| Candidate matching edges | 1,190 |
| Selected matching groups | 390 |
| Original OSM buildings represented | 1,475 |
| Original Microsoft buildings represented | 407 |
| Exported original building geometries | 1,882 |

The 390 selected matching groups represent 1,475 original OSM buildings and 407 original Microsoft buildings.

The matching is many-to-many: a selected hierarchy-node pair can represent multiple original buildings on either side.

The pipeline checks that:

- No original OSM building is represented in multiple selected matches.
- No original Microsoft building is represented in multiple selected matches.
- Selected candidate edge identifiers are unique.

The Canzar procedure uses conflict sets during matching; the pipeline does not perform a separate final pairwise conflict-validation check.

The current results are specific to the prepared Berlin datasets and the configured algorithm parameters.

To reproduce the experiment, run:

```powershell
python -m src.pipeline
```

---

## 8. Implementation notes and limitations

- The hierarchy construction uses deterministic tie-breaking when vertex scores are equal. This is an implementation choice rather than a rule explicitly attributed to the research paper.
- The matching algorithm uses a fractional LP relaxation and an approximate local-ratio procedure. It does not claim to solve every instance as an exact integer optimization problem.
- Numerical tolerance is used when interpreting LP values because numerical solvers return floating-point results.
- All 375 Berlin components with candidate edges produced integral LP solutions. For this dataset, the selected matching weight equalled the LP objective in every component. This is an empirical observation about this experiment, not a proof that the LP is always integral or that the implementation satisfies the approximation guarantee on every instance.

- A separate synthetic diagnostic based on Lemma 4 of the paper reaches the MWIS base case and finds conflicts among the reconstructed selected edges in the opposite tree. This exposes an unresolved feasibility discrepancy between the single-tree MWIS reconstruction and the two-tree matching constraints. The MWIS branch should therefore be treated as unverified on this construction.
- The current experiment and reported counts are specific to the prepared Berlin datasets and configured parameters.
- Building identifiers in the matching CSV refer to positional row indices unless explicitly mapped to source attributes.
- Generated outputs and local datasets are excluded from Git.

---

## 9. Repository validation

The implementation has been checked using:

```powershell
python -m compileall src tests
python -m pytest -v
python -m src.pipeline
```

The latest verified results are:

- Python compilation completed successfully.
- All 22 tests passed, including the diagnostic test that reproduces the MWIS feasibility discrepancy.
- The complete Berlin pipeline executed successfully.
- All three expected output files were generated.

---

## 10. Reference

Naumann, Bonerath and Haunert (2025).

*Scalable Many-to-Many Building Footprint Matching.*

Published in *Information Fusion*.

The implementation is intended as a modular research and educational implementation of the paper's building footprint matching workflow.
