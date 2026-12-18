# Building Footprint Matching

A Python implementation for matching building footprints from OpenStreetMap (OSM) and Microsoft building data using geometric relationships, hierarchical structures, and graph-based optimization.

**Study area:** Berlin Mitte / Alexanderplatz

## About the Project

Different geospatial datasets may represent the same real-world buildings using different geometries. For example, one building in one dataset may correspond to several footprints in another.

This project implements a many-to-many building footprint matching approach based on Naumann, Bonerath and Haunert (2025). It investigates how buildings from OSM and Microsoft data can be matched even when their geometries differ.

## How Does It Work?

The pipeline follows five main steps:

1. **Prepare the data:** Load both datasets, validate their geometries, and transform them into a projected coordinate system for area calculations.
2. **Build an intersection graph:** Represent buildings as nodes and connect OSM and Microsoft buildings whose geometries intersect.
3. **Build hierarchies:** Create separate building hierarchies by merging suitable geometries. Original buildings remain as leaves, while merged geometries become internal nodes.
4. **Generate matching candidates:** Compare hierarchy nodes using Intersection over Union (IoU) and retain pairs that pass a specified threshold.
5. **Select and export matches:** Use fractional linear programming and the implemented Canzar matching procedure to select matching groups.

Connected components are processed independently.

## Mathematical Approach

The implementation uses four main mathematical concepts.

### 1. Intersection over Union (IoU)

IoU measures the geometric overlap between two buildings:

$$
\operatorname{IoU}(A,B)=
\frac{\operatorname{Area}(A\cap B)}
{\operatorname{Area}(A\cup B)}
$$

Its value ranges from 0 (no overlap) to 1 (identical geometries).

### 2. Directed Inclusion Weight

The hierarchy construction uses a directed measure of how much one geometry is covered by another. Let $s(A,B)$ denote this inclusion score:

$
s(A,B)=
\frac{\operatorname{Area}(A\cap B)}
{\operatorname{Area}(A)}
$$

The reverse direction uses the area of $B$ as the denominator. These scores help identify suitable geometries for merging.

### 3. Candidate Matching

A pair of hierarchy nodes becomes a matching candidate when:

$$
\operatorname{IoU}(A,B)>\lambda
$$

Its weight is:

$$
w(A,B)=\operatorname{IoU}(A,B)-\lambda
$$

The default threshold is $\lambda=0.3$.

### 4. Fractional Linear Programming

The optimization model assigns a value $x_e$ to each candidate edge:

$$
\max \sum_{e\in E_C} w_e x_e
$$

Subject to:

$$
\sum_{e\in P(\ell)}x_e\leq 1
\qquad
\forall \ell\in L_{\mathrm{OSM}}\cup L_{\mathrm{Microsoft}}
$$

and:

$$
0\leq x_e\leq 1
$$

Here, $E_C$ is the set of candidate edges, $w_e$ is a candidate weight, and $P(\ell)$ contains candidate edges whose hierarchy endpoint represents the original building $\ell$. The constraints apply to original buildings in both datasets and limit each building's participation in selected matching groups.

The LP is solved using SciPy's `linprog` with the HiGHS dual-simplex method. Its solution is used by the subsequent matching procedure to select discrete matching groups.

The production pipeline uses `canzar_matching_3_approx()`, with a local-ratio threshold of 3.0 and the MWIS fallback disabled. The theoretical approximation guarantee depends on the assumptions of the underlying method and has not been independently verified for every implementation detail in this project.

## Experimental Results

The full Berlin experiment used 1,996 OSM buildings and 524 Microsoft footprints.

| Result | Count |
|---|---:|
| Building nodes | 2,520 |
| Intersection edges | 1,614 |
| Connected components | 910 |
| Components containing both datasets | 397 |
| Components with candidate edges | 375 |
| Components without candidate edges | 22 |
| Candidate matching edges | 1,190 |
| Selected matching groups | 390 |
| Original OSM buildings represented | 1,475 |
| Original Microsoft buildings represented | 407 |
| Original building geometries exported | 1,882 |

The 390 selected groups are not necessarily individual building matches. A group can represent multiple original buildings from either dataset because matching is performed between hierarchy nodes, which may represent merged geometries.

### LP observations

For the Berlin experiment, all 375 components containing candidate edges produced integral LP solutions in the recorded validation. The selected matching edges also coincided with the positive support of the corresponding LP solutions.

These are observations for this dataset and configuration, not general properties or guarantees of the LP relaxation. The exact numerical tolerance and classification procedure used in the separate validation are not documented in the repository.

No independent ground-truth matching dataset was available to measure precision, recall, or matching accuracy.

## Output Files

The pipeline writes its results to `outputs/`:

| File | Description |
|---|---|
| `matches.csv` | Selected matching groups, including candidate weights, IoU, and original building row indices. |
| `matched_buildings.geojson` | Original building geometries represented in the selected groups. |
| `matched_buildings.qml` | QGIS style distinguishing OSM and Microsoft features. |
| `run_summary.json` | Run parameters, statistics, timings, and output paths. |

The GeoJSON contains original geometries, not merged hierarchy geometries. Building IDs in the outputs are positional row indices in the loaded datasets, not official source identifiers.

## Input Data

The complete Berlin datasets are not included in the repository. The pipeline expects:

```text
data/
├── berlin_osm_exact.geojson
└── berlin_microsoft_exact.geojson
```

Small sample datasets are provided in `building_footprint_sample/`:

- `berlin_osm_sample.geojson` — 59 OSM features.
- `berlin_microsoft_sample.geojson` — 30 Microsoft features.

The samples use EPSG:4326 and are intended for inspection and basic testing. They cannot reproduce the full experiment. See `building_footprint_sample/SAMPLE_README.txt` for information about their selection, data sources, attribution, and licences.

To test the pipeline with the samples, copy them into `data/` and use the expected input filenames shown above. Keep the original sample files unchanged.

**Licensing:** OSM-derived data is subject to the OpenStreetMap Open Database Licence (ODbL). The Microsoft sample data is distributed under CDLA-Permissive-2.0. These data licences do not define the licence for the project's source code.

## Installation and Usage

Python 3.14.7 was used for development and testing.

Create and activate a virtual environment:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
```

Install the dependencies:

```powershell
python -m pip install --upgrade pip
pip install -r requirements.txt
```

Place the complete input datasets in the expected `data/` directory, then run:

```powershell
python -m src.pipeline
```

To run the tests:

```powershell
python -m pytest -v
```

## Configuration

Main settings are defined in `src/config.py`:

| Parameter | Value | Purpose |
|---|---|---|
| `METRIC_CRS` | `EPSG:25833` | Coordinate system for geometric calculations. |
| `OUTPUT_CRS` | `EPSG:4326` | Coordinate system for exported geometries. |
| `MATCH_LAMBDA` | `0.3` | Candidate matching threshold. |
| `OUTPUT_DIR` | `outputs` | Output directory. |

## Limitations

- The full input datasets are not included in the repository.
- The sample data cannot reproduce the full experiment.
- Matching accuracy has not been independently evaluated against ground truth.
- The observed LP integrality is specific to the tested dataset and configuration.
- The theoretical approximation guarantee depends on the assumptions of the underlying method and has not been independently established for every implementation detail.

## Reference

Naumann, A., Bonerath, A., & Haunert, J.-H. (2025). *Scalable Many-to-Many Building Footprint Matching*. Information Fusion, 124, 103360.

https://doi.org/10.1016/j.inffus.2025.103360
