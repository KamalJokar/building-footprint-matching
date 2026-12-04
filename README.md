# Scalable Many-to-Many Building Footprint Matching

Implementation of the research paper: Scalable Many-to-Many Building Footprint Matching

## Study Area
Central Berlin, Germany (Mitte / Alexanderplatz).

## Datasets
- OpenStreetMap (OSM): 1,996 buildings
- Microsoft Global ML Building Footprints: 524 buildings

## Bounding Box (WGS84)
- West: 13.40
- South: 52.51
- East: 13.43
- North: 52.53

Working projected CRS: EPSG:25833.

## Methodology
1. Dataset acquisition and preprocessing
2. Intersection graph and connected components
3. Inclusion graph and hierarchical tree construction
4. Tree-constrained many-to-many matching
5. Evaluation and visualization

## Project Structure
- data/: Local datasets (not tracked by Git)
- notebooks/: Jupyter notebooks
- src/: Python modules
- outputs/: Generated results (not tracked by Git)

## Environment
Install dependencies using: pip install -r requirements.txt

## Project Status
Dataset acquisition and preprocessing completed. Algorithm implementation in progress.
