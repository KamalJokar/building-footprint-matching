from pathlib import Path

PROJECT_ROOT = Path(__file__).resolve().parents[1]
DATA_DIR = PROJECT_ROOT / "data"
OUTPUT_DIR = PROJECT_ROOT / "outputs"

OSM_PATH = DATA_DIR / "berlin_osm_exact.geojson"
MICROSOFT_PATH = DATA_DIR / "berlin_microsoft_exact.geojson"

METRIC_CRS = "EPSG:25833"
OUTPUT_CRS = "EPSG:4326"
BBOX_WGS84 = (13.40, 52.51, 13.43, 52.53)
MATCH_LAMBDA = 0.3