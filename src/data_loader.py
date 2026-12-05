
from pathlib import Path

import geopandas as gpd


def load_buildings(osm_path, microsoft_path):
    """Load OSM and Microsoft building datasets after checking their paths."""

    osm_path = Path(osm_path)
    microsoft_path = Path(microsoft_path)

    for path, name in (
        (osm_path, "OSM"),
        (microsoft_path, "Microsoft"),
    ):
        if not path.is_file():
            raise FileNotFoundError(
                f"{name} input file does not exist or is not a file: {path}"
            )

    osm = gpd.read_file(osm_path)
    microsoft = gpd.read_file(microsoft_path)

    if osm.empty or microsoft.empty:
        raise ValueError(
            "One or both input building datasets are empty."
        )

    return osm, microsoft
