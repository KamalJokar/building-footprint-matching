import geopandas as gpd
from pyproj import CRS
from pyproj.exceptions import CRSError


def validate_buildings(gdf, name="dataset"):
    if gdf.crs is None:
        raise ValueError(f"{name} has no CRS.")

    if gdf.geometry.isna().any():
        raise ValueError(f"{name} contains missing geometries.")

    if gdf.geometry.is_empty.any():
        raise ValueError(f"{name} contains empty geometries.")

    invalid = int((~gdf.geometry.is_valid).sum())
    if invalid:
        raise ValueError(f"{name} contains {invalid} invalid geometries.")

    if gdf.crs.is_projected and (gdf.geometry.area <= 0).any():
        raise ValueError(f"{name} contains zero-area geometries.")


def prepare_buildings(gdf, target_crs, name="dataset"):
    validate_buildings(gdf, name)

    try:
        target = CRS.from_user_input(target_crs)
    except (CRSError, ValueError, TypeError) as exc:
        raise ValueError(f"Invalid target CRS: {target_crs}") from exc

    if not target.is_projected:
        raise ValueError(
            f"Target CRS must be projected for metric area calculations: {target_crs}"
        )

    result = gdf.to_crs(target).copy()

    validate_buildings(result, f"{name} projected")

    return result


def prepare_pair(osm, microsoft, target_crs):
    return (
        prepare_buildings(osm, target_crs, "OSM"),
        prepare_buildings(microsoft, target_crs, "Microsoft"),
    )
