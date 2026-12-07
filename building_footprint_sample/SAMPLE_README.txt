Berlin building-footprint sample
================================

Contents
--------
- berlin_osm_sample.geojson
- berlin_microsoft_sample.geojson
- CDLA-Permissive-2.0.txt

Study area
----------
Selection bounding box (WGS84 / EPSG:4326):

  west  = 13.4060
  south = 52.5136
  east  = 13.4120
  north = 52.5176

Selection method
----------------
Keep every source feature whose geometry intersects the bounding box.

Original geometries and feature properties are preserved. Geometries are
not clipped. The same bounding box and selection rule are applied
independently to both datasets.

Feature counts
--------------
OpenStreetMap: 59
Microsoft:     30

Coordinate reference system
----------------------------
Both sample datasets use EPSG:4326.

The selected geometries may extend beyond the bounding box because their
original geometries are intentionally preserved.

Data sources and attribution
----------------------------

1. OpenStreetMap

The OSM buildings originate from OpenStreetMap and were retrieved using
OSMnx with the building=True tag for the Berlin study area.

© OpenStreetMap contributors.
OpenStreetMap data is available under the Open Database License (ODbL):
https://www.openstreetmap.org/copyright

2. Microsoft Global Building Footprints

The Microsoft buildings originate from Microsoft's Global ML Building
Footprints dataset.

The Germany partition was identified using QuadKey 120210233 from the
official dataset manifest:

https://minedbuildings.z5.web.core.windows.net/global-buildings/dataset-links.csv

The Microsoft data is distributed under the Community Data License
Agreement - Permissive, Version 2.0 (CDLA-Permissive-2.0).

The accompanying CDLA-Permissive-2.0.txt file contains the licence text.

These files are sample extracts prepared for the Building Footprint
Matching project. They are not the complete source datasets.
