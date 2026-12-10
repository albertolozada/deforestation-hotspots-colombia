"""Why the analysis uses a Lambert Azimuthal Equal Area projection centred on Colombia.

Prints the UTM zones each study region spans and the area and distance scale errors
of three candidate CRS at the corners of the bounding box of each region, from
pyproj's projection factors.

Usage:  python scripts/00_crs_choice.py --raw data/raw
"""

from __future__ import annotations

import argparse
from pathlib import Path

import geopandas as gpd
import numpy as np
from pyproj import CRS, Proj

LAEA_COL = "+proj=laea +lat_0=4 +lon_0=-73.5 +x_0=0 +y_0=0 +datum=WGS84 +units=m +no_defs"
CANDIDATES = {
    "LAEA Colombia (used)": LAEA_COL,
    "WGS 84 / UTM zone 18N (EPSG:32618)": "EPSG:32618",
    "MAGNA-SIRGAS 2018 / Origen-Nacional (EPSG:9377)": "EPSG:9377",
}
REGIONS = {"amazon_arc": ["Meta", "Guaviare", "Caquetá", "Putumayo"], "choco": ["Chocó"]}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw", default="data/raw")
    args = ap.parse_args()
    adm = gpd.read_file(Path(args.raw) / "geoBoundaries-COL-ADM1.geojson").to_crs("EPSG:4326")
    corners = []
    for region, names in REGIONS.items():
        minx, miny, maxx, maxy = adm[adm["shapeName"].isin(names)].total_bounds
        zones = sorted({int((x + 180) // 6) + 1 for x in np.linspace(minx, maxx, 100)})
        hemis = "N and S" if miny < 0 < maxy else ("S" if maxy < 0 else "N")
        print(f"{region}: lon {minx:.2f} to {maxx:.2f}, lat {miny:.2f} to {maxy:.2f}, UTM zones {zones} {hemis}")
        corners += [(minx, miny), (minx, maxy), (maxx, miny), (maxx, maxy)]
    for name, crs in CANDIDATES.items():
        proj = Proj(CRS(crs))
        f = [proj.get_factors(lon, lat) for lon, lat in corners]
        area = [round(100 * (x.areal_scale - 1), 4) + 0.0 for x in f]
        lin = [100 * (s - 1) for x in f for s in (x.meridional_scale, x.parallel_scale)]
        print(f"{name}: area scale error {min(area):+.2f} to {max(area):+.2f} %, "
              f"linear {min(lin):+.2f} to {max(lin):+.2f} %")


if __name__ == "__main__":
    main()
