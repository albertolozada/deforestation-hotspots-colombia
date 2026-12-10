"""Year-by-year timelapse of tree cover loss, 2001-2025, for both study regions.

Two steps, so the animation never reloads the 30 m tiles:

  cache  Read the Hansen tiles once, in strips, and store per 15 x 15 pixel cell
         (0.00375 degrees, about 417 m) the number of forest pixels in 2000
         (tree cover >= 30 %) and of those, the pixels lost in each year.
         The result is a small compressed file per region in data/interim.
         The step is resumable: it stops after --budget seconds and continues
         where it left off on the next run.
  gif    Draw one frame per year from the cached counts. The background is the
         Landsat-derived tree cover of 2000 (Hansen), not a generic basemap:
         standing forest in green, land that was not forest in 2000 in sand and
         earlier loss in orange, each cell mixed in proportion to its pixels.
         The loss of the year is highlighted in yellow: a cell turns fully yellow
         when 20 or more of its pixels (about 1.8 ha) were lost that year.

Usage:
  python scripts/07_timelapse.py cache --region amazon_arc   # repeat until done, then --region choco
  python scripts/07_timelapse.py gif
"""

from __future__ import annotations

import argparse
import json
import math
import time
from pathlib import Path

import geopandas as gpd
import numpy as np
import rasterio
from PIL import Image, ImageDraw, ImageFont
from matplotlib import font_manager
from pyproj import Geod
from rasterio.features import geometry_mask
from rasterio.transform import from_origin
from rasterio.windows import Window

RES = 0.00025                 # Hansen pixel (degrees)
F = 15                        # cell = 15 x 15 Hansen pixels
CRES = RES * F
YEARS = 25                    # loss years 1..25 = 2001..2025
TILES = ["10N_080W", "00N_080W", "10N_070W"]
REGIONS = {
    "amazon_arc": ["Meta", "Guaviare", "Caquetá", "Putumayo"],
    "choco": ["Chocó"],
}
STRIP_CELLS = 20              # cell rows per strip (300 Hansen rows)
NOW_FULL = 20                 # pixels lost in the year (about 1.8 ha) that make a cell fully yellow


def region_grid(raw: Path, region: str):
    """Cell grid snapped to the Hansen pixel grid anchored at (-80, 10)."""
    adm = gpd.read_file(raw / "geoBoundaries-COL-ADM1.geojson").to_crs("EPSG:4326")
    sel = adm[adm["shapeName"].isin(REGIONS[region])]
    minx, miny, maxx, maxy = sel.total_bounds
    x0 = -80 + math.floor((minx - 0.02 + 80) / CRES) * CRES
    y0 = 10 - math.floor((10 - (maxy + 0.02)) / CRES) * CRES
    nx = math.ceil((maxx + 0.02 - x0) / CRES)
    ny = math.ceil((y0 - (miny - 0.02)) / CRES)
    transform = from_origin(x0, y0, CRES, CRES)
    inside = ~geometry_mask(sel.geometry, out_shape=(ny, nx), transform=transform, all_touched=False)
    return transform, ny, nx, inside, sel


def cache(args) -> None:
    raw, interim = Path(args.raw), Path(args.interim)
    interim.mkdir(parents=True, exist_ok=True)
    transform, ny, nx, inside, _ = region_grid(raw, args.region)
    part = interim / f"timelapse_{args.region}.partial.npz"
    final = interim / f"timelapse_{args.region}.npz"
    if final.exists() and not args.force:
        print(f"{final} already exists (use --force to rebuild it)")
        return
    if part.exists():
        d = np.load(part)
        forest, loss, done = d["forest"], d["loss"], int(d["done"])
    else:
        forest = np.zeros((ny, nx), np.uint8)
        loss = np.zeros((YEARS, ny, nx), np.uint8)
        done = 0
    srcs = {}
    for t in TILES:
        tc = raw / f"Hansen_GFC-2025-v1.13_treecover2000_{t}.tif"
        ly = raw / f"Hansen_GFC-2025-v1.13_lossyear_{t}.tif"
        if tc.exists() and ly.exists():
            srcs[t] = (rasterio.open(tc), rasterio.open(ly))
    x0, y0 = transform.c, transform.f
    t_start = time.time()
    while done < ny and time.time() - t_start < args.budget:
        r1 = min(done + STRIP_CELLS, ny)
        rows, cols = (r1 - done) * F, nx * F
        tc_buf = np.zeros((rows, cols), np.uint8)
        ly_buf = np.zeros((rows, cols), np.uint8)
        top = y0 - done * CRES
        for tc_src, ly_src in srcs.values():
            # global pixel offsets of this tile relative to the strip
            col_off = round((tc_src.transform.c - x0) / RES)
            row_off = round((top - tc_src.transform.f) / RES)
            c_a, c_b = max(0, col_off), min(cols, col_off + tc_src.width)
            r_a, r_b = max(0, row_off), min(rows, row_off + tc_src.height)
            if c_a >= c_b or r_a >= r_b:
                continue
            win = Window(c_a - col_off, r_a - row_off, c_b - c_a, r_b - r_a)
            tc_buf[r_a:r_b, c_a:c_b] = tc_src.read(1, window=win)
            ly_buf[r_a:r_b, c_a:c_b] = ly_src.read(1, window=win)
        is_forest = tc_buf >= 30
        cells = (np.arange(rows)[:, None] // F) * nx + (np.arange(cols)[None, :] // F)
        ncell = (r1 - done) * nx
        forest[done:r1] = np.bincount(cells[is_forest], minlength=ncell).reshape(r1 - done, nx)
        lost = is_forest & (ly_buf > 0)
        idx = (ly_buf[lost].astype(np.int64) - 1) * ncell + cells[lost]
        loss[:, done:r1] = np.bincount(idx, minlength=YEARS * ncell).reshape(YEARS, r1 - done, nx)
        done = r1
    for a, b in srcs.values():
        a.close(); b.close()
    if done < ny:
        np.savez_compressed(part, forest=forest, loss=loss, done=done)
        print(f"{args.region}: {done}/{ny} cell rows, run again to continue")
        return
    geod = Geod(ellps="WGS84")
    lat = y0 - (np.arange(ny) + 0.5) * CRES
    px_ha = np.array([abs(geod.polygon_area_perimeter([0, RES, RES, 0], [l, l, l - RES, l - RES])[0]) / 1e4
                      for l in lat])
    np.savez_compressed(final, forest=forest, loss=loss, inside=inside, px_ha=px_ha,
                        transform=np.array(transform)[:6])
    if part.exists():
        part.unlink()
    print(f"{final} written ({final.stat().st_size / 1e6:.1f} MB)")


def totals(d) -> tuple[np.ndarray, float]:
    """Loss per year (ha) and forest 2000 (ha) inside the region."""
    w = d["px_ha"][:, None] * d["inside"]
    return np.array([(d["loss"][y] * w).sum() for y in range(YEARS)]), float((d["forest"] * w).sum())


def frame_rgb(d, year: int) -> np.ndarray:
    """Cell colours for a year (1 = 2001): mix of four classes by pixel counts."""
    n = F * F
    forest = d["forest"].astype(np.float32)
    lost_before = d["loss"][: year - 1].sum(0).astype(np.float32)
    lost_now = d["loss"][year - 1].astype(np.float32)
    standing = forest - lost_before - lost_now
    other = n - forest
    cols = {
        "standing": np.array([47, 107, 79]), "other": np.array([222, 210, 180]),
        "before": np.array([232, 115, 37]), "now": np.array([255, 214, 10]),
    }
    rgb = (standing[..., None] * cols["standing"] + other[..., None] * cols["other"]
           + lost_before[..., None] * cols["before"] + lost_now[..., None] * cols["now"]) / n
    # the loss of one year is a small share of a cell: highlight it, fully yellow from NOW_FULL pixels
    alpha = np.clip(lost_now / NOW_FULL, 0, 1)[..., None]
    rgb = rgb * (1 - alpha) + cols["now"] * alpha
    rgb[~d["inside"]] = (255, 255, 255)
    return rgb.clip(0, 255).astype(np.uint8)


def gif(args) -> None:
    interim, out = Path(args.interim), Path(args.out)
    data = {r: np.load(interim / f"timelapse_{r}.npz") for r in ("amazon_arc", "choco")}
    stats = {r: totals(d) for r, d in data.items()}
    W, H, TOP, BOTTOM = 960, 740, 132, 74
    scale = min((W - 60) / (data["amazon_arc"]["forest"].shape[1] + data["choco"]["forest"].shape[1]),
                (H - TOP - BOTTOM) / max(d["forest"].shape[0] for d in data.values()))
    sans = font_manager.findfont("DejaVu Sans")
    bold = font_manager.findfont("DejaVu Sans:bold")
    f = lambda path, s: ImageFont.truetype(path, s)  # noqa: E731
    text, muted = (25, 25, 25), (102, 102, 102)
    frames = []
    for year in range(1, YEARS + 1):
        im = Image.new("RGB", (W, H), (255, 255, 255))
        dr = ImageDraw.Draw(im)
        dr.text((24, 18), "Tree cover loss, year by year", font=f(bold, 22), fill=text)
        dr.text((W - 24, 12), str(2000 + year), font=f(bold, 44), fill=text, anchor="ra")
        x = 30
        for i, (r, label) in enumerate([("choco", "Chocó"), ("amazon_arc", "Amazon deforestation arc")]):
            d = data[r]
            rgb = frame_rgb(d, year)
            h, w = rgb.shape[:2]
            panel = Image.fromarray(rgb).resize((max(1, round(w * scale)), max(1, round(h * scale))), Image.LANCZOS)
            im.paste(panel, (x, TOP))
            per_year, forest_ha = stats[r]
            cum = per_year[:year].sum()
            dr.text((x, TOP - 62), label, font=f(bold, 15), fill=text)
            dr.text((x, TOP - 40), f"{round(cum, -3):,.0f} ha lost since 2001", font=f(sans, 13), fill=text)
            dr.text((x, TOP - 22), f"{100 * cum / forest_ha:.1f} % of the 2000 forest", font=f(sans, 13), fill=muted)
            x += panel.width + 30
        ly = H - BOTTOM + 14
        lx = 30
        for colour, name in [((47, 107, 79), "forest in 2000, still standing"), ((232, 115, 37), "lost in earlier years"),
                             ((255, 214, 10), "lost this year"), ((222, 210, 180), "not forest in 2000")]:
            dr.rectangle([lx, ly, lx + 16, ly + 12], fill=colour)
            dr.text((lx + 22, ly - 1), name, font=f(sans, 13), fill=text)
            lx += 34 + dr.textlength(name, font=f(sans, 13))
        dr.text((30, H - 26), "Hansen GFC v1.13: tree cover 2000 >= 30 % and loss year, 30 m pixels mixed into 417 m cells. "
                "Yellow: 1.8 ha or more lost in the year. Same scale for both panels.", font=f(sans, 11), fill=muted)
        frames.append(im)
    durations = [450] * (YEARS - 1) + [3500]
    # one palette for every frame, so a colour means the same thing all through the animation
    sample = Image.new("RGB", (W, H * 3))
    for i, fr in enumerate((frames[0], frames[YEARS // 2], frames[-1])):
        sample.paste(fr, (0, H * i))
    palette = sample.quantize(colors=255, method=Image.Quantize.MEDIANCUT)
    pal = [fr.quantize(palette=palette, dither=Image.Dither.NONE) for fr in frames]
    out.mkdir(parents=True, exist_ok=True)
    path = out / "timelapse_2001_2025.gif"
    pal[0].save(path, save_all=True, append_images=pal[1:], duration=durations, loop=0, optimize=True)
    for r, (per_year, forest_ha) in stats.items():
        print(f"{r}: forest 2000 {forest_ha:,.0f} ha; loss 2001-2008 {per_year[:8].sum():,.0f}, "
              f"2009-2016 {per_year[8:16].sum():,.0f}, 2017-2025 {per_year[16:].sum():,.0f} ha")
    print(f"{path} ({path.stat().st_size / 1e6:.2f} MB, {len(frames)} frames)")


def main() -> None:
    p = argparse.ArgumentParser()
    sub = p.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("cache")
    c.add_argument("--region", required=True, choices=sorted(REGIONS))
    c.add_argument("--raw", default="data/raw")
    c.add_argument("--interim", default="data/interim")
    c.add_argument("--budget", type=float, default=150)
    c.add_argument("--force", action="store_true", help="rebuild the cache even if it exists")
    g = sub.add_parser("gif")
    g.add_argument("--interim", default="data/interim")
    g.add_argument("--out", default="outputs/maps")
    args = p.parse_args()
    cache(args) if args.cmd == "cache" else gif(args)


if __name__ == "__main__":
    main()
