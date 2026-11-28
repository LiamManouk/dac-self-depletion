"""2023 near-ground CO2 from NOAA CarbonTracker CT2026 (glb3x2, 3-hourly).

Each daily file stores CO2 as one compressed block, so a day is read whole
(~5 s) and only the needed grid cells are kept. Result is cached; the full
year is ~3 GB of transfer.
"""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import fsspec
import h5py
import numpy as np
import pandas as pd

BASE_URL = ("https://gml.noaa.gov/aftp/products/carbontracker/co2/CT2026/"
            "molefractions/co2_total/CT2026.molefrac_glb3x2_{date}.nc")
CACHE_DIR = Path(__file__).resolve().parent.parent / "results" / "co2_cache"


def _read_day(date, points):
    fs = fsspec.filesystem("https", client_kwargs={"trust_env": True})
    url = BASE_URL.format(date=date.strftime("%Y-%m-%d"))
    for attempt in range(4):
        try:
            with fs.open(url, block_size=2**22, cache_type="blockcache") as f, h5py.File(f, "r") as h:
                lat, lon = h["latitude"][:], h["longitude"][:]
                cells = {name: (np.abs(lat - la).argmin(), np.abs(lon - lo).argmin())
                         for name, (la, lo) in points.items()}
                co2 = h["co2"][:, 0, :, :]
                pbl = h["pbl_co2"][:]
                days = h["time"][:]
            break
        except OSError:
            if attempt == 3:
                raise
    times = pd.Timestamp("2000-01-01", tz="UTC") + pd.to_timedelta(days, unit="D")
    rows = {}
    for name, (i, j) in cells.items():
        rows[(name, "surface")] = co2[:, i, j]
        rows[(name, "pbl")] = pbl[:, i, j]
    return pd.DataFrame(rows, index=times)


def fetch_carbontracker_2023(points, workers=6):
    """points: dict name -> (lat, lon). Returns an hourly DataFrame with
    columns (name, 'surface'|'pbl'), linearly interpolated from 3-hourly."""
    cache_path = CACHE_DIR / "carbontracker_2023.parquet"
    if cache_path.exists():
        cached = pd.read_parquet(cache_path)
        if set(points) <= set(cached.columns.get_level_values(0)):
            return cached

    dates = pd.date_range("2022-12-31", "2024-01-01", freq="D")  # pad for interpolation at year edges
    with ThreadPoolExecutor(workers) as pool:
        days = list(pool.map(lambda d: _read_day(d, points), dates))
    raw = pd.concat(days).sort_index()

    hourly_index = pd.date_range("2023-01-01", "2023-12-31 23:00", freq="h", tz="UTC")
    hourly = (raw.reindex(raw.index.union(hourly_index))
                 .interpolate(method="time")
                 .reindex(hourly_index))
    hourly.index.name = "time"

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    hourly.columns = pd.MultiIndex.from_tuples(hourly.columns)
    hourly.to_parquet(cache_path)
    return hourly
