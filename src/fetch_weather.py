"""Hourly weather fetcher for DAC self-depletion sites.

Uses Open-Meteo's historical archive API (ERA5-based reanalysis),
https://open-meteo.com/en/docs/historical-weather-api — no API key needed,
but the free tier is rate-limited per IP, shared across whatever else is
using the egress proxy. Results are cached to parquet so repeated runs, and
runs resumed after hitting the daily quota, do not re-spend request budget.
"""
import time
from pathlib import Path

import pandas as pd
import requests

ARCHIVE_URL = "https://archive-api.open-meteo.com/v1/archive"
DEFAULT_VARIABLES = [
    "temperature_2m",
    "surface_pressure",
    "wind_speed_10m",
    "wind_speed_100m",
    "boundary_layer_height",
]
CACHE_DIR = Path(__file__).resolve().parent.parent / "results" / "weather_cache"


def _cache_path(site, start_date, end_date):
    safe_site = site.replace(" ", "_")
    return CACHE_DIR / f"{safe_site}_{start_date}_{end_date}.parquet"


def fetch_weather(site, latitude, longitude, start_date, end_date, variables=None, use_cache=True, max_retries=3):
    """Fetch hourly weather for one site/date range.

    Returns a DataFrame indexed by UTC timestamp with one column per
    variable. If a cached file exists but is missing a requested variable,
    it is refetched (the cache does not track variables incrementally).
    """
    variables = list(variables or DEFAULT_VARIABLES)
    cache_path = _cache_path(site, start_date, end_date)
    if use_cache and cache_path.exists():
        cached = pd.read_parquet(cache_path)
        if all(v in cached.columns for v in variables):
            return cached[variables]

    params = {
        "latitude": latitude,
        "longitude": longitude,
        "start_date": start_date,
        "end_date": end_date,
        "hourly": ",".join(variables),
        "wind_speed_unit": "ms",
        "timezone": "UTC",
    }

    resp = None
    last_exc = None
    for attempt in range(max_retries):
        resp = requests.get(ARCHIVE_URL, params=params, timeout=60)
        if resp.status_code == 429:
            try:
                reason = resp.json().get("reason", resp.text)
            except ValueError:
                reason = resp.text
            retry_after = resp.headers.get("Retry-After")
            raise RuntimeError(
                f"Open-Meteo rate limit hit fetching {site}: {reason} "
                f"(retry after {retry_after}s)"
            )
        if resp.ok:
            break
        last_exc = RuntimeError(f"Open-Meteo request failed ({resp.status_code}): {resp.text}")
        time.sleep(2 ** attempt)
    else:
        raise last_exc

    payload = resp.json()["hourly"]
    df = pd.DataFrame(payload)
    df["time"] = pd.to_datetime(df["time"], utc=True)
    df = df.set_index("time")

    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    df.to_parquet(cache_path)
    return df[variables]


def fetch_weather_for_sites(sites, start_date, end_date, variables=None, use_cache=True):
    """sites: dict of site_name -> (lat, lon). Returns dict of DataFrames."""
    return {
        name: fetch_weather(name, lat, lon, start_date, end_date, variables=variables, use_cache=use_cache)
        for name, (lat, lon) in sites.items()
    }
