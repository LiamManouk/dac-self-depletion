"""Hourly modelled surface CO2 (CAMS global forecast) via Open-Meteo's
air-quality API. Same caching and rate-limit behaviour as fetch_weather.
"""
from pathlib import Path

import pandas as pd
import requests

AIR_QUALITY_URL = "https://air-quality-api.open-meteo.com/v1/air-quality"
CACHE_DIR = Path(__file__).resolve().parent.parent / "results" / "co2_cache"


def fetch_co2(name, latitude, longitude, start_date, end_date, use_cache=True):
    """Return an hourly Series of surface CO2 (ppm) indexed by UTC time."""
    cache_path = CACHE_DIR / f"{name.replace(' ', '_')}_{start_date}_{end_date}.parquet"
    if use_cache and cache_path.exists():
        return pd.read_parquet(cache_path)["carbon_dioxide"]

    resp = requests.get(AIR_QUALITY_URL, params={
        "latitude": latitude,
        "longitude": longitude,
        "start_date": start_date,
        "end_date": end_date,
        "hourly": "carbon_dioxide",
        "timezone": "UTC",
    }, timeout=60)
    if resp.status_code == 429:
        raise RuntimeError(f"Open-Meteo rate limit hit fetching CO2 for {name}: {resp.text}")
    resp.raise_for_status()

    hourly = resp.json()["hourly"]
    df = pd.DataFrame({"carbon_dioxide": hourly["carbon_dioxide"]},
                      index=pd.to_datetime(hourly["time"], utc=True))
    df.index.name = "time"
    CACHE_DIR.mkdir(parents=True, exist_ok=True)
    df.to_parquet(cache_path)
    return df["carbon_dioxide"]
