"""Physical estimate of the recirculation factor r (Step 1 swept it 0.25-1),
and a comparison of layout fixes.

In the box model, r * h is the depth of air that actually dilutes the plant's
uptake. Here that depth comes from plume dispersion instead: as air crosses a
plant of depth L, depleted air from upstream rows mixes up to
delta(x) = z_release + 2.15 * sigma_z(x), using Briggs rural sigma_z curves
and a Pasquill stability class from wind speed and day/night. Averaging the
depletion over all rows gives an effective mixing depth h_eff, and
r_eff = h_eff / h.

Ignored (all would raise r, i.e. reduce loss): exhaust plume rise, extra
turbulence from the plant's own structures, fresh air entering from the sides.

Run as: python3 src/estimate_r.py
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from run_self_depletion import RESULTS_DIR, SITES, fetch_weather_resilient, local_hour  # noqa: E402
from self_depletion import annual_summary, run_hourly  # noqa: E402

SIGMA_Z = {  # Briggs (1973) open-country sigma_z(x), x in m
    "A": lambda x: 0.20 * x,
    "B": lambda x: 0.12 * x,
    "C": lambda x: 0.08 * x / np.sqrt(1 + 0.0002 * x),
    "D": lambda x: 0.06 * x / np.sqrt(1 + 0.0015 * x),
    "E": lambda x: 0.03 * x / (1 + 0.0003 * x),
    "F": lambda x: 0.016 * x / (1 + 0.0003 * x),
}

# Pasquill classes by 10 m wind (upper bounds, m/s). Day: moderate sunshine.
# Night: clear (<=3/8 cloud) vs overcast (>=4/8); no cloud data, so both are run.
WIND_BINS = [2, 3, 5, 6, np.inf]
DAY = ["AB", "B", "BC", "CD", "D"]
NIGHT = {"clear": ["F", "F", "E", "D", "D"], "overcast": ["E", "E", "D", "D", "D"]}

SIZE = 500_000
FOOTPRINT_KM2_PER_MT = {"compact (0.5 km2/Mt)": 0.5, "spread (1.5 km2/Mt)": 1.5}  # WRI / APS

# Layout fixes, all for 0.5 Mt/yr: (width m, km2 per Mt, release height m).
LEVERS = {
    "baseline: 1 km front, compact, 15 m release": (1_000, 0.5, 15),
    "wide: 3 km front, same area": (3_000, 0.5, 15),
    "spread: 1 km front, 3x the area": (1_000, 1.5, 15),
    "tall release: exhaust at 50 m": (1_000, 0.5, 50),
    "combined: 3 km front, 3x area, 50 m release": (3_000, 1.5, 50),
}

DEPTH_GRID = 400


def sigma_z(cls, x):
    return np.mean([SIGMA_Z[c](x) for c in cls], axis=0)


def effective_depths(classes, h, depth_m, z_release):
    """h_eff per hour with 1/h_eff = (1/L) * integral_0^L (x/L) / delta(x) dx."""
    x = np.linspace(1, depth_m, DEPTH_GRID)
    sz = {c: sigma_z(c, x) for c in set(classes)}
    out = np.empty(len(h))
    for k, (c, hh) in enumerate(zip(classes, h)):
        delta = np.minimum(z_release + 2.15 * sz[c], hh)
        out[k] = 1.0 / np.trapezoid((x / depth_m) / delta, x / depth_m)
    return out


def stability_classes(weather, lon, night_sky):
    lhour = local_hour(weather.index, lon)
    is_day = np.asarray((lhour >= 6) & (lhour < 18))
    bin_idx = np.digitize(weather["wind_speed_10m"].to_numpy(), WIND_BINS[:-1])
    return np.where(is_day, np.array(DAY)[bin_idx], np.array(NIGHT[night_sky])[bin_idx]), is_day


def plume_based_loss(weather, lon, size, width, km2_per_mt, z_release, night_sky):
    h = np.maximum(weather["boundary_layer_height"].to_numpy(), 20.0)
    depth_m = km2_per_mt * (size / 1e6) * 1e6 / width
    classes, is_day = stability_classes(weather, lon, night_sky)
    h_eff = effective_depths(classes, h, depth_m, z_release)
    w = weather.copy()
    w["boundary_layer_height"] = h_eff
    summary = annual_summary(run_hourly(w, size, width, r=1.0))
    r_eff = h_eff / h
    return {
        "plant_depth_m": depth_m,
        "r_eff_median_day": float(np.median(r_eff[is_day])),
        "r_eff_median_night": float(np.median(r_eff[~is_day])),
        **summary,
    }


def estimate_r(weather_by_site):
    rows = []
    for site, (_, lon) in SITES.items():
        for footprint, km2_per_mt in FOOTPRINT_KM2_PER_MT.items():
            for sky in NIGHT:
                rows.append({"site": site, "footprint": footprint, "night_sky": sky,
                             **plume_based_loss(weather_by_site[site], lon, SIZE, 1_000, km2_per_mt, 15, sky)})
    return pd.DataFrame(rows)


def compare_levers(weather_by_site):
    rows = []
    for lever, (width, km2_per_mt, z_release) in LEVERS.items():
        for site, (_, lon) in SITES.items():
            for sky in NIGHT:
                res = plume_based_loss(weather_by_site[site], lon, SIZE, width, km2_per_mt, z_release, sky)
                rows.append({"lever": lever, "site": site, "night_sky": sky,
                             "annual_loss": res["annual_loss"],
                             "frac_hours_loss_gt_5pct": res["frac_hours_loss_gt_5pct"]})
    return pd.DataFrame(rows)


def main():
    weather_by_site = fetch_weather_resilient(SITES, "2023-01-01", "2023-12-31")
    pd.set_option("display.width", 200)

    r_est = estimate_r(weather_by_site)
    r_est.to_csv(RESULTS_DIR / "r_estimate.csv", index=False)
    print(r_est.round(3).to_string(index=False))

    levers = compare_levers(weather_by_site)
    levers.to_csv(RESULTS_DIR / "design_levers.csv", index=False)
    table = levers.pivot_table(index="lever", columns="site", values="annual_loss", aggfunc="mean")
    table = table.reindex(list(LEVERS))
    table["mean"] = table.mean(axis=1)
    print("\nAnnual loss, 0.5 Mt/yr, mean of clear/overcast nights:")
    print((table * 100).round(1).to_string())


if __name__ == "__main__":
    main()
