"""Physical estimate of the recirculation factor r (Step 1 swept it 0.25-1).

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

Z_RELEASE = 15.0  # m, assumed exhaust/intake height
SIZE, WIDTH = 500_000, 1_000
FOOTPRINT_KM2_PER_MT = {"compact (0.5 km2/Mt)": 0.5, "spread (1.5 km2/Mt)": 1.5}  # WRI / APS


def sigma_z(cls, x):
    return np.mean([SIGMA_Z[c](x) for c in cls], axis=0)


def effective_depth(cls, depth_m, h):
    """h_eff with 1/h_eff = (1/L) * integral_0^L (x/L) / delta(x) dx."""
    x = np.linspace(1, depth_m, 400)
    delta = np.minimum(Z_RELEASE + 2.15 * sigma_z(cls, x), h)
    return 1.0 / np.trapezoid((x / depth_m) / delta, x / depth_m)


def stability_classes(weather, lon, night_sky):
    lhour = local_hour(weather.index, lon)
    is_day = np.asarray((lhour >= 6) & (lhour < 18))
    bin_idx = np.digitize(weather["wind_speed_10m"].to_numpy(), WIND_BINS[:-1])
    return np.where(is_day, np.array(DAY)[bin_idx], np.array(NIGHT[night_sky])[bin_idx]), is_day


def main():
    weather_by_site = fetch_weather_resilient(SITES, "2023-01-01", "2023-12-31")
    rows = []
    for site, (_, lon) in SITES.items():
        weather = weather_by_site[site]
        h = np.maximum(weather["boundary_layer_height"].to_numpy(), 20.0)
        for footprint, km2_per_mt in FOOTPRINT_KM2_PER_MT.items():
            depth_m = km2_per_mt * (SIZE / 1e6) * 1e6 / WIDTH
            for sky in NIGHT:
                classes, is_day = stability_classes(weather, lon, sky)
                h_eff = np.array([effective_depth(c, depth_m, hh) for c, hh in zip(classes, h)])
                w = weather.copy()
                w["boundary_layer_height"] = h_eff
                summary = annual_summary(run_hourly(w, SIZE, WIDTH, r=1.0))
                r_eff = h_eff / h
                rows.append({
                    "site": site, "footprint": footprint, "plant_depth_m": depth_m, "night_sky": sky,
                    "r_eff_median_day": float(np.median(r_eff[is_day])),
                    "r_eff_median_night": float(np.median(r_eff[~is_day])),
                    "annual_loss": summary["annual_loss"],
                    "frac_hours_loss_gt_5pct": summary["frac_hours_loss_gt_5pct"],
                })
    out = pd.DataFrame(rows)
    out.to_csv(RESULTS_DIR / "r_estimate.csv", index=False)
    pd.set_option("display.width", 200)
    print(out.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
