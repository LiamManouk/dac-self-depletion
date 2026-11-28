# Hypothesis: Can a DAC plant run out of air?

Self-depletion of large direct air capture (DAC) plants in stable boundary
layers — can a plant draw down CO2 in its own intake air faster than
advection/mixing resupplies it?

Fixed before data was collected.

## H1

A 0.5 Mt/yr plant with a 1 km crosswind front and recirculation fraction
r = 0.5 causes an annual capture loss >= 5% at >= 1 hub site.

Refuted if annual capture loss < 1% at all sites even with r = 1.

## H2

A critical plant size exists where self-depletion equals the natural
near-ground excess (from `table_2023.parquet`).

## H2 test definition (fixed before looking at excess data)

- **Natural excess** `e(t)`: hourly near-ground CO2 minus the 420 ppm
  reference, per site, 2023. Can be negative (daytime photosynthesis).
- **Net capture ratio** for a plant of size S: `R(S) = sum F_actual / sum F0`,
  with `F_actual` from the box model using `C_bg = 420` plus the hourly `e(t)`.
  `R > 1`: natural excess outweighs self-depletion. `R < 1`: self-depletion wins.
- **Critical size S\***: the S where `R(S) = 1`, searched over 1 kt–10 Mt,
  at the H1 configuration (W = 1 km, r = 0.5). Also reported for all
  W x r grid combinations as sensitivity.
- **H2 holds at a site** if S\* exists in that range. **H2 fails at a site**
  if the annual-mean excess is <= 0 (nothing to cancel) or S\* lies outside
  the range.
- **Caveat stated in advance:** if mean excess > 0, R falls steadily as S grows,
  so S\* exists almost automatically. The informative result is *where* S\*
  falls relative to real plant sizes (1 kt pilots to 0.5–1 Mt hubs).
- **Also reported:** correlation between hourly excess and hourly
  depletion. Both should peak in calm night hours, which would mean the
  plant loses most where nature gives most.

### Deviations from the plan (decided before computing S\*)

1. **Data source.** `table_2023.parquet` was not reachable (it is on the
   user's computer). Substitute: hourly modelled surface CO2 from the CAMS
   global forecast, via Open-Meteo's air-quality API. This is model output
   on a ~40 km grid at 1 ppm resolution, not measurements.
2. **Year 2025 instead of 2023.** CAMS CO2 on that API starts in Oct 2024,
   so 2025 is the only full year. Weather is refetched for 2025 so the
   hourly excess and hourly ventilation match up.
3. **Excess baseline.** CAMS surface CO2 at the sites runs ~15–25 ppm above
   the 2025 global mean (only checked at Stratos, absolute values only), so
   a fixed 420 ppm reference would mostly measure model offset and the
   global rise since 420 ppm. Instead:
   `e(t) = CAMS(site, t) - CAMS(remote ocean point at the same latitude, t)`.
   This cancels the model-wide bias and the north-south CO2 gradient but keeps
   regional enhancement. Reference points (upwind open ocean): Stratos
   31.9N 130W; Cypress 30.2N 130W; Mammoth 64.0N 32W; Phlair 52.0N 145W;
   Berlin 52.5N 25W.
   **Sensitivity:** `e(t) = site minus its own rolling 30-day 5th percentile`
   (local clean-air baseline). Reported alongside, not used for the verdict.

## Step 1 scope

Step 1 only builds and sanity-checks the hourly box model and runs the
{size x W x r} grid with excess = 0 at the hub sites (no near-ground excess
yet — that is H2's job). See `src/self_depletion.py`,
`results/self_depletion_annual.csv`, `results/figures/self_depletion_loss_vs_size.png`.

## Step 1 results

Sanity check (0.5 Mt, W=1 km, r=1): 1.70 ppm at h=1000m/u=5m/s (expected ~2),
38.68 ppm at h=100m/u=2m/s (expected ~40). Both OK.

Annual capture loss at the H1 test point (0.5 Mt/yr, W=1 km, r=0.5), 2023:

| Site | Annual loss | Hours >5% loss | Day loss | Night loss |
|---|---|---|---|---|
| Stratos TX | 4.5% | 21% | 2.9% | 6.0% |
| Project Cypress LA | 5.7% | 27% | 2.9% | 8.4% |
| Mammoth Iceland | 7.0% | 29% | 4.7% | 9.2% |
| Phlair Alberta | 8.5% | 46% | 5.9% | 11.2% |
| German site (Berlin-Marzahn) | 5.0% | 23% | 2.7% | 7.3% |

Night-time loss runs ~1.5-2x day-time loss at every site, consistent with
stable nocturnal boundary layers trapping depleted air near the plant. Even
at r=1 (the formula's mildest recirculation case), all 5 sites still show
2.5-4.9% annual loss at this size/width — well above the <1% refutation bar.

**H1: alive, not refuted.** 4 of 5 sites already exceed the 5% annual-loss
threshold at the literal test point (0.5 Mt / 1 km / r=0.5); the refutation
condition (<1% at all sites even at r=1) does not hold anywhere in the grid.
