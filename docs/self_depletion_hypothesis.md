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

## Step 1 scope

Step 1 only builds and sanity-checks the hourly box model and runs the
{size x W x r} grid with excess = 0 at the hub sites (no near-ground excess
yet — that is H2's job). See `src/self_depletion.py`,
`results/self_depletion_annual.csv`, `results/figures/self_depletion_loss_vs_size.png`.
