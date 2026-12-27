# Can electrical soundings find arsenic-safe sand? A re-analysis from Matlab, Bangladesh

Swapnil Ray, December 2026. Not peer reviewed.

## Summary

Brown sand in Matlab usually holds water low in arsenic, while the grey sand above it often does not. I tested whether 22 vertical
electrical soundings could tell sand from clay at five drill holes. They could not do it on their own: they scored 0.47,
where 0.5 is a coin toss. Most soundings also lose precision at about 28 m, above the first brown sand (38–67 m). The recurring Fourier
frequencies reported in my undergraduate thesis are explained by the number of readings, so that conclusion is withdrawn.

## Data

- 22 Schlumberger soundings with 27 readings each and electrode distances (AB/2) from 1 to 400 m.
- Five drill holes to 91.4 m, with 156 logged beds.
- Collected for the SASMIT project and used with the permission of Prof. Md. Moklesur Rahman.

One reading was corrected (site 21, 250 m: 34016 read as 34.016). The top 2 m is left out of the comparison with drill holes.

## Methods

1. **Fourier test.** The peaks were compared with peaks from shuffled readings, and with soundings simulated over known layers.
2. **Layer models.** Each sounding was fitted with five flat layers by Bayesian sampling (48 chains, 16,000 steps). Resistivity could range
   from 2 to 400 Ω·m. The noise level was estimated at each site. Jumps where the inner electrodes moved were allowed for.
3. **Blind test.** Each hole was paired with its nearest sounding. The score is the chance that a random sand depth has a higher
   resistivity than a random clay depth. It was compared with 5,000 random pairings.
4. **Power test.** The same steps were run on simulated surveys over the real drill logs, with a known contrast between sand and clay.
5. **Guided fit.** The drilled layers were fixed, and the sounding only had to give the resistivity of sand and clay.

## Results

| Test | Result |
|---|---|
| Fourier peaks | All lie on multiples of 1/27; no more common than in shuffled readings (p = 0.19) |
| Matching repeat soundings by their peaks | 6.1% correct (2.5% by chance); 99.6% using the readings themselves |
| 90% range of resistivity | Factor 1.4 at 20 m, 5.9 at 40 m, 8.6 at 60 m |
| Depth with a range within a factor of three | Median 27.8 m; 8 of 22 sites reach 38 m |
| Blind test | 0.47, against 0.42 for random pairings (p = 0.28) |
| Blind test with four or six layers | 0.50 and 0.47 |
| Simulated surveys | 0.53 with no contrast, 0.70 with sand twice as resistive as clay |
| Sand bed needed to be noticed | About 15 m thick at 20 m depth, 38 m thick at 50 m depth; 2 of 34 sand bodies qualify |
| Guided fit, hole 5 | Sand 24 Ω·m (19–37), clay 9 Ω·m (8–11) |

## What it means

The test could have found a clear contrast, because it did so in simulated surveys. Three explanations remain: the contrast here is weak, salty water hides it,
or the layers change between the hole and the sounding. The guided fit at hole 5 suggests that a sounding may help to
extend a drill hole over a short distance, but that is one site.

## Limits

- Five holes is a small test. Three are more than 0.5 km from the nearest sounding and one is 1.65 km away.
- There are no water tests or salinity measurements.
- The ground under each sounding is assumed to be flat layers.
- The distances between the inner electrodes were inferred from repeated readings.

## Use of AI

An AI assistant (Claude) wrote much of the code and the first draft of the text.

## References

- Hossain, M., et al. (2009). Delineation of the targeted arsenic-safe aquifers using vertical electrical soundings in Matlab, Bangladesh. *GSA Annual Meeting, Portland*, abstract.
- Hossain, M., et al. (2014). Sediment color tool for targeting arsenic-safe aquifers for the installation of shallow drinking water tubewells. *Science of the Total Environment*, 493, 615–625.
- Pedrazas, M. N., et al. (2021). Application of electrical resistivity to map the stratigraphy and salinity of fluvio-deltaic aquifers. *Hydrogeology Journal*. doi:10.1007/s10040-021-02342-y
- von Brömssen, M., et al. (2007). Targeting low-arsenic aquifers in Matlab Upazila, Southeastern Bangladesh. *Science of the Total Environment*, 379.
