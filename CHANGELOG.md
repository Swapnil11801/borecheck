# Changelog

## 1.0.0 (27 December 2026)

First release. A re-analysis of my undergraduate thesis data.

- **Corrected:** the "recurring frequencies" in the thesis came from having 27 readings per sounding, not from the ground.
- **Corrected:** the thesis peak table lists the results for sites 17–22 under the numbers 16–21. Site 22 appears twice and site 16 is missing.
- **Corrected:** one reading (site 21, 250 m) was typed as 34016. It is read as 34.016. The original value is kept in `data/soundings.csv`.
- **Added:** layered-earth models with uncertainty for all 22 soundings.
- **Added:** a blind test of the soundings against five drill holes, and the same test on simulated surveys.
- **Added:** the clean data, a results page, a research note, a user manual and automatic tests.
