# BoreCheck: can electrical soundings find arsenic-safe sand?

[![Tests](https://github.com/Swapnil11801/borecheck/actions/workflows/tests.yml/badge.svg)](https://github.com/Swapnil11801/borecheck/actions/workflows/tests.yml)

**22 electrical soundings tested against five drill holes in Matlab, Bangladesh, where the shallow groundwater contains arsenic.**
This re-analysis of my undergraduate thesis data also corrects the thesis: the "recurring frequencies" it reported came from the number of
readings, not from the ground.

🌍 **Live page:** https://swapnil11801.github.io/borecheck/ &nbsp;·&nbsp;
📄 **Research note:** [RESEARCH.md](RESEARCH.md) &nbsp;·&nbsp;
📘 **User manual:** [docs/USER_MANUAL.md](docs/USER_MANUAL.md)

![BoreCheck showing site 15 beside drill hole 5](docs/borecheck.png)

## Main results

| Question | Answer |
|---|---|
| Were the recurring Fourier frequencies geological? | No. All peaks fall on multiples of 1/27, because each sounding has 27 readings. They are as common after shuffling the readings. |
| How deep are the soundings precise? | To about 28 m at a typical site (90% range within a factor of three). Brown sand, a known sign of low arsenic, starts at 38 to 67 m in the drill holes. |
| Can they tell sand from clay on their own? | Not here. Score 0.47, where 0.5 is a coin toss. Random pairings of holes and soundings score 0.42 on average (p = 0.28). |
| Could the test have found a difference? | Yes. In simulated surveys with sand twice as resistive as clay, the score is about 0.70. |
| Do they help beside a drill hole? | Perhaps. With the drilled layers given, the sounding next to hole 5 needs sand about 2.6 times more resistive than clay. This is one well-fitted site. |

Limits: only five drill holes, three of them more than 0.5 km from a sounding, and no water chemistry. This is not advice on where to put a well.

## Files

```
data/soundings.csv      22 soundings, 27 readings each, with the original and corrected value
data/sites.csv          site locations
data/drill_holes.csv    drill hole locations
data/drill_logs.csv     156 logged beds, converted from feet to metres
data/thesis_peaks.csv   peak table from the thesis (Table 4.1)
src/ves.py              layered-earth model and Bayesian sampler
src/fourier_test.py     tests of the original Fourier result
src/layers.py           layered models with uncertainty, blind test against the drill holes
src/power_test.py       the same test on simulated surveys
src/guided.py           fits that use the drilled layers
src/resolution.py       how thick a sand bed must be before a sounding notices it
src/build_page.py       writes web/index.html
```

## Run it

```bash
pip install -r requirements.txt
python src/fourier_test.py
python src/layers.py        # about 7 minutes
python src/power_test.py    # about 6 minutes
python src/guided.py
python src/resolution.py
python src/build_page.py
python tests/test_borecheck.py
```

`src/clean_data.py` made the CSV files from the original spreadsheets.

## Data and credit

The soundings and drill logs were collected for SASMIT (Sustainable Arsenic Mitigation), a project of KTH Royal Institute of Technology, the University of Dhaka and NGO Forum for Public Health, funded by Sida. They are shared with the permission of my thesis supervisor, Prof. Md. Moklesur Rahman. If you use the data, please credit SASMIT. The MIT licence covers the code only.

The original interpretation of the SASMIT soundings is in Hossain et al. (2009), *GSA Annual Meeting, Portland*. Full references are on the results page.

An AI assistant (Claude) wrote much of the code and the first draft of the text.
