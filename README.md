# Project Advanced Math – Matej

**Website:** https://matejmar88rs.github.io/Matej-Marinkovic-/

## Question
Are there Earth-like planets out there, and why have we found so few?

## Data
- **Open Exoplanet Catalogue** – every known exoplanet with its size, mass, orbit, discovery year, discovery method and host-star properties.
  Source: https://github.com/OpenExoplanetCatalogue/oec_tables (file `comma_separated/open_exoplanet_catalogue.txt`).
- A copy is stored in `data/open_exoplanet_catalogue.csv`, so the analysis can be reproduced without downloading anything. Only confirmed planets (5,061) are used.

## Analyses
1. **Kepler's third law (linear regression).** Regression of log(orbital period) on log(orbit size). Theory predicts a slope of 1.5; this checks that the data are reliable and lets us fill in missing orbit sizes.
2. **Habitable-zone search.** For each planet, the starlight it receives relative to Earth is computed as `S = R_star² · (T_star / 5772 K)⁴ / a²`. A planet is called Earth-like if its radius is 0.5–1.6 Earth radii and S is 0.36–1.11 (conservative habitable zone).
3. **Detection bias (chi-square test + breakdown).** Chi-square test comparing the share of small planets (< 2 Earth radii) found before 2010 vs. since 2010 (the Kepler telescope launched in 2009), and the share of Earth-sized planets that are too hot / in the habitable zone / too cold.

## Main findings
- Kepler's law holds: slope = **1.496 ± 0.002** (theory 1.5), R² = 0.996 (2,267 planets).
- Only **10 of 3,635** planets with known size and starlight (0.28%) are Earth-like, e.g. TRAPPIST-1 e, TOI-700 d and Kepler-442 b.
- The share of small planets rose from **1.6% before 2010 to 36.1% since 2010** (χ² = 30.2, p < 0.001): better telescopes find smaller planets.
- But **98%** of the 832 Earth-sized planets found are too close to their star (median orbital period 4.7 days). Earth-like planets look rare mainly because they are the hardest to detect.

## Repository structure
All files are in the repository root:
```
├── README.md                     # this file
├── analysis.py                   # all analyses + figures
├── open_exoplanet_catalogue.csv  # raw data
├── earthlike_candidates.csv      # output: the 10 Earth-like planets
├── results.txt                   # printed output of analysis.py
├── fig1_habitable_zone.pdf       # figures exported as PDF
├── fig2_detection_bias.pdf
├── fig3_kepler_law.pdf
├── index.html                    # website source (served by GitHub Pages)
└── fig1/2/3 *.png                # images used by the website
```

## How to reproduce
```bash
pip install pandas numpy scipy matplotlib
python analysis.py
```
This prints all results and regenerates the PDF figures and the PNG images for the website.
