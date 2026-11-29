# ESS241-Stereonet
# ESS241 Stereonet Analysis

Python analysis of bedding orientations from a historical geological survey, completed as part of the term project for ESS241 Geologic Structures and Maps at the University of Toronto (Fall 2026).

## Data

About 150 strike/dip readings were digitized in ArcGIS Pro from a georeferenced historical survey map and exported as an Excel table (`Strike` and `Dip` columns). The raw data are not included in this repository.

## What the script does

- Reads the strike/dip table and removes unusable entries: missing or non-numeric dips and horizontal beds (dip = 0), whose strike is undefined. In this dataset, 13 of 155 rows were removed, leaving 142 measurements.
- Converts each bedding plane to its pole using the right-hand rule (dip direction = strike + 90°).
- Plots the poles on a lower-hemisphere equal-area (Schmidt) stereonet with Kamb-style density contours and the mean bedding plane.
- Draws a rose diagram of dip directions and a histogram of dip angles.
- Calculates the Fisher mean orientation, the concentration parameter (k) and the 95% confidence cone (α95).
- Reports steeply dipping beds (dip ≥ 25°) separately.

## Results

- Most beds dip gently to the west, with a mean bedding orientation of **270/12** (dip direction/dip).
- The cluster is very tight (Fisher k ≈ 204, α95 ≈ 0.9°).
- **22 beds dip 25° or more** and do not fit the main pattern.

## Open question

I do not yet know what the 22 steep beds represent. They could record a fault zone, a local fold, or errors in the original measurements or in digitizing. Plotting where they sit on the map is the next step to tell these apart.

## How to run

Requirements: Python 3, pandas, NumPy, Matplotlib and openpyxl.

```
pip install pandas numpy matplotlib openpyxl
python stereonet_analysis.py Strike_Dip.xlsx
```

The script also contains doctests, which run automatically before the analysis.

## Author

Safril Ilmi Ramadhan, Environmental Geosciences (Specialist) & GIS (Minor), University of Toronto
