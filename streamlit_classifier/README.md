# First-day sepsis trajectory classifier

This research app applies the study's frozen three-class MSI–electrolyte classifier. It returns the most likely trajectory class and posterior probabilities for C1, C2 and C3.

[Open the app](https://msi-electrolyte-classifier.streamlit.app/). English is the default, with a Chinese option in the language menu. Each window supports typing a number or dragging its slider. Classification updates when all five observation requirements are met.

The app includes a simulated example for each of the three trajectory classes and a short guide to the clinical patterns observed in the study. In the individual result view, probabilities below 0.01% and above 99.99% are shown as bounds.

## Inputs

Use window summaries from the first 24 hours after sepsis onset. The study population consisted of adults in the ICU who remained observable and free of kidney replacement therapy through 24 hours. Leave unavailable windows blank.

- `msi_m1`–`msi_m12` represent 0–2, 2–4, …, 22–24 h. For each window, take the maximum of the available hourly ratios of heart rate to mean arterial pressure. At least nine windows are required.
- `sodium_t1`–`sodium_t4`, `potassium_t1`–`potassium_t4`, `chloride_t1`–`chloride_t4` and `bicarbonate_t1`–`bicarbonate_t4` represent 0–6, 6–12, 12–18 and 18–24 h. Take the median available value in each window in mmol/L. At least two windows are required for every electrolyte.
- Upload a CSV or XLSX with one de-identified case per row, using the template headers. The first Excel sheet is used. `case_id` is optional. Each upload can contain up to 5,000 rows and 10 MB. Classification and validation status are returned row by row.

## Run

Run these commands from the repository root with Python 3.12.

```bash
python -m pip install -r streamlit_classifier/requirements.txt
python -m streamlit run streamlit_classifier/streamlit_app.py
```

For Community Cloud, use `streamlit_classifier/streamlit_app.py` as the entry point. This directory contains the app's dependencies.

## Frozen scoring

`frozen_parameters.json` contains the numeric design, standardisation, priors and class-specific coefficients and covariances needed to score a new case. `export_parameters.R` regenerates it from the verified V318 scoring state. The Python implementation follows the application of the frozen state in the study code, including the class-specific conditional completion, the final log likelihood and normalisation across the three classes.

The local replay recovered all 19,474 archived assignments across MIMIC-IV, eICU-CRD and SICdb. MIMIC-IV probabilities matched the four-decimal archive. The maximum absolute difference in either external cohort was below 2 × 10⁻¹². The app's example uses a fitted class mean as synthetic input.
