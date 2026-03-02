# ppIRIS Results Viewer

A web app for exploring predictions produced by [ppIRIS](https://github.com/lpiochi/ppiris). Upload a predictions CSV and get an interactive score distribution, filterable table, and force-directed network graph.

A built-in example dataset (*S. pyogenes* STRP1 surface proteins × 62 human complement and immune proteins) is included so you can explore the interface without any files.

---

## Two ways to use it

### Option A — Static web app (no installation)

`index.html` runs entirely in the browser. No Python, no server, no installation.

**GitHub Pages hosting** (recommended for sharing with non-technical users):

1. Go to the repository **Settings → Pages**.
2. Set Source to `main` branch, `/ (root)`.
3. Save. The app will be live at `https://lpiochi.github.io/ppirisStreamlitApp/`.

Users just visit the URL and upload their CSV. The example dataset is built into the page.

You can also send someone the raw `index.html` file — it works when opened directly in any browser.

### Option B — Streamlit app (local or server)

`app.py` provides the same interface as a Streamlit server. Useful if you want to run it on your own machine or cluster.

**Requirements:** Python >= 3.10

```bash
git clone https://github.com/lpiochi/ppirisStreamlitApp.git
cd ppirisStreamlitApp
pip install -r requirements.txt
streamlit run app.py
```

Then open [http://localhost:8501](http://localhost:8501).

**On a remote cluster**, forward the port from your local machine:

```bash
ssh -L 8501:localhost:8501 user@your-server
```

---

## Input format

Both versions accept any CSV with these three columns (standard ppIRIS output):

```
protein_A,protein_B,score
PRSA1,C4BPA,0.912
PRSA1,TRFE,0.847
...
```

Extra columns are displayed in the table as-is. Common column name variants (`ppi_score`, `protein_from_A`, etc.) are detected automatically.

---

## Features

**Results tab** — summary metrics, score histogram, pairs-above-threshold curve, filterable and searchable table, CSV download.

**Network tab** — interactive force-directed graph with adjustable score threshold, max proteins, layout algorithm (ForceAtlas2, Barnes-Hut, or hierarchical), label toggle, and edge thickness. Nodes are coloured by degree (viridis scale). The filtered network can be downloaded as CSV.

---

## Repository structure

```
ppirisStreamlitApp/
├── index.html                  # Static app (GitHub Pages, no install)
├── app.py                      # Streamlit app (local / server)
├── requirements.txt            # Five dependencies for Streamlit
├── .streamlit/
│   └── config.toml
└── example/
    └── demo_predictions.csv    # Precomputed example predictions
```

---

## Citation

If you use ppIRIS in your research, please cite the original paper (details to be added upon publication).
