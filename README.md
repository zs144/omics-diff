# omics-diff

**Short Description:**
Interactive visualization tool for comparing multiple spatial omics datasets side-by-side, with optional H&E overlay and flexible obs property selection.



## 🌎 Overview

**omics-diff** is a lightweight, extensible Dash-based web app that allows users to visually compare spatial transcriptomics datasets. Users can upload multiple `.h5ad` files, overlay H&E images if available, and interactively explore cell types or other annotation properties. The tool works locally to ensure privacy, and is suitable for both cell-level and subcellular spatial data.



## 🌟 Features

* Upload multiple `.h5ad` files for comparison.
* Optional background image layer (detects H&E images in `adata.uns['spatial']` or allows manual upload).
* Dropdown menu to select which `obs` property to visualize (e.g., `cell_type`, `cluster`).
* Hover over points to see cell IDs and their labels across all datasets.
* Side-by-side panels for visual comparison of N datasets.
* Local web app; can be run on a remote server and accessed via SSH port forwarding.
* Modular and extensible for future features like disagreement mapping or linked brushing.



## 📦 Installation

```bash
git clone https://github.com/yourusername/omics-diff.git
cd omics-diff
pip install -e .
```



## ⚙️ Usage

### CLI Mode (local files)

```bash
omics-diff --adata sample1.h5ad sample2.h5ad --open
```

This will launch a local Dash server and automatically open your browser.

### Web Upload Mode

```bash
omics-diff
```

Open the URL printed in your terminal, then upload `.h5ad` files via the web interface.



## 🚜 Example Workflow

1. Run the CLI with your `.h5ad` files.
2. Browse the interactive panels.
3. Select which `obs` property you want to display.
4. Hover over points to see detailed cell information across datasets.
5. Optionally, overlay H&E images for spatial context.



## 🌱 Extensibility

* Add new visualization layers (gene expression heatmaps, attention maps, cluster maps).
* Add automated disagreement highlighting between datasets.
* Adjust marker size, opacity, and color palettes via configuration.
* Integrate with subcellular spatial transcriptomics datasets.



## ⚖️ License

MIT License



## 🔖 Citation

If you use **omics-diff** in your research, please cite it as:

```
Z. Sheng (2025). omics-diff: An interactive tool for comparing spatial omics datasets.
```



## 🤝 Acknowledgments

Inspired by TissUUmaps and other spatial transcriptomics visualization tools. Built for simplicity, privacy, and extensibility.
