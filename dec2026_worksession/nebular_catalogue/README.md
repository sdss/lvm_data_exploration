# Nebular Catalogue

This folder contains scripts for identifying and comparing H-alpha bright nebulae in Small Magellanic Cloud (SMC) images.

- **`region_id_hips_astrodendro.py`** — Runs astrodendro on an LVM HIPS cutout. It identifies hierarchical structures and leaves, writes dendrogram and catalog files, and plots the detected regions.
- **`region_id_hips_photutils.py`** — Uses photutils background estimation, segmentation, and deblending to identify regions in the LVM cutout. It creates a region catalog and FITS footprint map.
- **`region_id_hips_pyhiiphot.py`** — Runs PyHIIPhot on the LVM cutout. It separates seed and grown-region footprints, writes an HII-region catalog and FITS footprint file, and generates a contour plot.
- **`region_id_demcels_astrodendro.py`** — Runs astrodendro on the DeMCELS SMC cutout to identify H-alpha structures and leaves. It saves a dendrogram and plots all structures alongside the leaf regions.
- **`compare_id_methods.py`** — Compares catalogs and footprints from astrodendro, photutils, and PyHIIPhot. It plots region size, flux, surface brightness, size-luminosity relations, and overlaid region boundaries.

The scripts assume that the relevant image cutouts are present in this folder. Contact Maren for these files.