# Cell Typing and Spatial Analysis of Multiplexed Tissue Images
This repository contains a Python workflow that identifies immune cells in multiplexed images of tumor tissues, then examines where those cells are and the identity of their neighboring cells. 

## About
The workflow was developed to help better understand the tumor microenvironment, the mix of tumor cells, immune cells, blood vessels, and supporting tissue that make up a tumor. The samples varied widely in staining quality, segmentation, and marker expression, so no single set of cutoffs was universal. Combining the samples with batch correction was also tested, but it was difficult to separate technical variation from real biological differences. Each sample is therefore analyzed separately. 

## Workflow
The analysis has four steps, each in its own folder. It starts with `quality_control`, which removes unreliable cells and transforms the marker intensities. Next, `clustering` groups cells with similar marker expression to find the major immune populations. In `manual_thresholding`, marker thresholds are set by eye on the original tissue image and used to assign specific cell types. Finally, `immune_composition` compares the identity immune cells in tumor and healthy regions and looks at which cells are found near each other. This last step is optional depending on the data available. 

Clustering is used only to find broad populations since subclustering did not provide consistent results across samples. Setting thresholds on the image makes it possible to check that cells called positive match the staining. Thresholds are still a judgment call, so another person may choose a slightly different value.

## Project Structure
```
multiplexed_imaging_analysis/
├── quality_control/       # Filter cells and transform marker intensities
├── clustering/            # Find the major immune populations
├── manual_thresholding/   # Set marker thresholds and assign cell types
└── immune_composition/    # Compare tumor and healthy regions
```

Each folder contains a notebook that runs the step and a Python file with the functions it uses.

## Requirements

The workflow is written in Python and uses these packages:

- **Data handling and clustering:** Scanpy, AnnData, igraph, NumPy, pandas
- **Image viewing and thresholding:** Napari, napari-ome-zarr, magicgui
- **Spatial analysis:** SciPy, Shapely
- **Plotting:** Matplotlib, seaborn

To install them:

```bash
pip install scanpy anndata igraph numpy pandas scipy shapely matplotlib seaborn "napari[all]" napari-ome-zarr magicgui jupyter
```

Image data is not included in this repository. To use the notebooks with your own data, replace the placeholder file paths, sample ID and marker names. Each sample needs an AnnData file of marker intensities, a CSV of cell measurements from segmentation, and an OME-Zarr image. The optional last step also needs a CSV of annotated tumor and healthy regions.
