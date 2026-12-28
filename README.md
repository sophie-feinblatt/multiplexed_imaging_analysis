# multiplexed_imaging_analysis

# Cell Typing and Spatial Analysis of Multiplexed tissue Images
This repository contains a Python workflow that identifies immune cells in multiplexed images of tumor tissues, then examines where those cells are and the identity of its neighboring cells. The workflow was developed on sarcoma samples imaged with COMET, with this analysis aiming to help better understand the tumor microenvironment. The samples varied widely in staining quality, segmentation, and marker expression, so no single set of cutoffs was universal. Combining the samples with batch correction was also tested, but was difficult to separate technical variation from real biological differences. Each sample is therefore analyzed separately. 

The analysis has four steps, each in its own folder. It starts with 'quality_control', which removes unreliable cells and transforms the marker intensities. Next, 'clustering' groups cells with similar marker expressions to find the major immune populations. In 'manual_thresholding', marker thresholds are set by the users eye on the original tissue image and used to assign specific cell tpyes. Finally, 'immune_composiition' compares the identity immune cells in tumor and helahty regions and looks at which cells are found near each other. This last step is optional depending on the data provided. 

Clustering is used only to find broad populations since subclustering did not provide consistent results across samples. Setting thresholds on the image makes it possible to check that cells called positive match the staining. Thresholds are still a judgment call, so another  person amy choose a slightly different value.

Image data is not included in this repository. To use the notebooks with your own data, replace hte placeholder file paths, sample ID and marker names.
