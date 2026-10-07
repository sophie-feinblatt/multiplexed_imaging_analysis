import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from scip.spatial import cKDTree
from shapley.geometry import Point, Polygon

def transfer_celltype_annotations(full_adata, annotated_adata, default_label="Non-immune"):
    """
    Transfer cell type annotations from an annotated subset to a full QC-filtered AnnData object
    
    Cells not present in the annotated subset are assigned the default label

    Parameters
    ----------
    full_adata : AnnData
        Full QC-filtered AnnData object containing all cells
    annotated_adata : AnnData
        AnnData object containing amnually annotated cell types for a subset of cells
    default_label : str, optional
        Cell type label assigned to cells without a transferred annotation.
    
    Returns
    -------
    AnnData
        Copy of the full AnnData object wiht transferred cell type annotations stored in 'obs["celltype"]'
    """

    full_adata = full_adata.copy()

    full_adata.obs["celltype"] = default_label

    # Identify cells present in both datasets
    matched_cells = full_adata.obs_names.intersection(annotated_adata.obs_names)

    full_adata.obs.loc[matched_cells, "celltype"] = annotated_adata.obs.loc[matched_cells, "celltype"]

    return full_adata

def neighborhood_analysis(adata, distance_um, pixel_size=0.28, exclude_self=True):
    """
    Calculate the average cellular composition surrounding each cell type

    Parameters
    ---------
    adata : AnnData
        Annotated spatial AnnData object
    distance_um : float
        Neihborhood radius in microns
    pixel_size : float
        Spatial resolution in microns per pixel
    exclude_self : bool
        Whether to exclude the center cell from its own neighborhood
    
    Returns
    -------
    pandas.DataFrame
        DataFrame wehre rows represent center cell types and columns represent neighboring cell types
        Values represent the mean percentage of neighboring cell types
    """

    distance_pixels = distance_um / pixel_size

    # Extract cell centroid coordinates
    coords = adata.obs[['centroid-0', 'centroid-1']].values

    # Build spatial search tree for efficient neighbor queries
    tree = cKDTree(coords)

    celltypes = adata.obs['celltype'].dropna().unique()

    all_results = {}

    # Calculate neighborhood composition for each annotated cell type 
    for center_celltype in celltypes:
        center_indices = np.where(adata.obs['celltype'] == center_celltype)[0]

        cell_neighborhoods = []

        for index in center_indices:
            # Find neighbors within defined spatial distance
            neighbors = tree.query_ball_point(coords[index], r=distance_pixels)

            # Excludes the target cell itself from its own neighborhood
            if exclude_self and index in neighbors:
                neighbors.remove(index)
            if len(neighbors) == 0:
                continue

            # Calculate percentage composition of neighboring cell types
            neighbor_types = (adata.obs.iloc[neighbors]['celltype'])

            composition = (neighbor_types.value_counts(normalize=True) *100)

            cell_neighborhoods.append(composition)

        # Average neighborhood composition across all cells of this type
        celltype_neighborhood_df = pd.DataFrame(cell_neighborhoods).fillna(0)

        mean_neighborhood = (celltype_neighborhood_df.mean().sort_values(ascending=False))

        all_results[center_celltype] = mean_neighborhood

    # Convert results into summary table
    neighborhood_table = pd.DataFrame(all_results).T

    return neighborhood_table

def plot_neighborhood_composition(neighborhood_table, sample_name):
    """
    Plot the average neighborhood composition for each center cell type

    Parameters
    ----------
    neighborhood_table : pandas.DataFrame
        Output table from 'neighborhood_analysis()', containing hte average percentage composition of neighboring cell types
    sample_name : str
        Name of hte sample displayed as the plot title

    Returns
    -------
    None
    """

    plot_df = neighborhood_table.copy()

    ax = plot_df.plot(
        kind="bar",
        stacked=True,
        figsize=(14, 7),
        width=0.8
    )

    ax.set_title(smple_name, ontsize=16, pad=15)
    ax.set_ylabel('Neighboring cell composition (%)')
    ax.set_xlabel('Center cell type')

    plt.xticks(
        rotation=45,
        ha="right"
    )

    plt.ylim(0, 100)
    plt.legend(
        title="Neighbouring cell types",
        bbox_to_anchor=(1.05, 1),
        loc="upper left",
        frameon=False
    )

    plt.tight_layout()
    plt.show()

def create_polygon(df, point_column=17):
    """
    Convert polygon coordinate strings from ROI measurements into Shapely Polygon objects

    Parameters
    ----------
    df : pandas.DataFrame
        ROI measurement dataframe
    print_column : int
        Column containing polygon coordinate strings
    
    Returns
    -------
    pandas.DataFrame
        Copy of hte input DataFrame with a new 'polygon' column containing Shapely Polygon objects
    """

    # Remove header row without polygon without polygon coordinates
    df = df[df[point_column] != 'Points'].copy()
    df = df.dropna(subset=[point_column])

    def parse_points(point_string):
        # Split coordinate pairs and convert into tuples
        coords = point_string.split()
        points = [tuple(map(float, coord.split(',')))
              for coord in coords]

        # Ensure polygon is closed by connecting first and last points
        if points[0] != points[-1]:
            points.append(points[0])

        return Polygon(points)  

    # Create polygon geometry column
    df['polygon'] = df[point_column].apply(parse_points)

    return df

def plot_polygons(polygon_df, title = 'Tumor and healthy regions', figsize=(10,10)):
    """
    Plot the boundaires of annotated spatial polygons

    Parameters
    ----------
    polygon_df : pandas.DataFrame
        DataFrame contianing Shapely Polygon objects in the 'polygon' column
    title : str, optional
        Title displayed above the plot

    Returns
    -------
    None
    """
    
    fig, ax = plt.subplots(figsize=figsize)

    # Plot each annotated polygon noundary
    for i, row in polygon_df.iterrows():
        x, y = row['polygon'].exterior.xy
        ax.plot(x, y, linewidth=2)

    plt.gca().invert_yaxis()
    plt.axis('off')
    plt.title(title)
    plt.show()

def assign_regions(adata, polygon_df)
    """
    Assign cells to spatial regions based on whether their centroid falls inside an annotated polygon
    
    Parameters
    ----------
    adata : AnnData
        Spatial AnnData object containing cell centroid coordinates in
        `obs["centroid-0"]` and `obs["centroid-1"]`.
    polygon_df : pandas.DataFrame
        DataFrame containing Shapely Polygon objects in the `polygon` column
        and corresponding region labels.

    Returns 
    -------
    AnnData
        Copy of the input object with spatial region assignments stored in 'obs["region"]
    """

    adata = adata.copy()

    adata.obs['region'] = 'Outside' 

    for j, row in polygon_df.iterrows():
        polygon = row['polygon']
        region = row[16]

        inside = []

        # Determine whether each cell centroid falls inside the polygon
        for x, y in zip(adata.obs['centroid-1'], adata.obs['centroid-0']):

            inside.append(polygon.contains(Point(x, y)))

        # Assign region label to cells within polygon
        adata.obs.loc[inside, 'region'] = region
    return adata

def calculate_immune_fraction(adata, immune_celltypes, region_col='region', celltype_col='celltype'):
    """
    Calcualte the percentage of cells that are immune within each spatial region

    Parameters
    ----------
    adata : AnnData
        AnnData object containing spatial region and cell type annotations
    immune_celltypes : list
        List of cell type labels considered immune cells
    region_col : str, optional
        Column in `adata.obs` containing spatial region labels
    celltype_col : str, optional
        Column in `adata.obs` containing cell type annotations

    Returns
    -------
    pandas.DataFrame
        DataFrame containing the total number of cells, number of immune
        cells, and percentage of immune cells for each spatial region
    """
    
    results = []

    for region in adata.obs[region_col].unique():

        # Select cells belonging to current region
        region_cells = adata.obs[
            adata.obs[region_col] == region]

        total_cells = len(region_cells)

        # Identify immune cells based on manual celltype annotations
        immune_cells = region_cells[
            region_cells[celltype_col].isin(immune_celltypes)]

        n_immune = len(immune_cells)

        results.append({
            'region': region,
            'total_cells': total_cells,
            'immune_cells': n_immune,
            'immune_percent': n_immune / total_cells *100
        })

    return pd.DataFrame(results)

def plot_immune_fraction(immune_fraction_df, sample_name):
    """
    Plot the percentage of immune cells within selected spatial regions.

    Parameters
    ----------
    immune_fraction_df : pandas.DataFrame
        Output from `calculate_immune_fraction()`
    sample_name : str
        Name of the sample displayed in the plot title
   
    Returns
    -------
    None
    """
    
    plot_df = immune_fraction_df[
        immune_fraction_df['region'].isin(
            ['tumor','healthy'])
    ]

    plt.figure(figsize=(2,3))

    ax = sns.barplot(data=plot_df, x='region', y='immune_percent')

    for container in ax.containers:
        ax.bar_label(container, fmt='%.1f%%', fontsize=8)

    plt.ylim(0,100)
    plt.ylabel('Immune cells (% of all cells)')
    plt.xlabel('')
    plt.title(f'{sample_name}: immune infiltration', pad=25)   

    plt.tight_layout()
    plt.show()

def calculate_immune_composition(adata, immune_celltypes, region_col='region', celltype_col='celltype'):
    """
    Calculate the relative composition of immune cell types within each spatial region
    
    Parameters
    ----------
    adata : AnnData
        AnnData object containing spatial region and cell type annotations
    immune_celltypes : list
        List of cell type labels considered immune cells
    region_col : str, optional
        Column in `adata.obs` containing spatial region labels
    celltype_col : str, optional
        Column in `adata.obs` containing cell type annotations

    Returns
    -------
    pandas.DataFrame
        DataFrame containing the percentage of each immune cell type
        within each spatial region
    """
    
    immune = adata[
        adata.obs[celltype_col].isin(immune_celltypes)
    ].copy()

    composition = (
        immune.obs
        .groupby(region_col)[celltype_col]
        .value_counts(normalize=True)
        .mul(100)
        .rename('percent')
        .reset_index()
    )

    return composition

def plot_immune_composition(composition_df, sample_name=None):
    """
    Plot the relative immune cell type composition within spatial regions.

    Parameters
    ----------
    composition_df : pandas.DataFrame
        Output from `calculate_immune_composition()`
    sample_name : str, optional
        Name of the sample displayed in the overall figure title

    Returns
    -------
    None
    """
    regions = ['tumor', 'healthy']

    celltype_colors = {
        'CD8a T cells': 'orange',
        'CD4 T cells': 'green',
        'Tregs': 'pink',
        'B cells': 'purple',
        'Macrophage': 'blue',
        'Monocytes': 'red',
        'Dendritic cells': 'cyan',
    }

    fig, axes = plt.subplots(1, 2, figsize=(8,5))

    for ax, region in zip(axes, regions):

        region_data = (
            composition_df[
                composition_df['region'] == region
            ]
            .set_index('celltype')['percent']
        )

        # Remove cell types not present in this region
        region_data = region_data[region_data > 0]

        colors = [celltype_colors.get(cell, 'grey')
                  for cell in region_data.index]

        wedges, texts = ax.pie(region_data.values, colors=colors, startangle=90)

        ax.set_title(region.capitalize(), fontsize=13)
        ax.legend(
            wedges,
            [
                f'{cell}: {value:.1f}%'
                for cell, value in region_data.items()
            ],
            bbox_to_anchor=(1,0.5),
            loc='center left',
            fontsize=8,
            title='Immune cell type'
        )

    if sample_name:
        fig.suptitle(
            f'{sample_name}: Immune composition',
            fontsize=10,
            y=0.8
        )

    plt.tight_layout()
    plt.show()

def summarize_region_counts(adata, region_col='region'):  
    """
    Count the total number of cels assigned to each spatial region
    
    Parameters
    ----------
    adata : AnnData
        AnnData object containing spatial region annotations
    region_col : str, optional
        Column in `adata.obs` containing spatial region labels
        Default is "region"

    Returns
    -------
    pandas.DataFrame
        DataFrame containing the total number of cells assigned to each
        spatial region, sorted from largest to smallest.
    """
    return (
        adata.obs
        .groupby(region_col)
        .size()
        .reset_index(name='total_cells')
        .sort_values('total_cells', ascending=False)
    )


def calculate_immune_clustering(adata, immune_celltypes, distance_um, pixel_size=0.28, region_col='region', celltype_col='celltype'):
    """
    Quantify the proportion of immune cells surrounding each cell
    
    Parameters
    ----------
    adata : AnnData
        Spatial AnnData object containing cell type annotations, spatial
        region labels, and centroid coordinates
    immune_celltypes : list
        List of cell type labels considered immune cells
    distance_um : float
        Radius of the neighborhood in microns
    pixel_size : float, optional
        Spatial resolution in microns per pixel. Default is 0.28
    region_col : str, optional
        Column in `adata.obs` containing spatial region labels
    celltype_col : str, optional
        Column in `adata.obs` containing cell type annotations

    Returns
    -------
    pandas.DataFrame
        DataFrame containing the center cell index, spatial region,
        cell type, total number of neighboring cells, number of immune
        neighboring cells, and percentage of immune neighboring cells.
    """
   
    distance_pixels = distance_um / pixel_size

    coords = adata.obs[['centroid-0','centroid-1']].values
    tree = cKDTree(coords)

    # Identify neighboring cells within the specified distance
    neighbors = tree.query_ball_point(coords, r=distance_pixels)

    results = []

    for i, neighbor_indices in enumerate(neighbors):
        neighbor_indices = [
            x for x in neighbor_indices
            if x != i
        ]
        if len(neighbor_indices) ==0:
            continue

        # Retrieve neighboring cells
        neighbor_cells = adata.obs.iloc[neighbor_indices]
        total_neighbors = len(neighbor_cells)
        immune_neighbors = neighbor_cells[neighbor_cells[celltype_col].isin(immune_celltypes)]

        results.append({
            'region': adata.obs.iloc[i][region_col],
            'celltype': adata.obs.iloc[i][celltype_col],
            'total_neighbors': total_neighbors,
            'immune_neighbor_count':len(immune_neighbors),
            'immune_neighbor_percent': len(immune_neighbors) / total_neighbors * 100
        })

    return pd.DataFrame(results)

def calculate_immune_density_map(adata, immune_celltypes, distance_um, pixel_size=0.28, region_col='region', celltype_col='celltype'):
    """
    Calculate local immune neighborhood density around every cell

    Immune density is defined as the percentage of neighboring cells that belong to the specified immune cell types

    Parameters
    ----------
    adata : AnnData
        Spatial AnnData object containing cell type annotations, spatial
        region labels, and centroid coordinates
    immune_celltypes : list
        List of cell type labels considered immune cells
    distance_um : float
        Radius of the neighborhood in microns
    pixel_size : float, optional
        Spatial resolution in microns per pixel. Default is 0.28
    region_col : str, optional
        Column in `adata.obs` containing spatial region labels
    celltype_col : str, optional
        Column in `adata.obs` containing cell type annotations

    Returns
    -------
    pandas.DataFrame
        DataFrame containing the cell index, spatial region, cell type,
        immune neighborhood density, total number of neighboring cells,
        and number of immune neighboring cells.
    """
    
    distance_pixels = distance_um / pixel_size

    coords = adata.obs[['centroid-0','centroid-1']].values
    tree = cKDTree(coords)

    neighbors = tree.query_ball_point(coords, r=distance_pixels)

    results = []

    for i, neighbor_indices in enumerate(neighbors):
        neighbor_indices = [
            x for x in neighbor_indices
            if x != i
        ]
        if len(neighbor_indices) == 0:
            continue

        neighborhood = adata.obs.iloc[neighbor_indices]
        total_cells = len(neighborhood)
        immune_cells = neighborhood[neighborhood[celltype_col].isin(immune_celltypes)]

        results.append({
            'cell_index': adata.obs.index[i],
            'region': adata.obs.iloc[i][region_col],
            'celltype': adata.obs.iloc[i][celltype_col],
            'immune_density': len(immune_cells) / total_cells * 100, # of immune neighbors / total neighbors for that cell
            'total_neighbors': total_cells,
            'immune_neighbors': len(immune_cells)
        })

    return pd.DataFrame(results)

def plot_immune_density_map(adata, density_df, title='Immune density map', save_path=None):
     """
    Visualize local immune density across a tissue section.

    Parameters
    ----------
    adata : AnnData
        Spatial AnnData object containing centroid coordinates
    density_df : pandas.DataFrame
        Output from `calculate_immune_density_map()`
    title : str, optional
        Title displayed above the plot. Default is "Immune density map"
    save_path : str, optional
        File path for saving the figure. If None, the figure is not saved.
        Default is None

    Returns
    -------
    None
    """

    coords = adata.obs.loc[
        density_df['cell_index'],
        ['centroid-0','centroid-1']
    ]

    plt.figure(figsize=(6,6))

    sc = plt.scatter(
        coords['centroid-1'],
        coords['centroid-0'],
        c=density_df['immune_density'],
        s=0.5,
        cmap='viridis'
    )

    plt.colorbar(sc, label='Immune neighborhood density (%)')

    plt.gca().invert_yaxis()
    plt.axis('off')
    plt.title(title)

    if save_path:
        plt.savefig(save_path, dpi=300, bbox_inches='tight')
    plt.show()