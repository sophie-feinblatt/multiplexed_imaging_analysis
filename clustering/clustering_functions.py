import scanpy as sc
import seaborn as sns
import matplotlib.pyplot as plt
import os

def clustering(adata, markers, output_dir, sample_id, n_neighbors=10, resolution = 0.5, n_comps=8):
  """
  Perform Scanpy clustering using selected markers.

  Parameters
  ----------
  adata : AnnData
    AnnData object containing COMET expression data
  markers : list
    List of marker names to include in clustering
  output_dir : str
    Directory where clustering outputs will be saved
  sample_id : str
    Sample identifier used for naming output files
  n_neighbors : int, optional
    Number of neighbors used to construct neighborhood graph
  resolution : float, optional
    Leiden clustering resolution
  n_comps: int, optional
    number of principal components used for PCA

  Returns
  -------
  AnnData
    AnnData object containing PCA, neighborhood graph, UMAP embedding, and Leiden cluster assignments
  """
  os.makedirs(output_dir, exist_ok=True)

  # Create a copy containing only selected markers
  adata_cluster = adata[:, markers].copy()

  # Scale marker expression
  sc.pp.scale(adata_cluster)

  # Compute principal components
  sc.tl.pca(adata_cluster, n_comps=n_comps)

  # Build nearest neighbor graph
  print('Computing neighbors')
  sc.pp.neighbors(
      adata_cluster,
      n_neighbors=n_neighbors,
      use_rep='X_pca'
  )

  # Save checkpoint after neighbor graph construction
  # This provides a recovery point if UMAP generation crashes
  neighbors_path = os.path.join(output_dir, f'{sample_id}_neighbors.h5ad')
  adata_cluster.write(neighbors_path)

  # Compute UMAP
  print('Computing UMAP')
  sc.tl.umap(adata_cluster)

  # Perform Leiden clustering
  print('Running leiden clustering')
  sc.tl.leiden(
      adata_cluster,
      resolution=resolution,
      flavor='igraph',
      n_iterations=2
  )

  # Save fully processed object
  final_path = os.path.join(output_dir, f'{sample_id}_final.h5ad')
  adata_cluster.write(final_path)

  return adata_cluster

def plot_umaps(adata, markers, output_dir, sample_id):
  """ 
  Generate and save UMAP plots showing Leiden clusters and marker expression feature plots

  Parameters
  ----------
  adata : AnnData
    Clustered AnnData object containing UMAP coordinates and Leiden clusters
  markers : list
    List of marker names to display in the feature plot
  output_dir : str
    Directory where the figures will be saved
  sample_id : str
    Sample identifier used for naming output files

  Returns
  -------
  None
  """

  os.makedirs(output_dir, exist_ok=True)

  # Plot Leiden clusters on UMAP
  fig1 = sc.pl.umap(
      adata,
      color='leiden',
      legend_loc='on data',
      title='Leiden Clusters',
      frameon=False,
      show=False,
      return_fig=True
  )

  fig1.savefig(
      os.path.join(output_dir, f'{sample_id}_umap.png'),
      dpi=300,
      bbox_inches='tight'
  )
  plt.close(fig1)

  # Plot marker expression across the UMAP embedding
  fig2 = sc.pl.umap(
      adata,
      color=markers,
      cmap='Spectral_r',
      ncols=3,
      vmin='p1',
      vmax='p99',
      frameon=False,
      show=False,
      return_fig=True
  )

  fig2.savefig(
        os.path.join(output_dir, f'{sample_id}_umap_features.png'),
        dpi=300,
        bbox_inches='tight'
  )

  plt.close(fig2)

def plot_spatial_cluster(adata, group, cluster_to_celltype, spatial_key='spatial',output_dir=None, sample_name='sample'):
  """
  Plot the spatial organization of a single Leiden cluster.

  Parameters
  ----------
  adata : AnnData
    AnnData object containing spatial coordinates and Leiden clusters.
  group : str or int
    Leiden cluster to plot
  cluster_to_celltype : dict
    Dictionary mapping Leiden cluster IDs to cell type annotations
  spatial_key : str, optional
    Key in adata.obsm containing spatial coordinates
  output_dir : str, optional
    Directory where the figure will be saved
  sample_name : str, optional
    Prefix used when naming the saved figure

  Returns
  -------
  matplotlib.figure.Figure
    Figure showing highlighted cluster
  """

  # Extract x/y spatial coordinates
  coords = adata.obsm[spatial_key]
  x, y = coords [:,0], coords[:,1]

  # Identify cells belonging to the selected Leiden cluster
  leiden = adata.obs['leiden'].astype('category')
  labels = leiden.astype(str)
  cells_in_group = labels == str(group)

  annotation = cluster_to_celltype.get(str(group), 'Unassigned')

  color = None

  # Use existing Scanpy cluster color when available
  if 'leiden_colors' in adata.uns:
      cat_order = list(leiden.cat.categories)

      try:
           idx = cat_order.index(str(group))
           color = adata.uns['leiden_colors'][idx]
      except ValueError:
           color = None
  # Otherwise use a default palette
  if color is None:
        palette = sns.color_palette('tab20', n_colors=len(leiden.cat.categories))
        color = palette[cat_order.index(str(group))] if str(group) in cat_order else 'red'

  fig=plt.figure(figsize=(10,10))

  # Plot all cells
  plt.scatter(x, y, s=0.02, c='lightgrey', alpha=0.4)

  # Highlight selected cluster
  plt.scatter(
      x[cells_in_group],
      y[cells_in_group],
      s=0.02, c=[color],
      alpha=0.9
  )

  # Match image coordinate orientation
  plt.gca().invert_yaxis()
  plt.axis('off')
  plt.title(f'Cluster {group} - {annotation}')

  # Save  figure if an output directory is provided
  if output_dir is not None:
        os.makedirs(output_dir, exist_ok=True)
        filename=f'{sample_name}_cluster_{group}.png'
        filepath=os.path.join(output_dir, filename)
        plt.savefig(filepath, dpi=300, bbox_inches='tight')

  return fig