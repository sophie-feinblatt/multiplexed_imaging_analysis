import numpy as np
from magicgui.widgets import FloatSlider, Container, PushButton

# Store active sliders and dock widgets so they can be reused
ACTIVE_SLIDERS = {}
ACTIVE_DOCKS = {}

def update_threshold(viewer, adata, marker, threshold, scale):
    """
    Update the Napari layer showing cells above a marker expression threshold
    
    Parameters
    ----------
    viewer : napari.Viewer
        Napari viewer containing the image and cell layers
    adata : AnnData
        AnnData object containing marker expression and cell centroids
    marker : str
        Marker name used for thresholding
    threshold : float
        Expression threshold for defining marker-positive cells
    scale : tuple or list
        Spatial scale used for the Napari points layer
    
    Returns
    -------
    None
    """

    # Extract expression values for the selected marker
    values = np.asarray(adata[:, marker].X).ravel() 

    # Identify cells above the threshold
    mask = values >= threshold

    # Get spatial coordinates of positive cells
    coords = np.column_stack([adata.obs.loc[mask, 'centroid-0'], adata.obs.loc[mask, 'centroid-1']])

    layer_name = f'{marker} positive cells'

    # Update existing layer or create a new layer
    if layer_name in viewer.layers:
       viewer.layers[layer_name].data = coords
    else:
        viewer.add_points(
            coords,
            name=layer_name, 
            size=10,
            face_color='orange',
            scale=scale
        )  

def add_slider(viewer, adata, marker, scale):
    """
    Add an interactive log-scale threshold slider for a marker

    The slider updates the spatial visualization of marker-positive cells and provides
    a button for saving the selected threshold and corresponding positive/negative cell masks

    Parameters
    ----------
    viewer : napari.Viewer
        Napari viewer used for spatial visualization
    adata : AnnData
        AnnData object containing marker expression and cell centroids
    marker : str
        Marker name used for thresholding
    scale : tuple or list
        Spatial scale used for the napari points layer
    
    Returns
    -------
    FloatSlider
        Interactive threshold slider
    """

    # Prevent duplicate sliders for the same marker
    if marker in ACTIVE_SLIDERS:
        return ACTIVE_SLIDERS[marker]

    values = np.asarray(adata[:, marker].X).ravel()

    # Define slider range using Log10 expression values
    vmin = max(np.percentile(values, 1), 1e-6)
    vmax = np.max(values)

    log_min = np.log10(vmin)
    log_max = np.log10(vmax)

    slider = FloatSlider(
        value = (log_min + log_max) / 2,
        min=log_min,
        max=log_max, 
        step = (log_max - log_min) / 1000,
        label=f'{marker} threshold'
    )

    save_button = PushButton(text='Save Threshold')

    # Update spatial marker-positive cells whenever slider changes
    def slider_changed(log_value):
        threshold = 10 ** log_value
        update_threshold(viewer, adata, marker, threshold, scale)

    slider.changed.connect(slider_changed)

    # Save current threshold and mask
    def save_marker():
        save_thresholds(adata, marker)

    save_button.clicked.connect(save_marker)

    container = Container(
        widgets = [slider, save_button],
        labels=False
    )

    # Add slider widget to Napari
    if marker not in ACTIVE_DOCKS:
        dock = viewer.window.add_dock_widget(
            container,
            area='right',
            name=f'{marker} log10 threshold'
        )
        ACTIVE_DOCKS[marker] = dock


    ACTIVE_SLIDERS[marker] = slider

    update_threshold(viewer, adata, marker, 10 ** slider.value, scale)

    return slider

def save_thresholds(adata, marker):
    """
    Save the current marker threshold and corresponding cell masks

    Each saved threshold is assigned a version number and stored in the AnnData
    object. Positive and negative cell masks are saved in adata.obs, while threshold
    metadata is stored in adata.uns

    Parameters
    ----------
    adata : AnnData
        AnnData object containing marker expression
    marker : str
        Marker whose current threshold should be saved
    
    Returns
    -------
    None
    """

    slider = ACTIVE_SLIDERS[marker]

    threshold = float(10 ** slider.value)
    log_threshold = float(slider.value)

    values = np.asarray(adata[:, marker].X).ravel()

    # Classify cells based on selected threshold
    binary = values >= threshold

    # Initialize threshold history if needed
    if 'threshold_versions' not in adata.uns:
        adata.uns['threshold_versions'] = {
            'marker': [],
            'version': [],
            'log_threshold': [],
            'threshold': [],
            'n_positive': [],
            'n_negative': []
        }

    storage = adata.uns['threshold_versions']

    # Determine next version number for this marker
    if marker in storage['marker']:
        previous_versions = [
            storage['version'][i]
            for i, m in enumerate(storage['marker'])
            if m == marker
        ]
        version = max(previous_versions) + 1
    else:
        version = 1

    # Save positive and negative masks
    adata.obs[f'{marker}_v{version}_positive'] = binary
    adata.obs[f'{marker}_v{version}_negative'] = ~binary

    # Save threshold metadata
    storage['marker'].append(str(marker))
    storage['version'].append(int(version))
    storage['log_threshold'].append(float(log_threshold))
    storage['threshold'].append(float(threshold))
    storage['n_positive'].append(int(binary.sum()))
    storage['n_negative'].append(int((~binary).sum()))

    print(
        f'{marker} v{version}: '
        f'log10 threshold={log_threshold:.3f},'
        f'threshold={threshold:.3f}, '
        f'positive={binary.sum()}, '
        f'negative={(~binary).sum()}'
    )

def add_celltype_layer(viewer, adata, celltype, scale):
    """
    Add or update Napari layer showing cells of a selected cell type

    Parameters
    ----------
    viewer : napari.Viewer
        Napari viewer used for spatial visualization
    adata : AnnData
        AnnData object containing cell type annotations and centroids
    celltype : str
        Cell type to display
    scale : tuple or list
        Spatial scale used for the Napari points layer
    
    Returns
    -------
    None
    """

    # Select cells belonging to the requested cell type
    mask = adata.obs['celltype'] == celltype

    coords = adata.obs.loc[mask, ['centroid-0', 'centroid-1']].to_numpy()    
    layer_name = celltype

    # Update existing layer or create a new one
    if layer_name in viewer.layers:
        viewer.layers[layer_name].data = coords

    else:
        viewer.add_points(
            coords,
            name=layer_name,
            size=10,
            face_color='red',
            scale=scale
        )

    print(f'{celltype}')