import anndata as ad
import pandas as pd
import numpy as np
import os
import base64
import tempfile

from PIL import Image

def parse_h5ad_from_contents(contents, filename_hint="uploaded.h5ad"):
    """Parse base64 content from Dash Upload into AnnData."""
    header, content_string = contents.split(",", 1)
    decoded = base64.b64decode(content_string)
    tmp = tempfile.NamedTemporaryFile(suffix=os.path.splitext(filename_hint)[1] or ".h5ad", delete=False)
    try:
        tmp.write(decoded)
        tmp.flush()
        tmp.close()
        adata = ad.read_h5ad(tmp.name)
    finally:
        try:
            os.unlink(tmp.name)
        except Exception:
            pass
    return adata

def adata_to_point_df(adata, obs_prop="cell_type", spatial_key="spatial"):
    """Convert AnnData to a DataFrame for plotting."""
    if spatial_key not in adata.obsm:
        raise KeyError(f"AnnData missing obsm['{spatial_key}']")
    coords = np.asarray(adata.obsm[spatial_key])
    df = pd.DataFrame(coords[:, :2], columns=["x","y"])
    df[obs_prop] = adata.obs[obs_prop].values if obs_prop in adata.obs else ["<missing>"] * adata.n_obs
    df["cell_id"] = adata.obs_names
    return df


def crop_histology_image(adata, sample_id=None, image_key="hires", margin=0):
    # Pick sample_id if not specified
    if sample_id is None:
        sample_id = list(adata.uns["spatial"].keys())[0]

    # Get spatial coordinates and scale
    coords = adata.obsm["spatial"]
    scale = adata.uns["spatial"][sample_id]["scalefactors"][f"tissue_{image_key}_scalef"]

    # Compute bounding box in pixel space
    x1, y1 = np.nanmin(coords, axis=0)
    x2, y2 = np.nanmax(coords, axis=0)

    # Convert to image pixel coordinates
    x1 = int(np.floor(x1 * scale)) - margin
    y1 = int(np.floor(y1 * scale)) - margin
    x2 = int(np.ceil(x2 * scale)) + margin
    y2 = int(np.ceil(y2 * scale)) + margin

    # Get image and crop
    img = adata.uns["spatial"][sample_id]["images"][image_key]
    if isinstance(img, np.ndarray):
        img = Image.fromarray((img * 255).astype(np.uint8) if img.max() <= 1 else img)

    cropped = img.crop((x1, y1, x2, y2))
    return cropped

def detect_he_image(adata, version="raw"):
    """
    Detect H&E image in adata.uns["spatial"] if present (common in 10x Visium)
    Returns the image if found, else None.
    """
    spatial = adata.uns.get("spatial", {})
    for key in spatial:
        img_dict = spatial[key].get("images", {})
        if version == "raw" and "raw" in img_dict:
            return adata.uns["spatial"][key]["images"]["raw"]
        if version == "hires" and "hires" in img_dict:
            return crop_histology_image(adata, sample_id=key, image_key="hires")
        if version == "lowres" and "lowres" in img_dict:
            return crop_histology_image(adata, sample_id=key, image_key="lowres")
    return None

def read_image_file(filepath):
    """Return base64-encoded image for Dash."""
    with open(filepath, "rb") as f:
        encoded = base64.b64encode(f.read()).decode()
    return "data:image/png;base64," + encoded