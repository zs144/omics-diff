# %%
import anndata
import sys
sys.path.append("/Users/zionshane/Develop/omics-diff/omics_diff")

from utils.io import adata_to_point_df
# %%
adata_fp = f"/Users/zionshane/Develop/omics-diff/data/crop1100-1/STHD/output_adata.h5ad"
adata = anndata.read_h5ad(adata_fp)
adata
# %%
df = adata_to_point_df(adata, obs_prop="cell_type", spatial_key="spatial")
# %%
