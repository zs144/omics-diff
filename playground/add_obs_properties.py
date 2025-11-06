# %%
import anndata
import pandas as pd

model_name = "SemiSeg/v5/v5.5_t1/cellpose_sam"
# model_name = "STHD"
adata_fp = "/Users/zionshane/Develop/omics-diff/data/crop1100-1/crop_adata.h5ad"
pdata_fp = f"/Users/zionshane/Develop/omics-diff/data/crop1100-1/{model_name}/_pdata.tsv"
# %%
adata = anndata.read_h5ad(adata_fp)
# %%
pdata = pd.read_csv(pdata_fp, sep="\t", index_col=0)
pdata
# %%
# add pdata as obs properties to adata with the name f"{model_name}_pred_ct"
# adata.obs[f"cell_type"] = pdata["STHD_pred_ct"]
adata.obs[f"cell_type"] = pdata["pred_ct"]
# %%
# add a new image to the first entry in adata.uns["spatial"] with key "raw"
import skimage
image_fp = f"/Users/zionshane/Develop/omics-diff/data/crop1100-1/h&e_crop1100-1.png"
img = skimage.io.imread(image_fp)
sample_id = list(adata.uns["spatial"].keys())[0]
adata.uns["spatial"][sample_id]["images"]["raw"] = img
# %%
# svae the output adata
output_adata_fp = f"/Users/zionshane/Develop/omics-diff/data/crop1100-1/{model_name}/output_adata.h5ad"
adata.write_h5ad(output_adata_fp)
# %%
