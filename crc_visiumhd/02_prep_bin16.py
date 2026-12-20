"""Export Visium HD CRC 16 um bins (in tissue) with author 8 um RCTD labels aggregated (prototype).
Each 16 um bin = 2 x 2 8 um bins (array_row // 2, array_col // 2; checked against pixel centres).
Label: coarse group of the singlet 8 um bins; a group needs >= 2 of the 4 sub-bins and more than any other group,
otherwise 'Unassigned'. Coordinates x = col * 16, y = -row * 16 (um). Usage: SRC OUT SAMPLE META"""
import sys, os, json, numpy as np, pandas as pd, h5py, scipy.sparse as sp, scipy.io
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
SRC, OUT, SAMPLE, META = sys.argv[1:5]; os.makedirs(OUT, exist_ok=True)
GROUP = {"Tumor I": "Tumor", "Tumor II": "Tumor", "Tumor III": "Tumor", "Tumor IV": "Tumor", "Tumor V": "Tumor",
         "Goblet": "Epithelium", "Enterocyte": "Epithelium", "Epithelial": "Epithelium", "Tuft": "Epithelium", "Neuroendocrine": "Epithelium",
         "CAF": "Fibroblasts", "Fibroblast": "Fibroblasts", "Myofibroblast": "Fibroblasts", "Proliferating Fibroblast": "Fibroblasts", "Vascular Fibroblast": "Fibroblasts",
         "Macrophage": "Macrophages", "Proliferating Macrophages": "Macrophages", "Endothelial": "Endothelial", "Lymphatic Endothelial": "Endothelial",
         "vSM": "SmoothMuscle", "Pericytes": "SmoothMuscle", "Smooth Muscle": "SmoothMuscle", "Unknown III (SM)": "SmoothMuscle", "SM Stress Response": "SmoothMuscle",
         "CD4 T cell": "T_NK", "CD8 T cell": "T_NK", "NK": "T_NK", "Proliferating Immune II": "T_NK", "Mature B": "B_Plasma", "Memory B": "B_Plasma", "Plasma": "B_Plasma",
         "Neutrophil": "Myeloid_other", "mRegDC": "Myeloid_other", "cDC I": "Myeloid_other", "pDC": "Myeloid_other", "Mast": "Myeloid_other",
         "Enteric Glial": "Glia", "Adipocyte": "Adipocyte"}
with h5py.File(os.path.join(SRC, "binned_outputs/square_016um/filtered_feature_bc_matrix.h5")) as f:
    g = f["matrix"]; X = sp.csc_matrix((g["data"][:], g["indices"][:], g["indptr"][:]), shape=tuple(g["shape"][:]))
    bc = g["barcodes"][:].astype(str); names = g["features/name"][:].astype(str); ft = g["features/feature_type"][:].astype(str)
keep = ft == "Gene Expression"; X = X[keep]; names = names[keep]
seen = {}; uniq = []
for n in names: k = seen.get(n, 0); uniq.append(n if k == 0 else f"{n}.{k}"); seen[n] = k + 1
m8 = pd.read_parquet(META, columns=["barcode", "DeconvolutionClass", "DeconvolutionLabel1"])
rc8 = m8.barcode.str.extract(r"s_008um_(\d+)_(\d+)").astype(int)
m8["b16"] = [f"s_016um_{r // 2:05d}_{c // 2:05d}-1" for r, c in zip(rc8[0], rc8[1])]
m8["grp"] = m8.DeconvolutionLabel1.where(m8.DeconvolutionClass == "singlet").map(GROUP)
cnt = m8.dropna(subset=["grp"]).groupby(["b16", "grp"]).size().unstack(fill_value=0)
top = cnt.max(axis=1); second = cnt.apply(lambda r: np.sort(r.values)[-2] if len(r) > 1 else 0, axis=1)
lab = pd.Series(np.where((top >= 2) & (top > second), cnt.idxmax(axis=1), "Unassigned"), index=cnt.index)
ct = pd.Series(bc).map(lab).fillna("Unassigned").values
rc = pd.Series(bc).str.extract(r"s_016um_(\d+)_(\d+)").astype(int).values
scipy.io.mmwrite(os.path.join(OUT, "exp_data.mtx"), X.tocoo(), field="integer")
open(os.path.join(OUT, "genes.txt"), "w").write("\n".join(uniq) + "\n"); open(os.path.join(OUT, "cells.txt"), "w").write("\n".join(bc) + "\n")
pd.DataFrame({"cell": bc, "x": rc[:, 1] * 16.0, "y": -rc[:, 0] * 16.0}).to_csv(os.path.join(OUT, "meta.csv"), index=False)
pd.DataFrame({"cell": bc, "celltype0": ct}).to_csv(os.path.join(OUT, "celltypes.csv"), index=False)
json.dump({"sample": SAMPLE, "disease": "CRC", "units": int(X.shape[1]), "genes": int(X.shape[0]), "bin_um": 16,
           "celltype0": pd.Series(ct).value_counts().to_dict()}, open(os.path.join(OUT, "qc.json"), "w"), indent=1)
print(SAMPLE, X.shape, pd.Series(ct).value_counts().head(8).to_dict())
