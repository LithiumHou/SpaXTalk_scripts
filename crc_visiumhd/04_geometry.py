"""Tumor geometry and H&E registration for P1/P2/P5 at 16 um (outside the package).
Geometry follows the CRC report (tumor_boundary.py): on the author 8 um grid, tumor mass = in-tissue bins whose 150 um
neighbourhood is >= 50% author Tumor bins (Periphery == 'Tumor'); signed distance to the mass edge (+ inside, - outside),
measured to the nearest in-tissue bin of the other class; bins within 150 um of the capture extent are flagged.
Alternative geometries for S7E: radius 100/200 um and fraction 0.3/0.7.
Transfer to 16 um by physical position: a 16 um bin is the 2 x 2 block of 8 um bins (array_row // 2, array_col // 2, as in
prep_crc_bin16.py); its distance is the mean over in-tissue sub-bins; flags use any / majority of sub-bins.
The external periphery (author '50 micron') is assigned when >= 2 sub-bins carry that label.
H&E: hires image resampled onto the um coordinates used by the workflow (x = col * 16, y = -row * 16) by an affine fit
between bin centres and their full-resolution pixel positions (tissue_positions.parquet), 4 um per output pixel.
Usage: python -I 01_geometry.py"""
import os, sys
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from config.paths import SPAX_RESULTS, SPAX_DATA, SPAX_DOWNSTREAM, PAPER_CODE
import json, numpy as np, pandas as pd
from scipy import ndimage
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
B = f"{SPAX_DOWNSTREAM}/CRC_Fig6/data"
META = {"P1CRC": f"{SPAX_DATA}/visiumhd_crc/P1CRC_Metadata.parquet",
        "P2CRC": f"{B}/he/P2CRC_Metadata.parquet", "P5CRC": f"{B}/he/P5CRC_Metadata.parquet"}
SETTINGS = {"main": (150, 0.5), "r100_f50": (100, 0.5), "r200_f50": (200, 0.5), "r150_f30": (150, 0.3), "r150_f70": (150, 0.7)}

def disk(r_um, step=8):
    k = int(np.floor(r_um / step)); yy, xx = np.mgrid[-k:k + 1, -k:k + 1]
    return ((xx * step) ** 2 + (yy * step) ** 2 <= r_um ** 2).astype(float)

def geometry(s):
    m = pd.read_parquet(META[s], columns=["barcode", "tissue", "Periphery"])
    rc = m.barcode.str.extract(r"s_008um_(\d+)_(\d+)").astype(int); m["row"] = rc[0]; m["col"] = rc[1]
    m = m[m.tissue.astype(int) == 1].reset_index(drop=True); m["Periphery"] = m.Periphery.astype(str)
    R, C = m.row.max() + 1, m.col.max() + 1
    tis = np.zeros((R, C), bool); tis[m.row, m.col] = True
    tum = np.zeros((R, C), float); tum[m.row, m.col] = (m.Periphery == "Tumor").values
    out = m[["barcode", "row", "col", "Periphery"]].copy()
    for name, (rad, f) in SETTINGS.items():
        K = disk(rad); num = ndimage.convolve(tum, K, mode="constant"); den = ndimage.convolve(tis.astype(float), K, mode="constant")
        mass = tis & (num >= f * np.maximum(den, 1e-9))
        d_in = ndimage.distance_transform_edt(~(tis & ~mass)) * 8      # mass bins: distance to nearest in-tissue non-mass bin
        d_out = ndimage.distance_transform_edt(~mass) * 8              # non-mass bins: distance to nearest mass bin
        d = np.where(mass, d_in, -d_out)
        out[f"dist_{name}"] = d[m.row, m.col]; out[f"mass_{name}"] = mass[m.row, m.col]
    x = m.col * 8.0; y = -m.row * 8.0
    out["edge8"] = ((x - x.min() < 150) | (x.max() - x < 150) | (y - y.min() < 150) | (y.max() - y < 150)).values
    out["b16"] = [f"s_016um_{r // 2:05d}_{c // 2:05d}-1" for r, c in zip(out.row, out.col)]
    g = out.groupby("b16")
    agg = {f"dist_{n}": g[f"dist_{n}"].mean() for n in SETTINGS}
    agg.update({f"mass_{n}": g[f"mass_{n}"].mean() >= 0.5 for n in SETTINGS})
    agg["edge"] = g.edge8.any(); agg["n_sub"] = g.size()
    agg["periph50"] = g.Periphery.apply(lambda v: (v == "50 micron").sum() >= 2)
    agg["author_tumor"] = g.Periphery.apply(lambda v: (v == "Tumor").sum() >= 2)
    res = pd.DataFrame(agg); res.index.name = "cell"; res = res.reset_index()
    print(s, "16 um bins with geometry:", len(res), "mass:", int(res.mass_main.sum()), "edge-flagged:", int(res.edge.sum()))
    return res

def register(s, pdir):
    pos = pd.read_parquet(f"{pdir}/binned_outputs/square_016um/spatial/tissue_positions.parquet")
    pos = pos[pos.in_tissue == 1]
    sf = json.load(open(f"{pdir}/binned_outputs/square_002um/spatial/scalefactors_json.json"))["tissue_hires_scalef"]
    x = pos.array_col.values.astype(float) * 16.0; y = -pos.array_row.values.astype(float) * 16.0
    A = np.c_[x, y, np.ones_like(x)]
    cx, *_ = np.linalg.lstsq(A, pos.pxl_col_in_fullres.values * sf, rcond=None)
    cy, *_ = np.linalg.lstsq(A, pos.pxl_row_in_fullres.values * sf, rcond=None)
    res = np.sqrt(np.mean((A @ cx - pos.pxl_col_in_fullres.values * sf) ** 2 + (A @ cy - pos.pxl_row_in_fullres.values * sf) ** 2))
    img = np.asarray(Image.open(f"{pdir}/binned_outputs/square_002um/spatial/tissue_hires_image.png").convert("RGB"))
    step = 4.0; xs = np.arange(x.min() - 40, x.max() + 40, step); ys = np.arange(y.max() + 40, y.min() - 40, -step)
    XX, YY = np.meshgrid(xs, ys); px = cx[0] * XX + cx[1] * YY + cx[2]; py = cy[0] * XX + cy[1] * YY + cy[2]
    outimg = np.stack([ndimage.map_coordinates(img[..., k].astype(float), [py, px], order=1, cval=255) for k in range(3)], -1)
    Image.fromarray(np.clip(outimg, 0, 255).astype(np.uint8)).save(f"{B}/he/{s}_he_um.png")
    ext = dict(sample=s, xmin=float(xs[0] - step / 2), xmax=float(xs[-1] + step / 2), ymin=float(ys[-1] - step / 2), ymax=float(ys[0] + step / 2),
               um_per_px=step, rms_residual_hires_px=float(res), hires_um_per_px=float(json.load(open(f"{pdir}/binned_outputs/square_002um/spatial/scalefactors_json.json"))["microns_per_pixel"] / sf))
    print(ext); return ext

if __name__ == "__main__":
    import sys; allg = []
    for s in META:
        g = geometry(s); g.insert(0, "sample", s); allg.append(g)
    pd.concat(allg).to_csv(f"{B}/geometry16.csv.gz", index=False)
    exts = []
    for s, p in [("P1CRC", f"{B}/he/P1"), ("P2CRC", f"{B}/he/P2"), ("P5CRC", f"{B}/he/P5")]:
        try: exts.append(register(s, p))
        except FileNotFoundError as e: print("H&E missing for", s, e)
    pd.DataFrame(exts).to_csv(f"{B}/he/he_extent.csv", index=False)
