import gzip
import os
import shutil
import tarfile

base = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\data\sp\GSE237183"
tar_path = os.path.join(base, "GSE237183_RAW.tar")
raw_dir = os.path.join(base, "raw")
out_root = os.path.join(base, "samples")
os.makedirs(raw_dir, exist_ok=True)
os.makedirs(out_root, exist_ok=True)

print("Extracting GSE237183_RAW.tar ...")
with tarfile.open(tar_path, "r") as tf:
    members = tf.getnames()
    tf.extractall(raw_dir)

# Identify all unique slice prefixes (GSMxxxxxxx_<sample>)
slices = sorted({
    f.split("_filtered_feature_bc_matrix.h5")[0]
    for f in members if f.endswith("_filtered_feature_bc_matrix.h5")
})
print(f"Found {len(slices)} Visium slices:")
for s in slices:
    print("  -", s)

# Organize each slice into standard 10x Visium folder layout (and gunzip spatial files)
for s in slices:
    short_name = "_".join(s.split("_")[1:])  # drop GSMxxxxxxx_
    sdir = os.path.join(out_root, short_name)
    sp_dir = os.path.join(sdir, "spatial")
    os.makedirs(sp_dir, exist_ok=True)

    # Copy/move h5
    h5_src = os.path.join(raw_dir, f"{s}_filtered_feature_bc_matrix.h5")
    if os.path.exists(h5_src):
        shutil.move(h5_src, os.path.join(sdir, "filtered_feature_bc_matrix.h5"))

    # Gunzip key spatial files into spatial/
    for sp_file in ["scalefactors_json.json", "tissue_lowres_image.png", "tissue_positions_list.csv"]:
        gz_src = os.path.join(raw_dir, f"{s}_{sp_file}.gz")
        dst = os.path.join(sp_dir, sp_file)
        if os.path.exists(gz_src):
            with gzip.open(gz_src, "rb") as fin, open(dst, "wb") as fout:
                shutil.copyfileobj(fin, fout)

print("All slices organized into:", out_root)
