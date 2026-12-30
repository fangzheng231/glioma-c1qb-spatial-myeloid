import gzip
import os
import shutil
import zipfile

base = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\data\sc\GSE162631"
gz_path = os.path.join(base, "GSE162631_raw_counts_matrix.zip.gz")
zip_path = os.path.join(base, "raw_counts_matrix.zip")

print("Decompressing gz -> zip ...")
with gzip.open(gz_path, "rb") as fin, open(zip_path, "wb") as fout:
    shutil.copyfileobj(fin, fout, 1024 * 1024 * 8)

print("Extracting zip ...")
with zipfile.ZipFile(zip_path, "r") as zf:
    names = zf.namelist()
    print("Files inside zip:", names[:30], f"(total={len(names)})")
    zf.extractall(base)

os.remove(zip_path)
print("Done!")
