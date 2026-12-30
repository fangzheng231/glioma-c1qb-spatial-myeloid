import os
import zipfile

src_dir = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\data\sc\GSE162631\raw_counts_matrix"
out_dir = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\data\sc\GSE162631\samples"
os.makedirs(out_dir, exist_ok=True)

for fname in sorted(os.listdir(src_dir)):
    if not fname.endswith(".zip"):
        continue
    sample = fname[:-4]
    zpath = os.path.join(src_dir, fname)
    with zipfile.ZipFile(zpath, "r") as zf:
        names = zf.namelist()
        print(f"{sample}: {names}")
        target = os.path.join(out_dir, sample)
        os.makedirs(target, exist_ok=True)
        for member in names:
            if member.endswith("/") or "__MACOSX" in member:
                continue
            bname = os.path.basename(member)
            with zf.open(member) as fin, open(os.path.join(target, bname), "wb") as fout:
                fout.write(fin.read())
print("All GSE162631 samples unpacked!")
