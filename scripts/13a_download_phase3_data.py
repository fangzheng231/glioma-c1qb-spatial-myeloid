import os
import json
import gzip
import urllib.request
import pandas as pd

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
DATA_DIR = os.path.join(BASE_DIR, "data", "external_phase3")
os.makedirs(DATA_DIR, exist_ok=True)

HEADERS = {"User-Agent": "Mozilla/5.0"}

def fetch_url(url, out_path=None, timeout=60):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        data = resp.read()
    if out_path:
        with open(out_path, "wb") as f:
            f.write(data)
    return data

# 1. GSE121810 (Cloughesy et al. Nature Medicine 2019: GBM neoadjuvant vs adjuvant anti-PD-1)
print("=== [1/2] Checking GSE121810 on NCBI GEO FTP ===")
gse_matrix_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE121nnn/GSE121810/matrix/GSE121810_series_matrix.txt.gz"
gse_suppl_url = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE121nnn/GSE121810/suppl/"

try:
    mat_path = os.path.join(DATA_DIR, "GSE121810_series_matrix.txt.gz")
    if not os.path.exists(mat_path):
        fetch_url(gse_matrix_url, mat_path)
    print(f"Downloaded GSE121810 series_matrix: {os.path.getsize(mat_path):,} bytes")
    # Inspect suppl directory listing
    suppl_html = fetch_url(gse_suppl_url).decode("utf-8", errors="ignore")
    import re
    files = re.findall(r'href="(GSE121810[^"]+)"', suppl_html)
    print("GSE121810 suppl files:", files)
    for fn in files:
        if any(ext in fn.lower() for ext in [".txt", ".csv", ".tsv", ".xlsx", ".xls", ".gz"]):
            if not fn.endswith(".tar"):
                out_f = os.path.join(DATA_DIR, fn)
                if not os.path.exists(out_f):
                    fetch_url(gse_suppl_url + fn, out_f)
                print(f"  Downloaded suppl: {fn} ({os.path.getsize(out_f):,} bytes)")
except Exception as e:
    print("GSE121810 error:", e)

# 2. CPTAC-GBM (gbm_cptac_2021) via cBioPortal REST API
print("\n=== [2/2] Checking CPTAC-GBM (gbm_cptac_2021) on cBioPortal API ===")
try:
    profs = json.loads(fetch_url("https://www.cbioportal.org/api/studies/gbm_cptac_2021/molecular-profiles").decode())
    for p in profs:
        print(f"  Profile: {p['molecularProfileId']} | type={p['molecularAlterationType']} | name={p['name']}")
    samples = json.loads(fetch_url("https://www.cbioportal.org/api/studies/gbm_cptac_2021/samples").decode())
    print(f"  Total samples in gbm_cptac_2021: {len(samples)}")
except Exception as e:
    print("cBioPortal error:", e)
