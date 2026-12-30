import os
import gzip
import json
import urllib.request
import pandas as pd

BASE_DIR = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA"
DATA_DIR = os.path.join(BASE_DIR, "data", "external_phase3")
HEADERS = {"User-Agent": "Mozilla/5.0", "Content-Type": "application/json", "Accept": "application/json"}

# --- 1. Inspect GSE121810 metadata and expression sheet ---
print("=== [1/2] Inspecting GSE121810 ===")
mat_path = os.path.join(DATA_DIR, "GSE121810_series_matrix.txt.gz")
with gzip.open(mat_path, "rt", errors="ignore") as f:
    for line in f:
        if line.startswith("!Sample_title") or line.startswith("!Sample_geo_accession") or line.startswith("!Sample_characteristics_ch1"):
            print(" ", line.strip()[:220])

xlsx_path = os.path.join(DATA_DIR, "GSE121810_Prins.PD1NeoAdjv.Jul2018.HUGO.PtID.xlsx")
xl = pd.ExcelFile(xlsx_path)
print("GSE121810 Excel sheets:", xl.sheet_names)
df_gse = xl.parse(xl.sheet_names[0])
print("GSE121810 shape:", df_gse.shape)
print("GSE121810 columns:", list(df_gse.columns)[:15])
print(df_gse.head(3).iloc[:, :8])

# --- 2. Fetch CPTAC-GBM (gbm_cptac_2021) clinical + Protein + mRNA for our gene panel ---
print("\n=== [2/2] Fetching CPTAC-GBM clinical + Protein + mRNA ===")
def api_get(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0", "Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.loads(r.read().decode())

def api_post(url, payload):
    data = json.dumps(payload).encode("utf-8")
    req = urllib.request.Request(url, data=data, headers=HEADERS, method="POST")
    with urllib.request.urlopen(req, timeout=90) as r:
        return json.loads(r.read().decode())

# Clinical data (patient + sample)
clin_pat = api_get("https://www.cbioportal.org/api/studies/gbm_cptac_2021/clinical-data?clinicalDataType=PATIENT")
clin_smp = api_get("https://www.cbioportal.org/api/studies/gbm_cptac_2021/clinical-data?clinicalDataType=SAMPLE")
pat_df = pd.DataFrame(clin_pat).pivot(index="patientId", columns="clinicalAttributeId", values="value")
smp_df = pd.DataFrame(clin_smp).pivot(index="sampleId", columns="clinicalAttributeId", values="value")
samples_meta = pd.DataFrame(api_get("https://www.cbioportal.org/api/studies/gbm_cptac_2021/samples"))
clin_merged = samples_meta[["sampleId", "patientId"]].merge(smp_df, on="sampleId", how="left").merge(pat_df, on="patientId", how="left")
clin_merged.to_csv(os.path.join(DATA_DIR, "CPTAC_GBM_clinical.csv"), index=False)
print(f"Saved CPTAC_GBM_clinical.csv: {clin_merged.shape}")
print("CPTAC clinical columns:", [c for c in clin_merged.columns if any(k in c.upper() for k in ["OS", "SURV", "SUBTYPE", "IDH", "AGE", "SEX", "STEROID", "DEX", "GRADE", "MGMT", "IMMUNE", "TUMOR"])])

# Gene panel (~170 genes)
PANEL_GENES = sorted(set([
    # 7 Myeloid funnel candidates + complement + TAM/Mg markers
    "C1QB", "C1QA", "C1QC", "C3", "C1R", "C1S", "APOC1", "TYMP", "SERPINA1", "LYZ", "ITGAM", "ITGB2",
    "CD163", "TREM2", "APOE", "SPP1", "FOLR2", "FCGR1A", "CD74", "GPNMB", "MRC1", "VSIG4", "CSF1R",
    "P2RY12", "TMEM119", "CX3CR1", "GPR34", "OLFML3", "AIF1", "CD68", "CD14", "HLA-DRA", "HLA-DPA1",
    "S100A8", "S100A9", "VCAN", "CD93", "LAIR1", "LRP1", "C1QBP", "LGALS9", "HAVCR2", "CCL2", "CCR2",
    # TFs
    "SPI1", "MAF", "MAFB", "IRF8", "IRF5", "IRF7", "CEBPB", "CEBPD", "STAT3", "HIF1A", "PPARG", "NR3C1",
    # Glucocorticoid / Dexamethasone markers
    "FKBP5", "TSC22D3", "DUSP1", "ZBTB16", "PER1", "SGK1", "ERRFI1",
    # Neftel MES1
    "CHI3L1", "ANXA2", "ANXA1", "CD44", "VIM", "MT2A", "NAMPT", "EFEMP1", "SOD2", "IFITM3", "TIMP1",
    "A2M", "S100A11", "S100A10", "FN1", "LGALS1", "S100A4", "EMP3", "SERPINE1", "WWTR1", "PLAU", "PDPN", "TNC", "NNMT", "COL1A2", "COL1A1",
    # Neftel MES2 / Hypoxia
    "HILPDA", "ADM", "DDIT3", "NDRG1", "ENO2", "AKAP12", "SQSTM1", "LDHA", "BNIP3", "VEGFA", "ENO1", "PGK1", "SLC2A1", "P4HA1", "CA9", "HK2", "PDK1",
    # Neftel AC
    "CST3", "S100B", "SLC1A3", "HOPX", "MT3", "SPARCL1", "MLC1", "GFAP", "FABP7", "BCAN", "SPARC", "AQP4", "PTPRZ1", "CLU", "ATP1A2", "ALDOC", "GJA1", "NDRG2",
    # Neftel OPC
    "PLP1", "OLIG1", "OLIG2", "OMG", "APOD", "SIRT2", "TNR", "THY1", "VCAN", "CNP", "PDGFRA", "CSPG4", "SOX10", "DLL3",
    # Neftel NPC
    "SOX4", "TUBB3", "HES6", "CD24", "STMN1", "STMN2", "DCX", "MLLT11", "SOX11", "MAP2", "TUBA1A", "SYT1",
    # T-cell cytotoxicity / exhaustion / checkpoints
    "CD8A", "CD8B", "CD3D", "CD3E", "GZMA", "GZMB", "PRF1", "IFNG", "CXCL9", "CXCL10", "PDCD1", "CD274", "PDCD1LG2", "CTLA4", "LAG3", "TIGIT", "TOX", "FOXP3"
]))

# Map HUGO symbols to Entrez IDs via cBioPortal
genes_resp = api_post("https://www.cbioportal.org/api/genes/fetch?geneIdType=HUGO_GENE_SYMBOL", PANEL_GENES)
sym_to_entrez = {g["hugoGeneSymbol"]: g["entrezGeneId"] for g in genes_resp}
entrez_to_sym = {g["entrezGeneId"]: g["hugoGeneSymbol"] for g in genes_resp}
entrez_ids = list(sym_to_entrez.values())
print(f"Mapped {len(entrez_ids)}/{len(PANEL_GENES)} panel genes to Entrez IDs.")

sample_ids = clin_merged["sampleId"].tolist()

for prof_id, out_name in [
    ("gbm_cptac_2021_protein_quantification", "CPTAC_GBM_protein_panel.csv"),
    ("gbm_cptac_2021_mrna", "CPTAC_GBM_mrna_panel.csv"),
]:
    mol_data = api_post(
        f"https://www.cbioportal.org/api/molecular-profiles/{prof_id}/molecular-data/fetch",
        {"sampleIds": sample_ids, "entrezGeneIds": entrez_ids}
    )
    mdf = pd.DataFrame(mol_data)
    if len(mdf) > 0:
        mdf["gene"] = mdf["entrezGeneId"].map(entrez_to_sym)
        piv = mdf.pivot_table(index="sampleId", columns="gene", values="value", aggfunc="mean")
        piv.to_csv(os.path.join(DATA_DIR, out_name))
        print(f"Saved {out_name}: {piv.shape} (C1QB present: {'C1QB' in piv.columns})")
    else:
        print(f"WARNING: No data returned for {prof_id}")
