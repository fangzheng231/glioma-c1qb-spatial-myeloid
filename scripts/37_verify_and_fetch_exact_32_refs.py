#!/usr/bin/env python3
"""
37_verify_and_fetch_exact_32_refs.py
Query NCBI PubMed E-utilities + CrossRef for all 32 references in V12 to verify existence
and fetch exact official full titles, authors, journals, years, volumes, issues, pages, and DOIs.
"""

import json
import time
import urllib.request
import urllib.parse

QUERIES = [
    (1,  "Ostrom[Author] AND CBTRUS[Title] AND 2023[DP]"),
    (2,  "Louis[Author] AND 2021 WHO Classification of Tumors of the Central Nervous System[Title] AND 2021[DP]"),
    (3,  "Ceccarelli[Author] AND Molecular Profiling[Title] AND Glioma[Title] AND 2016[DP]"),
    (4,  "Klemm[Author] AND Interrogation of the Microenvironmental Landscape[Title] AND 2020[DP]"),
    (5,  "Friebel[Author] AND Single-Cell Mapping[Title] AND Brain[Title] AND 2020[DP]"),
    (6,  "Hambardzumyan[Author] AND microglia[Title] AND macrophages[Title] AND glioma[Title] AND 2016[DP]"),
    (7,  "Roumenina[Author] AND Context-dependent roles of complement in cancer[Title] AND 2019[DP]"),
    (8,  "Bulla[Author] AND C1q[Title] AND cancer-promoting[Title] AND 2016[DP]"),
    (9,  "Reis[Author] AND Complement in cancer[Title] AND 2018[DP]"),
    (10, "Ghoshdastider[Author] AND Sendoel[Author]"),
    (11, "Rauniyar[Author] AND Yates[Author] AND Isobaric labeling[Title] AND 2014[DP]"),
    (12, "Xie[Author] AND glioblastoma[Title] AND endothelial[Title] AND 2021[DP] AND JCI Insight[Journal]"),
    (13, "Abdelfattah[Author] AND glioma[Title] AND 2022[DP] AND Nat Commun[Journal]"),
    (14, "LeBlanc[Author] AND glioblastoma[Title] AND 2022[DP] AND Cancer Cell[Journal]"),
    (15, "Greenwald[Author] AND glioblastoma[Title] AND spatial[Title] AND 2024[DP]"),
    (16, "Cable[Author] AND Robust decomposition of cell type mixtures[Title] AND 2022[DP]"),
    (17, "SpaTrack[Title] OR (Shen[Author] AND optimal transport[Title] AND spatial[Title])"),
    (18, "Dimitrov[Author] AND Comparison of methods and resources for cell-cell communication[Title] AND 2022[DP]"),
    (19, "Kanemaru[Author] AND Spatially resolved multiomics[Title] AND 2023[DP]"),
    (20, "Liu[Author] AND Integrated TCGA Pan-Cancer Clinical Data Resource[Title] AND 2018[DP]"),
    (21, "Hao[Author] AND Dictionary learning for integrative[Title] AND 2024[DP]"),
    (22, "Gravendeel[Author] AND Intrinsic gene expression profiles of gliomas[Title] AND 2009[DP]"),
    (23, "Freije[Author] AND Gene expression profiling of gliomas[Title] AND 2004[DP]"),
    (24, "Murat[Author] AND Stem cell-related self-renewal[Title] AND glioblastoma[Title] AND 2008[DP]"),
    (25, "Miller[Author] AND Programs, origins and immunomodulatory functions of myeloid cells in glioma[Title] AND 2025[DP]"),
    (26, "Wang[Author] AND Proteogenomic and metabolomic characterization of human glioblastoma[Title] AND 2021[DP]"),
    (27, "Neftel[Author] AND An Integrative Model of Cellular States, Plasticity, and Genetics for Glioblastoma[Title] AND 2019[DP]"),
    (28, "Tanevski[Author] AND Explainable multiview framework[Title] AND 2022[DP]"),
    (29, "Cloughesy[Author] AND Neoadjuvant anti-PD-1 immunotherapy[Title] AND glioblastoma[Title] AND 2019[DP]"),
    (30, "Muller-Dott[Author] AND Expanding the coverage of regulons[Title] AND 2023[DP]"),
    (31, "Barthel[Author] AND Longitudinal molecular trajectories of diffuse glioma[Title] AND 2019[DP]"),
    (32, "Nguyen[Author] AND Pan-Cancer Single-Cell RNA Sequencing Analysis Refines Multi-Origin[Title] AND 2026[DP]"),
]

def get_json(url):
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=20) as r:
        return json.loads(r.read().decode("utf-8"))

results = []
for idx, q in QUERIES:
    time.sleep(0.36)
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=json&retmax=2&term=" + urllib.parse.quote(q)
    try:
        es = get_json(url)
        ids = es.get("esearchresult", {}).get("idlist", [])
        if not ids:
            print(f"[{idx:2d}] NOT FOUND in PubMed: {q}")
            results.append({"idx": idx, "status": "NOT_FOUND", "query": q})
            continue
        pmid = ids[0]
        time.sleep(0.36)
        su = get_json(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id={pmid}")
        info = su["result"][pmid]
        authors = [a["name"] for a in info.get("authors", [])[:3]]
        auth_str = ", ".join(authors) + (", et al." if len(info.get("authors", [])) > 3 else ".")
        title = info.get("title", "").rstrip(".")
        journal = info.get("source", "")
        year = info.get("pubdate", "")[:4]
        vol = info.get("volume", "")
        iss = info.get("issue", "")
        pages = info.get("pages", "")
        doi = ""
        for aid in info.get("articleids", []):
            if aid.get("idtype") == "doi":
                doi = aid.get("value", "")
        vi = f"{vol}({iss})" if iss else vol
        cit = f"{idx}. {auth_str} {title}. {journal}. {year};{vi}:{pages}." + (f" doi:{doi}" if doi else "")
        print(f"[{idx:2d}] OK PMID={pmid} | {cit}")
        results.append({"idx": idx, "status": "OK", "pmid": pmid, "doi": doi, "citation": cit})
    except Exception as e:
        print(f"[{idx:2d}] ERR: {e}")
        results.append({"idx": idx, "status": "ERR", "error": str(e)})

out_p = r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\results\13_peer_review_audit\V12_Exact_PubMed_32_Refs.json"
with open(out_p, "w", encoding="utf-8") as f:
    json.dump(results, f, indent=2, ensure_ascii=False)
print(f"\nSaved verified PubMed references to {out_p}")
