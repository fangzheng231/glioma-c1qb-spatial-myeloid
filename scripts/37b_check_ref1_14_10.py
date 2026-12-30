import json, re, urllib.request, urllib.parse
for tag, q in [
    ("Ref1", "Ostrom[Author] AND CBTRUS[Title] AND 2023[DP] AND Neuro Oncol[Journal]"),
    ("Ref14", "LeBlanc[Author] AND glioblastoma[Title] AND 2022[DP]")
]:
    es = json.loads(urllib.request.urlopen("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmode=json&retmax=3&term=" + urllib.parse.quote(q)).read())
    for pmid in es["esearchresult"]["idlist"][:2]:
        su = json.loads(urllib.request.urlopen(f"https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esummary.fcgi?db=pubmed&retmode=json&id={pmid}").read())["result"][pmid]
        auth = ", ".join([a["name"] for a in su["authors"][:3]]) + ", et al."
        doi = next((x["value"] for x in su.get("articleids", []) if x.get("idtype") == "doi"), "")
        print(f"{tag} PMID={pmid}: {auth} {su['title']} {su['source']}. {su['pubdate'][:4]};{su['volume']}({su['issue']}):{su['pages']}. doi:{doi}")
txt = open(r"C:\Users\Adrien\.gemini\antigravity\scratch\glioma_c1qb_scRNA\scripts\29_build_manuscript_v12_final_locked.py", encoding="utf-8").read()
print("Occurrences of 10 in brackets:", re.findall(r"\[[^\]]*\b10\b[^\]]*\]", txt))
