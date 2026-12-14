import pandas as pd

redondance = pd.read_csv("redondance_fonctionnelle.tsv", sep="\t")
ko_ref = pd.read_csv("kegg_ko_list.tsv", sep="\t", header=None, names=["ko", "nom"])
ko_ref["ko"] = ko_ref["ko"].str.replace("ko:", "", regex=False)

result = redondance.merge(ko_ref, on="ko", how="left")
result = result.sort_values("nb_especes_distinctes", ascending=False)
result.to_csv("redondance_fonctionnelle_avec_noms.tsv", sep="\t", index=False)
print(result.head(20))
