import pandas as pd

# Table d'abondance
msp_abund = pd.read_csv("msp_decompresse.tsv", sep="\t")

# Taxonomie
taxo = pd.read_feather("/home/ubuntu/data/cloud4sams/homo_sapiens_gut_catalogue/hs_10_4_gut/database/hs_10_4_gut_1990MSPs_gtdb_r226.feather")

# Jointure
result = msp_abund.merge(taxo, left_on="msp_name", right_on="msp_name", how="left")

# Garder les colonnes utiles, trier par abondance
result = result[["msp_name", "value", "phylum", "genus", "species"]]
result = result.sort_values("value", ascending=False)

result.to_csv("msp_avec_taxonomie.tsv", sep="\t", index=False)
print(result.head(20))
