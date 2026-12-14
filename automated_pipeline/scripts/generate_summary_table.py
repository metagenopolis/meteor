#!/usr/bin/env python3
"""
Compile un tableau recapitulatif multi-echantillons a partir des sorties Meteor :
- mapping (census_stage_1.json) : reads, taux d'alignement, taux de comptage final
- profilage taxonomique (msp.tsv.xz) : nombre d'especes detectees, top espece

Usage :
    python3 generate_summary_table.py --mapping-dir mapping_output_filtered_all \
                                       --profile-dir profile_output_filtered_all \
                                       --samples ERR527007 ERR527008 ERR527011 ... \
                                       --output resultats_resume.tsv

Sans --samples, le script detecte automatiquement tous les sous-dossiers
presents dans --mapping-dir.
"""
import argparse
import json
import subprocess
from pathlib import Path

import pandas as pd


def find_census_stage_1(mapping_dir: Path, sample: str) -> Path | None:
    matches = list((mapping_dir / sample).glob("*_census_stage_1.json"))
    return matches[0] if matches else None


def read_mapping_stats(mapping_dir: Path, sample: str) -> dict:
    census_path = find_census_stage_1(mapping_dir, sample)
    if census_path is None:
        return {"mapping_status": "absent"}
    with open(census_path) as f:
        data = json.load(f)
    mapping = data.get("mapping", {})
    counting = data.get("counting", {})
    return {
        "mapping_status": "ok",
        "total_reads": mapping.get("total_read_count"),
        "mapped_reads": mapping.get("mapped_reads"),
        "overall_alignment_rate": mapping.get("overall_alignment_rate"),
        "counted_reads": counting.get("counted_reads"),
        "final_mapping_rate": counting.get("final_mapping_rate"),
        "database_type": mapping.get("database_type"),
        "reference_name": mapping.get("reference_name"),
    }


def read_msp_stats(profile_dir: Path, sample: str) -> dict:
    msp_files = list((profile_dir / sample).glob("*_msp.tsv.xz"))
    if not msp_files:
        return {"profiling_status": "absent"}
    df = pd.read_csv(msp_files[0], sep="\t", compression="xz")
    detected = df[df["value"] > 0]
    if detected.empty:
        return {"profiling_status": "ok", "nb_especes_detectees": 0}
    top = detected.sort_values("value", ascending=False).iloc[0]
    return {
        "profiling_status": "ok",
        "nb_especes_detectees": len(detected),
        "top_msp_id": top["msp_name"],
        "top_msp_abondance": round(float(top["value"]), 2),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mapping-dir", required=True, type=Path)
    parser.add_argument("--profile-dir", required=True, type=Path)
    parser.add_argument("--samples", nargs="*", default=None)
    parser.add_argument("--output", default="resultats_resume.tsv")
    args = parser.parse_args()

    if args.samples:
        samples = args.samples
    else:
        samples = sorted(p.name for p in args.mapping_dir.iterdir() if p.is_dir())

    rows = []
    for sample in samples:
        row = {"echantillon": sample}
        row.update(read_mapping_stats(args.mapping_dir, sample))
        row.update(read_msp_stats(args.profile_dir, sample))
        rows.append(row)

    df = pd.DataFrame(rows)
    df.to_csv(args.output, sep="\t", index=False)

    print(f"Tableau recapitulatif ecrit dans {args.output}\n")
    print(df.to_string(index=False))


if __name__ == "__main__":
    main()
