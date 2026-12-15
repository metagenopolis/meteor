# -*- coding: utf-8 -*-
#    This program is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
#    This program is distributed in the hope that it will be useful,
#    but WITHOUT ANY WARRANTY; without even the implied warranty of
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#    GNU General Public License for more details.
#    A copy of the GNU General Public License is available at
#    http://www.gnu.org/licenses/gpl-3.0.html

"""Test merging main object"""

# pylint: disable=redefined-outer-name
from ..session import Component
from ..merging import Merging
from pathlib import Path
import pytest
import pandas as pd
import shutil
import json


@pytest.fixture
def merging_profiles(datadir: Path, tmp_path: Path) -> Merging:
    meteor = Component
    meteor.profile_dir = datadir / "profiles"
    meteor.merging_dir = tmp_path
    meteor.ref_dir = datadir / "ref_dir"
    return Merging(
        meteor=meteor,
        prefix="my_test",
        min_msp_abundance=0.0,
        min_msp_occurrence=0,
        remove_sample_with_no_msp=False,
        output_mpa=False,
        mpa_taxonomic_level=None,
        output_biom=False,
        output_gene_matrix=True,
    )


# @pytest.fixture
# def merging_mapping(datadir: Path, tmp_path: Path) -> Merging:
#     meteor = Component
#     meteor.profile_dir = datadir / "mapping"
#     return Merging(meteor=meteor, output=tmp_path, prefix="my_test", fast=False)


@pytest.fixture
def merging_fast(datadir: Path, tmp_path: Path) -> Merging:
    meteor = Component
    meteor.profile_dir = datadir / "profiles"
    meteor.merging_dir = tmp_path
    meteor.ref_dir = datadir / "ref_dir"
    return Merging(
        meteor=meteor,
        prefix="my_test",
        min_msp_abundance=0.0,
        min_msp_occurrence=0,
        remove_sample_with_no_msp=False,
        output_mpa=False,
        mpa_taxonomic_level=None,
        output_biom=False,
        output_gene_matrix=False,
    )


# def test_extract_census_stage_1(merging_mapping: Merging) -> None:
#     all_census = list(
#         Path(merging_mapping.meteor.profile_dir).glob("**/*census_stage_*.json")
#     )
#     all_census_stages = merging_mapping.extract_census_stage(all_census)
#     assert all_census_stages == [1, 1, 1]


# def test_extract_census_stage_2(merging_profiles: Merging) -> None:
#     all_census = list(
#         Path(merging_profiles.meteor.profile_dir).glob("**/*census_stage_*.json")
#     )
#     all_census_stages = merging_profiles.extract_census_stage(all_census)
#     assert all_census_stages == [2, 2, 2]


def test_find_files_to_merge(merging_profiles: Merging) -> None:
    path_dict = {
        "sample1": merging_profiles.meteor.profile_dir / "sample1",
        "sample2": merging_profiles.meteor.profile_dir / "sample2",
        "sample3": merging_profiles.meteor.profile_dir / "sample3",
    }
    list_files = merging_profiles.find_files_to_merge(path_dict, "_genes.tsv.xz")
    assert list_files == {
        "sample1": merging_profiles.meteor.profile_dir
        / "sample1"
        / "sample1_genes.tsv.xz",
        "sample2": merging_profiles.meteor.profile_dir
        / "sample2"
        / "sample2_genes.tsv.xz",
        "sample3": merging_profiles.meteor.profile_dir
        / "sample3"
        / "sample3_genes.tsv.xz",
    }


def test_extract_json_info(merging_profiles: Merging) -> None:
    config = {}
    input_json = (
        merging_profiles.meteor.profile_dir / "sample1" / "sample1_census_stage_2.json"
    )
    with open(input_json, "rt", encoding="UTF-8") as json_data:
        config = json.load(json_data)
    info = merging_profiles.extract_json_info(
        config,
        param_dict={
            "profiling_parameters": ["msp_filter", "modules_def"],
            "mapping": ["mapping_file"],
        },
    )
    assert info == {
        "msp_filter": 0.1,
        "modules_def": "modules_definition.tsv",
        "mapping_file": "sample1.sam",
    }


def test_compare(merging_profiles: Merging) -> None:
    # Fetch all census ini files
    all_census = list(
        Path(merging_profiles.meteor.profile_dir).glob("**/*census_stage_*.json")
    )
    # Create the dict: path -> Dict
    all_census_dict = {
        my_census.parent: merging_profiles.read_json(my_census)
        for my_census in all_census
    }
    # Define parameters that will be checked
    param_to_check = {
        "mapping": [
            "reference_name",
            "trim",
            "alignment_number",
            "mapping_type",
            "database_type",
        ],
        "counting": [
            "identity_threshold",
        ],
        "profiling_parameters": [""],
    }
    # Retrieve information about parameters
    all_information = {
        my_path: merging_profiles.extract_json_info(my_config, param_to_check)
        for my_path, my_config in all_census_dict.items()
    }
    # Compare
    nb_inconsistencies = merging_profiles.compare_section_info(all_information)
    assert nb_inconsistencies == 1


def test_merge_df(merging_profiles: Merging, datadir: Path):
    # Test gene merging (1 key, same row numbers)
    files_to_merge = {
        "sample1": merging_profiles.meteor.profile_dir
        / "sample1"
        / "sample1_genes.tsv.xz",
        "sample2": merging_profiles.meteor.profile_dir
        / "sample2"
        / "sample2_genes.tsv.xz",
        "sample3": merging_profiles.meteor.profile_dir
        / "sample3"
        / "sample3_genes.tsv.xz",
    }
    merged_df = merging_profiles.merge_df(files_to_merge, key_merging=["gene_id"])
    expected_output = pd.read_table(
        datadir / "expected_output" / "test_project_genes.tsv"
    )
    for col in expected_output.select_dtypes(include=["float64"]).columns:
        expected_output[col] = expected_output[col].astype(pd.SparseDtype(float, 0.0))
    assert merged_df.equals(expected_output)
    # Test module merging (1 key, different row numbers)
    files_to_merge = {
        "sample1": merging_profiles.meteor.profile_dir
        / "sample1"
        / "sample1_modules.tsv.xz",
        "sample2": merging_profiles.meteor.profile_dir
        / "sample2"
        / "sample2_modules.tsv.xz",
        "sample3": merging_profiles.meteor.profile_dir
        / "sample3"
        / "sample3_modules.tsv.xz",
    }
    merged_df = merging_profiles.merge_df(files_to_merge, key_merging=["mod_id"])
    expected_output = pd.read_table(
        datadir / "expected_output" / "test_project_modules.tsv"
    )
    for col in expected_output.select_dtypes(include=["float64"]).columns:
        expected_output[col] = expected_output[col].astype(pd.SparseDtype(float, 0.0))
    assert merged_df.equals(expected_output)
    # Test module completeness merging (2 keys, different row numbers)
    files_to_merge = {
        "sample1": merging_profiles.meteor.profile_dir
        / "sample1"
        / "sample1_modules_completeness.tsv.xz",
        "sample2": merging_profiles.meteor.profile_dir
        / "sample2"
        / "sample2_modules_completeness.tsv.xz",
        "sample3": merging_profiles.meteor.profile_dir
        / "sample3"
        / "sample3_modules_completeness.tsv.xz",
    }
    merged_df = merging_profiles.merge_df(
        files_to_merge, key_merging=["msp_name", "mod_id"]
    )
    expected_output = pd.read_table(
        datadir / "expected_output" / "test_project_modules_completeness.tsv"
    )
    for col in expected_output.select_dtypes(include=["float64"]).columns:
        expected_output[col] = expected_output[col].astype(pd.SparseDtype(float, 0.0))
    merged_df = merged_df.sort_values(by=["msp_name", "mod_id"]).reset_index(drop=True)
    assert merged_df.equals(expected_output)


def test_execute1(merging_profiles: Merging, datadir: Path) -> None:
    merging_profiles.execute()

    # What is in the directory
    for path in Path(merging_profiles.meteor.merging_dir).iterdir():
        print(path)

    # Check report
    real_output = merging_profiles.meteor.merging_dir / "my_test_report.tsv"
    assert real_output.exists()
    expected_output = (
        datadir / "expected_output" / "test_project_census_stage_2_report.tsv"
    )
    real_output_df = pd.read_table(real_output)

    expected_output_df = pd.read_table(expected_output)
    real_output_df = (
        real_output_df.sort_values(by=["sample"])
        .reset_index(drop=True)
        .reindex(sorted(real_output_df.columns), axis=1)
    )
    expected_output_df = (
        expected_output_df.sort_values(by=["sample"])
        .reset_index(drop=True)
        .reindex(sorted(expected_output_df.columns), axis=1)
    )
    assert real_output_df.round(2).equals(expected_output_df.round(2))

    # Check existence and content of all files
    list_files = [
        "raw.tsv",
        "genes.tsv",
        "msp.tsv",
        "mustard_as_genes_sum.tsv",
        "dbcan_as_msp_sum.tsv",
        "modules.tsv",
        "modules_completeness.tsv",
    ]
    for my_file in list_files:
        real_output = merging_profiles.meteor.merging_dir / f"my_test_{my_file}"
        expected_output = datadir / "expected_output" / f"test_project_{my_file}"
        assert real_output.exists()
        real_output_df = pd.read_table(real_output).reindex(
            sorted(real_output_df.columns), axis=1
        )
        expected_output_df = pd.read_table(expected_output).reindex(
            sorted(expected_output_df.columns), axis=1
        )
        assert real_output_df.round(10).equals(expected_output_df.round(10))


def test_execute2(merging_fast: Merging, datadir: Path) -> None:
    merging_fast.execute()

    # Check report
    real_output = merging_fast.meteor.merging_dir / "my_test_report.tsv"
    assert real_output.exists()
    expected_output = (
        datadir / "expected_output" / "test_project_census_stage_2_report.tsv"
    )
    real_output_df = pd.read_table(real_output)
    expected_output_df = pd.read_table(expected_output)
    real_output_df = (
        real_output_df.sort_values(by=["sample"])
        .reset_index(drop=True)
        .reindex(sorted(real_output_df.columns), axis=1)
    )
    expected_output_df = (
        expected_output_df.sort_values(by=["sample"])
        .reset_index(drop=True)
        .reindex(sorted(expected_output_df.columns), axis=1)
    )
    assert real_output_df.round(2).equals(expected_output_df.round(2))

    # Check existence and content of all files
    list_files = [
        "raw.tsv",
        "genes.tsv",
        "msp.tsv",
        "mustard_as_genes_sum.tsv",
        "dbcan_as_msp_sum.tsv",
        "modules.tsv",
        "modules_completeness.tsv",
    ]
    for my_file in list_files:
        real_output = merging_fast.meteor.merging_dir / f"my_test_{my_file}"
        expected_output = datadir / "expected_output" / f"test_project_{my_file}"
        if my_file in ["genes.tsv", "raw.tsv"]:
            assert not real_output.exists()
        else:
            assert real_output.exists()
            real_output_df = pd.read_table(real_output).reindex(
                sorted(real_output_df.columns), axis=1
            )
            expected_output_df = pd.read_table(expected_output).reindex(
                sorted(expected_output_df.columns), axis=1
            )
            assert real_output_df.round(10).equals(expected_output_df.round(10))


@pytest.mark.parametrize("remove_samples", [False, True])
def test_merge_filter_write_matches_dataframe_path(
    merging_profiles: Merging, tmp_path: Path, remove_samples: bool
) -> None:
    """_merge_filter_write writes the same table as merge_df + filters + to_csv"""
    import numpy as np
    merging_profiles.remove_sample_with_no_msp = remove_samples
    merging_profiles.min_msp_occurrence = 1
    samples = {
        name: merging_profiles.meteor.profile_dir / name for name in ("sample1", "sample2", "sample3")
    }
    for pattern, keys in [("genes", ["gene_id"]), ("modules", ["mod_id"]),
                          ("modules_completeness", ["msp_name", "mod_id"]),
                          ("kegg_as_genes_sum", ["annotation"])]:
        files = merging_profiles.find_files_to_merge(samples, f"{pattern}.tsv.xz")
        merged_df = merging_profiles.merge_df(files, keys)
        numeric = merged_df.drop(columns=keys).to_numpy()
        row_sums = np.nansum(numeric, axis=1)
        occurrence = np.nansum((numeric != 0) & ~np.isnan(numeric), axis=1)
        expected = merged_df.loc[(row_sums >= merging_profiles.min_msp_abundance)
                                 & (occurrence >= merging_profiles.min_msp_occurrence), :]
        if remove_samples:
            expected = expected.loc[:, (expected.sum(axis=0) != 0)]
        expected.to_csv(tmp_path / f"{pattern}_expected.tsv", sep="\t", index=False)
        kept = merging_profiles._merge_filter_write(files, keys, tmp_path / f"{pattern}_fast.tsv")
        assert kept is not None
        assert (tmp_path / f"{pattern}_fast.tsv").read_text() == (
            tmp_path / f"{pattern}_expected.tsv"
        ).read_text(), pattern
        assert kept.equals(expected[keys].reset_index(drop=True)), pattern


def _write_profile(path: Path, rows: list[tuple]) -> Path:
    import lzma
    with lzma.open(path, "wt") as out:
        out.write("annotation\tvalue\n")
        for key, value in rows:
            out.write(f"{key}\t{value}\n")
    return path


def test_merge_filter_write_edge_cases(merging_profiles: Merging, tmp_path: Path, monkeypatch) -> None:
    """Cases handed back to the DataFrame path (None) and the pd.concat fallback"""
    merging_profiles.min_msp_occurrence = 1
    a = _write_profile(tmp_path / "a.tsv.xz", [("K1", 1.0), ("K2", 0.0)])
    b = _write_profile(tmp_path / "b.tsv.xz", [("K3", 2.5), ("K1", 0.5)])
    out = tmp_path / "out.tsv"
    keys = merging_profiles._merge_filter_write({"s1": a, "s2": b}, ["annotation"], out)
    assert list(keys["annotation"]) == ["K1", "K3"]
    expected = out.read_text()
    # K3 is missing from s1: written as 0.0, not as an empty (NA) field
    assert expected == "annotation\ts1\ts2\nK1\t1.0\t0.5\nK3\t0.0\t2.5\n"
    # pandas helper failing (e.g. another signature): indexes combined with
    # pd.concat, same table. Only the first call (meteor's) fails.
    import pandas.core.indexes.api as pandas_api
    original = pandas_api._get_combined_index
    calls = []

    def first_call_fails(*args, **kwargs):
        calls.append(1)
        if len(calls) == 1:
            raise TypeError("unexpected signature")
        return original(*args, **kwargs)

    monkeypatch.setattr(pandas_api, "_get_combined_index", first_call_fails)
    assert merging_profiles._merge_filter_write({"s1": a, "s2": b}, ["annotation"], out) is not None
    assert len(calls) > 1
    assert out.read_text() == expected
    monkeypatch.undo()
    # pandas >= 3.1 returns (index, all equal); another type falls back to
    # pd.concat. Only meteor's call (the first) is changed.
    for returned in (lambda index: (index, False), lambda index: list(index)):
        calls.clear()

        def first_call_changed(*args, convert=returned, **kwargs):
            calls.append(1)
            combined = original(*args, **kwargs)
            return convert(combined) if len(calls) == 1 else combined

        monkeypatch.setattr(pandas_api, "_get_combined_index", first_call_changed)
        assert merging_profiles._merge_filter_write({"s1": a, "s2": b}, ["annotation"], out) is not None
        assert out.read_text() == expected
        monkeypatch.undo()
    # duplicated key in a sample, missing key, quote in a sample name, nothing kept
    dup = _write_profile(tmp_path / "dup.tsv.xz", [("K1", 1.0), ("K1", 2.0)])
    assert merging_profiles._merge_filter_write({"s1": a, "s2": dup}, ["annotation"], out) is None
    missing = _write_profile(tmp_path / "nan.tsv.xz", [("", 1.0)])
    assert merging_profiles._merge_filter_write({"s1": missing}, ["annotation"], out) is None
    assert merging_profiles._merge_filter_write({'s"1': a}, ["annotation"], out) is None
    merging_profiles.min_msp_abundance = 1e9
    assert merging_profiles._merge_filter_write({"s1": a, "s2": b}, ["annotation"], out) is None


def test_execute_nothing_kept(merging_fast: Merging, tmp_path: Path) -> None:
    """No row passes the filters: tables written by the DataFrame path"""
    merging_fast.min_msp_abundance = 1e18
    merging_fast.output_mpa = True
    merging_fast.execute()
    table = pd.read_table(tmp_path / "my_test_kegg_as_genes_sum.tsv")
    assert table.empty
    mpa = pd.read_table(tmp_path / "my_test_msp_mpa.tsv", skiprows=1, index_col=0)
    assert mpa.empty
    assert (tmp_path / "my_test_modules_completeness.tsv").exists()


@pytest.fixture
def mpa_input() -> tuple[pd.DataFrame, pd.DataFrame]:
    """MSP table and taxonomy with the cases of the real catalogues"""
    msp_df = pd.DataFrame(
        {
            "msp_name": ["msp_1", "msp_2", "msp_3", "msp_4", "msp_5", "msp_6"],
            "s1": [1.0, 3.0, 4.0, 2.0, 0.0, 0.0],
            "s2": [0.0, 1.0, 0.0, 0.0, 0.0, 1.0],
            "s3": [0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
        }
    )
    lineages = {
        # two MSPs of the same species, name with a space
        "msp_1": ["Bacteria", "Bacillota", "Clostridia", "Lachnospirales", "Lachnospiraceae", "Blautia", "Blautia sp."],
        "msp_2": ["Bacteria", "Bacillota", "Clostridia", "Lachnospirales", "Lachnospiraceae", "Blautia", "Blautia sp."],
        # unknown genus named after the family, trailing spaces of the catalogues
        "msp_3": ["Bacteria", "Bacteroidota", "Bacteroidia", "Bacteroidales", "Muribaculaceae", "unclassified Muribaculaceae", "unclassified "],
        # unclassified MSP
        "msp_4": ["unclassified", "unclassified", "unclassified ", "unclassified ", "unclassified ", "unclassified ", "unclassified"],
        # absent from every sample
        "msp_5": ["Archaea", "Methanobacteriota", "Methanobacteria", "Methanobacteriales", "Methanobacteriaceae", "Methanobrevibacter", "Methanobrevibacter smithii"],
        # missing rank
        "msp_6": ["Bacteria", "Bacillota", "Bacilli", None, None, None, None],
    }
    taxonomy = pd.DataFrame(
        [[msp] + ranks for msp, ranks in lineages.items()],
        columns=["msp_name", "superkingdom", "phylum", "class", "order", "family", "genus", "species"],
    )
    return msp_df, taxonomy


def test_mpa_table(merging_fast: Merging, mpa_input) -> None:
    msp_df, taxonomy = mpa_input
    table = merging_fast.mpa_table(msp_df, taxonomy)
    assert list(table.columns) == ["s1", "s2", "s3"]
    assert table.index.name == "clade_name"
    blautia = "k__Bacteria|p__Bacillota|c__Clostridia|o__Lachnospirales|f__Lachnospiraceae|g__Blautia"
    muribaculaceae = "k__Bacteria|p__Bacteroidota|c__Bacteroidia|o__Bacteroidales|f__Muribaculaceae"
    unclassified = "k__unclassified|p__unclassified|c__unclassified|o__unclassified|f__unclassified|g__unclassified"
    bacilli = "k__Bacteria|p__Bacillota|c__Bacilli|o__unclassified|f__unclassified|g__unclassified|s__unclassified"
    # percent of the sample, MSPs of a clade summed
    assert table.loc["k__Bacteria", "s1"] == pytest.approx(80.0)
    assert table.loc["k__Bacteria|p__Bacillota", "s1"] == pytest.approx(40.0)
    assert table.loc[f"{blautia}|s__Blautia_sp.", "s1"] == pytest.approx(40.0)
    assert table.loc[f"{blautia}|s__Blautia_sp.|t__msp_1", "s1"] == pytest.approx(10.0)
    assert table.loc[f"{muribaculaceae}|g__unclassified_Muribaculaceae|s__unclassified|t__msp_3", "s1"] == pytest.approx(40.0)
    assert table.loc[f"{unclassified}|s__unclassified|t__msp_4", "s1"] == pytest.approx(20.0)
    assert table.loc[f"{bacilli}|t__msp_6", "s2"] == pytest.approx(50.0)
    # absent clades not written, empty sample at 0
    assert not table.index.str.contains("Archaea|msp_5").any()
    assert (table["s3"] == 0).all()
    # each rank sums to 100, a clade is the sum of its children
    depth = table.index.str.count(r"\|")
    assert list(depth) == sorted(depth)
    assert set(depth) == set(range(8))
    sums = table[["s1", "s2"]].groupby(depth).sum()
    assert sums.to_numpy() == pytest.approx(100.0)
    for clade in table.index[depth < 7]:
        children = table.index[table.index.str.startswith(clade + "|") & (depth == clade.count("|") + 1)]
        assert table.loc[children].sum().to_numpy() == pytest.approx(table.loc[clade].to_numpy())
    assert not table.index.str.contains(" ").any()


@pytest.mark.parametrize("level, expected", [("k", 0), ("s", 6), ("t", 7)])
def test_mpa_table_level(merging_fast: Merging, mpa_input, level: str, expected: int) -> None:
    merging_fast.mpa_taxonomic_level = level
    table = merging_fast.mpa_table(*mpa_input)
    assert set(table.index.str.count(r"\|")) == {expected}
    assert table[["s1", "s2"]].sum().to_numpy() == pytest.approx(100.0)


def test_mpa_table_msp_not_in_taxonomy(merging_fast: Merging, mpa_input, caplog) -> None:
    msp_df, taxonomy = mpa_input
    table = merging_fast.mpa_table(msp_df, taxonomy[taxonomy["msp_name"] != "msp_2"])
    assert "1 MSPs are not in the taxonomy" in caplog.text
    assert table.loc[
        "k__unclassified|p__unclassified|c__unclassified|o__unclassified|f__unclassified"
        "|g__unclassified|s__unclassified|t__msp_2", "s1"
    ] == pytest.approx(30.0)


def test_execute_mpa(merging_fast: Merging, datadir: Path) -> None:
    merging_fast.output_mpa = True
    merging_fast.execute()
    mpa_file = merging_fast.meteor.merging_dir / "my_test_msp_mpa.tsv"
    assert mpa_file.read_text().splitlines()[0] == f"#meteor_v{merging_fast.meteor.version}_gtdb_r207"
    mpa = pd.read_table(mpa_file, skiprows=1, index_col=0)
    msp = pd.read_table(datadir / "expected_output" / "test_project_msp.tsv", index_col=0)
    assert sorted(mpa.columns) == sorted(msp.columns)
    msp_rows = mpa.loc[mpa.index.str.count(r"\|") == 7]
    present = msp.loc[msp.sum(axis=1) > 0]
    assert sorted(msp_rows.index.str.split("|t__", regex=False).str[1]) == sorted(present.index)
    assert "k__Bacteria|p__Proteobacteria|c__Gammaproteobacteria|o__Enterobacterales|f__Enterobacteriaceae|g__Escherichia|s__Escherichia_coli|t__msp_0005" in mpa.index
    expected = 100 * present / present.sum()
    for clade, row in msp_rows.iterrows():
        assert row.to_numpy() == pytest.approx(expected.loc[clade.split("|t__")[1], row.index].to_numpy())


def test_write_mpa_header(merging_fast: Merging, mpa_input, tmp_path: Path) -> None:
    table = merging_fast.mpa_table(*mpa_input)
    ref_json = {
        "reference_info": {"reference_name": "hs_10_4_gut"},
        "annotation": {"taxonomy": {"filename": "taxonomy.tsv", "version": "226"}},
    }
    merging_fast.write_mpa(table, ref_json, tmp_path / "mpa.tsv")
    lines = (tmp_path / "mpa.tsv").read_text().splitlines()
    assert lines[0] == f"#meteor_v{merging_fast.meteor.version}_hs_10_4_gut_gtdb_r226"
    assert lines[1] == "clade_name\ts1\ts2\ts3"
    assert lines[2].startswith("k__Bacteria\t")


ALL_FILES = [
    "msp", "genes", "raw", "modules_completeness", "modules",
    *[f"{annotation}_as_{level}_sum"
      for annotation in ["mustard", "resfinder", "resfinderfg", "dbcan", "kegg"]
      for level in ["genes", "msp"]],
]


@pytest.mark.parametrize(
    "tables, gene_matrix, expected",
    [
        (None, False, [f for f in ALL_FILES if f not in ("genes", "raw")]),
        (None, True, ALL_FILES),
        (["msp"], False, ["msp"]),
        (["msp"], True, ["msp", "genes", "raw"]),
        (["genes"], False, ["genes", "raw"]),
        (["kegg", "modules_completeness"], False,
         ["modules_completeness", "kegg_as_genes_sum", "kegg_as_msp_sum"]),
    ],
)
def test_execute_tables(
    merging_fast: Merging, datadir: Path, tables, gene_matrix: bool, expected: list[str]
) -> None:
    """Only the tables asked are merged, each as without -t"""
    merging_fast.tables = tables
    merging_fast.output_gene_matrix = gene_matrix
    merging_fast.execute()
    merging_dir = merging_fast.meteor.merging_dir
    written = {
        path.name.removeprefix("my_test_").removesuffix(".tsv")
        for path in merging_dir.glob("my_test_*.tsv")
    }
    # annotation tables of the merged tables, and the report
    annotations = ("_taxonomy", "_definition", "_description", "_antimicrobial")
    report = {"report", "qc", "phylum"} if "msp" in expected else {"report", "qc"}
    assert report <= written
    assert {name for name in written if not name.endswith(annotations)} - report == set(expected)
    for name in expected:
        expected_file = datadir / "expected_output" / f"test_project_{name}.tsv"
        if expected_file.exists():
            real = pd.read_table(merging_dir / f"my_test_{name}.tsv")
            reference = pd.read_table(expected_file)
            # same rows and columns, whatever their order
            keys = [key for key in ("gene_id", "msp_name", "mod_id", "annotation") if key in reference]
            real, reference = (
                table.reindex(sorted(table.columns), axis=1).sort_values(keys).reset_index(drop=True)
                for table in (real, reference)
            )
            pd.testing.assert_frame_equal(real, reference, check_dtype=False, check_exact=False, rtol=1e-10)
    if "modules" in expected:
        definition = pd.read_table(merging_dir / "my_test_modules_definition.tsv")
        assert list(definition.columns) == ["id", "type", "name", "ontology"]
        assert not definition.isna().any().any()


def test_execute_prefix_with_dots(merging_fast: Merging, datadir: Path, tmp_path: Path) -> None:
    """A prefix containing dots gives the same files as without dots (#144)"""
    merging_fast.output_biom = True
    merging_fast.output_mpa = True
    names = {}
    for prefix in ("my_test", "my.test.v1"):
        merging_fast.meteor.merging_dir = tmp_path / prefix
        merging_fast.meteor.merging_dir.mkdir()
        merging_fast.prefix = prefix
        merging_fast.execute()
        names[prefix] = sorted(
            path.name.removeprefix(prefix) for path in merging_fast.meteor.merging_dir.iterdir()
        )
    assert names["my.test.v1"] == names["my_test"]
    assert {"_msp.tsv", "_msp.biom", "_genes.tsv"} - set(names["my_test"]) == {"_genes.tsv"}
    pd.testing.assert_frame_equal(
        pd.read_table(tmp_path / "my.test.v1" / "my.test.v1_msp.tsv"),
        pd.read_table(tmp_path / "my_test" / "my_test_msp.tsv"),
    )


def test_execute_biom_taxonomy_by_name(merging_fast: Merging, tmp_path: Path) -> None:
    """Each BIOM observation gets the taxonomy of its MSP, empty ranks when the
    MSP is not in the taxonomy"""
    merging_fast.output_biom = True
    merging_fast.execute()
    biom = json.loads((tmp_path / "my_test_msp.biom").read_text())
    taxonomy = {row["id"]: row["metadata"]["taxonomy"] for row in biom["rows"]}
    msp = pd.read_table(tmp_path / "my_test_msp.tsv")
    assert list(taxonomy) == msp["msp_name"].tolist()
    assert taxonomy["msp_0005"][0] == "k__Bacteria" and taxonomy["msp_0005"][-1].startswith("s__")
    assert taxonomy["msp_0001"] == ["k__", "p__", "c__", "o__", "f__", "g__", "s__"]


def _taxo_catalogue(datadir: Path, tmp_path: Path) -> Path:
    ref_dir = tmp_path / "taxo_ref"
    shutil.copytree(datadir / "ref_dir", ref_dir)
    ref_json = ref_dir / "hs_8_4_oral_taxo_reference.json"
    config = json.loads(ref_json.read_text())
    config["reference_info"]["database_type"] = "taxo"
    ref_json.write_text(json.dumps(config))
    return ref_dir


def test_execute_tables_taxo_catalogue(merging_fast: Merging, datadir: Path, tmp_path: Path) -> None:
    """Taxonomic catalogue: species table by default, functional tables refused"""
    merging_fast.meteor.ref_dir = _taxo_catalogue(datadir, tmp_path)
    merging_fast.meteor.merging_dir = tmp_path / "default"
    merging_fast.meteor.merging_dir.mkdir()
    merging_fast.execute()
    assert sorted(p.name for p in merging_fast.meteor.merging_dir.glob("*.tsv")) == [
        "my_test_msp.tsv", "my_test_msp_taxonomy.tsv", "my_test_phylum.tsv", "my_test_qc.tsv", "my_test_report.tsv",
    ]
    merging_fast.tables = ["msp", "kegg"]
    with pytest.raises(SystemExit):
        merging_fast.execute()


@pytest.mark.parametrize("output", ["output_biom", "output_mpa"])
def test_execute_tables_biom_mpa_without_msp(merging_fast: Merging, caplog, output: str) -> None:
    merging_fast.tables = ["modules"]
    setattr(merging_fast, output, True)
    merging_fast.execute()
    assert "no biom or mpa file" in caplog.text
    assert not list(merging_fast.meteor.merging_dir.glob("*.biom"))
    assert not list(merging_fast.meteor.merging_dir.glob("*_mpa.tsv"))


def test_execute_tables_msp_mpa(merging_fast: Merging) -> None:
    merging_fast.tables = ["msp"]
    merging_fast.output_mpa = True
    merging_fast.execute()
    assert sorted(p.name for p in merging_fast.meteor.merging_dir.glob("*.tsv")) == [
        "my_test_msp.tsv", "my_test_msp_mpa.tsv", "my_test_msp_taxonomy.tsv", "my_test_phylum.tsv", "my_test_qc.tsv", "my_test_report.tsv",
    ]


def test_select_samples(merging_fast: Merging, tmp_path: Path, caplog) -> None:
    samples = {"s1": 1, "s2": 2, "s3": 3}
    assert merging_fast.select_samples(samples, None) == samples
    sample_file = tmp_path / "samples.txt"
    # list order, first tab-separated column, comments, blank lines, duplicates, CRLF
    sample_file.write_text("# selected\ns3\r\n\n  s1\tcase\nunknown\ns3\n")
    assert list(merging_fast.select_samples(samples, sample_file).items()) == [("s3", 3), ("s1", 1)]
    assert "1 samples of" in caplog.text and "not found: unknown" in caplog.text
    sample_file.write_text("unknown\n")
    with pytest.raises(SystemExit):
        merging_fast.select_samples(samples, sample_file)


def test_execute_sample_list(merging_fast: Merging, datadir: Path, tmp_path: Path) -> None:
    """Only the samples of the list are merged, in its order"""
    sample_file = tmp_path / "samples.txt"
    sample_file.write_text("sample3\nsample1\n")
    merging_fast.sample_file = sample_file
    merging_fast.tables = ["msp", "modules"]
    merging_fast.meteor.merging_dir = tmp_path / "merging"
    merging_fast.meteor.merging_dir.mkdir()
    merging_fast.execute()
    merging_dir = merging_fast.meteor.merging_dir
    assert pd.read_table(merging_dir / "my_test_report.tsv")["sample"].tolist() == ["sample3", "sample1"]
    for name, key in (("msp", "msp_name"), ("modules", "mod_id")):
        real = pd.read_table(merging_dir / f"my_test_{name}.tsv", index_col=0)
        assert real.columns.tolist() == ["sample3", "sample1"]
        expected = pd.read_table(datadir / "expected_output" / f"test_project_{name}.tsv", index_col=0)
        expected = expected.loc[real.index, ["sample3", "sample1"]]
        pd.testing.assert_frame_equal(real, expected, check_dtype=False, check_exact=False, rtol=1e-10)



METAL_PROFILES = {
    "sample1": {"arsB": 1.0, "merA": 0.0},
    "sample2": {"arsB": 2.0, "fieF": 0.5},
    "sample3": {"merA": 3.0},
}


def add_metal(datadir: Path, samples=METAL_PROFILES, catalogue: bool = True) -> None:
    """metal tables of the profiles of the samples given, and the metal annotation of
    the catalogue (AMRFinderPlus gives fieF no class)"""
    for sample, values in samples.items():
        table = pd.DataFrame({"annotation": list(values), "value": list(values.values())})
        for level in ("genes", "msp"):
            table.to_csv(
                datadir / "profiles" / sample / f"{sample}_metal_as_{level}_sum.tsv.xz",
                sep="\t", index=False, compression="xz",
            )
    if catalogue:
        (datadir / "ref_dir" / "database" / "test_metal.tsv").write_text(
            "gene_id\tgene_name\tannotation\tsubtype\tclass\tmethod\n"
            "1\tg1\tarsB\tMETAL\tARSENIC\tBLASTP\n"
            "2\tg2\tmerA\tMETAL\tMERCURY\tHMM\n"
            "3\tg3\tfieF\tMETAL\t\tBLASTP\n"
            "4\tg4\tqacL\tBIOCIDE\tQUATERNARY AMMONIUM\tEXACTP\n"
        )
        ref_json = datadir / "ref_dir" / "hs_8_4_oral_taxo_reference.json"
        reference = json.loads(ref_json.read_text())
        reference["annotation"]["metal"] = {"filename": "test_metal.tsv", "version": "test"}
        ref_json.write_text(json.dumps(reference))


@pytest.mark.parametrize("tables", [None, ["metal"]])
def test_execute_metal(merging_fast: Merging, datadir: Path, tables) -> None:
    """The metal tables are merged when every sample has them, with the subtype
    and class of the merged genes from the catalogue"""
    add_metal(datadir)
    merging_fast.tables = tables
    merging_fast.execute()
    merging_dir = merging_fast.meteor.merging_dir
    for level in ("genes", "msp"):
        merged = pd.read_table(merging_dir / f"my_test_metal_as_{level}_sum.tsv", index_col="annotation")
        assert merged.loc[["arsB", "merA", "fieF"], ["sample1", "sample2", "sample3"]].to_numpy().tolist() == [
            [1.0, 2.0, 0.0], [0.0, 0.0, 3.0], [0.0, 0.5, 0.0]
        ]
    description = pd.read_table(merging_dir / "my_test_metal_as_genes_sum_description.tsv")
    assert list(description.columns) == ["annotation", "subtype", "class"]
    assert description["annotation"].tolist() == ["arsB", "fieF", "merA"]
    assert description["class"].isna().tolist() == [False, True, False]
    assert not (merging_dir / "my_test_metal_as_msp_sum_description.tsv").exists()


def test_execute_metal_missing(merging_fast: Merging, datadir: Path, caplog) -> None:
    """Samples profiled before the metal annotation: the metal tables are skipped
    with a warning naming them, the other tables are merged; -t metal is an error"""
    add_metal(datadir, {name: METAL_PROFILES[name] for name in ("sample1", "sample3")})
    merging_fast.execute()
    merging_dir = merging_fast.meteor.merging_dir
    assert not list(merging_dir.glob("my_test_metal*"))
    assert (merging_dir / "my_test_kegg_as_genes_sum.tsv").exists()
    assert "1 of 3 samples have no metal table" in caplog.text and "sample2" in caplog.text
    merging_fast.tables = ["msp", "metal"]
    with pytest.raises(SystemExit):
        merging_fast.execute()


def test_execute_metal_old_catalogue(merging_fast: Merging, datadir: Path) -> None:
    """A catalogue without the metal annotation: no metal table, no error,
    unless -t metal is given"""
    merging_fast.execute()
    assert not list(merging_fast.meteor.merging_dir.glob("my_test_metal*"))
    assert "metal" in Merging.TABLES and "metal" in Merging.DEFAULT_TABLES
    merging_fast.tables = ["metal"]
    with pytest.raises(SystemExit):
        merging_fast.execute()


def add_gene_catalogue(datadir: Path) -> None:
    """Gene table, MSPs and resfinder annotation of the test catalogue (genes 1-11);
    gene 4 is in two MSPs"""
    database = datadir / "ref_dir" / "database"
    (database / "test_annotation.tsv").write_text(
        "gene_id\tgene_name\tgene_length\n"
        + "".join(f"{i}\tg{i}\t1000\n" for i in range(1, 12))
    )
    (database / "test_msp.tsv").write_text(
        "msp_name\tgene_id\tgene_name\tgene_category\n"
        "msp_a\t1\tg1\tcore\nmsp_a\t2\tg2\tcore\nmsp_a\t3\tg3\taccessory\nmsp_a\t4\tg4\taccessory\n"
        "msp_b\t4\tg4\tcore\nmsp_b\t5\tg5\tcore\nmsp_b\t6\tg6\tcore\n"
    )
    (database / "test_resfinder.tsv").write_text(
        "gene_id\tgene_name\tannotation\n2\tg2\ttetM\n5\tg5\termB\n9\tg9\ttetM\n"
    )
    ref_json = datadir / "ref_dir" / "hs_8_4_oral_taxo_reference.json"
    reference = json.loads(ref_json.read_text())
    reference["annotation"].update(
        {
            "gene_id": {"filename": "test_annotation.tsv", "version": "test"},
            "msp": {"filename": "test_msp.tsv", "version": "test"},
            "resfinder": {"filename": "test_resfinder.tsv", "version": "test"},
        }
    )
    ref_json.write_text(json.dumps(reference))


def test_select_genes(merging_fast: Merging, datadir: Path, tmp_path: Path, caplog) -> None:
    """--genes (gene_id or gene names), --msp and --annotation [values], combined"""
    add_gene_catalogue(datadir)
    ref_json = json.loads((datadir / "ref_dir" / "hs_8_4_oral_taxo_reference.json").read_text())

    def selected(gene_file=None, msp=None, annotation=None) -> list[int]:
        merging_fast.gene_file, merging_fast.gene_msp = gene_file, msp
        merging_fast.gene_annotation = annotation
        return merging_fast.select_genes(ref_json)["gene_id"].tolist()

    assert merging_fast.select_genes(ref_json) is None
    gene_file = tmp_path / "genes.txt"
    gene_file.write_text("# my genes\ngene_id\n3\ng7\tnote\nunknown_gene\n\n")
    assert selected(gene_file=gene_file) == [3, 7]
    assert "1 gene names of" in caplog.text and "unknown_gene" in caplog.text
    assert selected(msp=["msp_a"]) == [1, 2, 3, 4]
    assert selected(annotation=["resfinder"]) == [2, 5, 9]
    assert selected(annotation=["resfinder", "tetM"]) == [2, 9]
    assert selected(msp=["msp_a", "msp_b"], annotation=["resfinder"]) == [2, 5]
    description = merging_fast.select_genes(ref_json)
    assert list(description.columns) == [
        "gene_id", "gene_name", "msp_name", "gene_category", "annotation"
    ]
    assert description.to_dict("records") == [
        {"gene_id": 2, "gene_name": "g2", "msp_name": "msp_a", "gene_category": "core",
         "annotation": "tetM"},
        {"gene_id": 5, "gene_name": "g5", "msp_name": "msp_b", "gene_category": "core",
         "annotation": "ermB"},
    ]
    merging_fast.gene_annotation = None
    merging_fast.gene_msp = ["msp_b"]
    gene4 = merging_fast.select_genes(ref_json).set_index("gene_id").loc[4]
    assert gene4["msp_name"] == "msp_a,msp_b" and gene4["gene_category"] == "accessory,core"
    # unknown MSP, annotation missing from the catalogue, not a gene annotation,
    # no gene matching every criterion
    for msp, annotation in [(["msp_z"], None), (None, ["kegg"]), (None, ["taxonomy"]),
                            (["msp_b"], ["resfinder", "tetM"])]:
        with pytest.raises(SystemExit):
            selected(msp=msp, annotation=annotation)


def test_merge_gene_selection_both_writers(merging_profiles: Merging, tmp_path: Path) -> None:
    """merge_df and _merge_filter_write keep the same genes, read file by file"""
    import numpy as np
    samples = {
        name: merging_profiles.meteor.profile_dir / name for name in ("sample1", "sample2", "sample3")
    }
    merging_profiles.min_msp_occurrence = 0
    for pattern in ("genes", "raw"):
        files = merging_profiles.find_files_to_merge(samples, f"{pattern}.tsv.xz")
        full = merging_profiles.merge_df(files, ["gene_id"]).set_index("gene_id")
        merged = merging_profiles.merge_df(files, ["gene_id"], {2, 5, 9, 404})
        assert merged["gene_id"].tolist() == [2, 5, 9]
        assert np.allclose(merged.set_index("gene_id").to_numpy(), full.loc[[2, 5, 9]].to_numpy())
        out = tmp_path / f"{pattern}.tsv"
        kept = merging_profiles._merge_filter_write(files, ["gene_id"], out, {2, 5, 9, 404})
        assert kept["gene_id"].tolist() == [2, 5, 9]
        written = pd.read_table(out).set_index("gene_id")
        assert np.allclose(written.to_numpy(), full.loc[[2, 5, 9]].to_numpy())


def test_execute_gene_selection(merging_fast: Merging, datadir: Path, tmp_path: Path) -> None:
    """A gene selection merges the gene tables (implies -g) for these genes only:
    the same rows as the full gene tables, and the description of the genes"""
    add_gene_catalogue(datadir)
    merging_fast.tables = ["genes"]
    merging_fast.meteor.merging_dir = tmp_path / "all"
    merging_fast.meteor.merging_dir.mkdir()
    merging_fast.execute()
    full = {
        pattern: pd.read_table(tmp_path / "all" / f"my_test_{pattern}.tsv", index_col="gene_id")
        for pattern in ("genes", "raw")
    }
    merging_fast.tables = ["msp"]
    merging_fast.gene_msp = ["msp_a"]
    merging_fast.meteor.merging_dir = tmp_path / "selection"
    merging_fast.meteor.merging_dir.mkdir()
    merging_fast.execute()
    out = tmp_path / "selection"
    assert (out / "my_test_msp.tsv").exists()
    for pattern in ("genes", "raw"):
        selection = pd.read_table(out / f"my_test_{pattern}.tsv", index_col="gene_id")
        assert selection.index.tolist() == [1, 2, 3, 4]
        pd.testing.assert_frame_equal(selection, full[pattern].loc[[1, 2, 3, 4]])
    description = pd.read_table(out / "my_test_genes_description.tsv")
    assert description["gene_id"].tolist() == [1, 2, 3, 4]
    assert description["gene_name"].tolist() == ["g1", "g2", "g3", "g4"]
