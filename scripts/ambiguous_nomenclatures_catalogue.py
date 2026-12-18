import argparse
import json
import warnings
from collections import defaultdict
from pathlib import Path

import pandas as pd

from script_utility import save_as_json
from tidytcells._utils.ambiguous_nomenclatures import parse_gene_designations

RESOURCES_DIR = Path("src") / "tidytcells" / "_resources"


def add_mapping(
    mappings: dict, prefixes: list[str], gene_designation: str, imgt_symbol: str, source: str
) -> None:
    for prefix in prefixes:
        sources = mappings[prefix][gene_designation][imgt_symbol]
        if source not in sources:
            sources.append(source)


def build_mappings(df: pd.DataFrame) -> dict:
    nomenclatures = list(df.columns[df.columns.get_loc("IMGT") + 1:])
    mappings = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))

    for _, row in df.iterrows():
        imgt_symbol = row["IMGT"].strip()
        prefixes = [imgt_symbol[:4]]
        if "/DV" in imgt_symbol:
            prefixes.append("TRDV")

        imgt_designations = parse_gene_designations(imgt_symbol)

        for nomenclature in nomenclatures:
            original_name = row[nomenclature].strip()
            if not original_name:
                continue

            for alt_nc_designation in parse_gene_designations(original_name):
                if alt_nc_designation in imgt_designations:
                    continue
                add_mapping(mappings, prefixes, alt_nc_designation, imgt_symbol, f"{nomenclature}: {original_name}")

    return {
        prefix: {
            gene_designation: {symbol: sources for symbol, sources in sorted(targets.items())}
            for gene_designation, targets in sorted(by_designation.items())
        }
        for prefix, by_designation in sorted(mappings.items())
    }


def warn_unknown_imgt_genes(df: pd.DataFrame, symbols_path: Path) -> None:
    with open(symbols_path) as f:
        valid_genes = json.load(f)["symbols"]

    valid_subgroups = {gene.split("-")[0] for gene in valid_genes}

    for imgt_symbol in df["IMGT"]:
        gene = imgt_symbol.strip().split("*")[0]
        if gene not in valid_genes:
            if gene in valid_subgroups:
                warnings.warn(f"{imgt_symbol} in the IMGT column is a subgroup in {symbols_path.name}, please ensure this is intended.")
            else:
                warnings.warn(f"{imgt_symbol} in the IMGT column is not a gene or subgroup in {symbols_path.name}, this name may be deprecated.")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("tsv")
    args = parser.parse_args()

    tsv_path = Path(args.tsv)
    df = pd.read_csv(tsv_path, sep="\t", dtype=str, keep_default_na=False)

    species = df["species"].unique()
    assert len(species) == 1, f"Expected a single species in {tsv_path.name}, found {list(species)}"
    assert tsv_path.stem.startswith(species[0]), f"{tsv_path.name} does not start with species {species[0]}"

    warn_unknown_imgt_genes(df, RESOURCES_DIR / f"{tsv_path.stem}_imgt_symbols.json")

    save_as_json(build_mappings(df), f"{tsv_path.stem}_ambiguous_nomenclature.json")


if __name__ == "__main__":
    main()