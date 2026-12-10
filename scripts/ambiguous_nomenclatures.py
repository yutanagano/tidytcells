import argparse
import re
from collections import defaultdict

import pandas as pd

from script_utility import save_as_json

GENE_NUMBER = re.compile(r"(\d+)(?:D?[-.S](\d+))?")


def parse_gene_numbers(name: str) -> list[str]:
    gene_numbers = []

    for subgroup, member in GENE_NUMBER.findall(name.split("*")[0]):
        gene_number = str(int(subgroup))
        if member != "":
            gene_number += f"-{int(member)}"
        gene_numbers.append(gene_number)

    return gene_numbers


def build_mappings(df: pd.DataFrame) -> dict:
    nomenclatures = list(df.columns[df.columns.get_loc("IMGT") + 1:])
    mappings = defaultdict(lambda: defaultdict(lambda: defaultdict(list)))

    def add(prefixes: list[str], gene_number: str, imgt_symbol: str, source: str) -> None:
        for prefix in prefixes:
            sources = mappings[prefix][gene_number][imgt_symbol]
            if source not in sources:
                sources.append(source)

    for _, row in df.iterrows():
        imgt_symbol = row["IMGT"].strip()
        prefixes = [imgt_symbol[:4]]
        if "/DV" in imgt_symbol:
            prefixes.append("TRDV")

        imgt_numbers = parse_gene_numbers(imgt_symbol)

        for nomenclature in nomenclatures:
            original_name = row[nomenclature].strip()
            if not original_name:
                continue

            for gene_number in parse_gene_numbers(original_name):
                if gene_number in imgt_numbers:
                    continue
                add(prefixes, gene_number, imgt_symbol, f"{nomenclature}: {original_name}")

    return {
        prefix: {
            gene_number: {symbol: sources for symbol, sources in sorted(targets.items())}
            for gene_number, targets in sorted(by_number.items())
        }
        for prefix, by_number in sorted(mappings.items())
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("tsv")
    parser.add_argument("--receptor", required=True)
    args = parser.parse_args()

    df = pd.read_csv(args.tsv, sep="\t", dtype=str, keep_default_na=False)

    for species, species_df in df.groupby("species"):
        save_as_json(
            build_mappings(species_df),
            f"{species}_{args.receptor}_ambiguous_nomenclature.json",
        )


if __name__ == "__main__":
    main()