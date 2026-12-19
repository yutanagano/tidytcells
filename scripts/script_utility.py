import warnings

from bs4 import BeautifulSoup
import collections
import itertools
from io import StringIO
import json
import pandas as pd
from pandas import DataFrame
from pathlib import Path
import requests
from typing import Tuple, Collection
import re
import time


def get_tr_alleles_list(species: str) -> dict:
    gene_groups = (
        "TRAC",
        "TRAV",
        "TRAJ",
        "TRBC",
        "TRBV",
        "TRBD",
        "TRBJ",
        "TRGC",
        "TRGV",
        "TRGJ",
        "TRDC",
        "TRDV",
        "TRDD",
        "TRDJ",
    )

    return get_alleles_list(species, gene_groups)


def get_ig_alleles_list(species: str) -> dict:
    gene_groups = (
        "IGHC",
        "IGHV",
        "IGHD",
        "IGHJ",
        "IGLC",
        "IGLV",
        "IGLJ",
        "IGKC",
        "IGKV",
        "IGKJ",
    )

    return get_alleles_list(species, gene_groups)


def get_alleles_list(species: str, gene_groups: Tuple[str]) -> dict:
    alleles_per_gene_group = [
        get_alleles_for_gene_group_for_species(gene_group, species)
        for gene_group in gene_groups
    ]

    combined = {}
    for alleles_dict in alleles_per_gene_group:
        combined.update(alleles_dict)

    return combined


def get_alleles_for_gene_group_for_species(gene_group: str, species: str) -> dict:
    alleles = collections.defaultdict(dict)

    time.sleep(5)  # to prevent getting blocked
    response = requests.get(
        f"https://www.imgt.org/genedb/GENElect?query=7.2+{gene_group}&species={species}"
    )
    parser = BeautifulSoup(response.text, features="html.parser")
    fasta = parser.find_all("pre")[1].string
    header_lines = filter(lambda line: line.startswith(">"), fasta.splitlines())

    for line in header_lines:
        gene, allele_designation, functionality = parse_fasta_header(line)
        alleles[gene][allele_designation] = functionality

    return alleles


def get_tr_aa_sequence_data(species: str) -> dict:
    v_gene_sequence_data = get_tr_v_gene_sequence_data(species)
    d_gene_sequence_data = get_tr_d_gene_sequence_data(species)
    j_gene_sequence_data = get_tr_j_gene_sequence_data(species)
    return {**v_gene_sequence_data, **d_gene_sequence_data, **j_gene_sequence_data}


def get_ig_aa_sequence_data(species: str) -> dict:
    v_gene_sequence_data = get_ig_v_gene_sequence_data(species)
    d_gene_sequence_data = get_ig_d_gene_sequence_data(species)
    j_gene_sequence_data = get_ig_j_gene_sequence_data(species)
    return {**v_gene_sequence_data, **d_gene_sequence_data, **j_gene_sequence_data}


def get_tr_v_gene_sequence_data(species: str) -> dict:
    gene_groups = ("TRAV", "TRBV", "TRGV", "TRDV")
    return get_v_gene_sequence_data(species, gene_groups)


def get_tr_d_gene_sequence_data(species: str) -> dict:
    gene_groups = ("TRBD", "TRDD")
    return get_d_gene_sequence_data(species, gene_groups)


def get_tr_j_gene_sequence_data(species: str) -> dict:
    gene_groups = ("TRAJ", "TRBJ", "TRGJ", "TRDJ")
    return get_j_gene_sequence_data(species, gene_groups)


def get_ig_v_gene_sequence_data(species: str) -> dict:
    gene_groups = ("IGHV", "IGLV", "IGKV")
    return get_v_gene_sequence_data(species, gene_groups)


def get_ig_d_gene_sequence_data(species: str) -> dict:
    gene_groups = ("IGHD",)
    return get_d_gene_sequence_data(species, gene_groups)


def get_ig_j_gene_sequence_data(species: str) -> dict:
    gene_groups = ("IGHJ", "IGLJ", "IGKJ")
    return get_j_gene_sequence_data(species, gene_groups)


def get_v_gene_sequence_data(species: str, gene_groups: Tuple[str]) -> dict:
    labels = ("FR1-IMGT", "CDR1-IMGT", "FR2-IMGT", "CDR2-IMGT", "FR3-IMGT", "V-REGION")
    return omit_incomplete_regions(get_gene_sequence_data(labels, gene_groups, species))


def get_d_gene_sequence_data(species: str, gene_groups: Tuple[str]) -> dict:
    labels = ("D-REGION",)
    return get_gene_sequence_data(labels, gene_groups, species)


def get_j_gene_sequence_data(species: str, gene_groups: Tuple[str]) -> dict:
    labels = ("J-REGION", "J-MOTIF", "J-PHE", "J-TRP")
    data = get_gene_sequence_data(labels, gene_groups, species)

    # Add known non-canonical cases
    if species == "Homo+sapiens":
        if "TRAJ" in gene_groups:
            data["TRAJ35*01"]["J-conserved"] = "C"
            data["TRAJ35*01"]["J-MOTIF"] = "CGSG"
        if "TRBJ" in gene_groups:
            data["TRBJ2-7*02"]["J-conserved"] = "V"
    elif species == "Mus+musculus":
        if "TRAJ" in gene_groups:
            data["TRAJ7*01"]["J-conserved"] = "L"
            data["TRAJ7*01"]["J-MOTIF"] = "LGKG"
            data["TRAJ44*01"]["J-conserved"] = "L"
            data["TRAJ44*01"]["J-MOTIF"] = "LGAG"

    return add_j_motifs(data)


def omit_incomplete_regions(v_aa_dict):
    for allele, seq_data in v_aa_dict.items():
        # Remove any empty sequences
        for region in (
            "CDR1-IMGT",
            "CDR2-IMGT",
            "FR1-IMGT",
            "FR2-IMGT",
            "FR3-IMGT",
            "V-REGION",
        ):
            if region in seq_data and seq_data[region] == "":
                seq_data.pop(region)

        # Remove CDR1 if FR1 is missing and V starts with CDR1 (CDR1 is likely incomplete)
        if (
            ("V-REGION" in seq_data)
            and ("FR1-IMGT" not in seq_data)
            and ("CDR1-IMGT" in seq_data)
        ):
            if seq_data["V-REGION"].startswith(seq_data["CDR1-IMGT"]):
                seq_data.pop("CDR1-IMGT")

    return v_aa_dict


def get_gene_sequence_data(
    labels: Tuple[str], gene_groups: Tuple[str], species: str
) -> dict:
    data_per_gene_group_per_label = [
        get_sequence_data_for_label_for_gene_group_for_species(
            label, gene_group, species
        )
        for label, gene_group in itertools.product(labels, gene_groups)
    ]

    combined = collections.defaultdict(dict)
    for alleles_dict in data_per_gene_group_per_label:
        for allele, data in alleles_dict.items():
            combined[allele].update(data)

    return combined


def get_sequence_data_for_label_for_gene_group_for_species(
    label: str, gene_group: str, species: str
) -> dict:
    aa_seqs = collections.defaultdict(dict)

    time.sleep(5)  # to prevent getting blocked
    response = requests.get(
        f"https://www.imgt.org/genedb/GENElect?query=8.2+{gene_group}&species={species}&IMGTlabel={label}",
        headers={"User-Agent": "Mozilla/5.0"},
    )

    parser = BeautifulSoup(response.text, features="html.parser")
    fasta = parser.find_all("pre")[1].string

    current_allele = None
    for line in fasta.splitlines():
        if line.startswith(">"):
            fields = line.split("|")
            allele = fields[1]
            functionality = fields[3]

            current_allele = allele

            aa_seqs[current_allele]["functionality"] = functionality

            continue

        if current_allele is None:
            continue

        if label == "J-PHE" and line.strip() != "F":
            continue

        if label == "J-TRP" and line.strip() != "W":
            continue

        if not label in aa_seqs[current_allele]:
            aa_seqs[current_allele][label] = line.strip()
        else:
            aa_seqs[current_allele][label] += line.strip()

    return aa_seqs


def parse_fasta_header(line: str) -> Tuple[str]:
    fields = line.split("|")
    allele_name = fields[1]
    gene, allele_designation = allele_name.split("*")
    functionality = fields[3].strip("()[]")

    return gene, allele_designation, functionality


def get_motif(j_region, conserved_aa):
    if conserved_aa is not None:
        if conserved_aa not in j_region:
            return None

        if j_region.count(conserved_aa) == 1:
            idx = j_region.index(conserved_aa)
            return j_region[idx : idx + 4]

        if (
            j_region.count(conserved_aa + "G") == 1
        ):  # G is a very common second amino acid in the motif
            idx = j_region.index(conserved_aa + "G")
            return j_region[idx : idx + 4]

    cons_aas_regex = "[FW]" if conserved_aa is None else conserved_aa
    motif_regex = ".+(" + cons_aas_regex + "[AGS][A-Z]G)"

    match = re.search(motif_regex, j_region)
    if match:
        return match.group(1)


def add_j_motifs(j_aa_dict):
    for allele, seq_data in j_aa_dict.items():
        if "J-REGION" not in seq_data or len(seq_data["J-REGION"]) < 4:
            continue

        conserved_aa = seq_data.pop(
            "J-PHE", seq_data.pop("J-TRP", seq_data.pop("J-conserved", None))
        )

        if not ("J-MOTIF" in seq_data and len(seq_data["J-MOTIF"]) == 4):
            motif_from_seq = get_motif(seq_data["J-REGION"], conserved_aa)

            if motif_from_seq is not None:
                seq_data["J-MOTIF"] = motif_from_seq

    return j_aa_dict


def combine_symbols(valid_tree: dict, aa_dict: dict) -> dict:
    combined = collections.defaultdict(dict)

    for gene, alleles in valid_tree.items():
        for allele, functionality in alleles.items():
            combined[gene][allele] = {"functionality": functionality}

    for allele_symbol, data in aa_dict.items():
        gene, allele = allele_symbol.split("*")
        if gene not in combined or allele not in combined[gene]:
            raise ValueError(
                f"{allele_symbol} has sequence data but is not a valid gene"
            )

        data = dict(data)
        if "functionality" in data:
            data["functionality"] = data["functionality"].strip("()[]")
            if data["functionality"] != combined[gene][allele]["functionality"]:
                raise ValueError(f"conflicting functionality for {allele_symbol}")

        combined[gene][allele].update(data)

    return {
        gene: dict(sorted(alleles.items()))
        for gene, alleles in sorted(combined.items())
    }


def get_genedb_release() -> str:
    response = requests.get(
        "https://www.imgt.org/download/GENE-DB/RELEASE",
        headers={"User-Agent": "Mozilla/5.0"},
    )
    response.raise_for_status()
    return response.text.strip()


def get_genedb_provenance() -> dict:
    return {"source": "IMGT", "resource": "IMGT/GENE-DB", "version":  get_genedb_release()}


def save_as_json(data: dict, file_name: str) -> None:
    path_to_resources_dir = Path("src") / "tidytcells" / "_resources"
    with open(path_to_resources_dir / file_name, "w", encoding="utf-8") as f:
        json.dump(data, f, indent=4, ensure_ascii=False)


def fetch_hgnc_data() -> DataFrame:
    response = requests.get(
        "https://www.genenames.org/cgi-bin/download/custom?col=gd_hgnc_id&col=gd_app_sym&col=gd_app_name&col=gd_status&col=gd_prev_sym&col=gd_aliases&col=gd_locus_type&col=family.name&status=Approved&hgnc_dbtag=on&order_by=gd_app_sym_sort&format=text&submit=submit",
        stream=True,
    )
    buffer = StringIO(response.text)
    return pd.read_csv(buffer, sep="\t", on_bad_lines="warn")


def _get_hcng_synonyms_data(
    genes: DataFrame, valid_genes: Collection[str],
) -> dict:
    # Only keep genes whose 'approved symbols' are in the provided list of valid genes
    genes = genes[genes["Approved symbol"].map(lambda x: x in valid_genes)].copy()

    # Get genes with "alias symbols"
    genes_with_aliases = genes[genes["Alias symbols"].notna()][
        ["Approved symbol", "Alias symbols"]
    ]
    genes_with_aliases["Alias symbols"] = genes_with_aliases["Alias symbols"].map(
        lambda x: [element.strip() for element in x.split(",")]
    )
    genes_with_aliases.columns = ["Approved symbol", "Synonym"]
    genes_with_aliases = genes_with_aliases.explode("Synonym")

    # Get genes with "previous symbols" (deprecated symbols)
    genes_with_depnames = genes[genes["Previous symbols"].notna()][
        ["Approved symbol", "Previous symbols"]
    ]
    genes_with_depnames["Previous symbols"] = genes_with_depnames[
        "Previous symbols"
    ].map(lambda x: [element.strip() for element in x.split(",")])
    genes_with_depnames.columns = ["Approved symbol", "Synonym"]
    genes_with_depnames = genes_with_depnames.explode("Synonym")

    # Combine and uppercase
    synonyms = pd.concat([genes_with_aliases, genes_with_depnames])
    synonyms["Synonym"] = synonyms["Synonym"].str.upper()

    # Remove ambiguous synonyms
    synonyms = synonyms.groupby("Synonym").aggregate(lambda x: x.tolist())
    synonyms = synonyms[synonyms["Approved symbol"].map(len) == 1].copy()
    synonyms["Approved symbol"] = synonyms["Approved symbol"].map(lambda x: x.pop())

    # Remove redundant items
    synonyms = synonyms[synonyms.index != synonyms["Approved symbol"]]

    return synonyms["Approved symbol"].to_dict()



def get_mh_hgnc_synonyms_data(valid_genes: Collection[str]) -> dict:
    hgnc = fetch_hgnc_data()

    mh_genes = hgnc[hgnc["Gene group name"].notna()]
    mh_genes = mh_genes[
        mh_genes["Gene group name"].str.contains("Histocompatibility complex")
    ]

    synonyms = _get_hcng_synonyms_data(mh_genes, valid_genes)

    # Remove synonyms that overlap with valid gene names
    # unlike TR/IG, three-letter locus prefixes are not removed
    synonyms = {
        key: value for key, value in synonyms.items()
        if key not in valid_genes
    }

    return synonyms


def _remove_valid_receptor_gene_collisions(synonyms: dict, valid_genes: Collection[str]) -> dict:
    '''
    Remove all synonyms that collide with valid gene names (with and without three-letter locus prefix)
    '''
    genes_without_locus = {name[3:] for name in valid_genes}
    exclude = set(valid_genes).union(genes_without_locus)

    return {
        key: value for key, value in synonyms.items()
        if key not in exclude
    }


def get_tr_hgnc_synonyms_data(valid_alleles: Collection[str]) -> dict:
    hgnc = fetch_hgnc_data()

    genes = hgnc[hgnc["Locus type"].notna()]
    genes = genes[genes["Locus type"].str.contains("T cell receptor gene")].copy()

    genes["Approved symbol"] = genes["Approved symbol"].str.replace(
        r"(?<!TR)DV", "/DV", regex=True
    )
    genes["Approved symbol"] = genes["Approved symbol"].str.replace(
        r"OR", "/OR", regex=True
    )

    synonyms = _get_hcng_synonyms_data(genes, valid_alleles)
    return _remove_valid_receptor_gene_collisions(synonyms, valid_alleles.keys())


def get_ig_hgnc_synonyms_data(valid_alleles: Collection[str]) -> dict:
    hgnc = fetch_hgnc_data()

    genes = hgnc[hgnc["Locus type"].notna()]
    genes = genes[genes["Locus type"].str.contains("immunoglobulin gene")].copy()

    genes["Approved symbol"] = genes["Approved symbol"].str.replace(
        r"OR", "/OR", regex=True
    )

    synonyms = _get_hcng_synonyms_data(genes, valid_alleles)
    return _remove_valid_receptor_gene_collisions(synonyms, valid_alleles.keys())


GREEK_TO_NAME = str.maketrans({"α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta"})
GREEK_TO_CHARACTER = str.maketrans({k: v[0] for k, v in GREEK_TO_NAME.items()})


def get_greek_style_synonyms_data(
    mapping: pd.DataFrame,
) -> dict:
    '''
    This function processes specifically the greek character-style curated synonyms.
    It creates three variants of the synonym:
    - Using the greek character (VΔxxx)
    - Spelling out the greek character name (VDELTAxxx)
    - Using the latin character (VDxxx)
    '''
    mapping = mapping[mapping["synonym type"] == "greek"]
    synonyms = mapping.set_index("synonym")[["IMGT"]]

    # # Add alternative spelling variants, e.g. Vbeta8.1 or Vb8.1, and uppercase
    variants = {}
    for legacy, gene in synonyms["IMGT"].items():
        for name in (legacy, legacy.translate(GREEK_TO_NAME), legacy.translate(GREEK_TO_CHARACTER)):
            name = name.upper()
            if variants.get(name, gene) != gene:
                raise ValueError(f"Conflicting synonym {name}: {variants[name]} vs {gene}")
            variants[name] = gene

    return variants



def get_direct_mapping_synonyms_data(
    mapping: pd.DataFrame,
) -> dict:
    '''
    This function processes direct mapping synonyms.
    The synonym names are only translated to upper case.
    '''
    mapping = mapping[mapping["synonym type"] == "direct"]
    mapping["synonym"].str.upper()

    return mapping.set_index("synonym")["IMGT"].to_dict()

def get_curated_synonyms_data(
            species: str,
            valid_alleles: Collection[str],
            mapping_path: Path,
    ) -> dict:
    valid_genes = valid_alleles.keys()

    species_cleaned = species.replace("+", "").replace(" ", "").lower()
    mapping = pd.read_csv(mapping_path, sep="\t", dtype=str)
    mapping = mapping[mapping["species"] == species_cleaned]

    # Only keep valid IMGT names as synonym targets
    # In practice, this filters out multi-gene mappings, which we may want to support at a later point
    subgroups = {gene.split("-")[0] for gene in valid_genes}
    is_valid = mapping["IMGT"].map(lambda gene_str: gene_str in valid_genes or
                                                    gene_str in subgroups or
                                                    all(single_gene in valid_genes for single_gene in gene_str.split(', ')))

    for _, row in mapping.loc[~is_valid].iterrows():
        warnings.warn(f"Omitting {species} synonym {row['synonym']}: target {row['IMGT']} is not a valid gene or subgroup")
    mapping = mapping[is_valid]

    synonyms = {**get_greek_style_synonyms_data(mapping),
                **get_direct_mapping_synonyms_data(mapping)}

    return _remove_valid_receptor_gene_collisions(synonyms, valid_genes)