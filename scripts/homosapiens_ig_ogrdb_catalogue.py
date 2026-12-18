import collections
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
from typing import Dict
import script_utility

LOCI = ("IGH", "IGK", "IGL")

V_REGIONS = (
    ("fwr1", "FR1-IMGT"),
    ("cdr1", "CDR1-IMGT"),
    ("fwr2", "FR2-IMGT"),
    ("cdr2", "CDR2-IMGT"),
    ("fwr3", "FR3-IMGT"),
)

CODON_TABLE = {
    "TTT": "F",
    "TTC": "F",
    "TTA": "L",
    "TTG": "L",
    "CTT": "L",
    "CTC": "L",
    "CTA": "L",
    "CTG": "L",
    "ATT": "I",
    "ATC": "I",
    "ATA": "I",
    "ATG": "M",
    "GTT": "V",
    "GTC": "V",
    "GTA": "V",
    "GTG": "V",
    "TCT": "S",
    "TCC": "S",
    "TCA": "S",
    "TCG": "S",
    "CCT": "P",
    "CCC": "P",
    "CCA": "P",
    "CCG": "P",
    "ACT": "T",
    "ACC": "T",
    "ACA": "T",
    "ACG": "T",
    "GCT": "A",
    "GCC": "A",
    "GCA": "A",
    "GCG": "A",
    "TAT": "Y",
    "TAC": "Y",
    "TAA": "*",
    "TAG": "*",
    "CAT": "H",
    "CAC": "H",
    "CAA": "Q",
    "CAG": "Q",
    "AAT": "N",
    "AAC": "N",
    "AAA": "K",
    "AAG": "K",
    "GAT": "D",
    "GAC": "D",
    "GAA": "E",
    "GAG": "E",
    "TGT": "C",
    "TGC": "C",
    "TGA": "*",
    "TGG": "W",
    "CGT": "R",
    "CGC": "R",
    "CGA": "R",
    "CGG": "R",
    "AGT": "S",
    "AGC": "S",
    "AGA": "R",
    "AGG": "R",
    "GGT": "G",
    "GGC": "G",
    "GGA": "G",
    "GGG": "G",
}


def main() -> None:
    print("Fetching IG germline sets from OGRDB...")
    germline_sets = {locus: download_germline_set(locus) for locus in LOCI}

    print("Converting IG gene sequence data...")
    sequence_data = get_ig_aa_sequence_data(germline_sets)

    print("Compiling valid IG genes...")
    valid_genes = get_valid_gene_data(sequence_data)

    combined = script_utility.combine_symbols(valid_genes, sequence_data)
    script_utility.save_as_json(
        {"provenance": get_ogrdb_provenance(germline_sets), "symbols": combined},
        "homosapiens_ig_ogrdb_symbols.json",
    )


def get_ogrdb_provenance(germline_sets: Dict[str, dict]) -> dict:
    versions = {}

    for locus, germline_set_file in germline_sets.items():
        germline_set = germline_set_file["GermlineSet"]
        assert len(germline_set) == 1, f"Found multiple germline sets for {locus}"
        versions[germline_set[0]["germline_set_name"]] = str(
            germline_set[0]["release_version"]
        )

    return {
        "source": "OGRDB",
        "resource": "AIRR-C human IG reference sets",
        "version": versions,
    }


def download_germline_set(locus: str) -> dict:
    if shutil.which("download_germline_set") is None:
        raise RuntimeError(
            "download_germline_set not found, install with 'pip install receptor-utils'"
        )

    command = ["download_germline_set", "Homo sapiens", locus, "-f", "AIRRC-JSON"]

    if locus == "IGH":
        command += ["-n", "IGH_VDJ"]

    # the tool can only write to a file (with a name it picks), so read it back from a temporary directory
    with tempfile.TemporaryDirectory() as tmp_dir:
        subprocess.run(command, cwd=tmp_dir, check=True)
        downloaded = list(Path(tmp_dir).glob("*.json"))
        assert len(downloaded) == 1, (
            f"Expected one downloaded file for {locus}, found {len(downloaded)}"
        )

        with open(downloaded[0], "r") as f:
            return json.load(f)


def get_ig_aa_sequence_data(germline_sets: Dict[str, dict]) -> dict:
    alleles = get_alleles(germline_sets)

    v_gene_sequence_data = get_v_gene_sequence_data(alleles)
    d_gene_sequence_data = get_d_gene_sequence_data(alleles)
    j_gene_sequence_data = get_j_gene_sequence_data(alleles)
    return {**v_gene_sequence_data, **d_gene_sequence_data, **j_gene_sequence_data}


def get_valid_gene_data(sequence_data: dict) -> dict:
    valid_genes = collections.defaultdict(dict)

    for allele, data in sequence_data.items():
        gene, designation = allele.split("*")
        valid_genes[gene][designation] = data["functionality"]

    return {
        gene: dict(sorted(alleles.items()))
        for gene, alleles in sorted(valid_genes.items())
    }


def get_alleles(germline_sets: Dict[str, dict]) -> dict:
    alleles = {}

    for locus, germline_set_file in germline_sets.items():
        germline_set = germline_set_file["GermlineSet"]
        assert len(germline_set) == 1, f"Found multiple germline sets for {locus}"

        for allele in germline_set[0]["allele_descriptions"]:
            alleles[allele["label"]] = allele

    return alleles


def get_alleles_of_type(alleles: dict, sequence_type: str) -> dict:
    alleles_of_type = {}

    for name, allele in alleles.items():
        if allele["sequence_type"] != sequence_type:
            continue

        if not allele["coding_sequence"]:
            print(f"Warning: {name} has no coding sequence, skipping")
            continue

        alleles_of_type[name] = allele

    return alleles_of_type


def get_v_gene_sequence_data(alleles: dict) -> dict:
    aa_seqs = collections.defaultdict(dict)

    for name, allele in get_alleles_of_type(alleles, "V").items():
        nt_seq = allele["coding_sequence"].upper()
        v_region = translate(nt_seq)

        aa_seqs[name]["functionality"] = get_functionality(allele)
        aa_seqs[name].update(get_v_regions(name, allele, nt_seq))
        aa_seqs[name]["V-REGION"] = v_region

    return script_utility.omit_incomplete_regions(aa_seqs)


def get_d_gene_sequence_data(alleles: dict) -> dict:
    aa_seqs = collections.defaultdict(dict)

    for name, allele in get_alleles_of_type(alleles, "D").items():
        aa_seqs[name]["functionality"] = get_functionality(allele)
        aa_seqs[name]["D-REGION"] = translate(allele["coding_sequence"].upper())

    return aa_seqs


def get_j_gene_sequence_data(alleles: dict) -> dict:
    aa_seqs = collections.defaultdict(dict)

    for name, allele in get_alleles_of_type(alleles, "J").items():
        frame = allele["j_codon_frame"]

        if frame is None:
            print(f"Warning: {name} has no J codon frame, skipping")
            continue

        j_region = translate(allele["coding_sequence"].upper()[frame - 1 :])

        aa_seqs[name]["functionality"] = get_functionality(allele)
        aa_seqs[name]["J-REGION"] = j_region

        conserved_aa = get_conserved_aa(name, allele, j_region)

        if conserved_aa == "F":
            aa_seqs[name]["J-PHE"] = conserved_aa
        elif conserved_aa == "W":
            aa_seqs[name]["J-TRP"] = conserved_aa
        elif conserved_aa is not None:
            aa_seqs[name]["J-conserved"] = conserved_aa

    return script_utility.add_j_motifs(aa_seqs)


def get_v_regions(name: str, allele: dict, nt_seq: str) -> dict:
    delineations = [
        d
        for d in allele["v_gene_delineations"] or []
        if d["delineation_scheme"] == "IMGT"
    ]

    if len(delineations) == 0:
        print(f"Warning: {name} has no IMGT delineation, only V-REGION available")
        return {}

    delineation = delineations[0]
    regions = {}

    for stem, label in V_REGIONS:
        start, end = delineation[f"{stem}_start"], delineation[f"{stem}_end"]

        if start is None or end is None:
            print(f"Warning: {name} has no {label} coordinates, region omitted")
            continue

        if (start - 1) % 3 != 0 or (end - start + 1) % 3 != 0:
            print(f"Warning: {name} {label} is not codon aligned, region omitted")
            continue

        regions[label] = translate(nt_seq[start - 1 : end])

    return regions


def get_conserved_aa(name: str, allele: dict, j_region: str) -> str:
    # j_cdr3_end marks the first nucleotide of the conserved anchor codon
    if allele["j_cdr3_end"] is None:
        print(f"Warning: {name} has no j_cdr3_end, conserved residue unknown")
        return None

    offset = allele["j_cdr3_end"] - allele["j_codon_frame"]

    if offset < 0 or offset % 3 != 0 or offset // 3 >= len(j_region):
        print(
            f"Warning: {name} j_cdr3_end is not codon aligned, conserved residue unknown"
        )
        return None

    return j_region[offset // 3]


def get_functionality(allele: dict) -> str:
    return "F" if allele["functional"] else "NF"


def translate(nt_seq: str) -> str:
    codons = [nt_seq[i : i + 3] for i in range(0, len(nt_seq) - len(nt_seq) % 3, 3)]
    return "".join(
        CODON_TABLE[codon] if codon in CODON_TABLE else "X" for codon in codons
    )


if __name__ == "__main__":
    main()