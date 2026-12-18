import re


# (?P<family>\d+) is the gene family number
# (?: … )? is an optional position after the family, in one of two styles:
#    simple style: an S or ., followed by digits only
#    IMGT style: an optional D (duplicated gene), then -, then one of three things:
#       NL\d+: not localized, e.g. 1-NL1.
#       \d+(?:-\d+)*: one or more dash-joined numbers, e.g. 7-1, 13D-4, 1-69-6.
#       [A-Z](?![A-Z0-9]): a single letter that isn't followed by a letter or digit, e.g. 1-f
# (?![S.\d]) means the match can't end right before an S, a . or a digit:

GENE_DESIGNATION_PATTERN = re.compile(
    r"""
    (?:(?P<clan>\([IV]+\))-)?
    (?P<family>\d+)
    (?:
        [S.] (?P<simple_gene_position>\d+)
      | D?-  (?P<imgt_gene_position> NL\d+ | \d+(?:-\d+)* | [A-Z](?![A-Z0-9]) )
    )?
    (?![S.\d])
    """,
    flags=re.IGNORECASE | re.VERBOSE,
)

def normalize_imgt_gene_position(position: str) -> str:
    if position.upper().startswith("NL"):
        return f"NL{int(position[2:])}"

    if position.isalpha():
        return position.upper()

    return "-".join(str(int(part)) for part in position.split("-"))


def parse_gene_designations(symbol: str) -> list[str]:
    designations = []

    for match in GENE_DESIGNATION_PATTERN.finditer(symbol.split("*")[0]):
        gene_designation = str(int(match["family"]))

        if match["clan"]:
            gene_designation = f"{match['clan'].upper()}-{gene_designation}"

        if match["simple_gene_position"]:
            gene_designation += f"-{int(match['simple_gene_position'])}"
        elif match["imgt_gene_position"]:
            gene_designation += f"-{normalize_imgt_gene_position(match['imgt_gene_position'])}"

        designations.append(gene_designation)

    return designations