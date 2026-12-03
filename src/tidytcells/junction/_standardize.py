import logging
from tidytcells import config
from tidytcells import _utils
from tidytcells._resources import (
    AMINO_ACIDS,
    AMINO_ACIDS_WITH_SPECIAL,
    IG_SYMBOLS_BY_SP_DB,
    TR_SYMBOLS_BY_SP_DB,
)

from tidytcells.result._junction import Junction
from tidytcells._utils.alignment import get_is_valid_locus_multi_gene_fn
from tidytcells._utils.parameter import Parameter
from tidytcells._standardized_junction import JunctionStandardizer

logger = logging.getLogger(__name__)


def standardize(
    seq: str,
    locus: str,
    j_symbol: str | None = None,
    v_symbol: str | None = None,
    species: str | None = None,
    allow_c_correction: bool | None = None,
    allow_fw_correction: bool | None = None,
    enforce_functional_v: bool | None = None,
    enforce_functional_j: bool | None = None,
    max_v_reconstruction: int | None = None,
    max_j_reconstruction: int | None = None,
    allow_special_chars: bool | None = None,
    log_failures: bool | None = None,
    suppress_warnings: bool | None = None,
) -> Junction:
    """
    Corrects a given CDR3/Junction sequence into a valid
    and complete Junction sequence, based on alignment to V and J genes.
    This may include recovery of incorrectly trimmed amino acids,
    correction of sequencing errors in the conserved start and end positions,
    or trimming of unnecessary amino acids at the beginning and end of the sequence.

    Parameters
    ----------
    seq
        The junction sequence.
    locus
        String value representing the locus (TRA, TRB, IGH, IGL, etc;
        TR or IG may be used if a more precise locus is unknown).
        This is used to select an applicable subset of V and J genes for junction correction.
    j_symbol
        The TR/IG J symbol used to correct the end of the junction sequence.
        If a specific J allele is supplied (e.g., human TRAJ1*01),
        the junction is corrected according to the known sequence
        for this J allele. If a less precise gene or subgroup is given
        (e.g., human TRAJ23 which has multiple alleles),
        all associated allele sequences will be tested for the best alignment.
        Multiple j_symbols may be given, separated by comma ',' (e.g., TRAJ13*01,TRAJ13*02).
        If no J symbol is given, all J genes for the given species + locus will be tested.
    v_symbol
        The TR/IG V symbol used to correct the start of the junction sequence.
        If a specific V allele is supplied (e.g., human TRAV1-1*01),
        the junction is corrected according to the known sequence
        for this V allele. If a less precise gene or subgroup is given
        (e.g., human TRAV1-1 which has multiple alleles, or TRAV1 which has multiple genes),
        all associated allele sequences will be tested for the best alignment.
        Multiple v_symbols may be given, separated by comma ',' (e.g., TRAV1-1*01,TRAV1-1*02).
        If no V symbol is given, all V genes for the given species + locus will be tested.
    species
        The species that produced the underlying receptor. Defaults to ``homosapiens``.
    allow_c_correction
        Whether to allow the first amino acid in the input sequence to be corrected to 'C'
        if it is a potential sequencing error (only "W", "S", "R", "G", "Y", "F")
        and correction improves the V gene alignment. Defaults to ``False``.
    allow_fw_correction
        Whether to allow the last amino acid in the input sequence to be corrected to 'F' or 'W'
        if it is a potential sequencing error (only "I", "L", "V", "Y", "S", "C", "G", "R")
        and correction improves the J gene alignment. Defaults to ``False``.
    enforce_functional_v
        Only consider V genes which are annotated to be 'functional' (excluding ORFs and pseudogenes).
        Defaults to ``True``.
    enforce_functional_j
        Only consider J genes which are annotated to be 'functional' (excluding ORFs and pseudogenes).
        Due to its shorter size it can be difficult to determine whether a J gene is truly functional,
        and including ORFs/pseudogenes is therefore recommended for J genes but not for V genes.
        Defaults to ``False``.
    max_v_reconstruction
        The maximum number of amino acids to reconstruct based on V gene information.
        Defaults to 1 (only construct the conserved C). It is recommended to only set this number
        to a value greater than 1 if V symbol information is supplied, and generally not recommended to set
        the value larger than 3.
    max_j_reconstruction
        The maximum number of amino acids to reconstruct based on J gene information.
        Defaults to 1 (only construct the conserved F / W / C). It is recommended to only set this number
        to a value greater than 1 if J symbol information is supplied, and generally not recommended to set
        the value larger than 3.
    allow_special_chars
        Whether to allow special characters 'X', '#' and '*' in the input sequence. This will only affect input
        validation, but not the result Junction (special characters will not be added).
        If ``False``, standardization automatically fails if special characters occur in the input sequence.
        Defaults to ``False``.
    log_failures
        Report standardization failures through logging (at level ``WARNING``).
        Defaults to ``True``.
    suppress_warnings
        Disable warnings that are usually logged when standardization fails.
        Deprecated in favour of `log_failures`.

    Returns
    -------
    ~tidytcells.result.Junction
        A standardized CDR3 junction.
        For details on how to use this output, please refer to the class documentation.

    Examples
    --------

        Strings that look like junction sequences will be accepted and corrected to capitalised form.
        Use attributes 'junction' and 'cdr3' to retrieve the corrected sequences.

        >>> result = tt.junction.standardize("csadaf", locus="TR")
        >>> result.is_standardized
        True
        >>> result.junction
        'CSADAF'
        >>> result.cdr3
        'SADA'

        Strings that are valid amino acid sequences but do not start and end
        with the conserved residues can be corrected based on V/J gene or locus information.
        When no gene information is provided, all genes for the given locus are tried.

        >>> tt.junction.standardize("ASQY", locus="TR").junction
        'CASQYF'

        When the provided sequence is too long, it will be trimmed.

        >>> tt.junction.standardize("yicsadafg", locus="TR").junction
        'CSADAF'

        The best matching V and J alleles on which the standardization was based are recorded
        in 'v_gene_match' and 'j_gene_match', along with their alignment scores in 'v_score' and
        'j_score'. If multiple alleles have the same score, all are listed.

        >>> result = tt.junction.standardize("CASSPGGADRRIDGYTF", locus="TR")
        >>> result.v_gene_match
        'TRBV18*01, TRBV18*02'
        >>> result.v_score
        5
        >>> result.j_gene_match
        'TRBJ1-2*01'
        >>> result.j_score
        4

        When `v_symbol` or `j_symbol` is supplied, only alleles of the given genes are considered.

        >>> result = tt.junction.standardize(
        ...     "CASSPGGADRRIDGYTF", locus="TRB", v_symbol="TRBV6-5", j_symbol="TRBJ1-2"
        ... )
        >>> result.v_gene_match
        'TRBV6-5*01'
        >>> result.v_score
        4

        The conserved trailing residue can be intelligently inferred if
        `j_symbol` is supplied.

        >>> tt.junction.standardize("CSADKLI", locus="TR", j_symbol="TRAJ38").junction
        'CSADKLIW'
        >>> tt.junction.standardize("CSADKLI", locus="TR", j_symbol="TRAJ37").junction
        'CSADKLIF'

        Missing conserved leading C residues can be inferred from the `v_symbol`, even
        when the provided sequence already starts with a C.

        >>> tt.junction.standardize("CSYAYVF", locus="IG", v_symbol="IGLV2-11").junction
        'CCSYAYVF'
        >>> tt.junction.standardize("CSYAYVF", locus="IG", v_symbol="IGLV2-14").junction
        'CSYAYVF'

        Automatic correction of sequencing errors in the leading/trailing amino acid may be
        enabled with `allow_c_correction` and `allow_fw_correction`. This will only correct
        amino acids which could have occurred with 1 nucleotide difference in the codon.

        >>> tt.junction.standardize("WASSPGVFGANVLTF", locus="TR", allow_c_correction=True).junction
        'CASSPGVFGANVLTF'

        Reconstruction of more than 1 amino acid can be enabled with `max_v_reconstruction`
        and `max_j_reconstruction`. Since this potentially adds many amino acids to the
        provided sequence, it is recommended to set `v_symbol` and `j_symbol` as precisely
        as possible to ensure correct results.

        >>> tt.junction.standardize(
        ...     "MRESENMD",
        ...     locus="TRA",
        ...     v_symbol="TRAV14/DV4",
        ...     j_symbol="TRAJ12",
        ...     max_v_reconstruction=3,
        ...     max_j_reconstruction=8,
        ... ).junction
        'CAMRESENMDSSYKLIF'

        Sequences which cannot be standardized to junctions will be rejected.
        The result object will provide an error message and attempted partial fix.

        >>> result = tt.junction.standardize("ASWEHGH", locus="TR")
        >>> print(result.junction)
        None
        >>> result.is_standardized
        False
        >>> result.error
        'J alignment unsuccessful for any J symbol (homosapiens)'
        >>> result.attempted_fix
        'CASWEHGH'

        If standardization fails solely because multiple reconstructions are possible,
        all candidate junctions can be retrieved with 'ambiguous_junctions'.

        >>> result = tt.junction.standardize(
        ...     "SEPGGADRRIDGYTF",
        ...     locus="TR",
        ...     v_symbol="TRBV10-1,TRBV10-3",
        ...     max_v_reconstruction=3,
        ... )
        >>> result.is_ambiguous
        True
        >>> result.ambiguous_junctions
        ['CAISEPGGADRRIDGYTF', 'CASSEPGGADRRIDGYTF']

        Other available properties are 'original_input', 'species' and 'germline_database'.

        >>> result = tt.junction.standardize("CASSPGGADRRIDGYTF", locus="TR")
        >>> result.original_input
        'CASSPGGADRRIDGYTF'
        >>> result.species
        'homosapiens'
        >>> result.germline_database
        {'source': 'IMGT', 'resource': 'IMGT/GENE-DB', 'version': '202646-7'}

    .. topic:: Decision Logic

        To provide an easy way to gauge the scope and limitations of
        standardization, below is a simplified overview of the decision logic
        employed when attempting to standardize a junction sequence. For more
        detail, please refer to the
        `source code <https://github.com/yutanagano/tidytcells>`_.

        .. code-block:: none

            0. sanity-check input
            Skip standardization if invalid parameters are passed (empty sequence, invalid amino acids,
            unsupported species or germline database, etc)

            1. select candidate V/J genes
            Retrieve all possible V and J alleles based on `locus`, `v_symbol`, `j_symbol`,
            `enforce_functional_v` and `enforce_functional_j`
            Alleles of the same gene with identical sequences are collapsed

            IF an allele-level V/J symbol is provided for which no sequence information is known:
                set standardization status as failed (no sequence information known for <symbol>)

            2. align sequence to V/J genes
            Align the sequence to each candidate V and J sequence through a sliding window approach:
                - Allow any number of amino acids to be removed from the V gene C-terminus or J gene N-terminus
                  (simulating junction site deletion)
                - Score alignments with +1 per match, a mismatch penalty (TR: -1.5, IG: -0.75),
                  and 0 for terminal overhangs
                - Keep only alignments reaching a minimum score (TR: 2, IG: 1)
                - Keep only the highest scoring V and J alignments

            IF (`allow_c_correction` is True AND sequence start is in ("W", "S", "R", "G", "Y", "F")) OR
               (`allow_fw_correction` is True AND sequence end is in ("I", "L", "V", "Y", "S", "C", "G", "R")):

                Repeat alignments with the 'sequencing error corrected' sequence (start -> C; end -> F or W)
                IF the corrected sequence yields a higher alignment score without changing the sequence length:
                    overwrite the original sequence with the corrected sequence

            IF no alignments are found:
                set standardization status as failed (<V/J> alignment unsuccessful)

            3. correct J side
            FOR each J alignment:
                compute the corrected sequence (unchanged, trimmed, or extended with up to
                `max_j_reconstruction` amino acids)

            IF any alignment matches the sequence perfectly up to the conserved amino acid:
                no J side correction needed, skip to step 4

            IF multiple corrections remain:
                prefer corrections adding only 1 terminal amino acid
                IF corrections differ only in the last amino acid, prefer canonical F / W

            IF no J side corrections remain:
                set standardization status as failed (J side reconstruction unsuccessful)

            IF multiple contradicting J side corrections remain:
                set standardization status as failed (J side reconstruction ambiguous)

            4. correct V side
            FOR each V alignment:
                compute the corrected sequence (unchanged, trimmed, or extended with up to
                `max_v_reconstruction` amino acids)
            Keep only corrections starting with C

            IF any alignment matches the sequence perfectly up to the conserved leading C:
                no V side correction needed, skip to step 5

            IF any correction adds only 1 leading C:
                keep only this correction, skip to step 5

            IF no V side corrections remain:
                set standardization status as failed (V side reconstruction unsuccessful)

            IF multiple contradicting V side corrections remain:
                set standardization status as failed (V side reconstruction ambiguous)

            5. check length
            IF the length of the remaining sequence is < 6:
                set standardization status as failed (junction too short)

            6. finalisation
            Record the best matching V and J alleles and their alignment scores
            IF standardization failed solely due to ambiguity:
                record all candidate junctions in `ambiguous_junctions`
            IF standardization has not failed:
                consider standardization a success
            RETURN :py:class:`~tidytcells.result.Junction`

    """
    seq = Parameter(seq, "seq").throw_error_if_not_of_type(str).value
    locus = (
        Parameter(locus, "locus")
        .throw_error_if_not_one_of(
            "TRA", "TRB", "TRG", "TRD", "IGH", "IGK", "IGL", "IG", "TR"
        )
        .value
    )
    j_symbol = (
        Parameter(j_symbol, "j_symbol")
        .throw_error_if_not_of_type(str, optional=True)
        .throw_error_if_failed_test(
            test=get_is_valid_locus_multi_gene_fn(locus, "J"),
            mssg=f'is not a valid J gene for "locus" {locus}',
            optional=True,
        )
        .value
    )
    v_symbol = (
        Parameter(v_symbol, "v_symbol")
        .throw_error_if_not_of_type(str, optional=True)
        .throw_error_if_failed_test(
            test=get_is_valid_locus_multi_gene_fn(locus, "V"),
            mssg=f'is not a valid V gene for "locus" {locus}',
            optional=True,
        )
        .value
    )
    species = (
        Parameter(species, "species")
        .set_default("homosapiens")
        .throw_error_if_not_of_type(str)
        .value
    )
    allow_c_correction = (
        Parameter(allow_c_correction, "allow_c_correction")
        .set_default(False)
        .throw_error_if_not_of_type(bool)
        .value
    )
    allow_fw_correction = (
        Parameter(allow_fw_correction, "allow_fw_correction")
        .set_default(False)
        .throw_error_if_not_of_type(bool)
        .value
    )
    enforce_functional_v = (
        Parameter(enforce_functional_v, "enforce_functional_v")
        .set_default(True)
        .throw_error_if_not_of_type(bool)
        .value
    )
    enforce_functional_j = (
        Parameter(enforce_functional_j, "enforce_functional_j")
        .set_default(False)
        .throw_error_if_not_of_type(bool)
        .value
    )
    max_v_reconstruction = (
        Parameter(max_v_reconstruction, "max_v_reconstruction")
        .set_default(1)
        .throw_error_if_not_of_type(int)
        .value
    )
    max_j_reconstruction = (
        Parameter(max_j_reconstruction, "max_j_reconstruction")
        .set_default(1)
        .throw_error_if_not_of_type(int)
        .value
    )
    allow_special_chars = (
        Parameter(allow_special_chars, "allow_special_chars")
        .set_default(False)
        .throw_error_if_not_of_type(bool)
        .value
    )
    suppress_warnings_inverted = (
        not suppress_warnings if suppress_warnings is not None else None
    )
    log_failures = (
        Parameter(log_failures, "log_failures")
        .set_default(True)
        .resolve_with_alias(suppress_warnings_inverted, "suppress_warnings")
        .throw_error_if_not_of_type(bool)
        .value
    )

    species = _utils.clean_and_lowercase(species)
    original_input = seq

    seq = seq.upper().strip()

    legal_chars = AMINO_ACIDS_WITH_SPECIAL if allow_special_chars else AMINO_ACIDS

    for char in seq:
        if char not in legal_chars:
            if log_failures:
                logger.warning(
                    f"Failed to standardize {original_input}. Not a valid amino acid sequence, found: {char}"
                )
            return Junction(
                original_input, f"Not a valid amino acid sequence, found: {char}"
            )

    if len(seq) == 0:
        if log_failures:
            logger.warning("Empty sequence input")
        return Junction(original_input, "Empty sequence input")

    if locus[0:2] == "TR":
        registry = TR_SYMBOLS_BY_SP_DB
    elif locus[0:2] == "IG":
        registry = IG_SYMBOLS_BY_SP_DB
    else:
        msg = _utils.unsupported_locus_message(locus, species, ("TR", "IG"))
        if log_failures:
            logger.warning(f"{msg} Skipping junction standardization.")

        return Junction(original_input, msg)

    if species not in registry:
        msg = _utils.unsupported_species_message(species, registry.keys())
        if log_failures:
            logger.warning(f"{msg} Skipping junction standardization.")

        return Junction(original_input, msg)

    receptor_databases = registry[species]

    receptor_database = config.get_receptor_database()
    if receptor_database not in receptor_databases:
        msg = _utils.unsupported_receptor_database_message(
            receptor_database,
            species,
            receptor_databases.keys(),
            locus=locus,
        )
        if log_failures:
            logger.warning(f"{msg} Skipping junction standardization.")

        return Junction(original_input, msg)

    allele_tree = receptor_databases[receptor_database]["symbols"]
    germline_database_info = receptor_databases[receptor_database]["provenance"]

    result = JunctionStandardizer(
        seq=seq,
        locus=locus,
        j_symbol=j_symbol,
        v_symbol=v_symbol,
        allow_c_correction=allow_c_correction,
        allow_fw_correction=allow_fw_correction,
        enforce_functional_v=enforce_functional_v,
        enforce_functional_j=enforce_functional_j,
        max_v_reconstruction=max_v_reconstruction,
        max_j_reconstruction=max_j_reconstruction,
        species=species,
        germline_database=germline_database_info,
        allele_tree=allele_tree,
    ).result

    if (not result.is_standardized) and log_failures:
        logger.warning(_utils.standardization_failure_message(result))

    return result


def standardise(*args, **kwargs) -> Junction:
    """Alias for :py:func:`tidytcells.junction.standardize`."""
    return standardize(*args, **kwargs)