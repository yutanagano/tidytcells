class Junction:
    """
    A wrapper object for the CDR3 junction sequence.

    If standardization was successful, this object provides access to the standardized junction and CDR3.
    When failed, the error message(s) and attempted partially standardized CDR3 can be retrieved.
    """

    def __init__(
        self,
        original_input: str,
        error: str | None,
        corrected_junction: str | None = None,
        ambiguous_junctions: list | None = None,
        species: str | None = None,
        j_gene_match: str | None = None,
        v_gene_match: str | None = None,
        j_gene_score: float | None = None,
        v_gene_score: float | None = None,
        germline_database: dict | None = None,
    ) -> None:
        self._original_input = original_input
        self._error = error
        self._corrected_junction = corrected_junction
        self._ambiguous_junctions = ambiguous_junctions
        self._species = species
        self._j_gene_match = j_gene_match
        self._v_gene_match = v_gene_match
        self._j_gene_score = j_gene_score
        self._v_gene_score = v_gene_score
        self._germline_database = germline_database

    def __str__(self) -> str:
        str_repr = self.junction

        if str_repr is not None:
            return str_repr
        else:
            return ""

    @property
    def original_input(self) -> str | None:
        """The original input sequence."""
        return self._original_input

    @property
    def error(self) -> str | None:
        """The error message, only if standardization failed, otherwise ``None``."""
        return self._error

    @property
    def is_standardized(self) -> bool:
        """``True`` if the standardization was successful, ``False`` otherwise."""
        return self.error is None

    @property
    def is_ambiguous(self) -> bool:
        """``True`` if the standardization was ambiguous, ``False`` otherwise.
        If ``True``, all junctions can be retrieved with `ambiguous_junctions`."""
        return self.ambiguous_junctions is not None

    @property
    def attempted_fix(self) -> str | None:
        """
        The best attempt at fixing the input sequence, only if standardization failed,
        if the standardization was a success this returns ``None``.
        """
        if not self.is_standardized:
            return self._corrected_junction

    @property
    def junction(self) -> str | None:
        """The IMGT-junction, including conserved leading C and trailing F / W / C if the standardization was successful, otherwise ``None``."""
        if self.is_standardized:
            return self._corrected_junction

    @property
    def cdr3(self) -> str | None:
        """The IMGT-CDR3, excluding conserved leading C and trailing F / W / C if the standardization was successful, otherwise ``None``."""
        if self.is_standardized:
            if (
                self._corrected_junction is not None
                and len(self._corrected_junction) > 2
            ):
                return self._corrected_junction[1:-1]

    @property
    def ambiguous_junctions(self) -> list[str] | None:
        """
        All candidate junctions, only if standardization failed solely due to V and/or J side
        reconstruction being ambiguous, otherwise ``None``.
        """
        if not self.is_standardized:
            return self._ambiguous_junctions

    @property
    def species(self) -> str | None:
        """The species used for the gene lookup to validate the CDR3 junction."""
        return self._species

    @property
    def j_gene_match(self) -> str | None:
        """The closest matching J allele(s) that were used to validate or reconstruct the CDR3 junction.
        Alleles with identical sequence information are grouped together; if multiple alleles have an
        identical matching score, the returned allele symbols will be separated by ', '.
        """
        return self._j_gene_match

    @property
    def j_score(self) -> float | None:
        """The alignment score of the best matching J gene(s)."""
        return self._j_gene_score

    @property
    def v_gene_match(self) -> str | None:
        """The closest matching V allele(s) that were used to validate or reconstruct the CDR3 junction.
        Alleles with identical sequence information are grouped together; if multiple alleles have an
        identical matching score, the returned allele symbols will be separated by ', '.
        """
        return self._v_gene_match

    @property
    def v_score(self) -> float | None:
        """The alignment score of the best matching V gene(s)."""
        return self._v_gene_score

    @property
    def germline_database(self) -> dict | None:
        """
        The germline database that was used to standardize this junction.
        The return value will contain a dictionary specifying the source (``"IMGT"`` / ``"OGRDB"``), resource and version number.
        """
        return self._germline_database