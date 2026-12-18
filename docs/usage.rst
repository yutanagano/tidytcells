Usage
=====

:py:mod:`tidytcells`' structure
-------------------------------

:py:mod:`tidytcells` is comprised of several modules, each of which provide a set of functions that help process a particular type of data that
bioinformaticians working on T cell receptor (TR), Major Histocompatibility (MH) or Immunoglobulin (IG) data may come across.

The submodules are:

+-------------------------------+------------------------------------------------------+---------------------------------------------+
| Submodule                     | For                                                  | Supported species                           |
+===============================+======================================================+=============================================+
| :py:mod:`tidytcells.tr`       | TR gene/allele data                                  | ``homosapiens`` (default), ``musmusculus``  |
+-------------------------------+------------------------------------------------------+---------------------------------------------+
| :py:mod:`tidytcells.ig`       | IG gene/allele data                                  | ``homosapiens`` (default), ``musmusculus``  |
+-------------------------------+------------------------------------------------------+---------------------------------------------+
| :py:mod:`tidytcells.junction` | TR/IG JUNCTION or CDR3-IMGT amino acid sequence data | ``homosapiens`` (default), ``musmusculus``  |
+-------------------------------+------------------------------------------------------+---------------------------------------------+
| :py:mod:`tidytcells.mh`       | MH gene/allele data                                  | ``homosapiens`` (default), ``musmusculus``, |
|                               |                                                      | ``bostaurus``, ``macacamulatta``,           |
|                               |                                                      | ``macacafascicularis``, ``pantroglodytes``, |
|                               |                                                      | ``rattusnorvegicus``, ``susscrofa``         |
+-------------------------------+------------------------------------------------------+---------------------------------------------+


.. tip::

    The :py:mod:`tidytcells.junction` submodule has undergone major updates in v3!
    Junction sequences are now standardized based on alignment to the V/J allele sequences.
    This allows for much more accurate junction standardization and validation, including trimming
    and reconstruction of junctions that are too long or short, and sequencing error corrections.
    See :ref:`junction-standardization` for an overview.


For ease of use, function APIs are standardized across modules wherever possible; for example, each module has a function named ``standardize`` (see below) which standardizes data to standardized nomenclature from `IMGT/GENE-DB <https://www.imgt.org/genedb/>`_, `OGRDB <https://ogrdb.airr-community.org/>`_, `IPD-IMGT/HLA <https://www.ebi.ac.uk/ipd/imgt/hla/>`_ and `MRO <https://github.com/IEDB/MRO>`_.
Refer to :ref:`here <api>` for a full review of :py:mod:`tidytcells`' API.


Standardizing data and using result objects
-------------------------------------------

Each submodule provides a ``standardize`` function (``standardise`` is a valid alias as well), which can be used on individual values or applied across a whole dataset.
It returns a result object giving access to the standardized symbol and further information:

>>> import tidytcells as tt
>>> result = tt.tr.standardize("TCRBV28*01")
>>> result.symbol
'TRBV28*01'
>>> result.gene
'TRBV28'
>>> result.gene_type
'V'
>>> result = tt.junction.standardize("CASSPGGADRRIDGYTF", locus="TR")
>>> result.junction
'CASSPGGADRRIDGYTF'
>>> result.cdr3
'ASSPGGADRRIDGYT'

When standardization fails, the result provides an error message and, where possible, a best attempted fix:

>>> result = tt.tr.standardize("tcrBV1", enforce_functional=True)
>>> result.is_standardized
False
>>> result.error
'Gene has no functional alleles'
>>> result.attempted_fix
'TRBV1'

Result objects also provide useful result-specific properties and utility functions.
See the :py:class:`~tidytcells.result.ReceptorGene`, :py:class:`~tidytcells.result.Junction` and :py:class:`~tidytcells.result.MhGene` classes for the full overview.
For example, TR/IG results can retrieve all alleles belonging to the standardized symbol, along with their amino acid sequence:

>>> result = tt.ig.standardize("IGHV3-23")
>>> result.get_all_alleles()
['IGHV3-23*01', 'IGHV3-23*02', 'IGHV3-23*03', 'IGHV3-23*04', 'IGHV3-23*05', 'IGHV3-23D*01']
>>> result.get_aa_sequences(sequence_type="CDR2")
{'IGHV3-23*01': 'ISGSGGST', 'IGHV3-23*02': 'ISGSGGST', 'IGHV3-23*03': 'IYSGGSST', 'IGHV3-23*04': 'ISGSGGST', 'IGHV3-23*05': 'IYSSGSST', 'IGHV3-23D*01': 'ISGSGGST'}

See also :ref:`nomenclature-ambiguities` for detecting V gene nomenclature ambiguities.


.. _junction-standardization:

V/J gene-informed junction standardization
------------------------------------------

:py:func:`tidytcells.junction.standardize` recovers the correct junction from a potentially malformed TR/IG junction or CDR3 sequence, by aligning it to the amino acid sequences of the relevant V and J alleles.
When no V/J symbols are given, all alleles of the given ``locus`` are tested and the best scoring alleles are kept.
Excess residues are trimmed, and correct junctions are validated:

>>> import tidytcells as tt
>>> tt.junction.standardize("CASSYSNQPQHFGDGTR", locus="TRB").junction
'CASSYSNQPQHF'

The result records the V and J alleles on which the standardization was based, and their alignment scores:

>>> result = tt.junction.standardize("CASSPGGADRRIDGYTF", locus="TR")
>>> result.cdr3
'ASSPGGADRRIDGYT'
>>> result.v_gene_match
'TRBV18*01, TRBV18*02'
>>> result.v_score
5
>>> result.j_gene_match
'TRBJ1-2*01'
>>> result.j_score
4

By default, only the conserved leading C and trailing F/W are reconstructed.
Reconstruction of further residues can be enabled with ``max_v_reconstruction`` and ``max_j_reconstruction``, but depends on the V/J genes: without them, the result may be ambiguous.
It is therefore recommended to supply ``v_symbol`` and ``j_symbol`` whenever these are known:

>>> result = tt.junction.standardize("SEPGGADRRIDGYTF", locus="TRB", max_v_reconstruction=3)
>>> result.ambiguous_junctions
['CAISEPGGADRRIDGYTF', 'CASSEPGGADRRIDGYTF']
>>> tt.junction.standardize("SEPGGADRRIDGYTF", locus="TRB", v_symbol="TRBV10-1", max_v_reconstruction=3).junction
'CASSEPGGADRRIDGYTF'

Sequencing errors in the conserved residues can additionally be corrected with ``allow_c_correction`` and ``allow_fw_correction``:

>>> tt.junction.standardize("WASSPGVFGANVLTF", locus="TRB", allow_c_correction=True).junction
'CASSPGVFGANVLTF'

For all parameters and a detailed overview of the decision logic, see :py:func:`tidytcells.junction.standardize`.


.. _nomenclature-ambiguities:

Detecting V gene nomenclature ambiguities
-----------------------------------------

Besides IMGT, several older V gene nomenclatures exist. The mapping between these nomenclatures can be non-trivial,
as the same family and gene numbers can refer to different genes across nomenclatures.
For instance, TRBV 6S3 refers to TRBV7-6 in Arden et al., but to TRBV7-8 in Wei et al.

``tidytcells`` attempts to interpret the symbol as IMGT numbering, but the :py:class:`~tidytcells.result.ReceptorGene` results
report which IMGT genes the input would refer to had it been interpreted as another nomenclature.
Only readings that clash with the IMGT interpretation are reported; if there are none, ``None`` is returned:


>>> result = tt.tr.standardize("TRBV6-3")
>>> result.symbol
'TRBV6-3'
>>> result.get_nomenclature_ambiguities()
{'TRBV7-6': ['Arden: 6S3'], 'TRBV7-8': ['Wei: 6S3']}
>>> print(tt.tr.standardize("TRAV7").get_nomenclature_ambiguities())
None


The lookup is based on the numbers in the original input, so it also works for genes that exist in another nomenclature but not in IMGT.
For example, mouse TRBV5-2 does not exist in IMGT, and likely originates from the Wilson or Arden nomenclature, both of which map to TRBV12-1:

>>> result = tt.tr.standardize("TRBV5-2", species="musmusculus")
>>> result.error
'Unrecognized gene name'
>>> result.get_nomenclature_ambiguities()
{'TRBV12-1': ['Wilson: 5.2', 'Arden: 5S2']}

This is currently implemented for human and mouse TR genes, and human IG genes, based on the IMGT correspondence tables between nomenclatures [#scaviner2000]_ [#bosc2003]_ [#lefranc2001]_ and [IMGT/GENE-DB data updates](https://www.imgt.org/IMGTgenedbdoc/dataupdates.html).

.. [#scaviner2000] Scaviner, D. and Lefranc, M.-P., *Exp. Clin. Immunogenet.*, 17, 83-96 (2000). `PMID: 10810225 <https://pubmed.ncbi.nlm.nih.gov/10810225/>`_
.. [#bosc2003] Bosc, N. and Lefranc, M.-P., *Dev. Comp. Immunol.*, 27, 465-497 (2003). `PMID: 12697305 <https://pubmed.ncbi.nlm.nih.gov/12697305/>`_
.. [#lefranc2001] Lefranc, M.-P. and Lefranc, G., `The Immunoglobulin FactsBook <https://www.imgt.org/IMGTindex/factsbook.php>`_, Academic Press, Harcourt, 458 pages (2001). 012441351



Standardizing tabular data with :py:mod:`tidytcells` and `pandas <https://pandas.pydata.org/>`_
---------------------------------------------------------------------------------------------------------------

In real-life scenarios one would like to clean a whole set of data contained in a table.
This can be achieved in a fairly straightforward manner by using :py:mod:`tidytcells` in conjunction with a data analysis tool like `pandas <https://pandas.pydata.org/>`_.
Pandas provides a nice way to blanket-apply data transformation functions to multiple ``DataFrame`` cells through their ``Series.map`` and ``DataFrame.map`` methods.
For example, given a table of TR/junction data:

>>> import pandas as pd
>>> df = pd.DataFrame(
...     data=[
...         ["TRbV11-2",     "CASSYSNQPQHFGDGTR",    "trbj1-5*01"],
...         ["TCRBV28*01",   "CASSLGQSGANVLTF",      "TRBJ2-6*01"],
...         ["unknown",      "ASSDWGSNYGYT",         "TRBJ1-2*01"]
...     ],
...     columns=["v_orig", "junction_orig", "j_orig"]
... )
>>> df
       v_orig      junction_orig      j_orig
0    TRbV11-2  CASSYSNQPQHFGDGTR  trbj1-5*01
1  TCRBV28*01    CASSLGQSGANVLTF  TRBJ2-6*01
2     unknown       ASSDWGSNYGYT  TRBJ1-2*01

One can apply the ``standardize`` functions from :py:mod:`tidytcells` over the whole table at once.
Use 'map' for standardization with default parameters.

>>> df[["v_std", "j_std"]] = df[["v_orig", "j_orig"]].map(tt.tr.standardize)
>>> df[["v_orig", "v_std", "j_orig", "j_std"]]
       v_orig      v_std      j_orig       j_std
0    TRbV11-2   TRBV11-2  trbj1-5*01  TRBJ1-5*01
1  TCRBV28*01  TRBV28*01  TRBJ2-6*01  TRBJ2-6*01
2     unknown             TRBJ1-2*01  TRBJ1-2*01

To set parameters across all values, such as standardizing with species *Mus musculus*, 'apply' can be used.
In this example, TRBV11-2 does not exist for mouse, but TRBV28*01 does.

>>> df["v_mouse"] = df["v_orig"].apply(tt.tr.standardize, species="musmusculus")
>>> df[["v_orig", "v_std", "v_mouse"]]  # doctest: +NORMALIZE_WHITESPACE
       v_orig      v_std    v_mouse
0    TRbV11-2   TRBV11-2
1  TCRBV28*01  TRBV28*01  TRBV28*01
2     unknown

Note that these standardized values contain results objects from which individual properties can be retrieved,
with 'symbol' always containing the highest available precision:

>>> df["v_symbol"] = df["v_std"].apply(lambda v_std: v_std.symbol)
>>> df["v_allele"] = df["v_std"].apply(lambda v_std: v_std.allele)
>>> df["v_gene"] = df["v_std"].apply(lambda v_std: v_std.gene)
>>> df["v_subgroup"] = df["v_std"].apply(lambda v_std: v_std.subgroup)
>>> df[["v_orig", "v_symbol", "v_allele", "v_gene", "v_subgroup"]]
       v_orig   v_symbol   v_allele    v_gene v_subgroup
0    TRbV11-2   TRBV11-2        NaN  TRBV11-2     TRBV11
1  TCRBV28*01  TRBV28*01  TRBV28*01    TRBV28     TRBV28
2     unknown        NaN        NaN       NaN        NaN

For full control over the input parameters, the ``standardize`` functions can be wrapped in a lambda expression.
This can be used during junction standardization, where the standardized V and J symbols are different for each junction:

>>> df["junction_std"] = df.apply(
...     lambda row: tt.junction.standardize(
...         seq=row["junction_orig"],
...         locus="TRB",
...         v_symbol=row["v_std"].symbol, # Convert object to string symbol
...         j_symbol=row["j_std"].symbol,
...     ),
...     axis=1,
... )
>>> df[["junction_orig", "junction_std"]]
       junction_orig     junction_std
0  CASSYSNQPQHFGDGTR     CASSYSNQPQHF
1    CASSLGQSGANVLTF  CASSLGQSGANVLTF
2       ASSDWGSNYGYT   CASSDWGSNYGYTF

For more complete documentation of the ``standardize`` functions, refer to :ref:`the api reference <api>`.

Querying genes and alleles
--------------------------

:py:mod:`tidytcells` also provides nifty functions :py:func:`tidytcells.tr.query`, :py:func:`tidytcells.ig.query` and :py:func:`tidytcells.mh.query`, which allow users to obtain a list (actually a ``FrozenSet``) of gene/allele names from the respective categories.
The results can be filtered by name patterns, as well as by functionality for TR/IG genes.
The ``query`` functions can be useful when checking if a particular dataset covers all the TR, IG or MH genes, or counting how many genes fulfill a particular set of constraints.
TR/IG queries are based on `IMGT/GENE-DB <https://www.imgt.org/genedb/>`_, while MH queries use the configured MH database (`MRO <https://github.com/IEDB/MRO>`_ by default, or `IPD-IMGT/HLA <https://www.ebi.ac.uk/ipd/imgt/hla/>`_; see below).
Since :py:mod:`tidytcells` has a local copy of all relevant data (updated with every new release), queries are blazingly fast and do not require an internet connection.


Configuring alternative reference databases for TR/IG/MH genes
--------------------------------------------------------------
By default, :py:mod:`tidytcells` uses `IMGT/GENE-DB <https://www.imgt.org/genedb/>`_ as the reference for TR and IG genes.
These are used by the :py:mod:`~tidytcells.tr`, :py:mod:`~tidytcells.ig` and :py:mod:`~tidytcells.junction` modules.
For human IG data, the AIRR Community's curated `OGRDB <https://ogrdb.airr-community.org/>`_ reference sets can be configured instead.

.. note::

   OGRDB reference sets are currently only available for human IG genes, so standardizing TR genes with OGRDB selected will fail.
   Support for OGRDB TR reference sets will be added once they are released.

For MH genes, the v3 default is the `MHC Restriction Ontology (MRO) <https://github.com/IEDB/MRO>`_, which covers antigen-presenting MH molecules across several vertebrate species.
In previous versions, :py:mod:`tidytcells` used `IPD-IMGT/HLA <https://www.ebi.ac.uk/ipd/imgt/hla/>`_, which additionally covers other HLA region genes (e.g. HLA-DM, HLA-DO, MICA, pseudogenes) as well as G and P allele groups.
For backwards compatibility, IPD-IMGT/HLA gene names can still be used by changing the MH reference database (see below).

Reference databases are set globally through :py:mod:`tidytcells.config`, and the database used is recorded in each result object.

*Receptor database example:*

>>> tt.config.get_receptor_database()
'IMGT'
>>> tt.ig.standardize("IGHV4-NL1").is_standardized
False
>>> tt.config.set_receptor_database("OGRDB")
>>> result = tt.ig.standardize("IGHV4-NL1")
>>> result.gene
'IGHV4-NL1'
>>> result.germline_database["source"]
'OGRDB'
>>> tt.config.reset_receptor_database() # Optional, reset to default

*MH database example:*

>>> tt.config.get_mh_database()
'MRO'
>>> tt.config.set_mh_database("IPD")
>>> tt.mh.standardize("HLA-B*08").mh_database["source"]
'IPD'
>>> tt.config.reset_mh_database() # Optional, reset to default

