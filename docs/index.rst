.. tidytcells documentation master file, created by
   sphinx-quickstart on Sun Nov  6 16:32:10 2022.
   You can adapt this file completely to your liking, but it should at least
   contain the root `toctree` directive.

tidytcells: Standardize TR/IG/MH data
=====================================

.. figure:: figure.png
   :alt: Cartoon of a T cell receptor binding to a peptide MH complex (left), and a cartoon demonstrating how messy data can be cleaned using tidytcells (right).

   **a)** A diagram of a T cell receptor (TR) interacting with a peptide-Major Histocompatibility (MH) complex.
   The V, D and J minigenes comprising each TR chain are shown by color.
   The red dotted lines point out the junction sequences of both TR chains.
   **b)** An illustration of how :py:mod:`tidytcells` can help clean TR data.
   By using :py:mod:`tidytcells`, non-standard nomenclature in the "messy data" is corrected, and any invalid values are filtered out.

:py:mod:`tidytcells` is a lightweight python package that cleans and standardizes T cell receptor (TR), Immunoglobulin (IG) and Major Histocompatibility (MH) gene names, as well as TR/IG junction sequences.
Gene names are standardized to established reference nomenclature (`IMGT/GENE-DB <https://www.imgt.org/genedb/>`_ or `OGRDB <https://ogrdb.airr-community.org/>`_ for TR/IG genes, `MRO <https://github.com/IEDB/MRO>`_ or `IPD-IMGT/HLA <https://www.ebi.ac.uk/ipd/imgt/hla/>`_ for MH genes).
The main purpose of the package is to solve the problem of parsing and collating together non-standardized TR/IG datasets.
It is often difficult to compile such data from multiple sources because the formats/nomenclature of how each dataset encodes gene names and junctions are slightly different, or even inconsistent within themselves.
:py:mod:`tidytcells` can ameliorate this issue by auto-correcting and auto-standardizing your data!

.. tip::

    The :py:mod:`tidytcells.junction` submodule has undergone major updates in v3!
    Junction sequences are now standardized based on alignment to the V/J allele sequences.
    This allows for much more accurate junction standardization and validation, including trimming
    and reconstruction of junctions that are too long or short, and sequencing error corrections.
    See :ref:`junction-standardization` for an overview.

Contents
--------

.. toctree::
   :maxdepth: 2

   installation
   usage
   api
   citing
   contribute

Indices and tables
==================

* :ref:`genindex`
* :ref:`modindex`
* :ref:`search`