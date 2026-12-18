import pytest
from tidytcells import tr, config
from tidytcells._resources import TR_SYMBOLS_BY_SP_DB

HOMOSAPIENS_TR_ALLELES = TR_SYMBOLS_BY_SP_DB["homosapiens"]["IMGT"]["symbols"]
MUSMUSCULUS_TR_ALLELES = TR_SYMBOLS_BY_SP_DB["musmusculus"]["IMGT"]["symbols"]


class TestStandardize:
    @pytest.mark.parametrize("species", ("foobar", "yoinkdoink", ""))
    def test_unsupported_species(self, species, caplog):
        result = tr.standardize(symbol="foobarbaz", species=species)
        assert "Unsupported" in caplog.text
        assert "Unsupported" in result.error
        assert result.original_input == "foobarbaz"
        assert result.symbol is None
        assert not result.is_standardized
        assert result.species is None

    @pytest.mark.parametrize("symbol", (1234, None))
    def test_bad_type(self, symbol):
        with pytest.raises(TypeError):
            tr.standardize(symbol=symbol)

    def test_default_homosapiens(self):
        result = tr.standardize("TRBV20/OR9-2*01")
        assert result.is_standardized
        assert result.error is None
        assert result.symbol == "TRBV20/OR9-2*01"
        assert result.species == "homosapiens"
        assert result.gene_type == "V"
        assert result.germline_database["source"] == "IMGT"
        assert "resource" in result.germline_database
        assert "version" in result.germline_database

    @pytest.mark.parametrize(
        ("symbol", "expected"),
        (("TRAV3*01&nbsp;", "TRAV3*01"), (" TRAV3 * 01 ", "TRAV3*01")),
    )
    def test_remove_pollutants(self, symbol, expected):
        result = tr.standardize(symbol=symbol, species="homosapiens")

        assert result.is_standardized
        assert result.error is None
        assert result.symbol == expected
        assert result.allele == expected

    @pytest.mark.filterwarnings("ignore:Failed to standardize")
    @pytest.mark.parametrize(
        ("symbol", "expected", "enforce_functional"),
        (
            ("TRAV35*01", "TRAV35*01", True),
            ("TRAV35*03", None, True),
            ("TRAV35*03", "TRAV35*03", False),
            ("TRAV35", "TRAV35", True),
            ("TRAV8-7", None, True),
            ("TRAV8-7", "TRAV8-7", False),
        ),
    )
    def test_enforce_functional(self, symbol, expected, enforce_functional):
        result = tr.standardize(
            symbol=symbol,
            species="homosapiens",
            enforce_functional=enforce_functional,
        )

        assert result.symbol == expected
        assert result.allele == expected or result.gene == expected
        if result.is_standardized:
            assert result.gene_type == "V"

    @pytest.mark.filterwarnings("ignore:Failed to standardize")
    @pytest.mark.parametrize(
        ("symbol", "expected", "allow_subgroup"),
        (
            ("TRBJ2-7", "TRBJ2-7", True),
            ("TRBJ2-7", "TRBJ2-7", False),
            ("TRBJ2", "TRBJ2", True),
            ("TRBJ2", None, False),
        ),
    )
    def test_allow_subgroup(self, symbol, expected, allow_subgroup):
        result = tr.standardize(
            symbol=symbol,
            species="homosapiens",
            allow_subgroup=allow_subgroup,
        )

        assert result.symbol == expected
        assert result.allele is None
        assert result.gene == expected or result.subgroup == expected

    @pytest.mark.filterwarnings("ignore:Failed to standardize")
    @pytest.mark.parametrize(
        ("symbol", "expected"),
        (
            ("TRAV14/DV4*01", "TRAV14/DV4*01"),
            ("TRAV14/DV4-1*01", "TRAV14/DV4*01"),
            ("TRAV14-1/DV4-1*01", "TRAV14/DV4*01"),
            ("TRAV14-1/DV4*01", "TRAV14/DV4*01"),
            ("TRAV14-1/DV4*01", "TRAV14/DV4*01"),
            ("TRAV1-1*02", "TRAV1-1*02"),
            ("TRAV10-1", "TRAV10"),
            ("TRAV10-1*01", "TRAV10*01"),
            ("TCRAV29-01", "TRAV29/DV5"),
            ("TCRAV36-01*01", "TRAV36/DV7*01"),
        ),
    )
    def test_remove_illegal_dash1(
        self,
        symbol,
        expected,
    ):
        result = tr.standardize(
            symbol=symbol,
            species="homosapiens",
        )

        assert result.is_standardized
        assert result.symbol == expected
        assert result.species == "homosapiens"

    @pytest.mark.parametrize(
        (
            "symbol",
            "allow_subgroup",
            "expected_allele",
            "expected_gene",
            "expected_subgroup",
            "expected_symbol",
        ),
        (
            (
                "TRBV24/OR9-2*01",
                True,
                "TRBV24/OR9-2*01",
                "TRBV24/OR9-2",
                "TRBV24/OR9",
                "TRBV24/OR9-2*01",
            ),
            (
                "TRBV24/OR9-2*01",
                False,
                "TRBV24/OR9-2*01",
                "TRBV24/OR9-2",
                "TRBV24/OR9",
                "TRBV24/OR9-2*01",
            ),
            ("TRAV16", True, None, "TRAV16", "TRAV16", "TRAV16"),
            ("TRAV16", False, None, "TRAV16", "TRAV16", "TRAV16"),
            ("TRBV24/OR9", True, None, None, "TRBV24/OR9", "TRBV24/OR9"),
            ("TRBV24/OR9", False, None, None, None, None),
        ),
    )
    def test_precision(
        self,
        symbol,
        allow_subgroup,
        expected_allele,
        expected_gene,
        expected_subgroup,
        expected_symbol,
    ):
        result = tr.standardize(
            symbol=symbol,
            species="homosapiens",
            allow_subgroup=allow_subgroup,
        )

        assert result.allele == expected_allele
        assert result.gene == expected_gene
        assert result.subgroup == expected_subgroup
        assert result.symbol == expected_symbol
        if result.is_standardized:
            assert str(result) == expected_symbol
        else:
            assert str(result) == ""

    def test_standardise(self):
        result = tr.standardise("TRBV20/OR9-2*01")

        assert result.symbol == "TRBV20/OR9-2*01"

    def test_log_failures(self, caplog):
        tr.standardize("foobarbaz", log_failures=False)
        assert len(caplog.records) == 0

    def test_receptor_database_config(self, caplog):
        config.set_receptor_database("OGRDB")

        result = tr.standardize("TRAV1-1", allow_subgroup=True)
        assert not result.is_standardized
        assert "Unsupported receptor_database" in caplog.text
        assert "Unsupported receptor_database" in result.error

        config.reset_receptor_database()


class TestStandardizeHomoSapiens:
    @pytest.mark.parametrize("symbol", HOMOSAPIENS_TR_ALLELES)
    def test_already_correctly_formatted(self, symbol):
        result = tr.standardize(symbol=symbol, species="homosapiens")

        assert result.symbol == symbol

    @pytest.mark.parametrize("symbol", ("foobar", "TRAV3D-3*01"))
    def test_invalid_tr(self, symbol, caplog):
        result = tr.standardize(symbol=symbol, species="homosapiens")
        assert "Failed to standardize" in caplog.text
        assert result.symbol is None
        assert str(result) == ""

    @pytest.mark.parametrize(
        ("symbol", "expected"),
        (
            ("TCRAV32S1", "TRAV25"),
            ("TCRAV14S2", "TRAV38-1"),
            ("TCRBV21S1*01", "TRBV11-1*01"),
        ),
    )
    def test_resolve_alternate_tr_names(self, symbol, expected):
        result = tr.standardize(symbol=symbol, species="homosapiens")

        assert result.symbol == expected

    @pytest.mark.parametrize(
        ("symbol", "expected", "species"),
        (
            ("TRAV14DV4", "TRAV14/DV4", "homosapiens"),
            ("TRBV20OR9-2", "TRBV20/OR9-2", "homosapiens"),
            ("TRBV01", "TRBV1", "homosapiens"),
            ("TCRBV1", "TRBV1", "homosapiens"),
            ("TRAV14", "TRAV14/DV4", "homosapiens"),
            ("TRDV4", "TRAV14/DV4", "homosapiens"),
            ("TCRAV13S2", "TRAV13-2", "homosapiens"),
            ("TCRAV38S2", "TRAV38-2/DV8", "homosapiens"),
            ("TCRAV30-1", "TRAV30", "homosapiens"),
            ("TCRDV01-01*01", "TRDV1*01", "homosapiens"),
            ("TCRAV14/4", "TRAV14/DV4", "homosapiens"),
            ("TCRAV36*01", "TRAV36/DV7*01", "homosapiens"),
            ("29/DV5*01", "TRAV29/DV5*01", "homosapiens"),
            ("TCRBJ2.7", "TRBJ2-7", "homosapiens"),
            ("TRAV15-1", "TRAV15", "homosapiens"),
            ("TRAV15-1", "TRAV15-1/DV6-1", "musmusculus"),
            ("TCRBJ2S1", "TRBJ2-1", "musmusculus"),
        ),
    )
    def test_various_typos(self, symbol, expected, species):
        result = tr.standardize(symbol=symbol, species=species)

        assert result.symbol == expected
        assert result.species == species

    @pytest.mark.parametrize(
        ("symbol", "expected", "expected_ambiguous"),
        (
                # Ambiguous nomenclature is based on the input, regardless of how it gets standardized with synonyms
                ("TRAV7S1", "TRAV7", {'TRAV1-1': ['Arden: 7S1'], 'TRAV7': ['Boysen: 7S1']}),
                ("TRAV7.1", "TRAV7", {'TRAV1-1': ['Arden: 7S1'], 'TRAV7': ['Boysen: 7S1']}),
                ("TCRAV7S1", "TRAV1-1", {'TRAV1-1': ['Arden: 7S1'], 'TRAV7': ['Boysen: 7S1']}),
                ("TRAV07-01", "TRAV7", {'TRAV1-1': ['Arden: 7S1'], 'TRAV7': ['Boysen: 7S1']}),
                ("AV7S1", "TRAV7", {'TRAV1-1': ['Arden: 7S1'], 'TRAV7': ['Boysen: 7S1']}),
                ("TRAV7S1*01", "TRAV7*01", {'TRAV1-1': ['Arden: 7S1'], 'TRAV7': ['Boysen: 7S1']}),
                ("TRAV7", "TRAV7", None),
                ("TRBV6-3", "TRBV6-3", {'TRBV7-6': ['Arden: 6S3'], 'TRBV7-8': ['Wei: 6S3']}),
                ("TRBV2", "TRBV2", {'TRBV20': ['Wilson: 2']}),
                ("TRBV13S2", None,
                 {'TRBV6-2': ['Arden: 13S2a', 'Wei: 13S2a'], 'TRBV6-3': ['Arden: 13S2b', 'Wei: 13S2b']}),
                ("TRBV6-14", None, {'TRBV7-7': ['Wei: 6S14']}),
                ("TRAV14S1", "TRAV14-1",
                 {'TRAV14/DV4': ['Boysen: hADV14S1'], 'TRAV38-2/DV8': ['Arden: 14S1-ADV14S1']}),
                ("TRAV38-2/DV8", "TRAV38-2/DV8", None),
                ("TRBV5-1", "TRBV5-1", None),
                ("TRAJ7", "TRAJ7", None),
        ),
    )
    def test_ambiguous_gene_symbol(self, symbol, expected, expected_ambiguous):
        result = tr.standardize(symbol=symbol)

        assert result.symbol == expected
        assert expected_ambiguous == result.get_nomenclature_ambiguities()


    @pytest.mark.parametrize(
        ("symbol", "expected_alleles", "enforce_functional", "species"),
        (
            ("TRAV1-1", ["TRAV1-1*01", "TRAV1-1*02"], True, "homosapiens"),
            ("TRAV12-4", [], True, "musmusculus"),
            (
                "TRAV12-4",
                ["TRAV12-4*01", "TRAV12-4*02", "TRAV12-4*03"],
                False,
                "musmusculus",
            ),
            (
                "TRAV14",
                [
                    "TRAV14/DV4*01",
                    "TRAV14/DV4*02",
                    "TRAV14/DV4*03",
                    "TRAV14/DV4*04",
                    "TRAV14/DV4*05",
                    "TRAV14/DV4*06",
                ],
                True,
                "homosapiens",
            ),
            (
                "TRAV14",
                [
                    "TRAV14-1*01",
                    "TRAV14-1*02",
                    "TRAV14-1*03",
                    "TRAV14-1*04",
                    "TRAV14/DV4*01",
                    "TRAV14/DV4*02",
                    "TRAV14/DV4*03",
                    "TRAV14/DV4*04",
                    "TRAV14/DV4*05",
                    "TRAV14/DV4*06",
                ],
                False,
                "homosapiens",
            ),
        ),
    )
    def test_get_all_alleles(
        self, symbol, expected_alleles, enforce_functional, species
    ):
        result = tr.standardize(symbol=symbol, species=species, allow_subgroup=True)

        assert result.symbol == symbol
        assert result.species == species
        assert sorted(
            result.get_all_alleles(enforce_functional=enforce_functional)
        ) == sorted(expected_alleles)

    @pytest.mark.parametrize(
        ("symbol", "sequence_type", "expected_result"),
        (
            ("TRAV1-1", "CDR1-IMGT", {"TRAV1-1*01": "TSGFYG", "TRAV1-1*02": "TSGFYG"}),
            ("TRAV1-1", "CDR1", {"TRAV1-1*01": "TSGFYG", "TRAV1-1*02": "TSGFYG"}),
            ("TRAV1-1", "cdr1", {"TRAV1-1*01": "TSGFYG", "TRAV1-1*02": "TSGFYG"}),
            (
                "TRAJ10",
                "all",
                {
                    "TRAJ10*01": {
                        "functionality": "F",
                        "J-REGION": "ILTGGGNKLTFGTGTQLKVEL",
                        "J-MOTIF": "FGTG",
                    }
                },
            ),
        ),
    )
    def test_get_aa_sequences(self, symbol, sequence_type, expected_result):
        result = tr.standardize(
            symbol=symbol, species="homosapiens", allow_subgroup=True
        )

        assert result.symbol == symbol
        assert result.get_aa_sequences(sequence_type) == expected_result


class TestStandardizeMusMusculus:
    @pytest.mark.parametrize("symbol", MUSMUSCULUS_TR_ALLELES)
    def test_already_correctly_formatted(self, symbol):
        result = tr.standardize(symbol=symbol, species="musmusculus")

        assert result.symbol == symbol
        assert result.species == "musmusculus"

    @pytest.mark.parametrize("symbol", ("foobar", "noice"))
    def test_invalid_tr(self, symbol, caplog):
        result = tr.standardize(symbol=symbol, species="musmusculus")
        assert "Failed to standardize" in caplog.text
        assert not result.is_standardized
        assert result.symbol is None
        assert result.species == "musmusculus"

    @pytest.mark.parametrize(
        ("symbol", "expected", "expected_ambiguous"),
        (
                ("TRAV8-1", "TRAV8-1", {'TRAV12D-1': ['Arden: AV8S1/AV8S8/AV8S12/AV8S15']}),
                ("TRAV12-1", "TRAV12-1", {'TRAV2': ['Arden: AV12S1']}),
                ("TRBV2", "TRBV2", {'TRBV1': ['Wilson: 2']}),
                ("TRBV13-1", "TRBV13-1", {'TRBV14': ['Arden: 13S1']}),
                ("TRBV2S1", "TRBV2", {'TRBV1': ['Arden: 2S1']}),
                ("AV8S8", None, {'TRAV12D-1': ['Arden: AV8S1/AV8S8/AV8S12/AV8S15']}),
                ("TRAV10S3", None, {'TRAV13D-4': ['Arden: AV10S3']}),
                ("TRAV16S2", None, {'TRAV20': ['Arden: AV16S2P']}),
                ("TRBV8S3", None, {'TRBV13-1': ['Wilson: 8.3', 'Arden: 8S3']}),
                ("TRBV5.2", None, {'TRBV12-1': ['Wilson: 5.2', 'Arden: 5S2']}),
                ("TRAV15D-1/DV6D-1", "TRAV15D-1/DV6D-1",
                 {'TRAV10': ['Arden: AV15S1'], 'TRAV21/DV12': ['Arden: AV6S1/DV6S2']}),
                ("TRBV13-2", "TRBV13-2", None),
                ("TRDV1", "TRDV1", None),
                ("TRAJ1", "TRAJ1", None),
        ),
    )
    def test_ambiguous_gene_symbol(self, symbol, expected, expected_ambiguous):
        result = tr.standardize(symbol=symbol, species="musmusculus")

        assert result.symbol == expected
        assert expected_ambiguous == result.get_nomenclature_ambiguities()



class TestQuery:
    @pytest.mark.parametrize(
        ("species", "precision", "expected_len", "expected_in", "expected_not_in"),
        (
            ("homosapiens", "allele", 601, "TRAJ8*02", "TRAJ8"),
            ("homosapiens", "gene", 251, "TRAJ8", "TRAJ8*02"),
            ("musmusculus", "allele", 556, "TRAJ4*01", "TRAJ4"),
            ("musmusculus", "gene", 273, "TRAJ4", "TRAJ4*01"),
        ),
    )
    def test_query_all(
        self, species, precision, expected_len, expected_in, expected_not_in
    ):
        result = tr.query(species=species, precision=precision)

        assert type(result) == frozenset
        assert len(result) == expected_len
        assert expected_in in result
        assert not expected_not_in in result

    @pytest.mark.parametrize(
        (
            "species",
            "precision",
            "contains",
            "expected_len",
            "expected_in",
            "expected_not_in",
        ),
        (
            ("homosapiens", "gene", "AJ", 61, "TRAJ11", "TRBJ1-6"),
            ("musmusculus", "gene", "GC", 4, "TRGC1", "TRGV1"),
        ),
    )
    def test_query_contains(
        self, species, precision, contains, expected_len, expected_in, expected_not_in
    ):
        result = tr.query(
            species=species, precision=precision, contains_pattern=contains
        )

        assert len(result) == expected_len
        assert expected_in in result
        assert not expected_not_in in result

    @pytest.mark.parametrize(
        (
            "species",
            "precision",
            "functionality",
            "expected_len",
            "expected_in",
            "expected_not_in",
        ),
        (
            ("homosapiens", "gene", "F", 187, "TRBJ2-7", "TRBV12-1"),
            ("homosapiens", "allele", "NF", 166, "TRAV35*03", "TRAV35*01"),
            ("homosapiens", "gene", "NF", 85, "TRAV35", "TRAJ30"),
            ("musmusculus", "gene", "P", 59, "TRGC3", "TRDV5"),
            ("musmusculus", "allele", "ORF", 24, "TRBV24*03", "TRBV24*01"),
        ),
    )
    def test_query_functionality(
        self,
        species,
        precision,
        functionality,
        expected_len,
        expected_in,
        expected_not_in,
    ):
        result = tr.query(
            species=species, precision=precision, functionality=functionality
        )

        assert len(result) == expected_len
        assert expected_in in result
        assert not expected_not_in in result

    def test_query_default_species(self):
        result = tr.query(precision="gene", contains_pattern="AJ")
        assert len(result) == 61
        assert "TRAJ11" in result
