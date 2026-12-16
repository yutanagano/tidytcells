import pytest
from tidytcells import ig, config
from tidytcells._resources import IG_SYMBOLS_BY_SP_DB

HOMOSAPIENS_IG_ALLELES = IG_SYMBOLS_BY_SP_DB["homosapiens"]["IMGT"]["symbols"]
MUSMUSCULUS_IG_ALLELES = IG_SYMBOLS_BY_SP_DB["musmusculus"]["IMGT"]["symbols"]


class TestStandardize:
    @pytest.mark.parametrize("species", ("foobar", "yoinkdoink", ""))
    def test_unsupported_species(self, species, caplog):
        result = ig.standardize(symbol="foobarbaz", species=species)
        assert "Unsupported" in caplog.text
        assert "Unsupported" in result.error
        assert result.original_input == "foobarbaz"
        assert result.symbol is None
        assert not result.is_standardized
        assert result.species is None

    @pytest.mark.parametrize("symbol", (1234, None))
    def test_bad_type(self, symbol):
        with pytest.raises(TypeError):
            ig.standardize(symbol=symbol)

    def test_default_homosapiens(self):
        result = ig.standardize("IGHV1/OR15-1*01")
        assert result.is_standardized
        assert result.error is None
        assert result.symbol == "IGHV1/OR15-1*01"
        assert result.species == "homosapiens"
        assert result.germline_database["source"] == "IMGT"
        assert "resource" in result.germline_database
        assert "version" in result.germline_database

    @pytest.mark.parametrize(
        ("symbol", "expected"),
        (("IGLJ1*01&nbsp;", "IGLJ1*01"), (" IGLJ1 * 01 ", "IGLJ1*01")),
    )
    def test_remove_pollutants(self, symbol, expected):
        result = ig.standardize(symbol=symbol, species="homosapiens")

        assert result.is_standardized
        assert result.error is None
        assert result.symbol == expected
        assert result.allele == expected

    @pytest.mark.filterwarnings("ignore:Failed to standardize")
    @pytest.mark.parametrize(
        ("symbol", "expected", "enforce_functional"),
        (
            ("IGHV6-1*01", "IGHV6-1*01", True),
            ("IGHV6-1*03", None, True),
            ("IGHV6-1*03", "IGHV6-1*03", False),
            ("IGLV6-57", "IGLV6-57", True),
            ("IGLV7-35", None, True),
            ("IGLV7-35", "IGLV7-35", False),
        ),
    )
    def test_enforce_functional(self, symbol, expected, enforce_functional):
        result = ig.standardize(
            symbol=symbol, species="homosapiens", enforce_functional=enforce_functional
        )

        assert result.symbol == expected
        assert result.allele == expected or result.gene == expected
        assert result.species == "homosapiens"
        if result.is_standardized:
            assert result.gene_type == "V"

    @pytest.mark.filterwarnings("ignore:Failed to standardize")
    @pytest.mark.parametrize(
        ("symbol", "expected", "allow_subgroup"),
        (
            ("IGLV6-57", "IGLV6-57", True),
            ("IGLV6-57", "IGLV6-57", False),
            ("IGLV6", "IGLV6", True),
            ("IGLV6", None, False),
        ),
    )
    def test_allow_subgroup(self, symbol, expected, allow_subgroup):
        result = ig.standardize(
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
            ("IGHV5-10-1*01", "IGHV5-10-1*01"),
            ("IGHV5-10-1", "IGHV5-10-1"),
            ("IGHJ1-1", "IGHJ1"),
            ("IGHJ1-1*01", "IGHJ1*01"),
            ("IGHJ4-1*02", "IGHJ4*02"),
            ("IGLV(VI)-22-1-1", "IGLV(VI)-22-1"),
        ),
    )
    def test_remove_illegal_dash1(
        self,
        symbol,
        expected,
    ):
        result = ig.standardize(
            symbol=symbol,
            species="homosapiens",
        )

        assert result.is_standardized
        assert result.symbol == expected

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
            ("IGLV7-43*01", True, "IGLV7-43*01", "IGLV7-43", "IGLV7", "IGLV7-43*01"),
            ("IGLV7-43*01", False, "IGLV7-43*01", "IGLV7-43", "IGLV7", "IGLV7-43*01"),
            (
                "IGHV3-30-3*01",
                False,
                "IGHV3-30-3*01",
                "IGHV3-30-3",
                "IGHV3",
                "IGHV3-30-3*01",
            ),
            ("IGLV8-61", True, None, "IGLV8-61", "IGLV8", "IGLV8-61"),
            ("IGLV8-61", False, None, "IGLV8-61", "IGLV8", "IGLV8-61"),
            ("IGLV8", True, None, None, "IGLV8", "IGLV8"),
            ("IGLV8", False, None, None, None, None),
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
        result = ig.standardize(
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
        result = ig.standardise("IGLV8/OR8-1*02")

        assert result.symbol == "IGLV8/OR8-1*02"

    def test_log_failures(self, caplog):
        ig.standardize("foobarbaz", log_failures=False)
        assert len(caplog.records) == 0


class TestStandardizeHomoSapiens:
    @pytest.mark.parametrize("symbol", HOMOSAPIENS_IG_ALLELES)
    def test_already_correctly_formatted(self, symbol):
        result = ig.standardize(symbol=symbol, species="homosapiens")

        assert result.symbol == symbol

    @pytest.mark.parametrize("symbol", ("foobar", "IGHD4-3*01"))
    def test_invalid_ig(self, symbol, caplog):
        result = ig.standardize(symbol=symbol, species="homosapiens")
        assert "Failed to standardize" in caplog.text
        assert result.symbol == None

    @pytest.mark.parametrize(
        ("symbol", "expected"),
        (
            (
                "A10",
                "IGKV6D-21",
            ),
            ("IGKV1OR2108", "IGKV1/OR2-108"),
            ("IGO1", "IGKV1/OR2-108"),
        ),
    )
    def test_resolve_alternate_ig_names(self, symbol, expected):
        result = ig.standardize(symbol=symbol, species="homosapiens")

        assert result.symbol == expected

    @pytest.mark.parametrize(
        ("symbol", "expected"),
        (
            (" IGKJ2*01", "IGKJ2*01"),
            ("IGLJ2-1", "IGLJ2"),
            ("IGHD01-01*01", "IGHD1-1*01"),
            ("IGKV19", "IGKV1-9"),
            ("IGHV1OR15-1*01", "IGHV1/OR15-1*01"),
            ("LV2-18", "IGLV2-18"),
            ("IGHV1/OR15-1*01", "IGHV1/OR15-1*01"),
            ("IGLV5.37", "IGLV5-37"),
        ),
    )
    def test_various_typos(self, symbol, expected):
        result = ig.standardize(symbol=symbol, species="homosapiens")

        assert result.symbol == expected
        assert result.species == "homosapiens"

    @pytest.mark.parametrize(
        ("symbol", "expected", "expected_ambiguous"),
        (
                ("IGLV3-2", "IGLV3-2", {'IGLV7-43': ['Kawasaki: 3-2']}),
                ("IGLV4-3", "IGLV4-3", {'IGLV5-48': ['Kawasaki: 4-3']}),
                ("IGLV3-1", "IGLV3-1", {'IGLV7-35': ['Kawasaki: 3-1P']}),
                ("IGLV2-14*01", "IGLV2-14*01", {'IGLV3-21': ['Kawasaki: 2-14']}),
                ("IGLV1-16", None, {'IGLV1-44': ['Kawasaki: 1-16']}),
                ("IGLV2-1", None, {'IGLV3-1': ['Kawasaki: 2-1']}),
                ("IGLV1-40", "IGLV1-40", None),
                ("IGKV1-39", "IGKV1-39", None),
                ("IGHV1-69", "IGHV1-69", None),
                ("IGHV1-f", None, {'IGHV1-69-2': ['Deprecated IMGT: IGHV1-f']}),
                ("IGHV(II)-4-2*01", None, {'IGHV(II)-4-4*01': ['Deprecated IMGT: IGHV(II)-4-2*01']}),
                ("IGKV1-NL1", None, {'IGKV1D-7-1*01': ['Deprecated IMGT: IGKV1-NL1*01']}),
                ("IGLV2-NL1*01", None, {'IGLV2-34*02': ['Deprecated IMGT: IGLV2-NL1*01']}),
                ("IGHV1-69-2", "IGHV1-69-2", None),
        ),
    )
    def test_ambiguous_gene_symbol(self, symbol, expected, expected_ambiguous):
        result = ig.standardize(symbol=symbol)

        assert result.symbol == expected
        assert expected_ambiguous == result.get_nomenclature_ambiguities()

    @pytest.mark.parametrize(
        ("symbol", "expected_alleles", "enforce_functional", "species"),
        (
            (
                "IGHV1-3",
                ["IGHV1-3*01", "IGHV1-3*02", "IGHV1-3*03", "IGHV1-3*04", "IGHV1-3*05"],
                True,
                "homosapiens",
            ),
            ("IGHV1-1", [], True, "musmusculus"),
            (
                "IGHV1-1",
                ["IGHV1-1*01", "IGHV1-1*02", "IGHV1-1*03"],
                False,
                "musmusculus",
            ),
            ("IGKJ5", ["IGKJ5*01"], True, "homosapiens"),
            ("IGHV3-36", [], True, "homosapiens"),
            (
                "IGHV3-36",
                ["IGHV3-36*01", "IGHV3-36*02", "IGHV3-36*03"],
                False,
                "homosapiens",
            ),
        ),
    )
    def test_get_all_alleles(
        self, symbol, expected_alleles, enforce_functional, species
    ):
        result = ig.standardize(symbol=symbol, species=species, allow_subgroup=True)

        assert result.symbol == symbol
        assert result.species == species
        assert sorted(
            result.get_all_alleles(enforce_functional=enforce_functional)
        ) == sorted(expected_alleles)

    @pytest.mark.parametrize(
        ("symbol", "sequence_type", "expected_result"),
        (
            (
                "IGLV1-40",
                "CDR1-IMGT",
                {
                    "IGLV1-40*01": "SSNIGAGYD",
                    "IGLV1-40*02": "SSNIGAGYD",
                    "IGLV1-40*03": "SSNIGAGYD",
                },
            ),
            (
                "IGLV1-40",
                "CDR1",
                {
                    "IGLV1-40*01": "SSNIGAGYD",
                    "IGLV1-40*02": "SSNIGAGYD",
                    "IGLV1-40*03": "SSNIGAGYD",
                },
            ),
            (
                "IGLV1-40",
                "cdr1",
                {
                    "IGLV1-40*01": "SSNIGAGYD",
                    "IGLV1-40*02": "SSNIGAGYD",
                    "IGLV1-40*03": "SSNIGAGYD",
                },
            ),
            (
                "IGKJ5",
                "all",
                {
                    "IGKJ5*01": {
                        "functionality": "F",
                        "J-REGION": "ITFGQGTRLEIK",
                        "J-MOTIF": "FGQG",
                    }
                },
            ),
        ),
    )
    def test_get_aa_sequences(self, symbol, sequence_type, expected_result):
        result = ig.standardize(
            symbol=symbol, species="homosapiens", allow_subgroup=True
        )

        assert result.symbol == symbol
        assert result.get_aa_sequences(sequence_type) == expected_result

    def test_receptor_database_symbol_standardization(self):
        config.set_receptor_database("IMGT")

        result = ig.standardize("IGHV4-NL1")
        assert not result.is_standardized
        assert result.error == "Unrecognized gene name"

        result = ig.standardize("IGHV1-69*I04")
        assert result.symbol == "IGHV1-69"
        assert result.allele is None

        config.set_receptor_database("OGRDB")

        result = ig.standardize("IGHV4-NL1")
        assert result.is_standardized
        assert result.gene == "IGHV4-NL1"

        result = ig.standardize("IGHV1-69*I04")
        assert result.is_standardized
        assert result.allele == "IGHV1-69*i04"

        result = ig.standardize("IGHV1-69*03")
        assert result.error == "Nonexistent allele for recognized gene"

        result = ig.standardize("IGHJ1P")
        assert result.error == "Unrecognized gene name"

        config.reset_receptor_database()

    def test_receptor_database_config_fetch_alleles(self):
        config.set_receptor_database("IMGT")
        result = ig.standardize("IGHV3-23", species="homosapiens")
        assert result.is_standardized
        imgt_alleles = {
            "IGHV3-23*01",
            "IGHV3-23*02",
            "IGHV3-23*03",
            "IGHV3-23*04",
            "IGHV3-23*05",
            "IGHV3-23D*01",
        }
        assert set(result.get_all_alleles()) == imgt_alleles
        assert set(result.get_aa_sequences("V-REGION")) == imgt_alleles

        config.set_receptor_database("OGRDB")
        result = ig.standardize("IGHV3-23", species="homosapiens")
        assert result.is_standardized
        ogrdb_alleles = {"IGHV3-23*01", "IGHV3-23*03", "IGHV3-23*04"}
        assert set(result.get_all_alleles()) == ogrdb_alleles
        assert set(result.get_aa_sequences("V-REGION")) == ogrdb_alleles

        config.reset_receptor_database()


class TestStandardizeMusMusculus:
    @pytest.mark.parametrize("symbol", MUSMUSCULUS_IG_ALLELES)
    def test_already_correctly_formatted(self, symbol):
        result = ig.standardize(symbol=symbol, species="musmusculus")

        assert result.symbol == symbol

    @pytest.mark.parametrize("symbol", ("foobar", "noice"))
    def test_invalid_ig(self, symbol, caplog):
        result = ig.standardize(symbol=symbol, species="musmusculus")
        assert "Failed to standardize" in caplog.text
        assert not result.is_standardized
        assert result.symbol is None
        assert result.species == "musmusculus"
        assert str(result) == ""


class TestQuery:
    @pytest.mark.parametrize(
        ("species", "precision", "expected_len", "expected_in", "expected_not_in"),
        (
            ("homosapiens", "allele", 1391, "IGKV3-15*02", "IGKV3-15"),
            ("homosapiens", "gene", 510, "IGKV3-15", "IGKV3-15*02"),
        ),
    )
    def test_query_all(
        self, species, precision, expected_len, expected_in, expected_not_in
    ):
        result = ig.query(species=species, precision=precision)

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
            ("homosapiens", "gene", "HJ", 9, "IGHJ1", "IGLJ1-6"),
            ("homosapiens", "gene", "LC", 11, "IGLC1", "IGHV1"),
        ),
    )
    def test_query_contains(
        self, species, precision, contains, expected_len, expected_in, expected_not_in
    ):
        result = ig.query(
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
            ("homosapiens", "gene", "F", 197, "IGHD6-19", "IGHV1/OR16-21*01"),
            ("homosapiens", "allele", "NF", 674, "IGHV1/OR16-21*01", "IGL35*01"),
            ("homosapiens", "gene", "P", 292, "IGKV3D-31", "IGHV3-20*02"),
            ("homosapiens", "allele", "ORF", 104, "IGHV3-20*02", "IGKV3D-31"),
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
        result = ig.query(
            species=species, precision=precision, functionality=functionality
        )

        assert len(result) == expected_len
        assert expected_in in result
        assert not expected_not_in in result

    def test_query_default_species(self):
        result = ig.query(precision="gene", contains_pattern="HJ")
        assert len(result) == 9
        assert "IGHJ3" in result
