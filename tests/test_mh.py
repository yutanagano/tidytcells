import pytest
from tidytcells import mh, config
from tidytcells._resources import *


class TestStandardize:
    @pytest.mark.parametrize("species", ("foobar", "yoinkdoink", ""))
    def test_unsupported_species(self, species, caplog):
        result = mh.standardize(symbol="HLA-A*01:01:01:01", species=species)
        assert "Unsupported" in caplog.text
        assert result.original_input == "HLA-A*01:01:01:01"
        assert not result.is_standardized
        assert result.symbol is None
        assert str(result) == ""

    @pytest.mark.parametrize("symbol", (1234, None))
    def test_bad_type(self, symbol):
        with pytest.raises(TypeError):
            mh.standardize(symbol=symbol)

    def test_default_homosapiens(self):
        result = mh.standardize("HLA-B*07")
        assert result.symbol == "HLA-B*07"
        assert result.allele == "HLA-B*07"
        assert result.protein == "HLA-B*07"
        assert result.gene == "HLA-B"
        assert result.is_standardized

    def test_pantroglodytes_forgotten_colon(self):
        result = mh.standardize(symbol="PATR-DRB7*0101", species="pantroglodytes")

        assert result.is_standardized
        assert result.symbol == "Patr-DRB7*01:01"

    @pytest.mark.parametrize(
        ("symbol", "expected", "precision_level"),
        (
            ("HLA-DRB3*01:01:02:01", "HLA-DRB3*01:01:02:01", "allele"),
            ("HLA-DRB3*01:01:02:01", "HLA-DRB3*01:01", "protein"),
            ("HLA-DRB3*01:01:02:01", "HLA-DRB3", "gene"),
        ),
    )
    def test_precision(self, symbol, expected, precision_level):
        result = mh.standardize(symbol=symbol, species="homosapiens")

        assert result.__getattribute__(precision_level) == expected

    def test_standardise(self):
        result = mh.standardise("HLA-B*07")

        assert result.symbol == "HLA-B*07"
        assert result.is_standardized
        assert result.error is None

    def test_log_failures(self, caplog):
        mh.standardize("foobarbaz", log_failures=False)
        assert len(caplog.records) == 0

    @pytest.mark.parametrize("database", ("foobar", "imgt", ""))
    def test_unsupported_database(self, database):
        with pytest.raises(ValueError):
            config.set_mh_database(database)

        config.reset_mh_database()

    @pytest.mark.parametrize(
        ("symbol", "species"),
        (
            ("HLA-A*02:01 foo", "homosapiens"),
            ("Mamu-A1*001:01 foo", "macacamulatta"),
            ("H2-Kb foo", "musmusculus"),
        ),
    )
    def test_unexpected_trailing_text(self, symbol, species):
        result = mh.standardize(symbol=symbol, species=species)

        assert not result.is_standardized
        assert result.error == "Unexpected trailing text: FOO"

    @pytest.mark.parametrize(
        ("symbol", "species", "expected", "expected_mutation"),
        (
            ("HLA-A*02:01 K66A", "homosapiens", "HLA-A*02:01 K66A mutant", "K66A"),
            ("HLA-A*02:01K66A", "homosapiens", "HLA-A*02:01 K66A mutant", "K66A"),
            (
                "hla-a*02:01 k66a mutation",
                "homosapiens",
                "HLA-A*02:01 K66A mutant",
                "K66A",
            ),
            (
                "HLA-B*35:08 Q65A, T69A",
                "homosapiens",
                "HLA-B*35:08 Q65A, T69A mutant",
                "Q65A, T69A",
            ),
            (
                "Mamu-A1*001:01 K66A",
                "macacamulatta",
                "Mamu-A1*001:01 K66A mutant",
                "K66A",
            ),
            ("H2-Kb k66a", "musmusculus", "H2-Kb K66A mutant", "K66A"),
        ),
    )
    def test_trailing_mutation_spec_without_keyword(
        self, symbol, species, expected, expected_mutation
    ):
        result = mh.standardize(symbol=symbol, species=species)

        assert result.is_standardized
        assert result.symbol == expected
        assert result.mutation == expected_mutation

    def test_symbol_error_takes_precedence_over_trailing_text(self):
        result = mh.standardize(symbol="HLA-FOO*01:01 random", species="homosapiens")

        assert not result.is_standardized
        assert result.error == "Unrecognized gene name"


class TestStandardizeHomoSapiens:
    @pytest.mark.parametrize(
        "symbol",
        [
            *MH_SYMBOLS_BY_SP_DB["homosapiens"]["IPD"]["symbols"],
            "B2M",
        ],
    )
    def test_already_correctly_formatted(self, symbol):
        config.set_mh_database("IPD")

        result = mh.standardize(symbol=symbol, species="homosapiens")
        assert result.symbol == symbol
        assert result.mh_database["source"] == "IPD"

        config.reset_mh_database()

    @pytest.mark.parametrize(
        "symbol", ("foobar", "yoinkdoink", "HLA-FOOBAR123456", "=======")
    )
    def test_invalid_mh(self, symbol, caplog):
        config.set_mh_database("IPD")

        result = mh.standardize(symbol=symbol, species="homosapiens")
        assert "Failed to standardize" in caplog.text
        assert result.symbol is None
        assert result.error is not None
        assert not result.is_standardized
        assert result.mh_database["source"] == "IPD"

        config.reset_mh_database()

    @pytest.mark.parametrize("symbol", ("HLA-A*01:01:1:1:1:1:1:1",))
    def test_bad_allele_designation(self, symbol, caplog):
        config.set_mh_database("IPD")

        result = mh.standardize(symbol=symbol, species="homosapiens")
        assert "Failed to standardize" in caplog.text
        assert result.symbol is None
        assert result.error is not None
        assert not result.is_standardized

        config.reset_mh_database()

    @pytest.mark.parametrize(
        ("symbol", "expected"),
        (
            ("D6S204", "HLA-C"),
            ("HLA-DQA*01:01", "HLA-DQA1*01:01"),
            ("HLA-DQB*05:01", "HLA-DQB1*05:01"),
            ("HLA-DRA1*01:01", "HLA-DRA*01:01"),
        ),
    )
    def test_fix_deprecated_names(self, symbol, expected):
        config.set_mh_database("IPD")

        result = mh.standardize(symbol=symbol, species="homosapiens")

        assert result.is_standardized
        assert result.error is None
        assert result.symbol == expected

        config.reset_mh_database()

    @pytest.mark.parametrize(
        "symbol",
        (
            "HLA-A*01:01:01:01N",
            "HLA-A*01:01:01:01L",
            "HLA-A*01:01:01:01S",
            "HLA-A*01:01:01:01C",
            "HLA-A*01:01:01:01A",
            "HLA-A*01:01:01:01Q",
        ),
    )
    def test_remove_expression_qualifier(self, symbol):
        config.set_mh_database("IPD")

        result = mh.standardize(symbol=symbol, species="homosapiens")

        assert result.is_standardized
        assert result.error is None
        assert result.symbol == "HLA-A*01:01:01:01"

        config.reset_mh_database()

    @pytest.mark.parametrize(
        ("symbol", "expected"),
        (
            ("HLA-B8", "HLA-B*08"),
            ("A*01:01", "HLA-A*01:01"),
            ("A1", "HLA-A*01"),
            ("HLA-B*5701", "HLA-B*57:01"),
            ("HLA-DQA1*0501", "HLA-DQA1*05:01"),
            ("B35.3", "HLA-B*35:03"),
            ("HLA-DQB103:01", "HLA-DQB1*03:01"),
            ("HLA-A*01:01:1:1", "HLA-A*01:01:01:01"),
            ("HLA-DRB*07:01", "HLA-DRB1*07:01"),
        ),
    )
    def test_various_typos(self, symbol, expected):
        config.set_mh_database("IPD")

        result = mh.standardize(symbol=symbol, species="homosapiens")

        assert result.symbol == expected

        config.reset_mh_database()


class TestStandardizeHomoSapiensMro:
    @pytest.mark.parametrize(
        "symbol",
        MH_SYMBOLS_BY_SP_DB["homosapiens"]["MRO"]["symbols"],
    )
    def test_already_correctly_formatted(self, symbol):
        result = mh.standardize(symbol=symbol, species="homosapiens")

        assert result.symbol == symbol
        assert result.is_standardized

    @pytest.mark.parametrize(
        ("symbol", "expected"),
        (
            ("HLA-A*0201", "HLA-A*02:01"),
            ("HLA-A0201", "HLA-A*02:01"),
            ("HLA-A02:01", "HLA-A*02:01"),
            ("HLA-Cw*0301", "HLA-C*03:04"),
            ("HLA-Cw*0601", "HLA-C*06:02"),
            ("hla-cw*0701", "HLA-C*07:01"),
        ),
    )
    def test_allele_synonyms(self, symbol, expected):
        result = mh.standardize(symbol=symbol, species="homosapiens")

        assert result.is_standardized
        assert result.symbol == expected

    @pytest.mark.parametrize("symbol", ("HLA-A*01:01:1:1:1:1:1:1",))
    def test_bad_allele_designation(self, symbol, caplog):
        result = mh.standardize(symbol=symbol, species="homosapiens")
        assert "Failed to standardize" in caplog.text
        assert result.symbol is None
        assert result.error is not None
        assert not result.is_standardized

    @pytest.mark.parametrize(
        ("symbol", "expected"),
        (
            ("HLA-DQA*01:01", "HLA-DQA1*01:01"),
            ("HLA-DQB*05:01", "HLA-DQB1*05:01"),
            ("HLA-DRA1*01:01", "HLA-DRA*01:01"),
        ),
    )
    def test_fix_deprecated_names(self, symbol, expected):
        result = mh.standardize(symbol=symbol, species="homosapiens")

        assert result.is_standardized
        assert result.error is None
        assert result.symbol == expected

    @pytest.mark.parametrize(
        "symbol",
        (
            "HLA-A*01:01:01:01N",
            "HLA-A*01:01:01:01L",
            "HLA-A*01:01:01:01S",
            "HLA-A*01:01:01:01C",
            "HLA-A*01:01:01:01A",
            "HLA-A*01:01:01:01Q",
        ),
    )
    def test_remove_expression_qualifier(self, symbol):
        result = mh.standardize(symbol=symbol, species="homosapiens")

        assert result.is_standardized
        assert result.error is None
        assert result.symbol == "HLA-A*01:01:01:01"

    def test_allele_synonyms_not_used_for_ipd(self, caplog):
        config.set_mh_database("IPD")
        result = mh.standardize(symbol="HLA-Cw*0301", species="homosapiens")

        assert not result.is_standardized
        config.reset_mh_database()

    @pytest.mark.parametrize(
        ("symbol", "expected"),
        (
            ("HLA-B8", "HLA-B*08"),
            ("A*01:01", "HLA-A*01:01"),
            ("HLA-B*5701", "HLA-B*57:01"),
            ("HLA-DQA1*0501", "HLA-DQA1*05:01"),
            ("HLA-DQB103:01", "HLA-DQB1*03:01"),
            ("HLA-DRB*07:01", "HLA-DRB1*07:01"),
            ("HLA-DQA*01:01", "HLA-DQA1*01:01"),
            ("HLA-A*3351", "HLA-A*33:51"),
            ("D6S204", "HLA-C"),
            ("HLA-C", "HLA-C"),
        ),
    )
    def test_various_typos(self, symbol, expected):
        result = mh.standardize(symbol=symbol, species="homosapiens")

        assert result.symbol == expected

    @pytest.mark.parametrize(
        "symbol", ("HLA-DMA", "HLA-MICA*001", "HLA-TAP1*01:01", "foobar")
    )
    def test_not_in_mro(self, symbol, caplog):
        result = mh.standardize(symbol=symbol, species="homosapiens")

        assert "Failed to standardize" in caplog.text
        assert result.symbol is None
        assert not result.is_standardized

    @pytest.mark.parametrize(
        ("symbol", "expected", "expected_mutation", "is_standardized", "error_mssg"),
        (
            ("HLA-A*02:01 K66A MUTANT", "HLA-A*02:01 K66A mutant", "K66A", True, None),
            (
                "HLA-B*35:08 Q65A, T69A, Q155A mutant",
                "HLA-B*35:08 Q65A, T69A, Q155A mutant",
                "Q65A, T69A, Q155A",
                True,
                None,
            ),
            (
                "HLA-B*08:01 B:I66A mutant",
                "HLA-B*08:01 B:I66A mutant",
                "B:I66A",
                True,
                None,
            ),
            (
                "HLA-Cw*0301 W167A mutant",
                "HLA-C*03:04 W167A mutant",
                "W167A",
                True,
                None,
            ),
            ("HLA-A*02:01 random MUTANT", None, None, False, "Invalid mutation"),
            ("HLA-FOO*01:01 K66A mutant", None, None, False, "Unrecognized gene name"),
        ),
    )
    def test_mutant_with_synonym(
        self, symbol, expected, expected_mutation, is_standardized, error_mssg
    ):
        result = mh.standardize(symbol=symbol, species="homosapiens")

        assert result.is_standardized == is_standardized
        assert result.symbol == expected
        assert result.mutation == expected_mutation

        if error_mssg is not None:
            assert error_mssg in result.error

    @pytest.mark.parametrize(
        ("symbol", "expected"),
        (
            ("HLA-A*3351", "HLA-A*33:51"),
            ("HLA-A3058", "HLA-A*30:58"),
            ("HLA-B*8101", "HLA-B*81:01"),
            ("HLA-A*02101", "HLA-A*02:101"),
            ("HLA-B*390101", "HLA-B*39:01:01"),
            ("HLA-A*03010101", "HLA-A*03:01:01:01"),
        ),
    )
    def test_missing_colons_ambiguous_split(self, symbol, expected):
        config.set_mh_database("IPD")
        result = mh.standardize(symbol=symbol, species="homosapiens")

        assert result.is_standardized
        assert result.symbol == expected
        config.reset_mh_database()

    @pytest.mark.parametrize(
        ("symbol", "expected"),
        (
            ("HLA-A*3351", "HLA-A*33:51"),
            ("HLA-A3058", "HLA-A*30:58"),
            ("HLA-B*8101", "HLA-B*81:01"),
            ("HLA-A*02101", "HLA-A*02:101"),
            ("HLA-B*390101", "HLA-B*39:01"),
            ("HLA-A*03010101", "HLA-A*03:01"),
        ),
    )
    def test_missing_colons_ambiguous_split_mro(self, symbol, expected):
        result = mh.standardize(symbol=symbol, species="homosapiens")

        assert result.is_standardized
        assert result.symbol == expected

    @pytest.mark.parametrize("database", ("IPD", "MRO"))
    @pytest.mark.parametrize(
        ("symbol", "expected", "expected_allele", "expected_mutation"),
        (
            (
                "HLA-A*02:01 K66A mutant",
                "HLA-A*02:01 K66A mutant",
                "HLA-A*02:01",
                "K66A",
            ),
            (
                "HLA-A0201 K66A, E63Q mutant",
                "HLA-A*02:01 K66A, E63Q mutant",
                "HLA-A*02:01",
                "K66A, E63Q",
            ),
            (
                "HLA-B*08:01 B:I66A Mutant",
                "HLA-B*08:01 B:I66A mutant",
                "HLA-B*08:01",
                "B:I66A",
            ),
            (
                "HLA-DRB1*01:01 G86Y mutant",
                "HLA-DRB1*01:01 G86Y mutant",
                "HLA-DRB1*01:01",
                "G86Y",
            ),
        ),
    )
    def test_mutant(
        self, symbol, expected, expected_allele, expected_mutation, database
    ):
        config.set_mh_database(database)

        result = mh.standardize(symbol=symbol, species="homosapiens")
        assert result.mh_database["source"] == database

        assert result.is_standardized
        assert result.symbol == expected
        assert str(result) == expected
        assert result.allele == expected_allele
        assert result.protein == expected_allele
        assert result.gene == expected_allele.split("*")[0]
        assert result.mutation == expected_mutation

        config.reset_mh_database()

    def test_mutant_invalid_allele(self):
        result = mh.standardize(
            symbol="HLA-FOO*01:01 K66A mutant", species="homosapiens"
        )

        assert not result.is_standardized
        assert result.symbol is None
        assert result.mutation is None
        assert result.attempted_fix == "HLA-FOO*01:01"

    def test_no_mutation(self):
        result = mh.standardize(symbol="HLA-A*02:01", species="homosapiens")

        assert result.mutation is None

    def test_mutation_case_normalized(self):
        result = mh.standardize(symbol="hla-a*02:01 k66a mutant", species="homosapiens")

        assert result.is_standardized
        assert result.symbol == "HLA-A*02:01 K66A mutant"
        assert result.mutation == "K66A"


class TestStandardizeMusMusculusMro:
    @pytest.mark.parametrize(
        "symbol",
        MH_SYMBOLS_BY_SP_DB["musmusculus"]["MRO"]["symbols"],
    )
    def test_already_correctly_formatted(self, symbol):
        result = mh.standardize(symbol=symbol, species="musmusculus")

        assert result.symbol == symbol
        assert result.gene == symbol
        assert result.allele is None
        assert result.is_standardized
        assert result.error is None
        assert result.species == "musmusculus"

    @pytest.mark.parametrize(
        ("symbol", "expected"),
        (
            ("H-2Kb", "H2-Kb"),
            ("H-2-Kb", "H2-Kb"),
            ("H2Kb", "H2-Kb"),
            ("h2-kb", "H2-Kb"),
            ("Kb", "H2-Kb"),
            ("H-2Db", "H2-Db"),
            ("I-Ab", "H2-IAb"),
            ("I-Ed", "H2-IEd"),
            ("IAg7", "H2-IAg7"),
            ("h2-d", "H2-D"),
            ("H-2 IEk", "H2-IEk"),
            ("H-2Lw16", "H2-Lq"),
            ("H2-Lw16", "H2-Lq"),
            ("Qa1b", "H2-Qa-1b"),
        ),
    )
    def test_various_typos_and_synonyms(self, symbol, expected):
        result = mh.standardize(symbol=symbol, species="musmusculus")

        assert result.is_standardized
        assert result.symbol == expected

    @pytest.mark.parametrize(
        "symbol", ("foobar", "DR", "KB", "H2-Kz", "MH1-M5", "=======")
    )
    def test_invalid_mh(self, symbol, caplog):
        result = mh.standardize(symbol=symbol, species="musmusculus")

        assert "Failed to standardize" in caplog.text
        assert result.symbol is None
        assert not result.is_standardized
        assert result.error is not None

    def test_mro_names_not_used_for_ipd(self, caplog):
        config.set_mh_database("IPD")

        result = mh.standardize(symbol="H2-Kb", species="musmusculus")

        assert not result.is_standardized

        config.reset_mh_database()

    @pytest.mark.parametrize(
        ("symbol", "expected", "expected_mutation", "is_standardized", "error_mssg"),
        (
            ("H2-Kb Y84A mutant", "H2-Kb Y84A mutant", "Y84A", True, None),
            (
                "H2-Kb Y22F, M23I, E24S, D30N mutant",
                "H2-Kb Y22F, M23I, E24S, D30N mutant",
                "Y22F, M23I, E24S, D30N",
                True,
                None,
            ),
            ("H-2Db H155A MUTANT", "H2-Db H155A mutant", "H155A", True, None),
            (
                "H2-Kb Y84A            ,                             E24S mutant",
                "H2-Kb Y84A, E24S mutant",
                "Y84A, E24S",
                True,
                None,
            ),
            (
                "I-Ab I67F, R70Q, T71K mutant",
                "H2-IAb I67F, R70Q, T71K mutant",
                "I67F, R70Q, T71K",
                True,
                None,
            ),
            ("H2-Kb random mutant", None, None, False, "Invalid mutation"),
            ("H2-Kz Y84A mutant", None, None, False, "Unrecognized gene name"),
        ),
    )
    def test_mutant(
        self, symbol, expected, expected_mutation, is_standardized, error_mssg
    ):
        result = mh.standardize(symbol=symbol, species="musmusculus")

        assert result.is_standardized == is_standardized
        assert result.symbol == expected
        assert result.mutation == expected_mutation

        if error_mssg is not None:
            assert error_mssg in result.error

    def test_mutation_case_normalized(self):
        result = mh.standardize(symbol="h2-kb k66a mutant", species="musmusculus")

        assert result.is_standardized
        assert result.symbol == "H2-Kb K66A mutant"
        assert result.mutation == "K66A"


class TestStandardizeAnySpeciesMro:
    @pytest.mark.parametrize(
        ("species", "symbol"),
        [
            (species, symbol)
            for species, databases in MH_SYMBOLS_BY_SP_DB.items()
            for symbol in databases["MRO"]["symbols"]
        ],
    )
    def test_already_correctly_formatted(self, species, symbol):
        result = mh.standardize(symbol=symbol, species=species)

        assert result.symbol == symbol
        assert result.gene == symbol
        assert result.allele is None
        assert result.is_standardized
        assert result.error is None
        assert result.species == species

    @pytest.mark.parametrize(
        ("species", "symbol"),
        [
            (species, symbol)
            for species, databases in MH_SYMBOLS_BY_SP_DB.items()
            for symbol in databases["MRO"]["symbols"]
        ],
    )
    def test_case_insensitive(self, species, symbol):
        result = mh.standardize(symbol=symbol.lower(), species=species)

        assert result.symbol == symbol
        assert result.gene == symbol
        assert result.allele is None
        assert result.is_standardized
        assert result.error is None
        assert result.species == species


class TestQuery:
    @pytest.mark.filterwarnings("ignore:tidytcells is not.+aware")
    @pytest.mark.parametrize(
        ("species", "precision", "expected_len", "expected_in", "expected_not_in"),
        (
            ("homosapiens", "allele", 17130, "HLA-DRB3*03:04", "HLA-DRB3*03:04P"),
            ("homosapiens", "gene", 18, "HLA-B", "HLA-FOO"),
            ("bostaurus", "allele", 681, "BoLA-1*007:01", "BoLA-FOO"),
            ("bostaurus", "gene", 16, "BoLA-1", "HLA-A"),
            ("macacamulatta", "allele", 1388, "Mamu-A1*001:01", "Mamu-FOO"),
            ("macacamulatta", "gene", 30, "Mamu-A", "HLA-A"),
            ("pantroglodytes", "allele", 299, "Patr-A*01:01", "Patr-FOO"),
            ("pantroglodytes", "gene", 20, "Patr-A", "HLA-A"),
            ("susscrofa", "allele", 453, "SLA-1*01:01", "SLA-FOO"),
            ("susscrofa", "gene", 21, "SLA-1", "HLA-A"),
            ("musmusculus", "allele", 44, "H2-D", "HLA-A"),
            ("musmusculus", "gene", 44, "H2-Kwm7", "MH1-Q8"),
            ("rattusnorvegicus", "allele", 16, "RT1-Aa", "RT1-FOO"),
            ("rattusnorvegicus", "gene", 16, "RT1-A", "HLA-A"),
        ),
    )
    def test_query_all(
        self, species, precision, expected_len, expected_in, expected_not_in
    ):
        result = mh.query(species=species, precision=precision)

        assert type(result) == frozenset
        assert len(result) == expected_len
        assert expected_in in result
        assert not expected_not_in in result

    @pytest.mark.filterwarnings("ignore:tidytcells is not.+aware")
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
            ("homosapiens", "gene", "DR", 6, "HLA-DRA", "HLA-A"),
            ("homosapiens", "allele", "DRB3", 258, "HLA-DRB3*01:01", "HLA-DRB4*01:01"),
            ("bostaurus", "allele", "BoLA-1", 18, "BoLA-1*007:01", "BoLA-3*033:01"),
            ("musmusculus", "gene", "H2", 44, "H2-IAk", "IAg7"),
            ("musmusculus", "gene", "^H2-D$", 1, "H2-D", "H2-Db"),
        ),
    )
    def test_query_contains(
        self, species, precision, contains, expected_len, expected_in, expected_not_in
    ):
        result = mh.query(
            species=species, precision=precision, contains_pattern=contains
        )

        assert len(result) == expected_len
        assert expected_in in result
        assert not expected_not_in in result

    def test_query_default_species(self):
        result = mh.query(precision="gene", contains_pattern="DR")

        assert len(result) == 6
        assert "HLA-DRA" in result

        config.set_mh_database("IPD")
        result = mh.query(precision="gene", contains_pattern="DR")

        assert len(result) == 10
        assert "HLA-DRA" in result
        config.reset_mh_database()


class TestGetChain:
    @pytest.mark.parametrize(
        ("symbol", "database", "expected"),
        (
            ("HLA-A", "IPD", "alpha"),
            ("HLA-A", "MRO", "alpha"),
            ("HLA-B", "IPD", "alpha"),
            ("HLA-B", "MRO", "alpha"),
            ("HLA-C", "IPD", "alpha"),
            ("HLA-C", "MRO", "alpha"),
            ("HLA-DPA1", "IPD", "alpha"),
            ("HLA-DPA1", "MRO", "alpha"),
            ("HLA-DQA2", "IPD", "alpha"),
            ("HLA-DQA2", "MRO", None),
            ("HLA-DRA", "IPD", "alpha"),
            ("HLA-DRA", "MRO", "alpha"),
            ("HLA-E", "IPD", "alpha"),
            ("HLA-E", "MRO", "alpha"),
            ("HLA-F", "IPD", "alpha"),
            ("HLA-F", "MRO", "alpha"),
            ("HLA-G", "IPD", "alpha"),
            ("HLA-G", "MRO", "alpha"),
            ("HLA-DPB2", "IPD", "beta"),
            ("HLA-DPB2", "MRO", None),
            ("HLA-DQB1", "IPD", "beta"),
            ("HLA-DQB1", "MRO", "beta"),
            ("HLA-DRB3", "IPD", "beta"),
            ("HLA-DRB3", "MRO", "beta"),
            ("B2M", "IPD", "beta"),
            ("B2M", "MRO", "beta"),
        ),
    )
    def test_get_chain(self, symbol, database, expected):
        config.set_mh_database(database)
        result = mh.standardize(symbol=symbol).get_chain()

        assert result == expected
        config.reset_mh_database()

    @pytest.mark.parametrize("symbol", ("foo", "HLA", "0"))
    def test_no_result_unrecognised_gene_names(self, symbol, caplog):
        result =  mh.standardize(symbol=symbol).get_chain()
        assert "Unrecognized gene" in caplog.text
        assert result == None


class TestGetClass:
    @pytest.mark.parametrize(
        ("symbol", "database", "expected"),
        (
            ("HLA-A", "IPD", 1),
            ("HLA-A", "MRO", 1),
            ("HLA-B", "IPD", 1),
            ("HLA-B", "MRO", 1),
            ("HLA-C", "IPD", 1),
            ("HLA-C", "MRO", 1),
            ("HLA-DPA1", "IPD", 2),
            ("HLA-DPA1", "MRO", 2),
            ("HLA-DQA2", "IPD", 2),
            ("HLA-DQA2", "MRO", None), # does not exist in MRO
            ("HLA-DRA", "IPD", 2),
            ("HLA-DRA", "MRO", 2),
            ("HLA-DPB2", "IPD", 2),
            ("HLA-DPB2", "MRO", None),
            ("HLA-DQB1", "IPD", 2),
            ("HLA-DQB1", "MRO", 2),
            ("HLA-DRB3", "IPD", 2),
            ("HLA-DRB3", "MRO", 2),
            ("HLA-E", "IPD", 1),
            ("HLA-E", "MRO", 1),
            ("HLA-F", "IPD", 1),
            ("HLA-F", "MRO", 1),
            ("HLA-G", "IPD", 1),
            ("HLA-G", "MRO", 1),
            ("B2M", "IPD", 1),
            ("B2M", "MRO", 1),
        ),
    )
    def test_get_class(self, symbol, database, expected):
        config.set_mh_database(database)
        result = mh.standardize(symbol=symbol).get_class()

        assert result == expected
        config.reset_mh_database()

    @pytest.mark.parametrize("symbol", ("foo", "HLA", "0"))
    def test_no_result_unrecognised_gene_names(self, symbol, caplog):
        result = mh.standardize(symbol=symbol).get_class()
        assert "Unrecognized gene" in caplog.text
        assert result == None
