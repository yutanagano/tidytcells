import pytest
from tidytcells import junction, config
from tidytcells._resources import TR_SYMBOLS_BY_SP_DB


class Teststandardize:
    @pytest.mark.parametrize(
        ("seq", "locus"),
        (
            ("CASSPGGADRRIDGYTF", "TR"),
            ("CASSLMPGQGSYEQYF", "TR"),
            ("CSARDPGDDKPQHF", "TR"),
            ("CAALRATGGNNKLTF", "TR"),
            ("CVVAVSNFGNEKLTF", "TR"),
            ("CAASASFGDNSKLIW", "IG"),
        ),
    )
    def test_already_correct(self, seq, locus):
        result = junction.standardize(seq=seq, locus=locus)

        assert result.junction == seq

    @pytest.mark.parametrize("seq", ("123456", "ASDFGHJKL", "A?AAAA", "AAAXAA"))
    def test_various_rejections(self, seq, caplog):
        result = junction.standardize(seq=seq, locus="TR")
        assert "Not a valid amino acid sequence" in caplog.text
        assert "Not a valid amino acid sequence" in result.error
        assert result.junction is None
        assert not result.is_standardized

    @pytest.mark.parametrize(
        ("seq", "expected"),
        (
            ("casqyf", "CASQYF"),
            ("ASQY", "CASQYF"),
            ("ASQGELF", "CASQGELFF"),
            ("CASQY", "CASQYF"),
            ("ASQYF", "CASQYF"),
        ),
    )
    def test_various_corrections(self, seq, expected):
        result = junction.standardize(seq=seq, locus="TR")

        assert result.junction == expected

    @pytest.mark.parametrize("seq", (None, 1, True, 5.4))
    def test_bad_input_type(self, seq):
        with pytest.raises(TypeError):
            junction.standardize(seq=seq, locus="TR")

    def test_standardize(self):
        result = junction.standardize(seq="CASSPGGADRRIDGYTF", locus="TR")

        assert result.junction == "CASSPGGADRRIDGYTF"
        assert result.is_standardized
        assert result.j_gene_match == "TRBJ1-2*01"
        assert result.v_gene_match == "TRBV18*01, TRBV18*02"
        assert result.error is None

    def test_multi_j_symbol(self):
        # When using either TRBJ1 and TRBJ2 subgroups, the best match is TRBJ1-2, no matter the order of the subgroups or spaces
        # TRBJ1-2 (NYGYTF) matches the last 4 residues (GYTF): score 4
        result = junction.standardize(
            seq="CASSPGGADRRIDGYTF", locus="TR", j_symbol="TRBJ1,TRBJ2"
        )
        assert result.j_gene_match == "TRBJ1-2*01"
        assert result.j_score == 4

        result = junction.standardize(
            seq="CASSPGGADRRIDGYTF", locus="TR", j_symbol="TRBJ2, TRBJ1"
        )
        assert result.j_gene_match == "TRBJ1-2*01"
        assert result.j_score == 4

        # When using only the TRBJ2 subgroup, TRBJ2-6 is the best match (only one ending with TF): score 2
        result = junction.standardize(
            seq="CASSPGGADRRIDGYTF", locus="TR", j_symbol="TRBJ2"
        )
        assert result.j_gene_match == "TRBJ2-6*01"
        assert result.j_score == 2

    def test_multi_v_symbol(self):
        # Reconstruction with TRBV10-1 adds 'CAS'
        result = junction.standardize(
            seq="SEPGGADRRIDGYTF",
            locus="TR",
            v_symbol="TRBV10-1",
            max_v_reconstruction=3,
        )
        assert result.junction == "CASSEPGGADRRIDGYTF"
        assert "TRBV10-1" in result.v_gene_match

        # Reconstruction with TRBV10-3 adds 'CAI'
        result = junction.standardize(
            seq="SEPGGADRRIDGYTF",
            locus="TR",
            v_symbol="TRBV10-3",
            max_v_reconstruction=3,
        )
        assert result.junction == "CAISEPGGADRRIDGYTF"
        assert "TRBV10-3" in result.v_gene_match

        # Allowing both TRBV10-1 and TRBV10-3 causes ambiguity, no matter the order or spaces
        result = junction.standardize(
            seq="SEPGGADRRIDGYTF",
            locus="TR",
            v_symbol="TRBV10-1,TRBV10-3",
            max_v_reconstruction=3,
        )
        assert result.v_gene_match is None
        assert result.error.startswith("V side reconstruction ambiguous: ")
        assert "CAISEPGGADRRIDGYTF" in result.error
        assert "CASSEPGGADRRIDGYTF" in result.error

        result = junction.standardize(
            seq="SEPGGADRRIDGYTF",
            locus="TR",
            v_symbol="TRBV10-3, TRBV10-1",
            max_v_reconstruction=3,
        )
        assert result.v_gene_match is None
        assert result.error.startswith("V side reconstruction ambiguous: ")
        assert "CAISEPGGADRRIDGYTF" in result.error
        assert "CASSEPGGADRRIDGYTF" in result.error

    def test_log_failures(self, caplog):
        junction.standardize(seq="123456", log_failures=False, locus="TR")
        assert len(caplog.records) == 0

    def test_failed_input(self, caplog):
        result = junction.standardize("foobarbaz", locus="TR")
        assert "Failed to standardize foobarbaz" in caplog.text
        assert "Not a valid amino acid sequence" in result.error
        assert result.junction == None
        assert result.cdr3 == None
        assert result.original_input == "foobarbaz"

    def test_bad_locus(self, caplog):
        with pytest.raises(ValueError):
            junction.standardize("AELNAGNNRKLI", locus="TRB", j_symbol="TRA")

    def test_j_symbol_fail(self, caplog):
        result = junction.standardize("AAAAAA", j_symbol="TRAJ", locus="TR")

        assert "J side reconstruction unsuccessful" in caplog.text
        assert "J side reconstruction unsuccessful" in result.error
        assert result.original_input == "AAAAAA"
        assert result.junction == None
        assert not result.is_standardized

    def test_j_symbol_fail_locus(self):
        with pytest.raises(
            ValueError, match='"j_symbol" IGH is not a valid J gene for "locus" TR'
        ):
            junction.standardize(
                "AAAAAA", j_symbol="IGH", species="musmusculus", locus="TR"
            )

    def test_j_symbol_fail_species(self, caplog):
        result = junction.standardize(
            "AAAAAA", j_symbol="IGHJ", species="nonexistent", locus="IG"
        )
        assert "Unsupported" in caplog.text
        assert "Unsupported" in result.error
        assert result.junction is None
        assert result.j_gene_match is None
        assert result.v_gene_match is None
        assert not result.is_standardized

    def test_germline_reference_config(self):
        # IGLV1-41*01 is ORF in IMGT but functional in OGRDB, so enforcing functional
        # V genes excludes it under IMGT and keeps it under OGRDB.
        kwargs = {
            "seq": "LASSPGVFGANVLTF",
            "locus": "IG",
            "v_symbol": "IGLV1-41",
            "enforce_functional_v": True,
        }

        config.set_receptor_database("IMGT")
        result = junction.standardize(**kwargs)
        assert not result.is_standardized
        assert result.germline_database["source"] == "IMGT"
        assert "resource" in result.germline_database
        assert "version" in result.germline_database

        config.set_receptor_database("OGRDB")
        result = junction.standardize(**kwargs)
        assert result.junction == "CLASSPGVFGANVLTF"
        assert result.germline_database["source"] == "OGRDB"
        assert "resource" in result.germline_database
        assert "version" in result.germline_database

        config.reset_receptor_database()\

    @pytest.mark.parametrize(
        ("seq", "j_symbol", "v_symbol", "locus", "species", "expected"),
        (
            (
                "SEPRPVAG",
                None,
                None,
                "TR",
                "homosapiens",
                [
                    "CASSEPRPVAGKSTF",
                    "CASSEPRPVAGTALIF",
                    "CASSEPRPVAGNNRKLIW",
                    "CASSEPRPVAGSYQLTF",
                    "CASSEPRPVAGNKLTF",
                    "CASSEPRPVAGNMLTF",
                    "CAISEPRPVAGKSTF",
                    "CAISEPRPVAGTALIF",
                    "CAISEPRPVAGNNRKLIW",
                    "CAISEPRPVAGSYQLTF",
                    "CAISEPRPVAGNKLTF",
                    "CAISEPRPVAGNMLTF",
                    "CALSEPRPVAGKSTF",
                    "CALSEPRPVAGTALIF",
                    "CALSEPRPVAGNNRKLIW",
                    "CALSEPRPVAGSYQLTF",
                    "CALSEPRPVAGNKLTF",
                    "CALSEPRPVAGNMLTF",
                ],
            ),
            (
                "WASSEPRPVAG",
                None,
                None,
                "TR",
                "homosapiens",
                [
                    "CASSEPRPVAGKSTF",
                    "CASSEPRPVAGTALIF",
                    "CASSEPRPVAGNNRKLIW",
                    "CASSEPRPVAGSYQLTF",
                    "CASSEPRPVAGNKLTF",
                    "CASSEPRPVAGNMLTF",
                ],
            ),  # C corrected, V resolved, J ambiguous
            (
                "SEPRPVAGKSTL",
                None,
                None,
                "TR",
                "homosapiens",
                [
                    "CASSEPRPVAGKSTF",
                    "CAISEPRPVAGKSTF",
                    "CALSEPRPVAGKSTF",
                ],
            ),  # F corrected, J resolved, V ambiguous
            (
                    "YFCASSEPRPVAG",
                    None,
                    None,
                    "TR",
                    "homosapiens",
                    [
                        "CASSEPRPVAGKSTF",
                        "CASSEPRPVAGTALIF",
                        "CASSEPRPVAGNNRKLIW",
                        "CASSEPRPVAGSYQLTF",
                        "CASSEPRPVAGNKLTF",
                        "CASSEPRPVAGNMLTF",
                    ],
            ),  # V side trimmed (YF), J ambiguous
            (
                    "SEPRPVAGKSTFGDG",
                    None,
                    None,
                    "TR",
                    "homosapiens",
                    [
                        "CASSEPRPVAGKSTF",
                        "CAISEPRPVAGKSTF",
                        "CALSEPRPVAGKSTF",
                    ],
            ),  # J side trimmed (GDG), V ambiguous
            (
                    "SEPRPVAG",
                    None,
                    "TRBV10-1",
                    "TR",
                    "homosapiens",
                    [
                        "CASSEPRPVAGKSTF",
                        "CASSEPRPVAGTALIF",
                        "CASSEPRPVAGNNRKLIW",
                        "CASSEPRPVAGSYQLTF",
                        "CASSEPRPVAGNKLTF",
                        "CASSEPRPVAGNMLTF",
                    ],
            ),  # V resolved by reconstructing CAS, J ambiguous
        ),
    )
    def test_ambiguous(self, seq, j_symbol, v_symbol, locus, species, expected):
        result = junction.standardize(
            seq=seq,
            j_symbol=j_symbol,
            v_symbol=v_symbol,
            species=species,
            locus=locus,
            allow_c_correction=True,
            allow_fw_correction=True,
            max_v_reconstruction=3,
            max_j_reconstruction=8,
            enforce_functional_j=True,
        )

        assert not result.is_standardized
        assert result.junction is None
        assert result.is_ambiguous
        assert "reconstruction ambiguous" in result.error
        assert sorted(result.ambiguous_junctions) == sorted(expected)

    @pytest.mark.parametrize(
        ("seq", "j_symbol", "v_symbol", "locus", "species", "expected"),
        (
            ("CASSPGVFGANVLTFG", None, None, "TR", "homosapiens", "CASSPGVFGANVLTF"),
            ("AELNAGNNR", "TRAJ38*01", None, "TR", "homosapiens", "CAELNAGNNRKLIW"),
            (
                "CASSPGVFGANVLTL",
                None,
                None,
                "TR",
                "homosapiens",
                "CASSPGVFGANVLTF",
            ),  # fw mismatch
            (
                "WASSPGVFGANVLTFG",
                None,
                None,
                "TR",
                "homosapiens",
                "CASSPGVFGANVLTF",
            ),  # C mismatch
            ("RASSPGVFGANVLTFG", None, None, "TR", "homosapiens", "CASSPGVFGANVLTF"),
            (
                "SASSPGVFGANVLTFG",
                None,
                "TRBV20-1",
                "TR",
                "homosapiens",
                "CSASSPGVFGANVLTF",
            ),
            ("SASSPGVFGANVLTFG", None, None, "TR", "homosapiens", "CASSPGVFGANVLTF"),
            (
                "DASSPGVFGANVLTFG",
                None,
                None,
                "TR",
                "homosapiens",
                None,
            ),  # do not correct D to C (only W/S/R/G/Y/F/A)
            ("MRESENMDSNYQYVF", None, None, "TRA", "homosapiens", "CAMRESENMDSNYQYVF"),
            (
                "AELNAGNNRKLI",
                "TRAJ38*01",
                None,
                "TR",
                "homosapiens",
                "CAELNAGNNRKLIW",
            ),  # for human this is CAE-
            (
                "AELNAGNNRKLI",
                "TRAJ38*01",
                None,
                "TR",
                "musmusculus",
                "CAAELNAGNNRKLIW",
            ),  # functional mouse gene best match contributes CAAE-
            (
                "AELNAGNNRKLI",
                "TRAJ38*01",
                "TRAV5-2*01",
                "TR",
                "musmusculus",
                "CAELNAGNNRKLIW",
            ),  # specifying a specific allele which contributes CAE- but is pseudogene overrides 'enforce_functional'
            (
                "YFCAVVFNMDSNYQLIWGLGTSL",
                "TRAJ38*01",
                "TRAV",
                "TR",
                "homosapiens",
                "CAVVFNMDSNYQLIW",
            ),
            (
                "YFCAVVFNMDSNYQLIWGLGTSL",
                None,
                None,
                "TRA",
                "homosapiens",
                "CAVVFNMDSNYQLIW",
            ),
            (
                "YFCAVVFNMDSNYQLIWTTTT",
                "TRAJ38*01",
                None,
                "TR",
                "homosapiens",
                None,
            ),  # J anchor invalid, no output
            (
                "VYYCARFNMDSNYQYFQHWGQGTLVTVSS",
                "IGHJ",
                "IGHV",
                "IG",
                "homosapiens",
                "CARFNMDSNYQYFQHW",
            ),
            ("YFCAELNAGNNVLH", "TRAJ35", None, "TR", "homosapiens", "CAELNAGNNVLHC"),
            ("AGGYQNFYFGKGTMLLVSP", None, None, "TR", "homosapiens", "CAGGYQNFYF"),
            ("VVNRGTGGFKTIFGAG", None, None, "TR", "homosapiens", "CVVNRGTGGFKTIF"),
            (
                "DSSIYLCSVEATRADTQYFGPGTRLTVL",
                None,
                None,
                "TR",
                "homosapiens",
                "CSVEATRADTQYF",
            ),
            ("ASSTRSSGEL", None, None, "TR", "homosapiens", "CASSTRSSGELFF"),
            ("YSTDSSGDIWV", None, None, "IG", "homosapiens", "CYSTDSSGDIWVF"),
            ("QQYGSSPLT", "IGKJ4", "IGKV3", "IG", "homosapiens", "CQQYGSSPLTF"),
            ("CASTGSYGYTFGSGTRLTV", None, None, "TR", "homosapiens", "CASTGSYGYTF"),
            ("ASRPVAG", None, None, "TR", "homosapiens", None),
            ("csadaf", None, None, "TR", "homosapiens", "CSADAF"),
            ("yicsadafg", None, None, "TR", "homosapiens", "CSADAF"),
            ("csadkli", "TRAJ38", None, "TR", "homosapiens", "CSADKLIW"),
            ("csadkli", "TRAJ37", None, "TR", "homosapiens", "CSADKLIF"),
            ("CSYAYVF", None, "IGLV2-11", "IG", "homosapiens", "CCSYAYVF"),
            ("SYAYVF", None, "IGLV2-11", "IG", "homosapiens", "CCSYAYVF"),
            ("CSYAYVF", None, "IGLV2-14", "IG", "homosapiens", "CSYAYVF"),
            ("MRESENMD", None, None, "TRA", "homosapiens", "CAMRESENMDSSYKLIF"),
            ("CAGGSYGLTFGAG", None, None, "IG", "musmusculus", "CAGGSYGLTF"),
            ("ASGDWQGQNT", None, "TRBV13-2*01", "TRB", "musmusculus", "CASGDWQGQNTLYF"),
            (
                "AIWDYEFHVMDY",
                "IGHJ4*01",
                "IGHV1S34*01",
                "IG",
                "musmusculus",
                "CAIWDYEFHVMDYW",
            ),
            ("ASSIRSNEKL", None, "TRBV19", "TRB", "homosapiens", "CASSIRSNEKLFF"),
            ("ASSSRSTGEL", None, "TRBV19", "TRB", "homosapiens", "CASSSRSTGELFF"),
            ("WASSPGVFGANVLTL", None, None, "TR", "homosapiens", "CASSPGVFGANVLTF"),
            ("WASSEPRPVAGKSTL", None, None, "TR", "homosapiens", "CASSEPRPVAGKSTF"),
        ),
    )
    def test_various_examples(self, seq, j_symbol, v_symbol, locus, species, expected):
        result = junction.standardize(
            seq=seq,
            j_symbol=j_symbol,
            v_symbol=v_symbol,
            species=species,
            locus=locus,
            allow_c_correction=True,
            allow_fw_correction=True,
            max_v_reconstruction=3,
            max_j_reconstruction=8,
            enforce_functional_j=True,
        )

        assert result.junction == expected
        assert result.species == species

        if expected is not None:
            assert result.cdr3 == expected[1:-1]
            assert result.is_standardized
            assert result.error is None
            assert str(result) == expected
            assert not result.is_ambiguous

            if j_symbol is not None:
                assert j_symbol in result.j_gene_match

            if v_symbol is not None:
                assert v_symbol in result.v_gene_match
        else:
            assert not result.is_standardized
            assert result.error is not None
            assert len(result.error) > 0
            assert str(result) == ""


class TestMissingVRegion:
    @pytest.mark.parametrize(
        "allele_data",
        (
            {"functionality": "F"},
            {"FR3-IMGT": "CASS", "functionality": "F"},
        ),
    )
    def test_v_allele_without_v_region_is_treated_as_no_sequence_data(
        self, monkeypatch, allele_data
    ):
        symbols = TR_SYMBOLS_BY_SP_DB["homosapiens"]["IMGT"]["symbols"]
        monkeypatch.setitem(symbols["TRBV1"], "01", allele_data)

        result = junction.standardize(
            "CASSPGGADRRIDGYTF",
            locus="TR",
            v_symbol="TRBV1*01",
            enforce_functional_v=False,
        )

        assert not result.is_standardized
        assert (
            "no sequence information known for TRBV1*01 (homosapiens)"
            in result.error
        )
        assert result.junction is None
