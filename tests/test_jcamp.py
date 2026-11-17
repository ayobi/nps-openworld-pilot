"""JCAMP parsing: block boundaries, wrapped values, comments and encoding."""


def block(title="Mass spectrum of Cocaine, SWGDRUG entry 42", name="Cocaine",
          formula="C17H21NO4", cas="50-36-2", peaks="82.0, 999\n182.0, 540"):
    return [
        f"##TITLE={title}",
        "##JCAMP-DX=4.24",
        f"##CAS NAME={name}",
        f"##MOLFORM={formula}",
        f"##CAS REGISTRY NO={cas}",
        "##SAMPLE DESCRIPTION=Cayman item 12345 batch 1",
        "##XYDATA=(XY..XY)",
        *peaks.splitlines(),
        "##END=",
    ]


def test_single_block_fields(pt):
    [rec] = pt.parse_jcamp(block())
    assert rec["name"] == "Cocaine"
    assert rec["formula"] == "C17H21NO4"
    assert rec["cas"] == "50-36-2"
    assert rec["id"] == 42
    assert rec["peaks"] == [(82.0, 999.0), (182.0, 540.0)]


def test_two_blocks_are_separate(pt):
    lines = block() + block(title="Mass spectrum of Heroin, SWGDRUG entry 43", name="Heroin",
                            formula="C21H23NO5", cas="561-27-3")
    recs = pt.parse_jcamp(lines)
    assert [r["name"] for r in recs] == ["Cocaine", "Heroin"]
    assert [r["id"] for r in recs] == [42, 43]


def test_new_title_flushes_a_block_without_end(pt):
    """Some entries run on without ##END=; a new ##TITLE must still close the previous one."""
    lines = [ln for ln in block() if not ln.startswith("##END")]
    lines += [ln for ln in block(title="Mass spectrum of Heroin, SWGDRUG entry 43", name="Heroin",
                                 formula="C21H23NO5")]
    recs = pt.parse_jcamp(lines)
    assert [r["name"] for r in recs] == ["Cocaine", "Heroin"]


def test_wrapped_text_value_is_joined(pt):
    lines = block()
    i = lines.index("##CAS NAME=Cocaine")
    lines[i:i + 1] = ["##CAS NAME=Methyl (1R,2R,3S,5S)-3-(benzoyloxy)-8-methyl-8-",
                      "azabicyclo[3.2.1]octane-2-carboxylate"]
    [rec] = pt.parse_jcamp(lines)
    assert rec["name"].endswith("octane-2-carboxylate")
    assert "8-azabicyclo" in rec["name"]


def test_comments_are_stripped(pt):
    lines = block(peaks="82.0, 999  $$ base peak\n182.0, 540")
    [rec] = pt.parse_jcamp(lines)
    assert rec["peaks"] == [(82.0, 999.0), (182.0, 540.0)]


def test_block_without_peaks_is_dropped(pt):
    lines = [ln for ln in block() if ln not in ("##XYDATA=(XY..XY)", "82.0, 999", "182.0, 540")]
    assert pt.parse_jcamp(lines) == []


def test_block_without_a_name_is_dropped(pt):
    lines = [ln for ln in block() if not ln.startswith(("##CAS NAME", "##TITLE"))]
    assert pt.parse_jcamp(lines) == []


def test_title_is_the_name_when_cas_name_is_absent(pt):
    lines = [ln for ln in block() if not ln.startswith("##CAS NAME")]
    [rec] = pt.parse_jcamp(lines)
    assert "Cocaine" in rec["name"]


def test_missing_entry_id_gives_none(pt):
    [rec] = pt.parse_jcamp(block(title="Mass spectrum of Cocaine"))
    assert rec["id"] is None


def test_label_punctuation_is_ignored(pt):
    """##CAS REGISTRY NO, ##CAS-REGISTRY-NO and ##CASREGISTRYNO are the same label."""
    lines = [ln.replace("##CAS REGISTRY NO=", "##CAS-REGISTRY-NO=") for ln in block()]
    [rec] = pt.parse_jcamp(lines)
    assert rec["cas"] == "50-36-2"


def test_read_lines_falls_back_to_cp1252(pt, tmp_path):
    """SWGDRUG files are not all UTF-8; a bad byte must not abort the read."""
    path = tmp_path / "entry.jdx"
    path.write_bytes("##TITLE=alpha-PVP\n##CAS NAME=\u03b1-PVP\n".encode("cp1252", errors="replace"))
    lines = pt.read_lines(path)
    assert lines[0].startswith("##TITLE=")
    assert len(lines) == 2
