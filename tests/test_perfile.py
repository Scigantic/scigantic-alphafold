"""The per-file fallback, ``pae()`` and ``confidence()``, against the synthetic local server.

No test here reaches EBI. The ``afdb`` fixture serves the prediction API under ``/api`` and
the per-file files under ``/files``, and turns the fallback off by default; each test that
wants it passes ``fallback=True`` or sets the environment variable.
"""

from __future__ import annotations

import gzip
import json
from email.utils import formatdate
from pathlib import Path

import pytest

import scigantic_alphafold as af
from scigantic_alphafold import _perfile
from scigantic_alphafold._version import USER_AGENT

from conftest import Afdb, structure_text

@pytest.fixture(autouse=True)
def _fallback_on(afdb: Afdb, monkeypatch: pytest.MonkeyPatch) -> None:
    monkeypatch.setenv(_perfile.ENV_FALLBACK, "1")


ACC = "A0A009IHW8"  # not in the synthetic bulk set


def files(afdb: Afdb) -> list[str]:
    return [r["path"] for r in afdb.server.requests if r["path"].startswith("/files/")]


def api(afdb: Afdb) -> list[str]:
    return [r["path"] for r in afdb.server.requests if r["path"].startswith("/api/")]


def test_bulk_accession_never_touches_the_per_file_endpoint(afdb: Afdb) -> None:
    afdb.add_prediction("P69905", "AF-P69905-F1")
    assert af.fetch("P69905", fallback=True) == afdb.text("AF-P69905-F1")
    assert files(afdb) == [] and api(afdb) == []


def test_fallback_reads_cif_via_the_api_url_with_the_honest_user_agent(afdb: Afdb) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    text = af.fetch(ACC, fallback=True)
    assert text == structure_text(f"AF-{ACC}-F1", "cif", "per-file")
    assert api(afdb) == [f"/api/prediction/{ACC}"]
    assert files(afdb) == [f"/files/AF-{ACC}-F1-model_v6.cif"]
    assert {r["user_agent"] for r in afdb.server.requests} == {USER_AGENT}
    assert all(r["range"] is None for r in afdb.server.requests)


def test_fallback_pdb_and_pdb_file_name_id(afdb: Afdb) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    afdb.add_prediction(f"AF-{ACC}-F1", f"AF-{ACC}-F1")
    assert af.fetch(ACC, "pdb", fallback=True) == structure_text(f"AF-{ACC}-F1", "pdb", "per-file")
    assert af.fetch(f"AF-{ACC}-F1-model_v6.pdb.gz", fallback=True).startswith("HEADER")


def test_fallback_uses_the_url_the_api_gives_not_a_guessed_name(afdb: Afdb) -> None:
    afdb.add_prediction("Q6GZX4", "AF-0000000365776990", version=1)
    assert af.fetch("Q6GZX4", fallback=True).startswith("data_AF-0000000365776990")
    assert files(afdb) == ["/files/AF-0000000365776990-model_v1.cif"]


def test_entry_id_with_fragment_asks_the_api_for_that_entry(afdb: Afdb) -> None:
    afdb.add_prediction(f"AF-{ACC}-F1", f"AF-{ACC}-F1")
    assert af.fetch(f"af-{ACC.lower()}-f1", fallback=True).startswith(f"data_AF-{ACC}-F1")
    assert api(afdb) == [f"/api/prediction/AF-{ACC}-F1"]


def test_several_entries_for_a_bare_accession_is_ambiguous(afdb: Afdb) -> None:
    rows = [{"entryId": f"AF-{ACC}-F1", "cifUrl": afdb.server.base + "/files/x-model_v6.cif"}, {"entryId": f"AF-{ACC}-F2"}]
    afdb.server.files[f"/api/prediction/{ACC}"] = json.dumps(rows).encode()
    with pytest.raises(af.AmbiguousEntryError) as caught:
        af.fetch(ACC, fallback=True)
    assert caught.value.candidates == (f"AF-{ACC}-F1", f"AF-{ACC}-F2")
    assert files(afdb) == []


def test_fetch_bytes_is_gzip_of_the_text(afdb: Afdb) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    raw = af.fetch_bytes(ACC, fallback=True)
    assert gzip.decompress(raw).decode() == structure_text(f"AF-{ACC}-F1", "cif", "per-file")


def test_download_names_the_file_as_ebi_does(afdb: Afdb, tmp_path: Path) -> None:
    afdb.add_prediction("Q6GZX4", "AF-0000000365776990", version=1)
    out = tmp_path / "out"
    path = af.download("Q6GZX4", out, fallback=True)
    assert path == out / "AF-0000000365776990-model_v1.cif"
    assert path.read_text() == structure_text("AF-0000000365776990", "cif", "per-file")
    gz = af.download("Q6GZX4", out, decompress=False, fallback=True)
    assert gz.name == "AF-0000000365776990-model_v1.cif.gz"
    assert gzip.decompress(gz.read_bytes()) == path.read_bytes()
    assert [p.name for p in out.iterdir() if p.name.startswith(".")] == []


def test_unknown_accession_is_not_found_and_stays_a_not_in_bulk_set_error(afdb: Afdb) -> None:
    with pytest.raises(af.NotFoundError, match="no prediction in AlphaFold DB") as caught:
        af.fetch("Q6GZX5", fallback=True)
    assert isinstance(caught.value, af.NotInBulkSetError)
    assert isinstance(caught.value, LookupError)
    assert files(afdb) == []
    assert len(api(afdb)) == 1  # a 404 is not retried


def test_empty_api_answer_is_not_found(afdb: Afdb) -> None:
    afdb.server.files[f"/api/prediction/{ACC}"] = b"[]"
    with pytest.raises(af.NotFoundError):
        af.fetch(ACC, fallback=True)


def test_listed_file_that_404s_is_not_found(afdb: Afdb) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    del afdb.server.files[f"/files/AF-{ACC}-F1-model_v6.cif"]
    with pytest.raises(af.NotFoundError, match="answered 404"):
        af.fetch(ACC, fallback=True)


def test_missing_url_in_the_record_is_not_found(afdb: Afdb) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1", pdbUrl=None)
    with pytest.raises(af.NotFoundError, match="lists no pdb file"):
        af.fetch(ACC, "pdb", fallback=True)


# -- the switch ---------------------------------------------------------------------------------


def test_switch_off_by_keyword_raises_not_in_bulk_set_without_a_request(afdb: Afdb) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    with pytest.raises(af.NotInBulkSetError) as caught:
        af.fetch(ACC, fallback=False)
    assert not isinstance(caught.value, af.NotFoundError)
    assert afdb.server.requests == []


@pytest.mark.parametrize("value", ["0", "false", "No", "OFF"])
def test_switch_off_by_environment(afdb: Afdb, monkeypatch: pytest.MonkeyPatch, value: str) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    monkeypatch.setenv(_perfile.ENV_FALLBACK, value)
    with pytest.raises(af.NotInBulkSetError):
        af.fetch(ACC)
    assert afdb.server.requests == []


@pytest.mark.parametrize("value", ["", "1", "yes"])
def test_on_by_default_and_the_keyword_beats_the_environment(afdb: Afdb, monkeypatch: pytest.MonkeyPatch, value: str) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    monkeypatch.setenv(_perfile.ENV_FALLBACK, value)
    assert af.fetch(ACC).startswith("data_")
    monkeypatch.setenv(_perfile.ENV_FALLBACK, "0")
    assert af.fetch(ACC, fallback=True).startswith("data_")


def test_format_missing_from_bulk_falls_back_for_that_format(afdb: Afdb) -> None:
    # P11111 is in the bulk set as cif only.
    afdb.add_prediction("P11111", "AF-P11111-F1")
    assert af.fetch("P11111", "pdb", fallback=True).startswith("HEADER")
    assert files(afdb) == ["/files/AF-P11111-F1-model_v6.pdb"]


# -- safety -------------------------------------------------------------------------------------


def test_a_file_url_off_ebi_is_refused(afdb: Afdb, monkeypatch: pytest.MonkeyPatch) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1", cifUrl="https://evil.example/files/AF-X-F1-model_v6.cif")
    monkeypatch.delenv(af._index.ENV_ALLOW_ANY_HOST)
    with pytest.raises(af.FetchError, match="not under https://alphafold.ebi.ac.uk/files/"):
        af.fetch(ACC, fallback=True)
    assert files(afdb) == []


def test_an_odd_file_name_is_refused(afdb: Afdb) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1", cifUrl=afdb.server.base + "/files/..%2Fsecret.cif")
    with pytest.raises(af.FetchError, match="does not look like"):
        af.fetch(ACC, fallback=True)


def test_invalid_id_makes_no_request(afdb: Afdb) -> None:
    with pytest.raises(af.InvalidIdError):
        af.fetch("not an id!", fallback=True)
    with pytest.raises(af.InvalidIdError):
        af.pae("AF-P69905-F1-model_v4.cif")
    assert afdb.server.requests == []


# -- retries, Retry-After, pacing ---------------------------------------------------------------


def test_403_is_not_retried_and_says_what_was_sent(afdb: Afdb) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    afdb.server.fail_first[f"/files/AF-{ACC}-F1-model_v6.cif"] = [403]
    with pytest.raises(af.FetchError, match="HTTP 403") as caught:
        af.fetch(ACC, fallback=True)
    assert caught.value.status == 403
    assert USER_AGENT in str(caught.value)
    assert afdb.server.count(f"/files/AF-{ACC}-F1-model_v6.cif") == 1


def test_5xx_is_retried_with_backoff(afdb: Afdb) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    afdb.server.fail_first[f"/api/prediction/{ACC}"] = [502, 500]
    assert af.fetch(ACC, fallback=True).startswith("data_")
    assert afdb.server.count(f"/api/prediction/{ACC}") == 3
    assert len([s for s in afdb.sleeps if s != _perfile.MIN_INTERVAL]) >= 2


def test_5xx_gives_up_after_four_attempts(afdb: Afdb) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    afdb.server.fail_first[f"/api/prediction/{ACC}"] = [500] * 9
    with pytest.raises(af.FetchError, match="after 4 attempts"):
        af.fetch(ACC, fallback=True)
    assert afdb.server.count(f"/api/prediction/{ACC}") == 4


def test_429_waits_the_retry_after_and_then_succeeds(afdb: Afdb) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    path = f"/files/AF-{ACC}-F1-model_v6.cif"
    afdb.server.fail_first[path] = [429]
    afdb.server.forced_headers[path] = {"Retry-After": "7"}
    assert af.fetch(ACC, fallback=True).startswith("data_")
    assert 7.0 in afdb.sleeps
    assert afdb.server.count(path) == 2


def test_retry_after_as_an_http_date(afdb: Afdb) -> None:
    value = formatdate(usegmt=True)
    assert _perfile._retry_after(value) is not None
    assert _perfile._retry_after("garbage") is None
    assert _perfile._retry_after("") is None


def test_a_retry_after_longer_than_the_cap_fails_without_waiting(afdb: Afdb) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    afdb.server.fail_first[f"/api/prediction/{ACC}"] = [429]
    afdb.server.forced_headers[f"/api/prediction/{ACC}"] = {"Retry-After": "3600"}
    with pytest.raises(af.FetchError, match="asked for a wait of 3600") as caught:
        af.fetch(ACC, fallback=True)
    assert caught.value.status == 429
    assert afdb.server.count(f"/api/prediction/{ACC}") == 1
    assert 3600.0 not in afdb.sleeps


def test_requests_are_paced_at_least_a_second_apart(afdb: Afdb, monkeypatch: pytest.MonkeyPatch) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    now = [100.0]
    monkeypatch.setattr(_perfile, "_clock", lambda: now[0])
    monkeypatch.setattr(_perfile, "_sleep", lambda s: (afdb.sleeps.append(s), now.__setitem__(0, now[0] + s)))
    afdb.sleeps.clear()
    af.fetch(ACC, fallback=True)  # API request, then the file request
    assert afdb.sleeps == [pytest.approx(_perfile.MIN_INTERVAL)]
    stamps = []
    original = _perfile._pace

    def recording() -> None:
        original()
        stamps.append(now[0])

    monkeypatch.setattr(_perfile, "_pace", recording)
    af.fetch(ACC, fallback=True)
    af.fetch(ACC, fallback=True)
    assert all(b - a >= _perfile.MIN_INTERVAL for a, b in zip(stamps, stamps[1:]))


def test_fetch_many_sends_every_fallback_request_through_the_shared_pace(afdb: Afdb) -> None:
    ids = [f"A0A000AA{i}0" for i in range(4)]
    for acc in ids:
        afdb.add_prediction(acc, f"AF-{acc}-F1")
    paced = []
    original = _perfile._pace
    afdb.monkeypatch.setattr(_perfile, "_pace", lambda: (paced.append(1), original()))
    got = af.fetch_many(["P69905", *ids], workers=4, fallback=True)
    assert set(got) == {"P69905", *ids}
    assert got[ids[0]].startswith(f"data_AF-{ids[0]}-F1")
    assert len(files(afdb)) == 4 and len(api(afdb)) == 4
    assert len(paced) == 8  # two requests per fallback id, none for the bulk id


def test_fetch_many_reports_not_found_beside_successes(afdb: Afdb) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    with pytest.raises(af.FetchManyError) as caught:
        af.fetch_many(["P69905", ACC, "Q6GZX5"], fallback=True)
    assert set(caught.value.results) == {"P69905", ACC}
    assert isinstance(caught.value.errors["Q6GZX5"], af.NotFoundError)
    assert af.fetch_many(["P69905", ACC, "Q6GZX5"], fallback=True, on_error="skip").keys() == {"P69905", ACC}


# -- pae and confidence -------------------------------------------------------------------------


def test_pae_and_confidence_are_parsed_json(afdb: Afdb) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    assert af.pae(ACC)[0]["max_predicted_aligned_error"] == 31.75
    assert af.confidence(ACC)["confidenceScore"] == [90.5, 71.0]
    assert files(afdb) == [
        f"/files/AF-{ACC}-F1-predicted_aligned_error_v6.json",
        f"/files/AF-{ACC}-F1-confidence_v6.json",
    ]


def test_pae_works_for_a_bulk_accession_without_using_the_index_files(afdb: Afdb) -> None:
    afdb.add_prediction("P69905", "AF-P69905-F1")
    assert af.pae("P69905")[0]["predicted_aligned_error"] == [[0, 1], [1, 0]]
    assert [r for r in afdb.server.requests if r["path"].startswith("/v6/")] == []


def test_pae_not_found_and_switched_off(afdb: Afdb, monkeypatch: pytest.MonkeyPatch) -> None:
    with pytest.raises(af.NotFoundError):
        af.pae("Q6GZX5")
    afdb.add_prediction(ACC, f"AF-{ACC}-F1", paeDocUrl=None)
    with pytest.raises(af.NotFoundError, match="no PAE file"):
        af.pae(ACC)
    n = len(afdb.server.requests)
    monkeypatch.setenv(_perfile.ENV_FALLBACK, "0")
    with pytest.raises(af.FetchError, match="switched off"):
        af.confidence(ACC)
    assert af.confidence(ACC, fallback=True)["residueNumber"] == [1, 2]
    assert len(afdb.server.requests) > n


def test_pae_that_is_not_json_is_an_error(afdb: Afdb) -> None:
    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    afdb.server.files[f"/files/AF-{ACC}-F1-predicted_aligned_error_v6.json"] = b"<html>"
    with pytest.raises(af.FetchError, match="not JSON"):
        af.pae(ACC)


# -- command line -------------------------------------------------------------------------------


def test_cli_get_falls_back_and_no_fallback_flag_refuses(afdb: Afdb, tmp_path: Path, capsys: pytest.CaptureFixture[str]) -> None:
    from scigantic_alphafold import cli

    afdb.add_prediction(ACC, f"AF-{ACC}-F1")
    assert cli.main(["get", ACC, "--no-fallback", "-o", str(tmp_path)]) == 1
    assert "not in any AlphaFold DB v6 bulk tar" in capsys.readouterr().err
    assert afdb.server.requests == []
    afdb.monkeypatch.setenv(_perfile.ENV_FALLBACK, "1")
    assert cli.main(["get", ACC, "-o", str(tmp_path)]) == 0
    assert (tmp_path / f"AF-{ACC}-F1-model_v6.cif").exists()
