"""One live check of the per-file fallback. Skipped unless SCIGANTIC_ALPHAFOLD_LIVE=1."""

from __future__ import annotations

import pytest

import scigantic_alphafold as af
from scigantic_alphafold import _index, _perfile


@pytest.mark.live
def test_live_per_file_fallback_and_not_found(monkeypatch: pytest.MonkeyPatch) -> None:
    """A few paced requests to EBI. Skipped unless SCIGANTIC_ALPHAFOLD_LIVE=1."""
    monkeypatch.delenv(_perfile.ENV_FALLBACK, raising=False)
    monkeypatch.delenv(_index.ENV_ALLOW_ANY_HOST, raising=False)
    _index.reset()
    text = af.fetch("A0A009IHW8", fallback=True)
    assert text.startswith("data_AF-A0A009IHW8-F1")
    with pytest.raises(af.NotFoundError):
        af.fetch("A0A0A0ZZZ9", fallback=True)
