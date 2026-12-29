from __future__ import annotations

from pathlib import Path
import struct

import pytest

from bijux_phylogenetics.ancestral.presentation import visualization


def test_png_renderer_writes_a_real_image_without_external_programs(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    svg = tmp_path / "figure.svg"
    svg.write_text(
        '<svg xmlns="http://www.w3.org/2000/svg" width="48" height="36">'
        '<rect width="48" height="36" fill="#1d4ed8"/></svg>',
        encoding="utf-8",
    )
    output = tmp_path / "nested" / "figure.png"
    monkeypatch.setattr(visualization.shutil, "which", lambda _name: None)

    visualization._convert_svg_to_png(svg, output)

    data = output.read_bytes()
    assert data.startswith(b"\x89PNG\r\n\x1a\n")
    assert struct.unpack(">II", data[16:24]) == (48, 36)
    assert b"IDAT" in data


def test_invalid_renderer_output_is_not_accepted(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    class InvalidRenderer:
        @staticmethod
        def svg_to_bytes(*, svg_path: str) -> bytes:
            assert svg_path
            return b"not a png"

    svg = tmp_path / "figure.svg"
    svg.write_text('<svg xmlns="http://www.w3.org/2000/svg"/>', encoding="utf-8")
    monkeypatch.setattr(visualization, "resvg_py", InvalidRenderer())
    monkeypatch.setattr(visualization.shutil, "which", lambda _name: None)

    with pytest.raises(RuntimeError, match="renderer did not produce a PNG"):
        visualization._convert_svg_to_png(svg, tmp_path / "figure.png")
