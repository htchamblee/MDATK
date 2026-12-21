"""MDATK's bundled IBM Plex fonts (mdatk/fonts.py): the files are IBM's, Matplotlib draws every figure in
them, and the interface registers and names them."""

import hashlib
import io
import os
import warnings

import pytest

from mdatk import fonts

pytest.importorskip("matplotlib")


def test_the_files_are_ibms_release_files():
    """Seven faces, each with the sha256 of IBM's release (the README's table too), and the licence."""
    readme = open(os.path.join(fonts.FONT_DIR, "README.md"), encoding="utf-8").read()
    for file, family, _style, sha in fonts.FACES + [fonts.FALLBACK]:
        path = fonts.font_path(file)
        assert hashlib.sha256(open(path, "rb").read()).hexdigest() == sha
        assert f"`{file}`" in readme and sha in readme and fonts.RELEASES[family] in readme
    assert len(fonts.all_paths()) == 7
    licence = open(os.path.join(fonts.FONT_DIR, fonts.LICENSE_FILE), encoding="utf-8").read()
    assert 'Reserved Font Name "Plex"' in licence and "SIL OPEN FONT LICENSE Version 1.1" in licence


def test_a_changed_file_is_refused(tmp_path, monkeypatch):
    bad = tmp_path / "IBMPlexSerif-Regular.ttf"
    bad.write_bytes(b"not a font")
    monkeypatch.setattr(fonts, "FONT_DIR", str(tmp_path))
    fonts.font_path.cache_clear()
    try:
        with pytest.raises(fonts.FontError, match="not IBM's release file"):
            fonts.font_path("IBMPlexSerif-Regular.ttf")
        with pytest.raises(fonts.FontError, match="cannot be read"):
            fonts.font_path("IBMPlexMono-Regular.ttf")
    finally:
        fonts.font_path.cache_clear()


def test_matplotlib_draws_in_plex():
    """After mdatk.render is imported: the generic families are Plex Serif (sans-serif, serif) and Plex Mono
    (monospace) in the face the weight and style ask for, whatever a matplotlibrc says; Plex Math draws the
    characters they lack (no missing-glyph warning)."""
    import matplotlib as mpl
    from matplotlib import font_manager as fm
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from matplotlib.figure import Figure

    import mdatk.render  # noqa: F401 - applies the fonts

    def face(family, weight="normal", style="normal"):
        return os.path.basename(fm.findfont(fm.FontProperties(family=family, weight=weight, style=style)))

    assert mpl.rcParams["font.family"] == ["sans-serif"]
    assert face("sans-serif") == "IBMPlexSerif-Regular.ttf"
    assert face("sans-serif", "bold") == "IBMPlexSerif-Bold.ttf"
    assert face("serif", style="italic") == "IBMPlexSerif-Italic.ttf"
    assert face("sans-serif", "bold", "italic") == "IBMPlexSerif-BoldItalic.ttf"
    assert face("monospace") == "IBMPlexMono-Regular.ttf"
    assert face("monospace", "bold") == "IBMPlexMono-Bold.ttf"
    assert {os.path.basename(e.fname) for e in fm.fontManager.ttflist} == {f for f, *_ in fonts.FACES}
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        fig = Figure()
        FigureCanvasAgg(fig)
        ax = fig.add_subplot()
        ax.set_title("Mg²⁺ Na⁺ Cl⁻ ε σ χ Å ° – I l 1")
        ax.text(0.1, 0.5, "ACGU ε Mg²⁺", family="monospace", weight="bold")
        fig.canvas.draw()
        for fmt in ("pdf", "svg"):
            fig.savefig(io.BytesIO(), format=fmt)
    assert not [w for w in caught if "missing from" in str(w.message) or "Glyph" in str(w.message)]
    fonts.apply_matplotlib()  # idempotent
    assert face("sans-serif") == "IBMPlexSerif-Regular.ttf"


def test_residue_ticks_are_in_the_sequence_font():
    import matplotlib  # noqa: F401
    from matplotlib.figure import Figure

    from mdatk.render import panels

    ax = Figure().add_subplot()
    panels._set_residue_ticks(ax.set_yticks, ["G1", "C2", "A3"])
    assert {t.get_fontfamily()[0] for t in ax.get_yticklabels()} == {"monospace"}


def test_every_character_mdatk_writes_has_a_glyph():
    """Each non-ASCII character in MDATK's source is in IBM Plex Serif or its fallback Plex Math, and in Plex
    Mono or Plex Math (code comments aside: an Arabic-Indic digit names a bug)."""
    from matplotlib.ft2font import FT2Font

    serif, mono, math = (FT2Font(fonts.font_path(f)) for f in
                         ("IBMPlexSerif-Regular.ttf", "IBMPlexMono-Regular.ttf", fonts.FALLBACK[0]))
    root = os.path.dirname(fonts.__file__)
    chars = set()
    for folder, _dirs, files in os.walk(root):
        for name in files:
            if name.endswith(".py"):
                for line in open(os.path.join(folder, name), encoding="utf-8"):
                    code = line.split("#", 1)[0] if line.lstrip().startswith("#") else line
                    chars |= {c for c in code if ord(c) > 127}
    has = lambda font, c: font.get_char_index(ord(c)) != 0  # noqa: E731
    assert chars
    assert [c for c in sorted(chars) if not (has(serif, c) or has(math, c))] == []
    assert [c for c in sorted(chars) if not (has(mono, c) or has(math, c))] == []


def test_the_interface_css_names_the_fonts():
    try:
        import gi

        gi.require_version("Gtk", "3.0")
        from mdatk.gui import widgets as W
    except (ImportError, ValueError) as exc:
        pytest.skip(f"no GTK 3: {exc}")
    css = W.font_css()
    assert '* { font-family: "IBM Plex Serif", "IBM Plex Math", sans-serif; }' in css
    assert '"IBM Plex Mono", "IBM Plex Math", monospace' in css and ".monospace" in css
    assert "font-size" not in css  # the desktop's size stays
