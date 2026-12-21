"""The fonts MDATK draws all its text in: IBM Plex, bundled (``mdatk/assets/fonts``).

The files are unmodified TrueType files of IBM's IBM Plex releases (SIL Open Font License 1.1,
``mdatk/assets/fonts/IBM-Plex-OFL-1.1.txt``; sources and checksums in ``mdatk/assets/fonts/README.md``),
the same files MDBridge bundles:

* **IBM Plex Serif** (Regular, Bold, Italic, Bold Italic): all text, in the interface and in every figure,
  chart and video. Its I, l and 1 cannot be mistaken for one another (DejaVu Sans, Matplotlib's default
  and MDATK's font until now, draws I and l as plain strokes).
* **IBM Plex Mono** (Regular, Bold): sequence text in figures (the sequence panels' letters, residue tick
  labels) and the interface's fixed-width text (logs, reports, script previews).
* **IBM Plex Math** (Regular): the fallback for the characters the other two lack: the superscript plus
  and minus of ion labels (Mg²⁺, Cl⁻), and Greek in Plex Mono.

:func:`apply_matplotlib` gives Matplotlib these faces and no others, so figures look and measure the same on
every machine, including a cluster node without fonts. :func:`register_ui_fonts` makes them available to
the interface (GTK / Pango, Cairo); :mod:`mdatk.gui.widgets` then names them in the interface's style.

Standard library only at import.
"""

from __future__ import annotations

import ctypes
import ctypes.util
import functools
import hashlib
import logging
import os
import sys
from typing import List, Tuple

log = logging.getLogger(__name__)

FONT_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "assets", "fonts")
LICENSE_FILE = "IBM-Plex-OFL-1.1.txt"

# (file, family, style, sha256 of IBM's release file): the faces in registry order (Matplotlib breaks ties
# between equally good faces in this order)
FACES: List[Tuple[str, str, str, str]] = [
    ("IBMPlexSerif-Regular.ttf", "IBM Plex Serif", "Regular",
     "6c490ccd38e856c674e0d163f3f40742a75058b7b935998dbfbc1745ba54e474"),
    ("IBMPlexSerif-Bold.ttf", "IBM Plex Serif", "Bold",
     "5fa66833dc80adb6252c793adb555716ec10833d2b1e5b0235b68c72cd69adf0"),
    ("IBMPlexSerif-Italic.ttf", "IBM Plex Serif", "Italic",
     "d28aa63cf618439712d6b459c5649af1d6d789cb911994f2357f1ce44128f163"),
    ("IBMPlexSerif-BoldItalic.ttf", "IBM Plex Serif", "Bold Italic",
     "e33c9d0a692bb26c9c1ece4a35fd2a351317f5a60009d0e9945ae30d0297bf42"),
    ("IBMPlexMono-Regular.ttf", "IBM Plex Mono", "Regular",
     "7c6fbddca4b700be918f5f6183d9bd4464fa427fe435f0b480d77fe2bb8c5a43"),
    ("IBMPlexMono-Bold.ttf", "IBM Plex Mono", "Bold",
     "74e5eedcfa4596497d34e19023cabdabd3a8c852b903007a5654a59591a72ffb"),
]
FALLBACK = ("IBMPlexMath-Regular.ttf", "IBM Plex Math", "Regular",
            "10d07a23cb322725f83ca51748a4c7a61cf14caf2c4d880d793c65d3a1402533")
# IBM's release tags of the files (https://github.com/IBM/plex/releases)
RELEASES = {"IBM Plex Serif": "@ibm/plex-serif@2.0.0", "IBM Plex Mono": "@ibm/plex-mono@2.5.0",
            "IBM Plex Math": "@ibm/plex-math@1.1.0"}

FAMILY = "IBM Plex Serif"  # all text
MONO_FAMILY = "IBM Plex Mono"  # sequence text in figures, fixed-width text in the interface
MATH_FAMILY = "IBM Plex Math"  # the fallback of both
# Pango / CSS family lists: the face, then its fallback, then the generic family
UI_FAMILIES = (FAMILY, MATH_FAMILY, "sans-serif")
UI_MONO_FAMILIES = (MONO_FAMILY, MATH_FAMILY, "monospace")
# Matplotlib's generic families and the bundled family each lists first
_FIRST = {"font.sans-serif": FAMILY, "font.serif": FAMILY, "font.monospace": MONO_FAMILY}


class FontError(RuntimeError):
    """A bundled font file is missing or is not IBM's release file."""


def _expected() -> dict:
    return {f: h for f, _fam, _style, h in FACES + [FALLBACK]}


@functools.lru_cache(maxsize=None)
def font_path(file: str) -> str:
    """A bundled font file, checked against IBM's release (:class:`FontError` otherwise)."""
    expected = _expected().get(file)
    if expected is None:
        raise FontError(f"{file} is not one of MDATK's fonts")
    path = os.path.join(FONT_DIR, file)
    try:
        with open(path, "rb") as fh:
            actual = hashlib.sha256(fh.read()).hexdigest()
    except OSError as exc:
        raise FontError(f"MDATK's font {path} cannot be read ({exc})") from exc
    if actual != expected:
        raise FontError(f"{path} is not IBM's release file (sha256 {actual}, expected {expected})")
    return path


def all_paths() -> List[str]:
    """Every bundled font file (the faces, then the fallback), checked."""
    return [font_path(f) for f, *_ in FACES + [FALLBACK]]


# --------------------------------------------------------------------------- Matplotlib
_MPL_APPLIED: List[bool] = []


def apply_matplotlib() -> None:
    """Matplotlib with MDATK's fonts (idempotent; :mod:`mdatk.render` calls it on import).

    * The font manager knows the six faces of :data:`FACES` and nothing else: the machine's fonts and the
      DejaVu files of Matplotlib's wheel never take part, so a figure has the same text on every machine.
    * ``font.family`` is the generic ``sans-serif`` (whatever a matplotlibrc says), IBM Plex Serif comes
      first in ``font.sans-serif`` and ``font.serif`` and IBM Plex Mono first in
      ``font.monospace`` (``rcParams`` and ``rcParamsDefault``), and Plex Serif is the font manager's default
      family: MDATK's default sans-serif text, and any family name it does not know, is drawn in Plex Serif;
      ``family="monospace"`` (sequence letters, residue tick labels) in Plex Mono.
    * Every font list Matplotlib's Agg renderer, text-to-path and PDF backends look up for a text gets
      IBM Plex Math as its next font, so the characters Plex Serif or Mono have no glyph for are drawn from
      Plex Math (Matplotlib >= 3.6 falls back between the fonts of a list per character).

    The same set-up as MDBridge's figures (MDBridge ``tests/parity/improvements_fonts.py``)."""
    import matplotlib as mpl
    from matplotlib import font_manager as fm

    if not _MPL_APPLIED:
        faces = [font_path(f) for f, *_ in FACES]
        math = font_path(FALLBACK[0])
        manager = fm.fontManager
        manager.ttflist = []
        manager.afmlist = []
        for path in faces:
            manager.addfont(path)
        # addfont lists a file once per family name it advertises; only the faces take part
        manager.ttflist = [e for e in manager.ttflist if os.path.abspath(e.fname) in faces]
        manager.defaultFamily = {"ttf": FAMILY, "afm": FAMILY}
        original = fm.FontManager._find_fonts_by_props

        def find_fonts_by_props(self, prop, *args, **kwargs):
            """Matplotlib's font list for ``prop``, with IBM Plex Math as its next font."""
            found = list(original(self, prop, *args, **kwargs))
            if not any(os.path.abspath(str(getattr(f, "path", f))) == math for f in found):
                found.append(math)
            return found

        fm.FontManager._find_fonts_by_props = find_fonts_by_props
        _MPL_APPLIED.append(True)
    for rc in (mpl.rcParams, mpl.rcParamsDefault):
        # the generic family, whatever a matplotlibrc names (a family not bundled would only be looked up,
        # logged as not found and replaced by Plex Serif)
        if list(rc["font.family"]) != ["sans-serif"]:
            rc["font.family"] = ["sans-serif"]
        for key, first in _FIRST.items():
            names = list(rc[key])
            if names[:1] != [first] or (first != FAMILY and FAMILY in names):
                rc[key] = [first] + [n for n in names if n not in (FAMILY, MONO_FAMILY)]
    fm.fontManager._findfont_cached.cache_clear()
    fm._get_font.cache_clear()


# --------------------------------------------------------------------------- the interface
_UI_REGISTERED: List[str] = []


def _fontconfig_add(paths: List[str]) -> bool:
    """The files added to fontconfig's current configuration as application fonts (Linux, and any system
    whose Pango and Cairo use fontconfig): Pango's font map and Cairo's font faces find them by family."""
    name = ctypes.util.find_library("fontconfig") or "libfontconfig.so.1"
    try:
        fc = ctypes.CDLL(name)
    except OSError:
        return False
    fc.FcConfigAppFontAddFile.argtypes = [ctypes.c_void_p, ctypes.c_char_p]
    fc.FcConfigAppFontAddFile.restype = ctypes.c_int
    if not all(fc.FcConfigAppFontAddFile(None, os.fsencode(p)) for p in paths):
        return False
    _pango_reread_fontconfig()
    return True


def _pango_reread_fontconfig() -> None:
    """Pango's fontconfig font map made to read fontconfig's configuration again: one created before the
    files were added (GTK may have made it already) would not know them."""
    try:
        import gi

        gi.require_version("PangoFc", "1.0")
        gi.require_version("PangoCairo", "1.0")
        from gi.repository import PangoCairo, PangoFc
    except (ImportError, ValueError):
        return
    fontmap = PangoCairo.FontMap.get_default()
    if isinstance(fontmap, PangoFc.FontMap):
        fontmap.config_changed()


def _pango_add(paths: List[str]) -> bool:
    """The files added to Pango's default font map (Pango >= 1.56: fontconfig, CoreText and DirectWrite font
    maps alike)."""
    try:
        import gi

        gi.require_version("PangoCairo", "1.0")
        from gi.repository import PangoCairo
    except (ImportError, ValueError):
        return False
    fontmap = PangoCairo.FontMap.get_default()
    if not hasattr(fontmap, "add_font_file"):
        return False
    ok = True
    for path in paths:
        try:
            ok = bool(fontmap.add_font_file(path)) and ok
        except Exception as exc:  # noqa: BLE001 - GLib.Error: the font map refused the file
            log.debug("Pango did not add %s: %s", path, exc)
            ok = False
    return ok


def register_ui_fonts() -> str:
    """Make the bundled fonts available to the interface (once per process; before the first window).

    Returns how: ``"fontconfig"`` (Linux: application fonts of fontconfig's configuration, which Pango and
    Cairo both use), ``"pango"`` (Pango >= 1.56 elsewhere: its font map loads the files) or ``""`` (neither
    worked: the interface keeps the desktop's fonts, logged as a warning)."""
    if _UI_REGISTERED:
        return _UI_REGISTERED[0]
    try:
        paths = all_paths()
    except FontError as exc:
        log.warning("the interface keeps the desktop's fonts: %s", exc)
        _UI_REGISTERED.append("")
        return ""
    how = ""
    if sys.platform not in ("win32", "darwin") and _fontconfig_add(paths):
        how = "fontconfig"
    elif _pango_add(paths):
        how = "pango"
    if not how:
        log.warning("the interface keeps the desktop's fonts: neither fontconfig nor Pango (1.56 or later) "
                    "could load MDATK's fonts")
    _UI_REGISTERED.append(how)
    return how
