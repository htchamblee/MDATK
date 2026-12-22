"""Presentation layer: panels, layouts, colouring, orientation, video and charts.

All figures are plain :class:`matplotlib.figure.Figure` objects drawn with the
Agg canvas (``FigureCanvasAgg``); pyplot and interactive backends are never
used, so rendering is headless and safe inside GUI worker threads.
"""

from ..fonts import apply_matplotlib as _apply_fonts

_apply_fonts()  # every figure, chart and video in MDATK's bundled IBM Plex (mdatk.fonts)
