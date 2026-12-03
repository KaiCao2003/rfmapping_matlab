"""Draw one screen-coordinate RF and its azimuth ring on an opaque PDF page."""
import os
from pathlib import Path
from uuid import uuid4

import cairocffi as cairo
import numpy as np


def _ink(ctx, gray):
    ctx.set_source_rgb(gray, gray, gray)


def _text(ctx, x, y, text, size=9, align="left"):
    ctx.set_font_size(size)
    x_bearing, _, width, _, _, _ = ctx.text_extents(text)
    shift = {"left": 0, "center": width / 2 + x_bearing, "right": width + x_bearing}[align]
    ctx.move_to(x - shift, y)
    ctx.show_text(text)


def _stroke(ctx, x1, y1, x2, y2):
    ctx.move_to(x1, y1)
    ctx.line_to(x2, y2)
    ctx.stroke()


def _number(x):
    return f"{x:.4g}".replace("-", "−")


def _colors(rf, response_units):
    finite = np.isfinite(rf)
    if not finite.any():
        return np.full_like(rf, np.nan), (0., 1.)
    lo, hi = np.min(rf[finite]), np.max(rf[finite])
    if response_units != "Hz":
        # Keep the existing PlotColorMap limits for spike-count summaries.
        sample_axis = 1 if rf.shape[0] == 1 else 0
        hi = np.nanmax(np.nanpercentile(rf, 90, axis=sample_axis, method="hazen"))
    if hi == lo:
        if response_units == "Hz":
            lo, hi = min(0., lo), max(1., hi)
        else:
            hi = lo + 1
    # Reserve opaque white for unsampled bins. Share this scale with the ring.
    gray = np.full_like(rf, np.nan)
    gray[finite] = .85 * np.clip((rf[finite] - lo) / (hi - lo), 0., 1.)
    return gray, (lo, hi)


def _screen(ctx, gray, x_edges, y_edges, xlim, ylim, full_height):
    left, top, width = 55., 63., 368.
    scale = width / (xlim[1] - xlim[0])
    height = (ylim[1] - ylim[0]) * scale
    xp = left + (x_edges - xlim[0]) * scale
    yp = top + (y_edges - ylim[0]) * scale
    ctx.save()
    ctx.rectangle(left, top, width, height)
    ctx.clip()
    for row, col in zip(*np.nonzero(np.isfinite(gray))):
        _ink(ctx, gray[row, col])
        ctx.rectangle(xp[col], yp[row], xp[col+1] - xp[col], yp[row+1] - yp[row])
        ctx.fill()
    ctx.restore()
    _ink(ctx, .12)
    ctx.set_line_width(.6)
    ctx.rectangle(left, top, width, height)
    ctx.stroke()
    for angle in np.linspace(*xlim, 5):
        x = left + (angle - xlim[0]) * scale
        _stroke(ctx, x, top + height, x, top + height + 3)
        _text(ctx, x, top + height + 15, _number(angle), align="center")
    for angle in (ylim[0], 0., ylim[1]):
        y = top + (angle - ylim[0]) * scale
        _stroke(ctx, left - 3, y, left, y)
        _text(ctx, left - 6, y + 3, _number(angle), align="right")
    _text(ctx, left + width/2, top + height + 31, "Azimuth (°)", 10, "center")
    ctx.save()
    ctx.translate(13, top + height/2)
    ctx.rotate(-np.pi/2)
    _text(ctx, 0, 0, "Screen Y (°)", 9, "center")
    ctx.restore()
    if full_height:
        _text(ctx, left, top - 9, "Full-height bars · azimuth only", 9)


def _colorbar(ctx, limits, response_units):
    left, top, width, height = 443., 63., 8., 92.
    gradient = cairo.LinearGradient(0, top + height, 0, top)
    gradient.add_color_stop_rgb(0, 0, 0, 0)
    gradient.add_color_stop_rgb(1, .85, .85, .85)
    ctx.set_source(gradient)
    ctx.rectangle(left, top, width, height)
    ctx.fill_preserve()
    _ink(ctx, .12)
    ctx.set_line_width(.6)
    ctx.stroke()
    for fraction in (0., .5, 1.):
        y = top + (1 - fraction)*height
        value = limits[0] + fraction*(limits[1] - limits[0])
        _stroke(ctx, left + width, y, left + width + 3, y)
        _text(ctx, left + width + 6, y + 3, _number(value))
    label = "Rate (Hz)" if response_units == "Hz" else "Spike count"
    _text(ctx, left, top - 9, label, 9)


def _ring(ctx, gray, x_edges):
    cx, cy, radius = 608., 112., 63.
    nrows = len(gray)
    # Preserve the existing polar display: upper screen rows occupy outer rings.
    rscale = radius / (4 + nrows)
    angles = np.deg2rad(x_edges - 90)
    for row, col in zip(*np.nonzero(np.isfinite(gray))):
        outer = (4 + nrows - row) * rscale
        inner = outer - rscale
        a, b = angles[col:col+2]
        _ink(ctx, gray[row, col])
        ctx.new_path()
        ctx.arc(cx, cy, outer, a, b)
        ctx.arc_negative(cx, cy, inner, b, a)
        ctx.close_path()
        ctx.fill()
    _ink(ctx, .16)
    ctx.set_line_width(.5)
    for r in (radius, 4*rscale):
        ctx.arc(cx, cy, r, 0, 2*np.pi)
        ctx.stroke()
    for x, y, label, align in ((cx, cy-radius-6, "0°", "center"),
                                (cx, cy+radius+15, "±180°", "center"),
                                (cx-radius-6, cy+3, "−90°", "right"),
                                (cx+radius+6, cy+3, "+90°", "left")):
        _text(ctx, x, y, label, align=align)


def write_rf_pdf(path, rf, x_edges_deg, y_edges_deg, x_limits_deg, y_limits_deg,
                 unit_id, lum_name, response_units, full_height):
    """Write an atomic unit PDF. Input RF rows increase down the screen."""
    path = Path(path)
    rf = np.asarray(rf, dtype=float)
    x = np.asarray(x_edges_deg, dtype=float)
    y = np.asarray(y_edges_deg, dtype=float)
    if rf.shape != (len(y)-1, len(x)-1):
        raise ValueError("RF shape must match the supplied spatial bin edges")
    gray, limits = _colors(rf, response_units)
    tmp = path.with_name(f".{path.name}.{uuid4().hex}.tmp")
    try:
        surface = cairo.PDFSurface(str(tmp), 720, 211)
        ctx = cairo.Context(surface)
        _ink(ctx, 1.)
        ctx.paint()
        ctx.select_font_face("DejaVu Sans", cairo.FONT_SLANT_NORMAL, cairo.FONT_WEIGHT_NORMAL)
        _ink(ctx, .1)
        _text(ctx, 55, 28, f"Unit {unit_id}  |  {lum_name} onset RF map", 14)
        _screen(ctx, gray, x, y, x_limits_deg, y_limits_deg, full_height)
        _colorbar(ctx, limits, response_units)
        _ring(ctx, gray, x)
        ctx.show_page()
        surface.finish()
        os.replace(tmp, path)
    finally:
        tmp.unlink(missing_ok=True)
