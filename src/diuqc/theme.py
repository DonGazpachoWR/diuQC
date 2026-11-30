"""
theme.py

Look of the HTML pages of diuQC (the report and the reading guide):
the logo, the style sheet, the header with the full name of the tool,
the status chips and the inline percentile track that shows where a
value lies among the reference null partitions. Both pages are built
from the same pieces so that the guide looks like the report it
explains.

Version: 0.1
Author: Adrian Berenguer-Agustí (I2SysBio-CSIC)
Date: 2026-11-30
"""

import html
from importlib import resources

from diuqc import __version__
from diuqc.plots import AXIS, BAND, FLAG_COLOURS, GRID, INK, INK_2, MUTED

# Full name of the tool.
TOOL_NAME = "Differential Isoform Usage Quality Control"
# File name of the reading guide written next to the report.
GUIDE_FILE = "qc_guide.html"
# Prefix of the ids of the guide panels embedded in the report. The
# guide travels inside the report because sandboxed browsers (snap or
# flatpak, through the document portal) can only read the file that
# was opened, not the guide next to it.
PANEL_PREFIX = "guide-"
# Closes an open guide panel with the Escape key.
PANEL_SCRIPT = (
    "document.addEventListener('keydown',function(e){"
    "if(e.key==='Escape'&&location.hash.indexOf('#" + PANEL_PREFIX
    + "')===0){location.hash='_';}});")
# Status of a module or finding: label, icon, background and text.
STATUS = {
    "red": ("Problem", "✕", FLAG_COLOURS["red"], "#ffffff"),
    "amber": ("Check", "!", FLAG_COLOURS["amber"], INK),
    "unusual": ("Unusual", "◆", "#e9e5fb", "#3f2f9e"),
    "green": ("Typical", "✓", FLAG_COLOURS["green"], "#ffffff"),
    "grey": ("Not run", "–", BAND, INK_2),
}
# Colour of the strips and dots of a status whose chip is too pale.
STRIPES = {"unusual": "#6250d6", "grey": AXIS}
# Size of the inline percentile track in pixels.
TRACK_WIDTH = 150
TRACK_HEIGHT = 18
TRACK_PAD = 6
# Percentile below which (or above 100 minus which) the track is
# shaded, as in the findings, and the colour of the shading.
TRACK_END = 5.0
TRACK_SHADE = "#dedbd2"


def logo_svg() -> str:
    """Logo of diuQC as inline SVG.

    Returns:
        The SVG markup of ``data/logo.svg``.
    """
    path = resources.files("diuqc") / "data" / "logo.svg"
    result = path.read_text(encoding="utf-8")

    return result


def status_chip(status: str, label: str | None = None) -> str:
    """HTML chip of a status, with an icon so colour is not alone.

    Args:
        status: Key of ``STATUS``.
        label: Text of the chip; the label of the status when None.

    Returns:
        The chip.
    """
    name, icon, _, _ = STATUS[status]
    text = html.escape(label if label is not None else name)
    result = f"<span class='chip {status}'>{icon} {text}</span>"

    return result


def help_link(anchor: str, label: str = "How to read this") -> str:
    """Round question-mark button that opens a panel of the guide.

    Args:
        anchor: Id of the section of the guide.
        label: Tooltip of the button.

    Returns:
        The link to the guide panel embedded in the same page.
    """
    result = (f"<a class='help' href='#{PANEL_PREFIX}{anchor}' "
              f"title='{html.escape(label, quote=True)}' "
              f"aria-label='{html.escape(label, quote=True)}'>?</a>")

    return result


def section_head(number: int, anchor: str | None, title: str,
                 status: str | None) -> str:
    """Header of a section: number, title, status and help button.

    Args:
        number: Number of the section.
        anchor: Id of the section in the guide, or None for no button.
        title: Title.
        status: Status of the section, or None for no chip.

    Returns:
        The header.
    """
    chip = status_chip(status) if status is not None else ""
    button = help_link(anchor) if anchor is not None else ""
    result = (f"<div class='shead'><span class='num'>{number}</span>"
              f"<h2>{html.escape(title)}</h2>{chip}{button}</div>")

    return result


def percentile_track(points: list[tuple[float, str, bool, str]]) -> str:
    """Inline SVG with the percentiles of a metric on a 0-100 track.

    Args:
        points: (percentile, colour, is_diamond, label) per scope; the
            label goes into the tooltip.

    Returns:
        The SVG, or an empty string when there are no points.
    """
    span = TRACK_WIDTH - 2 * TRACK_PAD
    middle = TRACK_HEIGHT / 2
    end = span * TRACK_END / 100
    marks = []
    for percentile, colour, diamond, _ in points:
        x = TRACK_PAD + span * min(max(percentile, 0), 100) / 100
        if diamond:
            marks.append(
                f"<rect x='{x - 3.6:.1f}' y='{middle - 3.6:.1f}' "
                f"width='7.2' height='7.2' fill='{colour}' "
                f"stroke='#fff' stroke-width='1.2' "
                f"transform='rotate(45 {x:.1f} {middle:.1f})'/>")
        else:
            marks.append(f"<circle cx='{x:.1f}' cy='{middle:.1f}' r='4.6' "
                         f"fill='{colour}' stroke='#fff' "
                         f"stroke-width='1.2'/>")
    tip = " · ".join(f"{label}: p{percentile:.0f}"
                     for percentile, _, _, label in points)
    if points:
        text = (
            f"<svg class='track' width='{TRACK_WIDTH}' "
            f"height='{TRACK_HEIGHT}' role='img' "
            f"aria-label='{html.escape(tip, quote=True)}'>"
            f"<title>{html.escape(tip)}</title>"
            f"<rect x='{TRACK_PAD}' y='3' width='{end:.1f}' "
            f"height='{TRACK_HEIGHT - 6}' fill='{TRACK_SHADE}'/>"
            f"<rect x='{TRACK_PAD + span - end:.1f}' y='3' "
            f"width='{end:.1f}' height='{TRACK_HEIGHT - 6}' "
            f"fill='{TRACK_SHADE}'/>"
            f"<line x1='{TRACK_PAD}' x2='{TRACK_PAD + span}' "
            f"y1='{middle}' y2='{middle}' stroke='{AXIS}'/>"
            f"<line x1='{TRACK_PAD + span / 2}' "
            f"x2='{TRACK_PAD + span / 2}' y1='4' "
            f"y2='{TRACK_HEIGHT - 4}' stroke='{AXIS}'/>"
            f"{''.join(marks)}</svg>")
    else:
        text = ""
    result = text

    return result


def page_style() -> str:
    """CSS shared by the report and the guide.

    Returns:
        The style sheet.
    """
    chips = "".join(
        f".chip.{s}{{background:{bg};color:{fg}}}"
        f".tile.{s}{{border-top-color:{STRIPES.get(s, bg)}}}"
        f".finding.{s}{{border-left-color:{STRIPES.get(s, bg)}}}"
        f".dot.{s}{{background:{STRIPES.get(s, bg)}}}"
        for s, (_, _, bg, fg) in STATUS.items())
    result = (
        f":root{{color-scheme:light;--ink:{INK};--ink2:{INK_2};"
        f"--muted:{MUTED};--grid:{GRID};--axis:{AXIS};--band:{BAND};"
        "--page:#f4f4f1;--card:#ffffff;--brand:#16324f;"
        "--accent:#2a78d6}"
        "*{box-sizing:border-box}"
        "html{scroll-behavior:smooth;scroll-padding-top:84px}"
        "body{margin:0;background:var(--page);color:var(--ink);"
        "font:15px/1.55 system-ui,-apple-system,'Segoe UI',Roboto,"
        "sans-serif}"
        "a{color:var(--accent)}"
        "header.top{position:sticky;top:0;z-index:10;display:flex;"
        "align-items:center;gap:14px;padding:10px 24px;"
        "background:var(--brand);color:#fff}"
        "header.top svg{width:44px;height:44px;flex:none}"
        "header.top .word{font-size:22px;font-weight:700;"
        "letter-spacing:.5px;line-height:1.1}"
        "header.top .full{font-size:13px;color:#c9d6e5}"
        "header.top .right{margin-left:auto;display:flex;gap:16px;"
        "align-items:center;font-size:13px;color:#c9d6e5}"
        "header.top .right a{color:#fff;text-decoration:none;"
        "border:1px solid #5d7a99;border-radius:16px;padding:4px 12px}"
        "header.top .right a:hover{background:#244a70}"
        ".layout{display:flex;align-items:flex-start}"
        "nav{position:sticky;top:64px;flex:none;width:230px;"
        "height:calc(100vh - 64px);overflow:auto;padding:20px 14px;"
        "font-size:13.5px}"
        "nav a{display:flex;align-items:center;gap:8px;color:var(--ink2);"
        "text-decoration:none;padding:5px 8px;border-radius:6px}"
        "nav a:hover{background:var(--card);color:var(--ink)}"
        "nav .group{font-size:11px;text-transform:uppercase;"
        "letter-spacing:.6px;color:var(--muted);margin:14px 8px 4px}"
        ".dot{width:9px;height:9px;border-radius:50%;flex:none;"
        "background:var(--axis)}"
        "main{flex:1;min-width:0;padding:24px 32px 80px;"
        "max-width:1280px}"
        "@media (max-width:900px){nav{display:none}"
        "main{padding:16px}header.top .full{display:none}}"
        "h1{font-size:1.75rem;margin:0 0 2px;line-height:1.2}"
        "h2{font-size:1.25rem;margin:0}"
        "h3{font-size:1.05rem;margin:18px 0 6px}"
        "p.lead{color:var(--ink2);margin:0 0 16px;max-width:85ch}"
        "p.note{color:var(--ink2);margin:6px 0 12px;max-width:85ch}"
        "section{background:var(--card);border:1px solid var(--grid);"
        "border-radius:10px;padding:18px 22px;margin:18px 0}"
        ".shead{display:flex;align-items:center;gap:10px;"
        "margin-bottom:6px}"
        ".shead .num{display:inline-flex;align-items:center;"
        "justify-content:center;width:26px;height:26px;border-radius:50%;"
        "background:var(--band);color:var(--ink2);font-size:13px;"
        "font-weight:700;flex:none}"
        ".shead .help{margin-left:auto}"
        ".help{display:inline-flex;align-items:center;"
        "justify-content:center;width:24px;height:24px;border-radius:50%;"
        "border:1.5px solid var(--axis);color:var(--ink2);"
        "font-weight:700;font-size:13px;text-decoration:none;flex:none;"
        "background:#fff}"
        ".help:hover{background:var(--accent);border-color:var(--accent);"
        "color:#fff}"
        ".facts{display:flex;flex-wrap:wrap;gap:8px 28px;margin:12px 0 0}"
        ".facts div{font-size:12px;color:var(--muted)}"
        ".facts b{display:block;font-size:15px;color:var(--ink);"
        "font-weight:600}"
        ".tiles{display:grid;grid-template-columns:repeat(auto-fill,"
        "minmax(225px,1fr));gap:12px;margin:12px 0 4px}"
        ".tile{position:relative;background:var(--card);"
        "border:1px solid var(--grid);border-top:5px solid var(--axis);"
        "border-radius:10px;padding:12px 14px 12px}"
        ".tile .thead{display:flex;align-items:center;gap:8px}"
        ".tile .thead a.t{font-weight:700;color:var(--ink);"
        "text-decoration:none;font-size:15px}"
        ".tile .thead a.t:hover{text-decoration:underline}"
        ".tile .thead .help{margin-left:auto;width:20px;height:20px;"
        "font-size:11.5px}"
        ".tile .head{font-size:13px;color:var(--ink2);margin-top:8px}"
        ".tile .head b{color:var(--ink);font-variant-numeric:"
        "tabular-nums}"
        ".tile .line{font-size:13px;color:var(--ink);margin-top:6px}"
        ".tile .chip{margin-top:8px}"
        ".finding{border:1px solid var(--grid);border-left:5px solid "
        "var(--axis);border-radius:8px;padding:12px 16px;margin:12px 0;"
        "background:var(--card)}"
        ".ftitle{display:flex;align-items:center;gap:10px;"
        "font-weight:700;font-size:15.5px}"
        ".ftitle .go{margin-left:auto;font-weight:500;font-size:13px}"
        ".fgrid{display:grid;grid-template-columns:repeat(3,1fr);"
        "gap:6px 22px;margin-top:8px}"
        "@media (max-width:900px){.fgrid{grid-template-columns:1fr}}"
        ".fgrid .k{font-size:11px;text-transform:uppercase;"
        "letter-spacing:.6px;color:var(--muted);font-weight:600}"
        ".fgrid p{margin:2px 0 0;font-size:14px}"
        ".chip{display:inline-block;font-size:12px;font-weight:700;"
        "padding:0 9px;border-radius:11px;line-height:22px;"
        "white-space:nowrap}"
        f"{chips}"
        "table{border-collapse:collapse;width:100%;font-size:13.5px;"
        "margin:10px 0}"
        "th{font-weight:600;color:var(--ink2);text-align:left;"
        "border-bottom:1px solid var(--axis);padding:6px 8px;"
        "font-size:12.5px}"
        "td{border-bottom:1px solid var(--grid);padding:7px 8px;"
        "vertical-align:middle}"
        "tbody tr:hover{background:#fafaf8}"
        ".num{text-align:right;font-variant-numeric:tabular-nums;"
        "white-space:nowrap}"
        ".name{font-weight:600}"
        ".desc{color:var(--muted);font-size:12.5px}"
        ".desc code{color:var(--muted);font-size:11.5px}"
        ".pct{display:inline-block;min-width:34px;color:var(--muted);"
        "font-size:11.5px;text-align:left;margin-left:4px}"
        ".pct.ext{color:#3f2f9e;font-weight:700}"
        ".na{color:var(--muted)}"
        ".track{vertical-align:middle}"
        ".legend{display:flex;flex-wrap:wrap;gap:4px 16px;"
        "font-size:12.5px;color:var(--ink2);margin:6px 0}"
        ".legend span{display:inline-flex;align-items:center;gap:5px}"
        ".sw{display:inline-block;width:10px;height:10px;"
        "border-radius:50%}"
        ".sw.d{border-radius:1px;transform:rotate(45deg);width:9px;"
        "height:9px}"
        ".sw.band{border-radius:2px;width:16px;background:#dedbd2;"
        "border:1px solid var(--axis)}"
        "details{margin:12px 0}summary{cursor:pointer;font-weight:600}"
        ".plot{margin:8px 0}"
        ".example{border-top:1px solid var(--grid);padding-top:14px;"
        "margin-top:16px}"
        ".example img{width:100%;height:auto;border:1px solid "
        "var(--grid);border-radius:8px}"
        ".pair{display:grid;grid-template-columns:1fr 1fr;gap:14px;"
        "margin-top:8px}"
        "@media (max-width:900px){.pair{grid-template-columns:1fr}}"
        ".pair .good,.pair .bad{border-radius:8px;padding:8px 12px;"
        "font-size:14px}"
        ".pair .good{background:#eef8ee;border:1px solid #bfe3bf}"
        ".pair .bad{background:#fdf0ef;border:1px solid #f0c4c1}"
        ".pair .k{font-weight:700}"
        ".plain{background:#eef4fb;border:1px solid #cfe0f3;"
        "border-radius:8px;padding:10px 14px;margin:6px 0 12px;"
        "max-width:95ch;color:var(--ink)}"
        ".gpanel{display:none;position:fixed;inset:0;z-index:50;"
        "background:rgba(22,50,79,.55)}"
        ".gpanel:target{display:block}"
        ".gpanel .gback{position:absolute;inset:0}"
        ".gbox{position:relative;margin:28px auto;width:min(1080px,"
        "calc(100% - 32px));max-height:calc(100vh - 56px);overflow:auto;"
        "background:var(--card);border-radius:12px;padding:0 26px 26px;"
        "box-shadow:0 12px 40px rgba(0,0,0,.35)}"
        ".gbar{position:sticky;top:0;z-index:2;display:flex;"
        "align-items:center;gap:6px 10px;flex-wrap:wrap;margin:0 -26px "
        "14px;padding:10px 26px;background:var(--brand);color:#fff;"
        "font-size:12.5px}"
        ".gbar b{font-size:14px;margin-right:6px}"
        ".gbar a{color:#c9d6e5;text-decoration:none;padding:2px 8px;"
        "border-radius:12px}"
        ".gbar a:hover,.gbar a.on{background:#244a70;color:#fff}"
        ".gbar a.gclose{margin-left:auto;border:1px solid #5d7a99;"
        "color:#fff;padding:3px 12px}"
        ".todo{font-size:14px;margin:10px 0 0}"
        ".sim{font-size:11px;text-transform:uppercase;letter-spacing:.6px;"
        "color:var(--muted)}")

    return result


def page_header(link: tuple[str, str] | None) -> str:
    """Top bar with the logo, the name of the tool and one link.

    Args:
        link: (href, text) of the link on the right, or None.

    Returns:
        The header.
    """
    right = (f"<a href='{link[0]}'>{html.escape(link[1])}</a>"
             if link is not None else "")
    result = (f"<header class='top'>{logo_svg()}<div><div class='word'>"
              f"diuQC</div><div class='full'>{TOOL_NAME}</div></div>"
              f"<div class='right'><span>v{__version__}</span>{right}"
              f"</div></header>")

    return result


def page(title: str, nav: str, body: str,
         link: tuple[str, str] | None) -> str:
    """Complete HTML page.

    Args:
        title: Title of the browser tab.
        nav: Inner HTML of the side index.
        body: Inner HTML of the main column.
        link: Link of the header, see ``page_header``.

    Returns:
        The document.
    """
    icon = (logo_svg().replace('"', "'").replace("#", "%23")
            .replace("\n", ""))
    result = (f"<!doctype html><html lang='en'><head><meta charset='utf-8'>"
              f"<meta name='viewport' content='width=device-width,"
              f"initial-scale=1'><title>{html.escape(title)}</title>"
              f"<link rel='icon' href=\"data:image/svg+xml,{icon}\">"
              f"<style>{page_style()}</style></head><body>"
              f"{page_header(link)}<div class='layout'><nav>{nav}</nav>"
              f"<main>{body}</main></div><script>{PANEL_SCRIPT}"
              f"</script></body></html>")

    return result
