"""Sketches and plots of the review page (inline SVG). Sketches are drawn, not to scale; plots read frozen files."""
import math
from html import escape

C1, C2, C3, INK, INK2, GRID = "#257de0", "#f47230", "#00b894", "#191919", "#666666", "#dddddd"
SOFT = "#eef3f8"


def text(x, y, s, anchor="start", size=13, color=INK, bold=False):
    return f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" font-size="{size}" fill="{color}"{" font-weight=" + chr(34) + "600" + chr(34) if bold else ""}>{s}</text>'


def line(x1, y1, x2, y2, color=INK2, w=1.5, dash="", arrow=False):
    return (f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" stroke="{color}" stroke-width="{w}"'
            + (f' stroke-dasharray="{dash}"' if dash else "") + (' marker-end="url(#arr)"' if arrow else "") + "/>")


ARROW = f'<defs><marker id="arr" viewBox="0 0 8 8" refX="7" refY="4" markerWidth="7" markerHeight="7" orient="auto"><path d="M0 0L8 4L0 8z" fill="{INK2}"/></marker></defs>'


def figure(w, h, body, title, caption="", sketch=False, wide=False):
    tag = "Sketch, not to scale. " if sketch else ""
    style = ' style="grid-column: 1 / -1"' if wide else ""
    return (f'<figure{style}><figcaption><b>{title}</b></figcaption><svg viewBox="0 0 {w} {h}" role="img" aria-label="{escape(title)}">{body}</svg>'
            f'<figcaption class="upd">{tag}{caption}</figcaption></figure>')


def legend(items):
    return "<br>" + "".join(f'<span class="key" style="background:{c}"></span>{n}' for n, c in items)


# ---------------------------------------------------------------- sketches
def chain():
    """How one estimate is made."""
    steps = [("1. Simulate", ["Z decays with the", "wanted B decay, and", "ordinary Z&#8594;bb&#772;"]), ("2. Emulate", ["replace the photons", "by what another", "calorimeter would see"]),
             ("3. Reconstruct", ["combine two tracks", "and a photon,", "without using truth"]), ("4. Select", ["simple cuts, then", "a BDT, against", "background"]),
             ("5. Scale", ["to the number of", "decays expected in", "6&#215;10&#185;&#178; Z"]), ("6. Fit", ["mass, angle or time", "shapes give the", "expected error"])]
    out, w, gap = ARROW, 146, 22
    for i, (t, ls) in enumerate(steps):
        x = 4 + i * (w + gap)
        out += f'<rect x="{x}" y="6" width="{w}" height="98" rx="6" fill="{SOFT}" stroke="#c9d6e3"/>' + text(x + 10, 28, t, bold=True, size=14)
        out += "".join(text(x + 10, 50 + 18 * k, s) for k, s in enumerate(ls))
        if i:
            out += line(x - gap + 3, 55, x - 3, 55, arrow=True)
    for i, s in ((1, "resolution is assumed,"), (3, "few simulated background"), (4, "depends on measured"), (5, "same model generates")):
        x = 4 + i * (w + gap)
        out += line(x + 14, 106, x + 14, 122, C2, 2) + text(x + 4, 138, s, size=12, color=INK2)
    for i, s in ((1, "not simulated in full"), (3, "events survive"), (4, "rates and fractions"), (5, "and fits")):
        out += text(4 + i * (w + gap) + 4, 153, s, size=12, color=INK2)
    return figure(1010, 160, out, "From simulated events to an expected error", "Orange marks: where the estimate can go wrong. Each one is discussed under <a href='#trust'>how far to trust the numbers</a>.", wide=True)


def event():
    """One Z -> bb event with a Bs -> phi gamma decay."""
    out = ARROW + f'<path d="M330 10A330 140 0 0 1 330 290" fill="none"/><rect x="330" y="8" width="326" height="284" rx="8" fill="{SOFT}"/>'
    out += line(20, 150, 650, 150, INK2, 1.5, "6 4") + text(24, 170, "thrust axis", size=16, color=INK2)
    out += line(330, 8, 330, 292, INK2, 1)
    out += text(645, 28, "candidate's hemisphere", "end", bold=True, size=16) + text(20, 28, "opposite hemisphere", bold=True, size=16)
    for dx, dy in ((-190, -70), (-230, -35), (-250, 10), (-215, 45), (-160, 85), (-120, -95), (-255, -15)):
        out += line(330, 150, 330 + dx, 150 + dy, "#9aa7b4", 1.5)
    for dx, dy in ((52, 88), (45, -105), (30, 105)):
        out += line(330, 150, 330 + dx, 150 + dy, "#9aa7b4", 1.5)
    out += f'<circle cx="330" cy="150" r="5" fill="{INK}"/>' + text(322, 200, "collision point", "end", 16) + line(330, 158, 318, 186, INK2, 1)
    out += line(330, 150, 430, 128, C1, 3) + text(345, 112, "B<tspan baseline-shift='sub' font-size='11'>s</tspan> flight", size=16)
    out += line(430, 128, 640, 118, C1, 2) + line(430, 128, 640, 136, C1, 2) + text(648, 106, "K&#8314;K&#8315; from &#966;", "end", 16)
    out += line(430, 128, 612, 52, C2, 2.5, "5 4") + text(530, 66, "photon", "end", 16) + f'<circle cx="430" cy="128" r="4" fill="{C1}"/>' + text(446, 176, "decay point", size=16) + line(432, 134, 450, 162, INK2, 1)
    out += text(395, 262, "rest of this side: little energy", size=16, color=INK2) + text(395, 281, "for signal, a lot for background", size=16, color=INK2)
    out += text(20, 262, "the other b hadron: used for", size=16, color=INK2) + text(20, 281, "tagging and energy balance", size=16, color=INK2)
    return figure(660, 300, out, "What a signal event looks like", "The Z decays to two b quarks, back to back. One gives the B we want, with most of the energy on its side.", sketch=True)


def calorimeter():
    """Coarse against fine cells, and what sets the energy precision."""
    out = ARROW
    for k, (x0, n, name, a, b) in enumerate(((20, 3, "Coarse cells (reference: 45 mm)", "photon placed anywhere in the cell:", "direction wrong by about 7 mrad"),
                                             (350, 12, "Fine cells (5&#8211;10 mm)", "impact point known to 1&#8211;3 mm:", "direction good to about 1 mrad"))):
        out += text(x0, 22, name, bold=True, size=16)
        top, h = 45, 156
        for i in range(n):
            hit = (i == n // 2)
            out += f'<rect x="{x0 + 220}" y="{top + i * h / n:.1f}" width="34" height="{h / n - 2:.1f}" fill="{C2 if hit else "#dbe4ed"}"/>'
        ym = top + h * (n // 2 + .5) / n
        half = h / n / 2
        out += f'<circle cx="{x0 + 10}" cy="{ym + 40}" r="4" fill="{INK}"/>' + line(x0 + 10, ym + 40, x0 + 218, ym, C2, 2.5, "5 4")
        if n == 3:
            out += line(x0 + 10, ym + 40, x0 + 218, ym - half + 3, INK2, 1) + line(x0 + 10, ym + 40, x0 + 218, ym + half - 5, INK2, 1)
        out += text(x0, 224, a, size=15, color=INK2) + text(x0, 240, b, size=15, color=INK2)
    return figure(640, 250, out, "What the cell size does", "A photon leaves no track, so its direction comes only from where it hits the calorimeter. The candidate mass needs both energy and direction.", sketch=True)


def decay_time():
    """Why the flight direction helps."""
    out = ARROW
    for x0, name, constrained in ((10, "Vertex only", False), (340, "With the flight direction", True)):
        out += text(x0, 20, name, bold=True, size=16) + f'<circle cx="{x0 + 20}" cy="150" r="5" fill="{INK}"/>' + text(x0, 178, "collision point", size=15)
        vx, vy = x0 + 170, 95
        ang = math.degrees(math.atan2(vy - 150, vx - x0 - 20))
        if constrained:
            out += line(x0 + 20, 150, x0 + 290, 150 + 270 * math.tan(math.radians(ang)), C1, 2) + text(x0, 208, "B must fly along its momentum: only", size=15, color=INK2)
            out += text(x0, 226, "the crossing with the tracks is left", size=15, color=INK2)
            out += f'<ellipse cx="{vx}" cy="{vy}" rx="14" ry="5" transform="rotate({ang:.1f} {vx} {vy})" fill="{C1}" opacity=".8"/>'
        else:
            out += line(x0 + 20, 150, vx, vy, INK2, 1.5, "5 4") + text(x0, 208, "nearly parallel tracks: the crossing", size=15, color=INK2)
            out += text(x0, 226, "point is uncertain along the flight", size=15, color=INK2)
            out += f'<ellipse cx="{vx}" cy="{vy}" rx="70" ry="6" transform="rotate({ang:.1f} {vx} {vy})" fill="{C2}" opacity=".75"/>'
        out += line(vx, vy, x0 + 300, vy - 62, INK2, 1.5) + line(vx, vy, x0 + 300, vy - 42, INK2, 1.5) + text(x0 + 302, vy - 66, "K&#8314;K&#8315;", "end", 15)
    return figure(660, 236, out, "Measuring the decay time from two nearly parallel kaons", "The decay time is flight length &times; mass / momentum. The coloured area is the uncertainty on the decay point.", sketch=True)


# ---------------------------------------------------------------- plots
def _axes(w, h, x0, x1, y0, y1, xt, yt, xlabel, X, Y, yf=str, xf=str):
    out = "".join(line(x0, Y(v), x1, Y(v), GRID, 1) + (text(x0 - 6, Y(v) + 4, yf(v), "end", 11, INK2)) for v in yt)
    out += line(x0, y0, x1, y0, INK2, 1) + "".join(text(X(v), y0 + 16, xf(v), "middle", 11, INK2) for v in xt)
    return out + text((x0 + x1) / 2, h - 4, xlabel, "middle", 12, INK2)


def hists(title, series, xlabel, xt, caption="", w=450, h=250, unit=""):
    """Step lines of normalised histograms. series: [(name, colour, {lo, hi, fraction})]."""
    x0, x1, y0, y1 = 16, w - 16, h - 38, 10
    lo, hi = series[0][2]["lo"], series[0][2]["hi"]
    top = 1.06 * max(max(s["fraction"]) for _, _, s in series)
    X = lambda v: x0 + (x1 - x0) * (v - lo) / (hi - lo)  # noqa: E731
    Y = lambda v: y0 - (y0 - y1) * v / top  # noqa: E731
    out = _axes(w, h, x0, x1, y0, y1, xt, [], xlabel, X, Y)
    n = len(series[0][2]["fraction"])
    dx = (hi - lo) / n
    for name, c, s in series:
        pts = [(lo, 0)]
        for i, v in enumerate(s["fraction"]):
            pts += [(lo + i * dx, v), (lo + (i + 1) * dx, v)]
        pts.append((hi, 0))
        p = " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in pts)
        out += f'<polygon points="{p}" fill="{c}" opacity=".08"/><polyline points="{p}" fill="none" stroke="{c}" stroke-width="2" stroke-linejoin="round"/>'
    for i in range(n):
        tip = f"{lo + i * dx:.4g} to {lo + (i + 1) * dx:.4g}{unit}" + "".join(f"\n{100 * s['fraction'][i]:.1f}%  {name}" for name, _, s in series)
        out += f'<rect data-tip="{escape(tip)}" x="{X(lo + i * dx):.1f}" y="{y1}" width="{(x1 - x0) / n:.1f}" height="{y0 - y1}" fill="transparent"/>'
    return figure(w, h, out, title + legend([(a, b) for a, b, _ in series]), caption)


def curves(title, series, xlabel, xt, xr, yt, yr, caption="", log=False, target=None, w=450, h=290, yf=str, xf=str, tip="{y}"):
    """Lines with points. series: [(name, colour, [(x, y)])]."""
    x0, x1, y0, y1 = 58, w - 14, h - 38, 14
    f = math.log10 if log else (lambda v: v)
    X = lambda v: x0 + (x1 - x0) * (v - xr[0]) / (xr[1] - xr[0])  # noqa: E731
    Y = lambda v: y0 - (y0 - y1) * (f(v) - f(yr[0])) / (f(yr[1]) - f(yr[0]))  # noqa: E731
    out = _axes(w, h, x0, x1, y0, y1, xt, yt, xlabel, X, Y, yf, xf)
    if target:
        out += line(x0, Y(target[0]), x1, Y(target[0]), INK2, 1.5, "6 4") + text(x0 + 6, Y(target[0]) - 6, target[1], size=12, color=INK2)
    for name, c, pts in series:
        out += f'<polyline fill="none" stroke="{c}" stroke-width="2" stroke-linejoin="round" points="' + " ".join(f"{X(a):.1f},{Y(b):.1f}" for a, b in pts) + '"/>'
        for a, b in pts:
            t = f"{name}\n{tip.format(x=xf(a), y=b)}"
            out += (f'<g data-tip="{escape(t)}" tabindex="0"><circle cx="{X(a):.1f}" cy="{Y(b):.1f}" r="12" fill="transparent"/>'
                    f'<circle class="m" cx="{X(a):.1f}" cy="{Y(b):.1f}" r="4.5" fill="{c}" stroke="#fff" stroke-width="2"/></g>')
    return figure(w, h, out, title + legend([(a, b) for a, b, _ in series]), caption)


def funnel(title, rows, caption=""):
    """Log bars: [(label, value per million, note)]."""
    w, x0, x1, row = 1000, 330, 850, 34
    h = 8 + row * len(rows)
    lo, hi = 0, 6
    out = ""
    for i, (lab, v, note) in enumerate(rows):
        y, L = 6 + i * row, max(3, (x1 - x0) * (math.log10(v) - lo) / (hi - lo))
        out += (f'<g data-tip="{escape(note)}" tabindex="0"><rect x="0" y="{y}" width="{w}" height="{row}" fill="transparent"/>' + text(x0 - 10, y + 18, lab, "end", 14)
                + f'<path class="m" fill="{C1}" d="M{x0} {y + 3}h{L - 4:.1f}q4 0 4 4v12q0 4 -4 4h-{L - 4:.1f}z"/>' + text(x0 + L + 8, y + 18, f"{v:,.0f}", size=14) + "</g>")
    out += line(x0, 4, x0, h - 4, INK2, 1)
    return figure(w, h, out, title, caption, wide=True)
