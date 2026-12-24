"""Site page: full review of 23 December 2026 and the analyses updated with it.

Every result is read from the frozen files in SOURCES; the text follows the review notes in NOTES.
notes() gives the dated boxes shown on the older pages whose numbers this review replaces.
"""
import json
from html import escape
from pathlib import Path

import review_figures as rf

FILENAME = "review_2026_12.html"
TITLE = "Review of December 2026: where the programme stands"
SOURCES = {
    "chains": "docs/data/whole_event_chains_20261223.json",
    "toys": "docs/data/lb_alpha_gamma_toys_flb0084_20261223.json",
    "yields": "docs/data/lbgamma_v5_flb0084_yields_20261223.json",
    "alpha": "docs/data/lb_alpha_vs_mass_resolution_20261223.json",
    "phi": "docs/data/bs2phigamma_chain_20261223.json",
    "cp": "docs/data/bs2phigamma_cp_projection_20261223.json",
    "gg": "docs/data/gg_sm_reach_20261224.json",
    "gg_old": "docs/data/gg_sm_reach_20261212.json",
    "v4": "docs/data/calo_v4_review_20261223.json",
    "bdt": "docs/data/bs2phigamma_bdt_groups_20261223.json",
    "bdt2": "docs/data/bs2phigamma_bdt_20261224.json",
    "full": "docs/data/bs2phigamma_bdt_full_zbb_20261224.json",
    "des": "docs/data/bs2phigamma_bdt_designs_20261224.json",
    "dbkg": "docs/data/bs2phigamma_design_background_20261225.json",
    "surv": "docs/data/bs2phigamma_bdt_survivors_20261224.json",
    "timing": "docs/data/bs2phigamma_preselection_timing_20261223.json",
    "tag": "docs/data/light_flavour_tagging_20261223.json",
    "plots": "docs/data/review_plot_data_20261223.json",
    "table": "config/calo_designs_v4.json",
    "ref": "config/radiative_bf_reference.json",
    "pi0": "docs/data/gg_pi0pi0_requirement_20261224.json",
}
NOTES = ["docs/PROJECT_REVIEW_2026-12-23.md", "docs/CALO_V4_REVIEW.md", "docs/WHOLE_EVENT_CHAINS_2026-12-23.md",
         "docs/NEW_PHYSICS_REVIEW_2026-12-23.md", "docs/LB_ALPHA_GAMMA_TOYS_2026-12-23.md",
         "docs/PHIGAMMA_DECAY_TIME_2026-12-23.md", "docs/BS2PHIGAMMA_CHAIN_2026-12-23.md",
         "docs/BS2PHIGAMMA_CP_PROJECTION_2026-12-23.md", "docs/BS2PHIGAMMA_BDT_WORKFLOW_2026-12-23.md", "docs/BS2PHIGAMMA_BDT_2026-12-24.md",
         "docs/BS2PHIGAMMA_BDT_FULL_ZBB_2026-12-24.md", "docs/BS2PHIGAMMA_DESIGN_BACKGROUND_2026-12-25.md",
         "docs/CODE_REVIEW_FIXES_2026-12-24.md"]
# widest to narrowest mass peak; "delphes" is the reference detector itself
DESIGNS = {"cld": "CLD", "delphes": "reference", "idea_delphes": "reference, emulated", "allegro": "ALLEGRO",
           "grainita": "GRAiNITA", "idea_crystal": "crystal", "best": "best case"}
LB = "&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;"
PHI = "B<sub>s</sub>&rarr;&phi;&gamma;"
B0GG = "B<sup>0</sup>&rarr;&gamma;&gamma;"
AG = "&alpha;<sub>&gamma;</sub>"
ADG = "A<sub>&Delta;&Gamma;</sub>"
FLB = "f(&Lambda;<sub>b</sub>)"
ZBB = "Z&rarr;bb&#772;"
C1, C2, INK, INK2, GRID = "#257de0", "#f47230", "#191919", "#666666", "#dddddd"
VETO = "pi0_0p2_eta_1p0"

STYLE = f"""<style>
.viz {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(min(400px, 100%), 1fr)); gap: 1em; margin: .8em 0; }}
.viz figure {{ margin: 0; }} .viz figcaption {{ font-size: .92em; }}
.viz svg {{ width: 100%; height: auto; display: block; }}
.viz [data-tip] {{ outline: none; }} .viz [data-tip]:hover .m, .viz [data-tip]:focus .m {{ filter: brightness(.82); }}
.key {{ display: inline-block; width: .8em; height: .8em; border-radius: 2px; margin: 0 .3em 0 .9em; vertical-align: -.05em; }}
.tiles {{ display: grid; grid-template-columns: repeat(auto-fit, minmax(210px, 1fr)); gap: .8em; margin: .8em 0; }}
.tile {{ border: 1px solid #c9d6e3; border-radius: 6px; padding: .6em .9em; }}
.tile b {{ display: block; font-size: 1.55em; line-height: 1.25; }}
.wide {{ overflow-x: auto; }} table.wraps td:first-child {{ white-space: normal; }}
.viz > div {{ align-self: center; }}
#tip {{ position: fixed; display: none; pointer-events: none; background: #fff; color: {INK}; border: 1px solid #bbb;
        border-radius: 4px; padding: .3em .6em; font-size: .88em; z-index: 9; box-shadow: 0 1px 4px rgba(0,0,0,.2); white-space: pre-line; }}
</style>"""
SCRIPT = """<div id="tip" role="status"></div><script>
(function () {
  var t = document.getElementById("tip");
  function show(e, x, y) { t.textContent = e.getAttribute("data-tip"); t.style.display = "block";
    t.style.left = Math.min(x + 14, innerWidth - t.offsetWidth - 8) + "px"; t.style.top = Math.max(4, y - t.offsetHeight - 10) + "px"; }
  document.querySelectorAll(".viz [data-tip]").forEach(function (e) {
    e.addEventListener("pointermove", function (v) { show(e, v.clientX, v.clientY); });
    e.addEventListener("pointerleave", function () { t.style.display = "none"; });
    e.addEventListener("focus", function () { var r = e.getBoundingClientRect(); show(e, r.left + r.width / 2, r.top); });
    e.addEventListener("blur", function () { t.style.display = "none"; });
  });
})();
</script>"""


# ---------------------------------------------------------------- small helpers
def _load(repo):
    return {k: json.loads((Path(repo) / p).read_text()) for k, p in SOURCES.items()}


def _table(head, rows, text=False):
    h = "".join(f"<th>{x}</th>" for x in head)
    b = "".join("<tr>" + "".join(f"<td>{x}</td>" for x in r) + "</tr>" for r in rows)
    return f'<div class="wide"><table{" class=text" if text else ""}><tr>{h}</tr>{b}</table></div>'


def _ul(items):
    return "<ul>" + "".join(f"<li>{x}</li>" for x in items) + "</ul>"


def _text(x, y, s, anchor="start", size=13, color=INK, extra=""):
    return f'<text x="{x:.1f}" y="{y:.1f}" text-anchor="{anchor}" font-size="{size}" fill="{color}"{extra}>{s}</text>'


def _bars(title, series, fmt, unit="", target=None):
    """Horizontal bars per design. series: [(name, colour, {design: value})]; target: (value, label)."""
    x0, x1, n = 140, 400, len(series)
    row = 15 * n + 13
    ds = [d for d in DESIGNS if d in series[0][2]]
    top = 22 if target else 6
    height = top + row * len(ds) + 4
    hi = max([v for _, _, s in series for v in s.values()] + ([target[0]] if target else []))
    X = lambda v: x0 + (x1 - x0) * v / hi  # noqa: E731
    out = ""
    for i, d in enumerate(ds):
        y = top + row * i
        tip = DESIGNS[d] + "".join(f"\n{fmt.format(s[d])}{unit}" + (f"  {name}" if n > 1 else "") for name, _, s in series)
        marks = ""
        for j, (_, col, s) in enumerate(series):
            yb, w, h = y + 5 + 15 * j, X(s[d]) - x0, 13
            r = min(4, w / 2)
            marks += (f'<path class="m" fill="{col}" d="M{x0} {yb}h{w - r:.1f}q{r:.1f} 0 {r:.1f} {r:.1f}v{h - 2 * r:.1f}q0 {r:.1f} -{r:.1f} {r:.1f}h-{w - r:.1f}z"/>'
                      + _text(X(s[d]) + 5, yb + 11, fmt.format(s[d]), size=12))
        out += (f'<g data-tip="{escape(tip)}" tabindex="0"><rect x="0" y="{y}" width="450" height="{row}" fill="transparent"/>'
                + _text(x0 - 8, y + row / 2 + 4, DESIGNS[d], "end", extra=' font-weight="600"' if d == "delphes" else "") + marks + "</g>")
    if target:
        tx = X(target[0])
        out += (f'<line x1="{tx:.1f}" x2="{tx:.1f}" y1="{top - 4}" y2="{height - 4}" stroke="{INK2}" stroke-width="1.5" stroke-dasharray="6 4"/>'
                + _text(tx, top - 8, target[1], "middle", 12, INK2))
    out += f'<line x1="{x0}" x2="{x0}" y1="{top}" y2="{height - 4}" stroke="{INK2}" stroke-width="1"/>'
    legend = "<br>" + "".join(f'<span class="key" style="background:{c}"></span>{m}' for m, c, _ in series) if n > 1 else ""
    return (f'<figure><figcaption><b>{title}</b>{legend}</figcaption>'
            f'<svg viewBox="0 0 450 {height}" role="img" aria-label="{escape(_plain(title))}">{out}</svg></figure>')


def _plain(s):
    import html
    import re
    return html.unescape(re.sub("<[^>]+>", "", s))


def _alpha_curve(a):
    """sigma(alpha_gamma) against mass resolution: calculated curve and the designs on it."""
    W, H, x0, x1, y0, y1 = 760, 330, 62, 740, 280, 16
    pts = [(p["core_mev"], 1e3 * p["no_eta"]) for p in a["scan"]]
    free = sorted((v["core_mev"], 1e3 * v["eta_free"]) for v in a["designs"].values())
    xm, ylo, yhi = 120, 3.5, 5.5
    pts = [p for p in pts if p[0] <= xm]
    X = lambda v: x0 + (x1 - x0) * v / xm  # noqa: E731
    Y = lambda v: y0 - (y0 - y1) * (v - ylo) / (yhi - ylo)  # noqa: E731
    out = ""
    for v in (3.5, 4.0, 4.5, 5.0, 5.5):
        out += f'<line x1="{x0}" x2="{x1}" y1="{Y(v):.1f}" y2="{Y(v):.1f}" stroke="{GRID}"/>' + _text(x0 - 8, Y(v) + 4, f"{v / 1e3:.4f}", "end", 12, INK2)
    for v in range(0, xm + 1, 20):
        out += _text(X(v), y0 + 18, v, "middle", 12, INK2)
    out += _text((x0 + x1) / 2, y0 + 40, "Mass resolution (MeV)", "middle", 13, INK2)
    nb = 1e3 * a["no_background"]
    out += (f'<line x1="{x0}" x2="{x1}" y1="{Y(nb):.1f}" y2="{Y(nb):.1f}" stroke="{INK2}" stroke-width="1.5" stroke-dasharray="6 4"/>'
            + _text(x1, Y(nb) - 7, f"no background at all: {nb / 1e3:.4f}", "end", 12, INK2))
    for line, col in ((pts, C2), (free, C1)):
        out += f'<polyline fill="none" stroke="{col}" stroke-width="2" stroke-linejoin="round" points="' + " ".join(f"{X(x):.1f},{Y(y):.1f}" for x, y in line) + '"/>'
    for d, name in DESIGNS.items():
        v = a["designs"][d]
        x, y = X(v["core_mev"]), Y(1e3 * v["eta_free"])
        tip = f"{name}, {v['core_mev']:.0f} MeV\n{v['eta_free']:.4f}  \u039b\u03b7 free in the fit\n{v['no_eta']:.4f}  no \u039b\u03b7 background"
        y2 = Y(1e3 * v["no_eta"])
        out += f'<circle cx="{x:.1f}" cy="{y2:.1f}" r="4" fill="{C2}" stroke="#fff" stroke-width="2"/>'
        # the emulated reference lies next to the reference: label it on the other side
        lab = _text(x + 4, y2 + 24, name, "start", 13) if d == "idea_delphes" else _text(x - 9, y - 9, name, "end", 13, extra=' font-weight="600"' if d == "delphes" else "")
        out += (f'<g data-tip="{escape(tip)}" tabindex="0"><circle cx="{x:.1f}" cy="{y:.1f}" r="13" fill="transparent"/>'
                f'<circle class="m" cx="{x:.1f}" cy="{y:.1f}" r="5" fill="{C1}" stroke="#fff" stroke-width="2"/>{lab}</g>')
    return (f'<figure><figcaption><b>&sigma;({AG}) against mass resolution</b>. The vertical axis does not start at zero.<br>'
            f'<span class="key" style="background:{C1}"></span>&Lambda;&eta; background free in the fit<span class="key" style="background:{C2}"></span>no &Lambda;&eta; background</figcaption>'
            f'<svg viewBox="0 0 {W} {H}" role="img" aria-label="Error on alpha gamma against mass resolution">{out}</svg></figure>')


def _summary(D):
    """The numbers used in more than one place."""
    a, cp = D["alpha"]["designs"], D["cp"]["designs"]
    toys = D["toys"]["results"]
    return {
        "a": {d: a[d]["eta_free"] for d in DESIGNS}, "a0": {d: a[d]["no_eta"] for d in DESIGNS},
        "wl": {d: a[d]["half68_mev"] for d in DESIGNS},
        "toy": {f: {c: toys[f][c]["alphaG"] for c in ("ref", "eta_free")} for f in ("flb0100", "flb0084")},
        "ignored": toys["flb0084"]["eta_ignored"]["alphaG"],
        "s": {d: cp[d]["direction"]["SM"]["0.236"]["S"] for d in DESIGNS},
        "sv": {d: cp[d]["vertex"]["SM"]["0.236"]["S"] for d in DESIGNS},
        "z": {d: D["pi0"]["designs"]["nominal" if d == "delphes" else d]["Z_frozen"] for d in DESIGNS},
        "signal": D["yields"]["samples"]["signal_physics"]["expected"],
    }


def _wp(gg, d, cut):
    """B0 significance with the veto scenario at the working point used in the corrected result."""
    c = gg["designs"][d]["cuts"]
    k = next(k for k in c if float(k) == float(cut))
    return c[k][VETO]["Z_B0"]


def _old_z(D, d):
    d = "nominal" if d == "delphes" else d
    return _wp(D["gg_old"], d, D["pi0"]["designs"][d]["cut"])


# ---------------------------------------------------------------- sections
def _short(D, S):
    r, amp = "delphes", D["phi"]["review"]["designs"]["delphes"]["time"]["direction"]["amplitude"][0]
    tiles = [(f"{LB}: error on {AG}", f"{S['a'][r]:.4f}", f"{S['a']['best']:.4f} to {S['a']['cld']:.4f} depending on the calorimeter"),
             (f"{PHI}: error on S", f"{S['s'][r]:.4f}", f"{S['s']['best']:.4f} to {S['s']['cld']:.4f}. No background yet: a best case"),
             (f"{B0GG}: significance at the SM rate", f"{S['z'][r]:.1f}&sigma;", f"{S['z']['cld']:.1f}&sigma; (CLD) to {S['z']['best']:.0f}&sigma; (best case)")]
    t = "".join(f'<div class="tile">{a}<b>{b}</b><span class="upd">{c}</span></div>' for a, b, c in tiles)
    return (f"<p>Reference detector, 6&times;10<sup>12</sup> Z decays, statistical errors only.</p><div class='tiles'>{t}</div>"
            + _ul([f"<b>{PHI} is now a working analysis.</b> Candidates are selected with 83&ndash;84% efficiency in every design. "
                   f"Using the B flight direction for the decay time keeps {100 * amp:.0f}% of the oscillation signal, and halves the error on S compared with the vertex alone.",
                   f"<b>The calorimeter matters, by different amounts.</b> From CLD to the best case, the error falls by {100 * (1 - S['a']['best'] / S['a']['cld']):.0f}% for {AG} "
                   f"and {100 * (1 - S['s']['best'] / S['s']['cld']):.0f}% for S, while the {B0GG} significance rises by a factor {S['z']['best'] / S['z']['cld']:.0f}.",
                   f"<b>Two published inputs were corrected.</b> The &Lambda;<sub>b</sub> fraction is now 0.084 instead of 0.10, and the {ZBB} background of &gamma;&gamma; is no longer counted too high.",
                   f"<b>The {PHI} errors are too optimistic today.</b> They contain no background. With the Z&rarr;bb&#772; background and a BDT they become about 1.2 to 1.5 times larger for the reference, depending on kaon identification "
                   "(<a href='#rejection'>details</a>).",
                   "<b>Only some results can choose a calorimeter.</b> The &gamma;&gamma; reach and the separation of B<sub>s</sub> from B<sup>0</sup> depend on it strongly; "
                   f"{AG} and S much less, once their other errors are counted (<a href='#decide'>how to decide</a>)."]))


def _decisions():
    rows = [("Calorimeter table", "v3", "<b>v4</b>: 99% photon efficiency and photon directions as in Delphes. v3 stays the source of the published numbers"),
            ("Calorimeter emulation", "candidate photon only", "<b>the whole event</b>, in all decay chains"),
            (f"{FLB}", "0.10", "<b>0.084</b>, the measured fraction of all b baryons at the Z (HFLAV), so an upper value for &Lambda;<sub>b</sub>"),
            ("Flavour tagging", "original Delphes event", "<b>the emulated event</b> when a design is emulated"),
            (f"{PHI} decay time", "vertex only", "<b>B flight direction</b>; vertex-only is kept for comparison"),
            ("&gamma;&gamma; target", "&ndash;", "<b>Standard Model rates</b>: 1.35&times;10<sup>&minus;8</sup> (B<sup>0</sup>) and 2.96&times;10<sup>&minus;7</sup> (B<sub>s</sub>)")]
    return _table(["", "Before", "Now"], rows, True)


def _how():
    return ("<p>We look for rare decays of b hadrons that emit a photon. The photon's spin direction, or the rate, shows whether unknown heavy particles take part. "
            "FCC-ee does not exist yet, so every number here answers one question: <b>if it ran for 6&times;10<sup>12</sup> Z decays, how small would our error be?</b></p>"
            f'<div class="viz">{rf.chain()}{rf.event()}<div>'
            + "<p><b>Why these events can be found.</b></p>"
            + _ul(["<b>The B carries a lot of energy</b>, typically 35 GeV of the 45 GeV on its side. Random combinations carry much less.",
                   "<b>The B flies a few millimetres</b> before it decays, so its tracks do not come from the collision point.",
                   "<b>Little else is on its side.</b> Background events have many more particles there.",
                   "<b>The mass must be right.</b> This is where the calorimeter matters: the narrower the peak, the less background lies under it."]) + "</div></div>")


def _setups(D, S):
    sm = D["v4"]["samples"]["kst"]["designs"]
    get = lambda d, k: (sm["delphes_input"] if d == "delphes" else sm[f"v4/{d}"])[k]  # noqa: E731
    en = {d: get(d, "energy_half68_pct") for d in DESIGNS}
    an = {d: get(d, "angle_median_mrad") for d in DESIGNS}
    t = {x["name"]: x for x in D["table"]["designs"]}
    kind = {"cld": "silicon and tungsten layers", "delphes": "crystal-like energy, coarse cells", "idea_delphes": "the same, rebuilt by our emulation", "allegro": "liquid-argon layers", "grainita": "crystal grains in liquid",
            "idea_crystal": "fine crystals", "best": "idealised target"}
    rows = []
    for d, n in DESIGNS.items():
        x = t["idea_delphes" if d == "delphes" else d]
        sep = f"{1e3 * x['merge_size']:.0f} mrad cells" if x["merge_mode"] == "tower" else f"{x['merge_size']:.0f} mm"
        rows.append([f"<b>{n}</b>" if d == "delphes" else n, kind[d], f"{100 * x['stochastic']:.3g}%/&radic;E, {100 * x['constant']:.1f}% floor", f"{en[d]:.1f}%", f"{an[d]:.2g} mrad", sep])
    mass = D["plots"]["mass"]
    return ("<p>One simulated detector, IDEA, is the reference. For each other design we keep the same events, tracks and vertices, and <b>replace only the photons</b> by what that calorimeter would measure. "
            "Differences between designs therefore come from the calorimeter alone.</p>"
            f'<div class="viz">{rf.calorimeter()}<div><p><b>Three properties are varied.</b></p>'
            + _ul(["<b>Energy precision.</b> Crystals measure almost the whole shower; layered detectors sample only part of it.",
                   "<b>Direction precision,</b> set by the cell size.",
                   "<b>Separation of close photons.</b> A &pi;<sup>0</sup> gives two photons close together. If they merge, it looks like one signal photon."]) + "</div></div>"
            + _table(["Design", "Type", "Energy precision assumed", "Energy error found", "Direction error found", "Photons separated above"], rows, True)
            + "<p class='upd'>\u201cFound\u201d: half of the central 68% (energy) and median angle (direction) of the photons in 1,000 simulated B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma; events. The CLD and ALLEGRO direction precision is our assumption; no published value was found.</p>"
            f'<div class="viz">' + _bars("Photon energy error (%)", [("", C1, en)], "{:.1f}", "%") + _bars("Photon direction error (mrad)", [("", C1, an)], "{:.1f}", " mrad") + "</div>"
            + "<p><b>What this does to the mass peak.</b> The reference is limited by direction, CLD by energy. The crystal design is good at both, so its peak is more than three times narrower.</p>"
            '<div class="viz">' + rf.hists("B<sub>s</sub> mass in B<sub>s</sub>&rarr;&phi;&gamma;, simulated", [("CLD", C2, mass["cld"]), ("reference", C1, mass["delphes"]), ("crystal", rf.C3, mass["idea_crystal"])],
                                           "candidate mass (GeV)", (5.0, 5.2, 5.4, 5.6), "True decays only, about 830 per design. All three curves hold the same number of decays.", unit=" GeV")
            + "<div><p><b>Why a narrow peak matters.</b></p>"
            + _ul(["<b>Less background.</b> Background is spread over the whole mass range, so the amount under the peak is proportional to its width.",
                   "<b>Neighbouring peaks separate.</b> B<sup>0</sup> and B<sub>s</sub> are only 87 MeV apart. The reference peak is about as wide as that; the crystal one is much narrower.",
                   "<b>Better decay time,</b> because the time is calculated from the B momentum, which includes the photon."]) + "</div></div>")


def _rejection_full(D):
    """Frozen BDTs on the full Z->bb sample, and on the same signal decays in every design."""
    f, d = D["full"], D["des"]["designs"]
    names = [("without decay length, plus event shape", "without + shape"), ("with decay length", "with")]
    cuts = [("BDT only", "BDT only"), ("&phi; mass &plusmn;10 MeV", "phi +-10 MeV"), ("perfect kaon identification", "kaon ID"), ("both", "phi +-10 MeV and kaon ID")]
    rows = [[n, c, f"{100 * q['signal_kept']:.0f}%", f"{q['zbb_events_in_peak']:,}", f"{q['kstar_gamma_in_peak']}", f"{q['error_growth']:.2f}&times;"]
            for n, k in names for c, t in cuts for q in [f["results"][k + " @ 0.9"][t]]]
    des = [[DESIGNS[k], f"{d[k]['selected']}", f"{d[k]['width_mev']:.0f} MeV", f"{100 * d[k]['noDLshape']['kept_fraction']:.0f}%", f"{100 * d[k]['DL']['kept_fraction']:.0f}%"] for k in DESIGNS]
    db, s0 = D["dbkg"]["designs"], {k: v["direction"]["SM"]["0.236"]["S"] for k, v in D["cp"]["designs"].items()}
    est = [[DESIGNS[k], f"&plusmn;{db[k]['half_window_mev']:.0f} MeV", f"{db[k]['noDLshape @ 0.9']['events']}", f"{db[k]['noDLshape @ 0.9']['in_window']}", f"{s0[k]:.4f}"]
           + [f"{s0[k] * db[k]['estimate'][t]['error_growth']:.4f}" for t in ("BDT only", "phi +-10 MeV", "kaon ID")] for k in DESIGNS]
    return (f"<h3>Full sample: what remains under the peak, and what removes it</h3><p>The frozen BDTs, trained on 10 million events, were applied to all {f['zbb_processed'] / 1e6:.0f} million {ZBB} events. Cut at 90% signal.</p>"
            + _table(["BDT", "Extra cut", "Signal kept", "Events in the peak", "of which K<sup>*0</sup>&gamma;", "Error on S grows by"], rows)
            + _ul(["<b>Kaon identification is the strongest tool.</b> Here it is perfect, so this is the largest possible gain. Without it, a &plusmn;10 MeV &phi; window recovers about half.",
                   "<b>With kaon identification, almost half of the rest is a real &phi; with a photon from a &pi;<sup>0</sup> or &eta;.</b> A veto on these is the next step."])
            + "<h3>Does this BDT depend on the calorimeter?</h3><p>It is trained on the reference detector, and its inputs include the photon and the energy around it. The same 1,000 decays in each design, with the same BDT and cut:</p>"
            + _table(["Design", "Selected decays", "Mass width", "Kept, no decay length plus shape", "Kept, with decay length"], des)
            + "<p>The signal kept is the same in every design. The background was then measured on the same 10 million {ZBB} events in every design:</p>".replace("{ZBB}", ZBB)
            + _table(["Design", "Mass window", "Left after the BDT, of 10 million", "in the window", "&sigma;(S), no background", "with background", "and &phi; &plusmn;10 MeV", "or perfect kaon ID"], est)
            + "<p>The last three columns carry the full sample over to each design. <b>A finer calorimeter has less background because its mass window is narrower, not because the BDT works better.</b> It also measures the decay time better, which is already in the column without background. "
              "B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma; stays under the B<sub>s</sub> peak in every design: with the pion taken for a kaon its mass is about 5.35 GeV. Every design is below the goal of 0.01.</p>")


def _rejection_real(D):
    """BDT trained on phi gamma candidates of 10M Z->bb events (2026-12-24)."""
    b, res = D["bdt2"], D["bdt2"]["results"]
    at = lambda k, e: next(q for q in res[k] if q["signal_eff"] == e)  # noqa: E731
    sets = [("without decay length", C2, "without"), ("without, plus event shape", rf.C3, "without + shape"), ("with decay length", C1, "with")]
    eff = rf.curves("Background kept against signal kept", [(n, c, [(100 * q["signal_eff"], 1e6 * q["per_zbb_event"]) for q in res[k]]) for n, c, k in sets], "signal kept (%)", (70, 80, 90, 100), (68, 100),
                    (1, 10, 100, 1000), (1, 2000), "Events kept per million Z&rarr;bb&#772;, 10 million events. Signal kept is relative to the new preselection.", log=True, target=(1000, "your target: 1 in 1,000"),
                    yf=lambda x: f"{x:,.0f}", tip="{y:,.1f} per million at {x}% signal")
    tb = ["0\u20130.5", "0.5\u20131", "1\u20132", "2\u20134", "above 4"]
    tim = rf.curves("Signal kept against decay time", [(n, c, [(i, 100 * y) for i, y in enumerate(at(k, .85)["eff_vs_time"])]) for n, c, k in sets[1:]], "true decay time (ps)", range(5), (-.4, 4.4),
                    (75, 80, 85, 90, 95), (74, 96), "Both cuts keep 85% of the signal overall, 81,252 simulated decays. The vertical axis starts at 74%.", yf=lambda x: f"{x}%", xf=lambda i: tb[int(i)], tip="{y:.1f}% kept, {x} ps")
    rows = [[n, f"{100 * e:.0f}%", f"{at(k, e)['zbb_events']}", f"{1e6 * at(k, e)['per_zbb_event']:.1f}", f"{at(k, e)['zbb_events_in_peak']}", f"{at(k, e)['error_growth']:.1f}&times;"]
            for n, _, k in sets for e in (.95, .9, .85)]
    sv = D["surv"]["sets"]["without + shape @ 0.9"]
    return ("<h3>Training, 24 December: the first 10 million events</h3>"
            f"<p>The new selection ran on 10 million {ZBB} events and 100,000 {PHI} decays. It keeps {100 * D['bdt2']['counts']['signal'] / 1e5:.0f}% of the signal and 0.67% of {ZBB}. BDTs trained on these events pass the target by a wide margin.</p>"
            f'<div class="viz">{eff}{tim}</div>'
            + _table(["BDT", "Signal kept", "Events left, of 10 million", "Left per million", "In the peak", "Error on S grows by"], rows)
            + _ul(["<b>Leaving out the decay length costs about 10% on the error of S</b> (1.43 against 1.30 at 90% signal here, 1.51 against 1.33 on the full sample). In return, the decay-time shape is not changed. Both BDTs see the same events: at 90% signal, the one without decay length leaves the same 12 events in the peak and 7 more.",
                   f"<b>Much of what is left is real physics.</b> Of {sv['peak_candidates']} candidates left in the peak (without decay length, plus event shape, 90% signal), {sv['peak_origin']['K*0->K pi + photon from b hadron']} are a true K<sup>*0</sup> with a photon from a b hadron. Only {sv['peak_within_10MeV_of_phi']} lie within 10 MeV of the &phi; mass. A &phi; mass window and kaon identification are the next tools.",
                   f"<b>Check:</b> at 95% signal the BDT without decay length, plus event shape, keeps {at('without + shape', .95)['central_true_kept']} of the {at('without + shape', .95)['central_true']} real {PHI} decays found in the central sample, so it did not learn a difference between productions.",
                   "The full sample above has 44 times more events and replaces the last two columns of this table."])
            + "<h3>First study, 23 December, with a stand-in background (superseded)</h3>")


def _rejection(D, S):
    b, tm, v = D["bdt"], D["timing"], D["plots"]["variables"]
    res = b["results"]
    at = lambda name, eff: next(q for q in res[name] if q["phi_eff"] == eff)  # noqa: E731
    lab = {"mva_b_p": ("Candidate momentum (GeV)", (0, 10, 20, 30, 40, 50)), "mva_delta_e": ("Energy balance: candidate + other side \u2212 91.2 (GeV)", (-60, -40, -20, 0)),
           "mva_n_same_hemi": ("Other particles on the candidate's side", (0, 10, 20, 30, 40, 50)), "mva_pointing_cos": ("Cosine, momentum against flight direction", (-1, -0.5, 0, 0.5, 1))}
    figs = "".join(rf.hists(t, [("signal", C1, v[k]["signal"]), (f"background (stand-in)", C2, v[k]["background"])], "", x, h=215) for k, (t, x) in lab.items())
    sets = [("all variables", C1, "all"), ("no decay-length information", C2, "no lifetime"), ("momenta only", rf.C3, "kinematics")]
    eff = rf.curves("Background kept against signal kept", [(n, c, [(100 * q["phi_eff"], 1e6 * q["per_zbb_event"]) for q in res[k]]) for n, c, k in sets], "signal kept (%)", (70, 80, 90, 100), (68, 100),
                    (10, 100, 1000, 10000), (6, 12000), "Events kept per million Z&rarr;bb&#772;. Signal kept is relative to the storage selection.", log=True, target=(1000, "your target: 1 in 1,000"),
                    yf=lambda x: f"{x:,.0f}", tip="{y:,.0f} per million at {x}% signal")
    tb = ["0\u20130.5", "0.5\u20131", "1\u20132", "2\u20134", "above 4"]
    tim = rf.curves("Signal kept against decay time", [(n, c, [(i, 100 * y) for i, y in enumerate(at(k, .95)["eff_vs_time"])]) for n, c, k in sets[:2]], "true decay time (ps)", range(5), (-.4, 4.4),
                    (80, 85, 90, 95, 100), (80, 101), "Both cuts keep 95% of the signal overall. The vertical axis starts at 80%.", yf=lambda x: f"{x}%", xf=lambda i: tb[int(i)], tip="{y:.0f}% kept, {x} ps")
    full = tm["full_sample"]
    kept6, kept7 = tm["v6"]["events_kept"], tm["v7"]["events_kept"]
    A, N = at("all", .95), at("no lifetime", .95)
    A9 = at("all", .9)
    fun = rf.funnel("Z&rarr;bb&#772; events left, out of one million (logarithmic bars)", [
        ("generated", 1e6, "1,000,000"), ("storage selection used so far", 1e3 * kept6, f"{kept6} of 1,000 simulated events"),
        ("candidate energy above 15 GeV", 1e3 * kept7, f"{kept7} of 1,000 simulated events: +-40%"),
        ("BDT without decay length, 95% signal", 1e6 * N["per_zbb_event"], f"{N['zbb_events_pass']:,} of 3 million stand-in events"),
        ("BDT with all variables, 95% signal", 1e6 * A["per_zbb_event"], f"{A['zbb_events_pass']} of 3 million stand-in events")],
        "The first three rows are measured on &phi;&gamma; candidates (1,000 events). The BDT rows use the stand-in sample and are alternatives, not successive cuts.")
    rate = [[n, f"{100 * q['phi_eff']:.0f}%", f"{1e6 * q['per_zbb_event']:,.0f}", f"{q['expected_signal'] / 1e6:.1f} million", f"{q['expected_background_in_peak'] / 1e6:.0f} million", f"{q['error_factor']:.1f}&times;"]
            for n, q in (("no decay length", N), ("no decay length", at("no lifetime", .85)), ("all variables", A), ("all variables", A9), ("all variables", at("all", .8)))]
    v6h, v7h = full["v6_cpu_hours"], full["v7_cpu_hours"]
    return (_rejection_full(D) + _rejection_real(D) + f"<p><b>Question.</b> Can simple cuts and a BDT reduce {ZBB} by a factor 1,000 and keep most of the signal, so that the whole sample can be processed without filling the disk?</p>"
            f"<p><b>Answer: yes.</b> With 95% of the selected signal kept, about {1e6 * N['per_zbb_event']:.0f} in a million events remain without using the decay length, and about {1e6 * A['per_zbb_event']:.0f} with it. "
            "But 1 in 1,000 is only a <b>storage</b> target. The measurement itself needs far more.</p>"
            f'<div class="viz">{fun}</div>'
            "<h3>What separates signal from background (stand-in)</h3>"
            f'<div class="viz">{figs}</div>'
            "<p>The candidate's momentum is the strongest simple variable. The number of other particles on its side and the energy balance come next. "
            "The agreement between momentum and flight direction is very strong too, but it needs a decay length.</p>"
            "<h3>With or without decay length (stand-in)</h3>"
            f'<div class="viz">{eff}{tim}</div>'
            "<p>In background, the pair and the photon rarely come from one decay, so decay-length variables reject it well. But they also remove real B<sub>s</sub> that decay early, which changes the very decay-time shape we want to fit. "
            "The update above confirms this on the right background.</p>"
            "<h3>Why 1 in 1,000 is not enough for the measurement (stand-in)</h3>"
            + _table(["BDT", "Signal kept", "Left per million", "Signal, 6&times;10<sup>12</sup> Z", "Background in the peak", "Error on S grows by"], rate)
            + "<p class='upd'>Reference mass resolution, peak &plusmn;2.5 widths, no use of the mass shape. The growth factor assumes the background does not oscillate, and includes the lost signal. "
              f"At 80% signal only {at('all', .8)['peak_events_pass']} simulated events remain, so this row is uncertain by about 30%.</p>"
            f"<p>With &sigma;(S) = {S['s']['delphes']:.4f} without background, a factor 2 to 4 gives about {2 * S['s']['delphes']:.3f} to {4 * S['s']['delphes']:.3f}, close to the goal of 0.01. A narrower mass peak then helps directly, so <b>the calorimeter matters more for S than the background-free numbers suggest</b>.</p>"
            "<h3>Cost</h3>"
            + _table(["Selection", "Time per event", f"All {full['events'] / 1e6:.0f} million events", "Disk", "Signal kept"],
                     [["used so far", f"{sum(tm['v6']['ms_per_event']) / 3:.0f} ms", f"{v6h:,.0f} CPU hours", f"{full['v6_disk_gb']} GB", "100% (reference)"],
                      ["<b>new, energy above 15 GeV</b>", f"{min(tm['v7']['ms_per_event']):.0f}&ndash;5 ms", f"<b>{v7h[0]:.0f}&ndash;{v7h[1]:.0f} CPU hours</b>", "<b>7 GB</b>", f"{100 * tm['signal']['v7_matched'] / tm['signal']['v6_matched']:.0f}%"]])
            + "<p>The new selection first checks whether a pair and a photon near the cuts exist, and only then runs the slow steps. On the same 1,000 signal and 1,000 background events it gives exactly the candidates of the old one above 15 GeV. "
              "<b>So the disk problem is solved by the energy cut alone, before any BDT.</b> The disk size is scaled from the 157 MB of the first 10 million events.</p>"
            "<h3>Limits</h3>"
            + _ul([f"<b>The BDT background is a stand-in:</b> {ZBB} candidates of the B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma; selection, which has the same topology but another mass window and a flight cut. The &phi;&gamma; sample has only 104 candidates. All {len(D['bdt']['sets'])} BDTs were trained on K<sup>*0</sup>&gamma; signal and tested on &phi;&gamma; signal.",
                   "<b>Lighter quarks:</b> your assumption holds in the same stand-in. Requiring the other side to look like a b quark (score above 0.9) keeps "
                   f"{100 * D['tag']['signal']['kept']['0.9']:.0f}% of the signal, {100 * D['tag']['zbb']['kept']['0.9']:.0f}% of Z&rarr;bb&#772; and {100 * D['tag']['zcc']['kept']['0.9']:.1f}% of charm candidates; light quarks are similar. "
                   "This was tested after a loose BDT cut.",
                   "Angles to the thrust axis, energy in cones around the B, energy on each side, other displaced tracks and the &phi; decay angle are now stored too. They are not in these BDTs; see the update above."]))


def _trust(D, S):
    a = S["a"]
    tot = {d: (x * x + .004 ** 2) ** .5 for d, x in a.items()}
    f = _bars(f"Error on {AG}", [("statistical only", C1, a), ("with the &Lambda; decay parameter", C2, tot)], "{:.4f}")
    rows = [(f"{AG}", "Statistical error, background from 19 simulated events, same model generates and fits", f"The &Lambda; decay parameter adds 0.004. The gain from CLD to the best case shrinks from {100 * (1 - a['best'] / a['cld']):.0f}% to {100 * (1 - tot['best'] / tot['cld']):.0f}%", "a statistical error, not a total error. The background yield alone is uncertain by about 25%"),
            ("S and C in &phi;&gamma;", "No background, full selection efficiency", "Z&rarr;bb&#772; background and the BDT make the error 1.2 to 1.5 times larger (reference). Theory is uncertain by about 0.03 on S, ten times more than our error", "a lower limit on the error, not an estimate"),
            (f"{ADG}", "No background", "Set by the B<sub>s</sub> lifetime inputs, not by our detector", "says that a lifetime measurement is needed"),
            (f"{B0GG}", "Background shape and BDT of the reference detector for every design; assumed Standard Model rate", "The predicted rate is uncertain by +92% &minus;55%, and the significance scales with it", "the gap between coarse and fine designs is large enough to believe; values like 40&sigma; are not"),
            ("Mass widths", "1,000 events per design, assumed resolutions", "5% statistical; no dead areas, no overlap with other showers", "good for comparing designs; full simulation needed for absolute values")]
    return ("<p>All numbers are expectations from a fast simulation. The question is which conclusions survive the simplifications.</p>"
            + _table(["Result", "What was assumed", "What this hides", "How to read it"], rows).replace("<table>", '<table class="text wraps">')
            + f'<div class="viz">{f}<div><p><b>Example: why statistical errors mislead.</b> Going from CLD to the best case looks like a clear gain in {AG}. But the &Lambda; decay parameter, measured elsewhere, adds an error of about 0.004 that no calorimeter reduces. '
              "With it, the designs differ by little.</p><p>The same holds for S in &phi;&gamma;: below about 0.01, the theory prediction is the limit, not the detector.</p></div></div>"
            "<p><b>Three weaknesses to fix first:</b></p><ol><li>Too few simulated background events survive. Results then hang on a handful of events.</li>"
            "<li>Backgrounds are not recalculated per design, so a better calorimeter gets no credit for rejecting more background, and no penalty where it rejects less.</li>"
            "<li>Selections are tuned once, for the reference. Each design should get its own best cut.</li></ol>")


def _decide():
    rows = [(B0GG + " and B<sub>s</sub>&rarr;&gamma;&gamma;", "observe B<sup>0</sup> even at the low end of the prediction (6&times;10<sup>&minus;9</sup>)", "<b>yes</b>: the reference and CLD miss it, the four others reach it", "<b>main argument</b>"),
            ("B<sub>s</sub> against B<sup>0</sup> in K<sup>*0</sup>&gamma;", "separate two peaks 87 MeV apart", "<b>yes</b>: needs a width well below 87 MeV", "<b>main argument</b>, once the per-design fit exists"),
            (f"S, C in {PHI}", "0.01, total error", "no: every design reaches it, also with the Z&rarr;bb&#772; background (0.0026 to 0.0043)", "cross-check only"),
            (AG, "0.004 statistical", "weakly, once the &Lambda; decay parameter is counted", "cross-check only"),
            ("&mu;&mu;&gamma;", "first observation in each q&sup2; range", "through the lowest photon energy that can be used, not studied with background yet", "open")]
    return ("<p>So far, decisions were proposed by ranking designs with whatever number was available. That can favour a design for a gain nobody needs. A better order:</p>"
            "<ol><li><b>Fix the goal first:</b> the error that would teach us something, from theory and from what LHCb and Belle II will reach.</li>"
            "<li><b>Use the total error:</b> background, external inputs and theory included.</li>"
            "<li><b>Ask whether a design passes or fails the goal,</b> not only which is best.</li>"
            "<li><b>Vary the assumptions.</b> A conclusion counts only if it survives, for example, twice the background or the pessimistic direction precision.</li>"
            "<li><b>Then compare</b> with what the calorimeter costs elsewhere: other physics, price, feasibility. This study cannot answer that.</li></ol>"
            "<h3>Applied to today's results</h3>"
            + _table(["Measurement", "Goal", "Does the calorimeter decide?", "Use in the decision"], rows).replace("<table>", '<table class="text wraps">')
            + "<p><b>What can be said now:</b> a good direction <i>and</i> energy precision matters for this programme, and the evidence comes from &gamma;&gamma; and from separating B<sub>s</sub> and B<sup>0</sup>. "
              "It is too early to choose between ALLEGRO, GRAiNITA and crystals: all pass the &gamma;&gamma; goal, and their backgrounds have not been recalculated.</p>"
            "<p>Choices inside the analysis, such as a cut or a mass window, are different. They can be undone cheaply, so a small test is enough, provided the looser version stays on disk.</p>")


def _designs(D, S):
    ch = D["chains"]["cases"]
    w = lambda c, d: (ch[c][d].get("v4") or ch[c][d])["half68_mev"]  # noqa: E731
    pm = {d: D["phi"]["review"]["designs"][d]["signal"]["mass_half68_mev"][0] for d in DESIGNS}
    figs = "".join([
        _bars(f"{LB}: mass resolution (MeV)", [("", C1, S["wl"])], "{:.0f}", " MeV"),
        _bars(f"{LB}: error on {AG}", [("", C1, S["a"])], "{:.4f}"),
        _bars(f"{PHI}: error on S, no background", [("", C1, S["s"])], "{:.4f}"),
        _bars(f"{B0GG}: significance (higher is better)", [("", C1, S["z"])], "{:.1f}", "\u03c3", (5, "5\u03c3")),
    ])
    rows = [[f"<b>{n}</b>" if d == "delphes" else n] + [f"{w(c, d):.0f}" for c in ("lb_signal", "kst_signal")] + [f"{pm[d]:.0f}"]
            + [f"{w(c, d):.0f}" for c in ("mumu_signal", "gg_signal")] + [f"{S['a'][d]:.4f}", f"{S['s'][d]:.4f}", f"{S['z'][d]:.1f}"] for d, n in DESIGNS.items()]
    return (f"<p>Designs are ordered from the widest to the narrowest mass peak. <b>Reference</b> is the IDEA detector card used for the central samples; the others replace only its electromagnetic calorimeter. <b>Reference, emulated</b> is the same detector passed through our emulation, as a check. <b>Best case</b> is an idealised calorimeter.</p>"
            f'<div class="viz">{figs}</div>'
            "<h3>All numbers</h3>"
            + _table(["Design", "&Lambda;&gamma;", "K<sup>*0</sup>&gamma;", "&phi;&gamma;", "&mu;&mu;&gamma;", "&gamma;&gamma;", f"&sigma;({AG})", "&sigma;(S), &phi;&gamma;", f"{B0GG} significance"], rows)
            + "<p class='upd'>The first five columns are B mass resolutions in MeV: half of the central 68%, truth-matched candidates from 1,000 generated events, so about 5% precise. &mu;&mu;&gamma; and &gamma;&gamma; widths are for B<sub>s</sub>.</p>"
            + _ul(["Tracker, vertex detector and particle identification are those of the reference in every design.",
                   f"For {AG} only the mass shapes change per design; selection and background are those of the reference.",
                   "The &gamma;&gamma; significances use design table v3 and the background mass shape and BDT score of the reference detector.",
                   "CLD, ALLEGRO and GRAiNITA here are emulated calorimeter responses, not full simulations of those detectors."]))


def _lb(D, S):
    t = S["toy"]
    rows = [[n, f"{t[k]['ref']['mean_error']:.4f}", f"{t[k]['eta_free']['mean_error']:.4f}"] for k, n in (("flb0100", "0.10 (published)"), ("flb0084", "<b>0.084</b>"))]
    ig = S["ignored"]
    return (f"<p><b>&sigma;({AG}) = {t['flb0084']['eta_free']['mean_error']:.4f}</b> with {FLB} = 0.084, from 128 simulated experiments per case at {AG} = 0.82.</p>"
            + _table([FLB, f"&sigma;({AG}), no &Lambda;&eta; background", "&Lambda;&eta; free in the fit"], rows)
            + _ul([f"Expected signal in 5.4&ndash;5.9 GeV: {S['signal']:,.0f} decays.",
                   f"The &Lambda;<sub>b</sub>&rarr;&Lambda;&eta; background must be in the fit. Leaving it out shifts {AG} by &minus;{abs(ig['bias']):.3f}, ten times the statistical error.",
                   "A narrower mass peak helps twice: less background lies under it, and it separates better from &Lambda;&eta;. The gain is limited because the fit already uses the full mass shape."])
            + f'<div class="viz" style="grid-template-columns: 1fr">{_alpha_curve(D["alpha"])}</div>'
            + "<p><b>Limits.</b> Statistical error only; the &Lambda; decay parameter adds about 0.004. The same model generates and fits the simulated experiments. "
              "Few simulated background events survive. The curve is a direct calculation that matches 11 sets of simulated experiments to 0.00002.</p>")


def _phi(D, S):
    rv, cf, cp = D["phi"]["review"]["designs"], D["phi"]["cutflow"], D["cp"]["designs"]
    tm = {k: {d: rv[d]["time"][k]["sigma_fs"][0] for d in DESIGNS} for k in ("direction", "vertex")}
    figs = _bars("Decay-time resolution (fs)", [("flight direction", C1, tm["direction"]), ("vertex only", C2, tm["vertex"])], "{:.0f}", " fs")
    figs += _bars("Error on S, 23.6% tagging power", [("flight direction", C1, S["s"]), ("vertex only", C2, S["sv"])], "{:.4f}")
    td = D["plots"]["time"]
    tplot = rf.hists("Measured minus true decay time, reference", [("flight direction", C1, td["direction"]), ("vertex only", C2, td["vertex"])], "difference (fs)", (-300, -150, 0, 150, 300),
                     "One B<sub>s</sub> oscillation takes about 350 fs, so an error of 85 fs washes out most of it. The outermost bins include everything beyond.", unit=" fs")
    c = cf["designs"]["delphes"]
    names = ["Generated decays", "Primary vertex found", "Both kaon tracks", "Photon above 2 GeV", "Vertex fit", "Vertex quality", "&phi; mass window", "B mass 4.5&ndash;6.5 GeV", "Same hemisphere"]
    assert len(names) == len(cf["steps"])
    cut = [[n, p, f"{100 * k:.1f}%", f"{100 * u:.1f}%"] for n, p, k, u in zip(names, c["passed"], c["conditional"], c["cumulative"])]
    ev = [[n] + [f"{100 * x[0]:.0f}%" for x in c["efficiency_vs_time"][k][:4]] for k, n in (("0", "no cut"), ("3", "above 3"))] \
        if "3" in c["efficiency_vs_time"] else []
    tag = [[n] + [f"{cp[d]['direction']['SM'][k]['S']:.4f}" for k in cp[d]["direction"]["SM"]] + [f"{cp[d]['direction']['SM']['0.236']['C']:.4f}"] for d, n in DESIGNS.items()]
    r = cp["delphes"]["direction"]
    ad = [r[k]["0.236"]["A"] for k in ("SM", "SM, CEPC-era Gs and DGs errors", "SM, Gs and DGs known")]
    zb = rv["delphes"]["phi_zbb"]["all"]["peak"]
    ck = D["cp"]["check_cepc"]
    ref_kk = D["ref"]["B_phi_KK"]
    ref_kk = ref_kk["value"] if isinstance(ref_kk, dict) else ref_kk
    return (f"<p><b>Why this mode.</b> The time-dependent rate measures S and {ADG}, which are about twice the imaginary and real part of C7&prime;/C7, "
            "the right-handed share of the photon. C tests new phases in C7.</p>"
            f"<p><b>What is simulated.</b> Only &phi;&rarr;K<sup>+</sup>K<sup>&minus;</sup>: every simulated decay has it, and both tracks are reconstructed as kaons. "
            f"The expected {D['cp']['produced_decays'] / 1e6:.1f}&times;10<sup>6</sup> decays include its probability, B(&phi;&rarr;K<sup>+</sup>K<sup>&minus;</sup>) = {ref_kk:.3f}.</p>"
            f'<div class="viz">{rf.decay_time()}{tplot}{figs}</div>'
            "<p><b>Why the flight direction helps.</b> The two kaons from the &phi; are almost parallel, so their vertex is poor along the flight. "
            "Requiring the B to fly from the primary vertex along its measured momentum recovers the decay length, and makes the time resolution depend on the calorimeter.</p>"
            "<h3>Selection, 1,000 generated decays, reference detector</h3>"
            + _table(["Step", "Left", "Kept at this step", "Kept in total"], cut)
            + (f"<p><b>No flight cut is applied.</b> A cut on the flight significance, as used for K<sup>*0</sup>&gamma;, would remove short decay times:</p>"
               + _table(["Flight significance", "0&ndash;0.5 ps", "0.5&ndash;1 ps", "1&ndash;2 ps", "2&ndash;4 ps"], ev) if ev else "")
            + "<h3>Reach on S and C, no background, Standard Model values</h3>"
            + _table(["Design", "&sigma;(S), 23.6% tagging", "37.4%", "50%", "&sigma;(C), 23.6%"], tag)
            + f"<h3>Reach on {ADG}</h3>"
            + f"<p>It needs no tagging and does not depend on the calorimeter. The B<sub>s</sub> lifetime inputs limit it: {ad[0]:.3f} with today's values, {ad[1]:.3f} with the precision CEPC expects, {ad[2]:.3f} if they were known exactly. "
              "A lifetime measurement on the same data is therefore essential.</p>"
            + "<h3>Read these errors as best cases</h3>"
            + _ul(["<b>No background is included.</b> Before any BDT, "
                   f"{zb['events']} of 1,000 {ZBB} events have a candidate in the B peak. A BDT is needed, and its efficiency is not counted. With <a href='#rejection'>a BDT</a>, the error grows by 1.2 to 1.5.",
                   "With CEPC's efficiency and published errors as a guide, &sigma;(S) could be up to 1.9 times larger.",
                   f"With CEPC's own inputs our calculation gives {ck['ours_no_background']['S']:.4f} on S; CEPC publishes {ck['published']['S']:.3f} with 7% background. The gap is not fully understood.",
                   "<b>Theory limits S first:</b> a cautious estimate of the charm-loop effect is about 0.03, more than ten times our error.",
                   "Two kaons this close together still need a check in full simulation. Tagging power is an assumption."]))


def _gg(D, S):
    rows = []
    for d, n in DESIGNS.items():
        p = D["pi0"]["designs"]["nominal" if d == "delphes" else d]
        km, bf = p["kappa_max_5sigma"]["1.35e-08"]["0.13"], p["bf_5sigma"]["0.13"]
        rows.append([n, f"{_old_z(D, d):.1f}", f"<b>{S['z'][d]:.1f}</b>", f"{p['kappa']:.3f}",
                     "above 1" if km > 1 else f"{km:.3f}" + (" <b>(not met)</b>" if km < p["kappa"] else ""), f"{1e9 * bf['1.0']:.1f}", f"{1e9 * bf['inf']:.1f}"])
    return (f"<p>Corrections and one new requirement for {B0GG}.</p>"
            + _ul([f"<b>Background weight corrected.</b> Part of the {ZBB} sample was counted too often, which made the published reach conservative. This correction raises the significances by 2&ndash;3%.",
                   "<b>Training events removed (24 December).</b> Half of the light-flavour background events had also trained the BDT. Without them the significances move by about 1%. That is chance: only 8 light-flavour events passed the cut for the reference before, and 3 do now.",
                   "<b>How much B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> can be tolerated.</b> This decay is 105 times more frequent than the signal. The table compares the &pi;<sup>0</sup>&pi;<sup>0</sup> efficiency relative to &gamma;&gamma; today "
                   "with the largest value that still gives 5&sigma;. <b>Only CLD misses it.</b>",
                   "<b>The target itself is uncertain</b> by +92% &minus;55%. At its lower edge, 6.1&times;10<sup>&minus;9</sup>, the reference and CLD miss 5&sigma; even without any &pi;<sup>0</sup>&pi;<sup>0</sup>; the other four designs reach it."])
            + _table(["Design", "Significance, 12 December", "Corrected", "&pi;<sup>0</sup>&pi;<sup>0</sup> / &gamma;&gamma; efficiency", "Largest allowed for 5&sigma;",
                      "Smallest rate at 5&sigma; (10<sup>&minus;9</sup>)", "Same, no &pi;<sup>0</sup>&pi;<sup>0</sup>"], rows)
            + "<p class='upd'>Significances are with the &pi;<sup>0</sup>/&eta; veto. The requirement columns let the &pi;<sup>0</sup>&pi;<sup>0</sup> yield float within its 13% uncertainty.</p>"
              "<p>Full study: <a href='b2gg_study.html'>&gamma;&gamma; full study</a>.</p>")


def _others():
    return (_ul(["<b>&mu;&mu;&gamma;: the 2 GeV photon threshold costs signal, mostly at high q&sup2;.</b> At generator level, 94% of photons pass it for q&sup2; of 1&ndash;6 GeV&sup2;, 69% for 20&ndash;24 and 29% for 24&ndash;27 (17 decays only). "
                 "Lowering it to 0.2 GeV gives 13% more reconstructed signal events. The background at low threshold is still unknown.",
                 "<b>&mu;&mu;&gamma; is limited by rate:</b> about 54 B<sub>s</sub> decays are produced at q&sup2; = 2&ndash;6 GeV&sup2;. Proposed bins: up to 2.89, 2&ndash;6 (B<sub>s</sub>) or 1&ndash;6 (B<sup>0</sup>), and above 17.6 GeV&sup2;.",
                 "<b>K<sup>*0</sup>&gamma;:</b> the per-design fit is blocked by too few simulated background events. The central "
                 f"{ZBB} sample contains about 2.4 times the expected B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma;, so that decay must be removed from it by truth.",
                 "<b>Proposed next mode, B<sup>0</sup>&rarr;K<sup>*0</sup>(K<sub>S</sub>&pi;<sup>0</sup>)&gamma;:</b> it measures a different mix of the same C7&prime; numbers, so it adds most to &phi;&gamma;. Not started."]))


def _status():
    rows = [(LB, "yes", "yes", "yes, optimised", "all Z flavours, few events", f"fit for {AG}, redone with {FLB} = 0.084"),
            (PHI, "<b>new</b>", "loose storage cuts", "none", "439 million Z&rarr;bb&#772; events, BDT trained on 10 million", f"<b>new</b>: S, C and {ADG}, no background"),
            ("B<sup>0</sup>, B<sub>s</sub>&rarr;&gamma;&gamma;", "yes", "proposed, not in use", "yes, all flavours", "all Z flavours", "significance and limits, corrected"),
            ("B<sup>0</sup>, B<sub>s</sub>&rarr;K<sup>*0</sup>&gamma;", "yes", "none defined", "yes", f"{ZBB} only", "projections, no per-design fit"),
            ("B<sub>s</sub>, B<sup>0</sup>&rarr;&mu;&mu;&gamma;", "yes", "none defined", "trained, no cut chosen", f"{ZBB} only", "none"),
            ("B<sup>+</sup>&rarr;&ell;<sup>+</sup>&nu;&gamma;", "separate code", "in the code", "yes", "one-off scripts", "rate fit"),
            ("B&rarr;&pi;&ell;&ell;", "none", "none", "none", "none", "rough estimate from generated decays"),
            ("B<sup>0</sup>&rarr;K<sup>*0</sup>(K<sub>S</sub>&pi;<sup>0</sup>)&gamma;", "none", "none", "none", "none", "none")]
    return (_table(["Decay", "Candidates", "Cuts before the BDT", "BDT", "Background", "Final result"], rows, True)
            + f"<p><b>No mode yet has signal, background, BDT and vetoes all evaluated in the emulated calorimeter.</b> Only {LB} goes from a configuration file to a table of expected yields.</p>")


def _checks(D):
    c = D["chains"]["cases"]["lb_signal"]
    rows = [("Emulation switched off", "all outputs identical to the frozen ones; the published &Lambda;<sub>b</sub> yields reproduce (328,223 signal, figure of merit 491)"),
            ("New engine against old, four decays", "matched-event counts within 2.3%; no mass width differs by more than 1.8 standard deviations"),
            ("Emulated reference against Delphes itself", f"{LB} mass width {c['idea_delphes']['v4']['half68_mev']:.0f} MeV against {c['delphes']['half68_mev']:.0f} &plusmn; {c['delphes']['err_mev']:.0f} MeV"),
            ("Calorimeter table v4 against v3", "no significant change in any mass width; photon count closer to Delphes (+0.5% instead of +1.5%)"),
            (f"{AG} at the old {FLB}", "new simulated experiments reproduce the published 0.0042 and 0.0044; all fits converged"),
            (f"{PHI} projection", "200 simulated experiments show no significant bias; pull widths 0.99&ndash;1.07"),
            (f"{PHI} selection", "two separate codes give identical counts in all seven cases")]
    return _table(["Check", "Result"], rows, True) + "<p class='upd'>Engine checks use 1,000 events per sample: width changes below about 10% cannot be seen.</p>"


def _problems():
    tag = lambda c, t: f'<span class="tag {c}">{t}</span>'  # noqa: E731
    done, part, todo = tag("done", "fixed"), tag("run", "partly"), tag("todo", "open")
    rows = [(f"{FLB} = 0.10 was above the measured fraction of all b baryons", done, "0.084 used; yields and fit redone"),
            (f"&gamma;&gamma;: {ZBB} background counted too high", done, "new outputs; the frozen files are unchanged"),
            ("&gamma;&gamma;: light-flavour events used both to train the BDT and to estimate the background", done, "training half removed; the change of about 1% is within the statistics of the few surviving events"),
            ("B<sup>+</sup>&rarr;&ell;&nu;&gamma;: exclusive backgrounds selected harder than the central sample", done, "rate errors 3.2% (e) and 2.3% (&mu;) instead of 2.7% and 2.2%, for exactly known background shapes"),
            ("&gamma;&gamma;: the first photon is not always the more energetic one", part, "ordered in a new configuration; the BDT must be retrained to use it"),
            ("Very few simulated background events survive", todo, f"15 {ZBB}, 3 Z&rarr;cc&#772; and 1 Z&rarr;ss&#772; for {LB}. This limits every background estimate"),
            ("Design comparisons use the background of the reference detector", todo, "needs background reprocessed per design"),
            ("&gamma;&gamma; preselection table: light flavours not comparable with Z&rarr;bb&#772;", todo, "the light-flavour files already contain a BDT cut"),
            (f"The central {ZBB} sample contains the signal decays", todo, "remove them by truth, take peaking decays from dedicated samples"),
            ("Soft BDT cuts were trained on Z&rarr;bb&#772; alone", todo, "for &gamma;&gamma; they pass 13&ndash;25% of light-flavour events. Proposal: store samples after simple cuts only"),
            ("Losses at each selection step are not recorded", part, f"done for {PHI}, missing elsewhere"),
            ("Few or no surviving events are treated in four different ways", todo, "one common rule needed"),
            ("&gamma;&gamma; and K<sup>*0</sup>&gamma; assume 1,000 generated events per file", todo, "read the event counter instead"),
            (f"Z&rarr;uu&#772;/dd&#772; is missing from the {LB} yields", todo, "add it to the yield table"),
            ("The K<sup>*0</sup>&gamma; flight cut mixes tracker and calorimeter effects", part, "not used for &phi;&gamma;; still applied for K<sup>*0</sup>&gamma;"),
            ("External inputs have several values in use", todo, f"for example the number of Z decays (1, 5 or 6&times;10<sup>12</sup>) and B({LB}) (7.1 or 10&times;10<sup>&minus;6</sup>). One input file is proposed")]
    return _table(["Finding", "State", "What was done or is needed"], rows, True)


def _todo():
    return ("<h3>Decisions</h3><ol>"
            f"<li>Accept the {PHI} storage selection, with no flight cut?</li>"
            "<li>Tighten the &phi; mass window to &plusmn;10 MeV offline? It keeps 90% of the signal and removes the K<sup>*0</sup>&gamma; background seen so far (4 candidates). Proposal: yes, once a larger sample confirms it.</li>"
            f"<li>Run the new &phi;&gamma; selection on 100 {ZBB} files (10 million events, 3&ndash;13 CPU hours, about 0.2 GB) and simulate 100,000 &phi;&gamma; decays (about 2 CPU hours), to train the BDT on the right background?</li>"
            "<li>Store events with the BDT that ignores the decay length?</li>"
            f"<li>Which rate is the Standard Model expectation for {LB}: the measured 7.1&times;10<sup>&minus;6</sup> or the predicted 1.22&times;10<sup>&minus;5</sup>?</li></ol>"
            "<h3>Proposed order of work</h3><ol>"
            "<li>One definition file per decay, and one file of external inputs that keeps the published values as a named set.</li>"
            "<li>The same three tables for every decay and design: losses per step, expected signal and backgrounds, final result.</li>"
            "<li>&phi;&gamma; with background, then K<sub>S</sub>&pi;<sup>0</sup>&gamma;.</li>"
            "<li>Large background production only once the simple cuts are approved.</li></ol>")


def _replaced(D, S):
    t, z = S["toy"]["flb0084"], S["z"]
    rows = [(f"&sigma;({AG}), reference", "0.0042 (0.0044 with &Lambda;&eta;)", f"{t['ref']['mean_error']:.4f} ({t['eta_free']['mean_error']:.4f} with &Lambda;&eta;)", FLB + " = 0.084"),
            (f"{LB} signal, 5.4&ndash;5.9 GeV", "328,223", f"{S['signal']:,.0f}", FLB + " = 0.084"),
            (f"&sigma;({AG}) per design, 5 December", "0.0037 to 0.0044", f"{S['a0']['best']:.4f} to {S['a0']['cld']:.4f} (no &Lambda;&eta;)", "the old table had a wrong crystal response (101 MeV instead of 30 MeV)"),
            (f"{B0GG} significance", f"{_old_z(D, 'delphes'):.1f} reference, {_old_z(D, 'cld'):.1f} CLD, {_old_z(D, 'idea_crystal'):.1f} crystal", f"{z['delphes']:.1f}, {z['cld']:.1f}, {z['idea_crystal']:.1f}", f"{ZBB} weight corrected, training events removed"),
            (f"{PHI}, first estimate", "&sigma;<sub>t</sub> = 83 fs", "29 fs", "B flight direction used")]
    return _table(["Quantity", "Earlier value", "Use now", "Why"], rows, True) + "<p>The older pages keep their original numbers, with a note at the top.</p>"


def page_html(h, repo):
    page, block = h["page"], h["block"]
    D = _load(repo)
    S = _summary(D)
    parts = [("In short", _short(D, S), "short"), ("What we measure, and how an estimate is made", _how(), "how"), ("The detector setups, and what they change", _setups(D, S), "setups"),
             ("What this does to each measurement", _designs(D, S), "designs"), (f"{LB}: photon polarisation", _lb(D, S), "lb"), (f"{PHI}: new analysis", _phi(D, S), "phigamma"),
             (f"{PHI}: rejecting the background", _rejection(D, S), "rejection"), ("B<sup>0</sup>, B<sub>s</sub>&rarr;&gamma;&gamma;: corrected reach", _gg(D, S), "gg"),
             ("&mu;&mu;&gamma;, K<sup>*0</sup>&gamma; and what comes next", _others(), "others"), ("How far to trust the numbers", _trust(D, S), "trust"), ("How to decide", _decide(), "decide"),
             ("What was decided so far", _decisions(), "decisions"), ("Where each decay stands", _status(), "status"), ("How the calorimeter emulation was checked", _checks(D), "checks"),
             ("Problems found, and their state", _problems(), "problems"), ("Numbers that replace earlier ones", _replaced(D, S), "replaced"), ("For the PI: decisions and next steps", _todo(), "next")]
    toc = "<p>" + " &middot; ".join(f'<a href="#{a}">{t}</a>' for t, _, a in parts) + "</p>"
    rep = ("<p>Review notes:</p>" + _ul(f"<code>{n}</code>" for n in NOTES) + "<p>Numbers:</p>" + _ul((f'<a href="data/{Path(p).name}"><code>{p}</code></a>' if p.startswith("docs/data") else f"<code>{p}</code>") for p in SOURCES.values())
           + "<p>Each note gives the commands that produce its numbers. This page: <code>tools/radiative_site/review_page.py</code>.</p>")
    body = STYLE + toc + "".join(block(t, x, a) for t, x, a in parts) + block("Reproduce", rep, "reproduce") + SCRIPT
    return page(FILENAME, TITLE, body)


def notes(repo):
    """Dated note for the top of each older page whose numbers the review replaces."""
    D = _load(repo)
    S = _summary(D)
    link = lambda a, t: f'<a href="{FILENAME}#{a}">{t}</a>'  # noqa: E731
    t = S["toy"]["flb0084"]
    lb = (f"With {FLB} = 0.084, &sigma;({AG}) is <b>{t['eta_free']['mean_error']:.4f}</b> with &Lambda;&eta; free in the fit ({t['ref']['mean_error']:.4f} without &Lambda;&eta;) and {S['signal']:,.0f} signal decays are expected. "
          f"Per design it runs from {S['a']['best']:.4f} (best case) to {S['a']['cld']:.4f} (CLD). The numbers below use {FLB} = 0.10. {link('lb', 'Updated result')}.")
    gg = (f"The {ZBB} background weight was corrected. The {B0GG} significance is now <b>{S['z']['delphes']:.1f}</b> for the reference, {S['z']['cld']:.1f} for CLD and {S['z']['idea_crystal']:.1f} for the crystal design. "
          f"The numbers below are the frozen ones from before the correction. {link('gg', 'Updated result')}.")
    calo = (f"The standard is now design table v4 with the whole event emulated. The {AG} errors per design of 5 December on this page used a wrong crystal response and are superseded. {link('designs', 'Updated comparison')}.")
    return {"lb2lgamma.html": lb, "bgammagamma.html": gg, "b2gg_study.html": gg, "gg_systematics.html": gg, "calo_designs.html": calo, "calo_primer.html": calo,
            "detector_setups.html": f"The standard for new work is now design table v4 with the whole event emulated, and the {PHI} selection exists. {link('decisions', 'What was decided')}.",
            "bkstgamma.html": f"K<sup>*0</sup>&gamma; now runs on the whole-event emulation with unchanged results. {link('others', 'Open points')}.",
            "bmumugamma.html": f"New: effect of the photon threshold against q&sup2;, and proposed q&sup2; bins. {link('others', 'Details')}.",
            "inputs.html": f"{FLB} = 0.084 replaces 0.10 for new results. {link('decisions', 'What was decided')}."}


def card(repo):
    """Overview texts: (review banner, Lambda_b headline, phi gamma headline)."""
    D = _load(repo)
    S = _summary(D)
    t = S["toy"]["flb0084"]
    banner = (f"All decay chains were reviewed and moved to one calorimeter emulation, two inputs were corrected, and {PHI} was added. "
              f"Reference detector: &sigma;({AG}) = {t['eta_free']['mean_error']:.4f}, &sigma;(S) = {S['s']['delphes']:.4f} for &phi;&gamma; (no background yet), and {S['z']['delphes']:.1f}&sigma; for {B0GG}.")
    lb = (f"&sigma;({AG}) = {t['eta_free']['mean_error']:.4f} with {S['signal']:,.0f} expected signal decays ({FLB} = 0.084, &Lambda;&eta; free in the fit, statistical). "
          f"Per calorimeter design: {S['a']['best']:.4f} to {S['a']['cld']:.4f}. The published 0.0042 used {FLB} = 0.10 and no &Lambda;&eta;.")
    phi = (f"New: 83&ndash;84% selection efficiency, decay-time resolution 29 fs, &sigma;(S) = {S['s']['best']:.4f} to {S['s']['cld']:.4f} per design. "
           "No background yet, so a best case; a BDT is the next step.")
    return banner, lb, phi
