#!/usr/bin/env python3
"""Build the FCC-ee radiative-b landing site, one page per task.

Pages (written to the site folder, default /eos/user/r/rquaglia/www/workshare/bmumugamma_fccee):
  index.html          overview: task cards (question, headline, status), slides
  summary.html        ongoing work and results, slide-ready bullets (docs/summary/summary.json)
  inputs.html         inputs and assumptions shared by all tasks
  lb2lgamma.html      Lambda_b -> Lambda gamma (v5 chain, alpha_gamma sensitivity)
  bmumugamma.html     B(s) -> mu mu gamma (sections 1-7 of the 2026-11-29 page, unchanged)
  bgammagamma.html    B(s) -> gamma gamma (section 7b of that page + calorimeter-design results)
  bkstgamma.html      B(s) -> K*0 gamma
  calo_designs.html   calorimeter-design emulation, validation, cross-mode comparison
  detector_setups.html new Delphes, 3 T, upstream IDEA and ALFA cards on the signal modes (detector_setups.py)
  status.html         dated log
Every task page has the same blocks: Question, Inputs, Method, Results, Assumptions and
limitations, Reproduce, Status, so material can be lifted into slides.

Numbers come only from frozen files in the repository (listed in each Reproduce block);
the 2026-11-29 sections are taken verbatim from index.html.bak_20261205 in the site folder.
Usage: build_site.py [--site DIR] [--dry-run]
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import primer  # noqa: E402
import detector_setups  # noqa: E402
import mva_page  # noqa: E402
import b2pill_page  # noqa: E402
import summary_page  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
SITE = Path("/eos/user/r/rquaglia/www/workshare/bmumugamma_fccee")
ORIGINAL = "index.html.bak_20261205"      # the 2026-11-29 page (omp session), kept verbatim
DECK = REPO / "presentations/calo_designs_20261205"
DECK_V3 = REPO / "presentations/calo_designs_v3_20261206"
TALK = REPO / "presentations/v5_sensitivity_talk_20261007"
STRAT = REPO / "presentations/v5_analysis_strategy_20261007"
FIT = REPO / "rootfit_mh/studies/fccee_v5_shapes/out_score0p99684_dscb_bkgangle0p9_alpha0p82"
UPDATED = "2026-12-11"
LR_CACHE, REF_CACHE = {}, {}

CSS = """
  body { font-family: -apple-system, "Segoe UI", Helvetica, Arial, sans-serif;
         max-width: 1060px; margin: 0 auto 2em; padding: 0 1em; color: #1b1b1b; line-height: 1.5; }
  nav { position: sticky; top: 0; background: #0053a1; margin: 0 -1em 1em; padding: .45em 1em; z-index: 5; }
  nav a { color: #fff; text-decoration: none; margin-right: 1.1em; font-size: .92em; white-space: nowrap; }
  nav a.here { font-weight: bold; text-decoration: underline; }
  h1 { font-size: 1.5em; border-bottom: 3px solid #0053a1; padding-bottom: .3em; }
  h2 { font-size: 1.2em; color: #0053a1; margin-top: 1.6em; border-bottom: 1px solid #ccc; padding-bottom: .2em;}
  h3 { font-size: 1.05em; margin-bottom: .2em; }
  table { border-collapse: collapse; margin: .6em 0; font-size: .93em; }
  th, td { border: 1px solid #bbb; padding: .25em .6em; text-align: right; }
  th { background: #eef3f8; text-align: center; }
  td:first-child, th:first-child { text-align: left; }
  img { max-width: 100%; border: 1px solid #ddd; padding: 4px; background: #fff; }
  .warn { background: #fff4e5; border-left: 4px solid #e8912d; padding: .5em .8em; margin: .8em 0; }
  .note { background: #eef6ee; border-left: 4px solid #3a9d4e; padding: .5em .8em; margin: .8em 0; }
  .block { border: 1px solid #d5dee8; border-radius: 6px; padding: .2em 1em .6em; margin: 1em 0; }
  .block > h2 { margin-top: .5em; }
  .cards { display: grid; grid-template-columns: repeat(auto-fill, minmax(300px, 1fr)); gap: .8em; }
  .card { border: 1px solid #c9d6e3; border-radius: 6px; padding: .6em .9em; background: #fafcfe; }
  .card h3 { margin-top: .1em; } .card a.go { font-weight: bold; }
  .tag { display: inline-block; font-size: .78em; padding: .05em .5em; border-radius: 9px; color: #fff; }
  .done { background: #3a9d4e; } .run { background: #e8912d; } .todo { background: #888; }
  code, pre { font-family: "SF Mono", Consolas, monospace; font-size: .9em; }
  pre { background: #f6f6f6; padding: .6em; overflow-x: auto; border: 1px solid #ddd; }
  .upd { font-size: .9em; color: #444; }
"""
NAV = [("index.html", "Overview"), ("summary.html", "Summary"), ("inputs.html", "Inputs & assumptions"), ("lb2lgamma.html", "&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;"),
       ("bmumugamma.html", "B<sub>q</sub>&rarr;&mu;&mu;&gamma;"), ("bgammagamma.html", "B<sub>q</sub>&rarr;&gamma;&gamma;"),
       ("bkstgamma.html", "B<sub>q</sub>&rarr;K<sup>*0</sup>&gamma;"), ("b2pill.html", "B&rarr;&pi;&ell;&ell;"), ("calo_primer.html", "Calorimetry primer"),
       ("calo_designs.html", "Calorimeter designs"), ("detector_setups.html", "Detector setups"), ("mva.html", "BDTs"), ("status.html", "Status log")]
MAIN = ["idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]
LAB = {"nominal": "Delphes IDEA (nominal)", "idea_delphes": "IDEA towers (emulated)", "idea_crystal": "IDEA crystal, 10 mm",
       "cld": "CLD Si-W, 5 mm", "allegro": "ALLEGRO LAr, 5 mm", "grainita": "GRAiNITA, 10 mm", "best": "best case, 5 mm"}


def load(p):
    return json.loads(Path(p).read_text())


def page(fname, title, body):
    here = ' class="here"'
    nav = "".join(f'<a href="{f}"{here if f == fname else ""}>{t}</a>' for f, t in NAV)
    return (f'<!DOCTYPE html>\n<html lang="en">\n<head>\n<meta charset="utf-8">\n'
            f'<meta name="viewport" content="width=device-width, initial-scale=1">\n<title>{re.sub("<[^>]+>", "", title)} | FCC-ee radiative b</title>\n'
            f'<style>{CSS}</style>\n</head>\n<body>\n<nav>{nav}</nav>\n<h1>{title}</h1>\n'
            f'<p class="upd">FCC-ee radiative-b studies, repository <code>fccee_lblgamma_study</code>. Last updated <b>{UPDATED}</b>.</p>\n'
            f'{body}\n</body>\n</html>\n')


def block(title, html, anchor=None):
    a = f' id="{anchor}"' if anchor else ""
    return f'<div class="block"{a}><h2>{title}</h2>\n{html}\n</div>\n'


def img(path, cap, width=None):
    src = {"plots/calo": DECK / "figures", "plots/calov3": DECK_V3 / "figures", "plots/mumu": DECK / "figures",
           "plots/lb": TALK / "figures", "plots/gg": REPO / "studies/calo_designs/figures",
           "plots/mva": REPO / "studies/mva/figures", "plots/b2pill": REPO / "studies/b2pill/figures"}.get(str(Path(path).parent))
    if src is not None and not (src / Path(path).name).exists():
        return f'<p class="upd"><i>{cap} &mdash; pending: the study outputs for this figure are not complete yet.</i></p>'
    w = f' style="max-width:{width}px"' if width else ""
    return f'<p><img src="{path}"{w} alt="{Path(path).name}"><br><span class="upd">{cap}</span></p>'


def mev(x):
    return "&ndash;" if x is None or x != x else f"{1000 * x:.0f}"


def sci(x, d=1):
    m, e = f"{x:.{d}e}".split("e")
    return f"{m}&times;10<sup>{int(e)}</sup>"


# ---------------------------------------------------------------- original sections
def original_sections(site):
    s = (site / ORIGINAL).read_text()
    parts = re.split(r"(?=<h2>)", s.split("<body>", 1)[1].rsplit("</body>", 1)[0])
    out = {}
    for p in parts:
        m = re.match(r"<h2>(\S+)\.?\s", p)
        if m:
            out[m.group(1).rstrip(".")] = p
    return out


# ---------------------------------------------------------------- pages
def index(cal, lr, ref, fom):
    lb = fom["scenarios"]["lambda3_arm_narrow"]["chosen_on_validation"]
    ggl = lr.get("pairs", {}).get("gammagamma", {}).get("designs", {})
    ksl = lr.get("pairs", {}).get("kstgamma", {}).get("designs", {})
    ul = lambda d, pair, twin: {x["flat_per_100mev"]: x for x in d[pair]["designs"]["nominal"]["scan"][twin]}[100.0]["ul_bf"]  # noqa: E731
    gg_txt = (f"expected 95% CL limit on B(B<sup>0</sup>&rarr;&gamma;&gamma;) {sci(ul(lr['pairs'], 'gammagamma', '3e-07'))} (Delphes IDEA), "
              f"set by the B<sub>s</sub> twin and merged-&pi;<sup>0</sup>&pi;<sup>0</sup> fakes") if ggl else "pending"
    k_twin = f"{ref['modes']['B0_Kst0gamma']['value']:.3g}"
    ks_txt = (f"Bs/B<sup>0</sup> peaks separated only with a best-case ECAL; limit on B(B<sub>s</sub>&rarr;K&#772;<sup>*0</sup>&gamma;) "
              f"{sci(ul(lr['pairs'], 'kstgamma', k_twin))} (IDEA)") if ksl else "pending"
    cards = [
        ("lb2lgamma.html", "&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma; photon polarisation", "done",
         f"v5 selection: {lb['test']['signal']['expected']:,.0f} expected signal in 5.4&ndash;5.9 GeV, FoM {lb['test_fom_conservative']:.0f}; "
         "&sigma;(&alpha;<sub>&gamma;</sub>) = 0.0042 at &alpha;<sub>&gamma;</sub>=0.82 (statistical, toys). Per-design sensitivity: in progress."),
        ("bmumugamma.html", "B<sub>s</sub>, B<sup>0</sup>&rarr;&mu;&mu;&gamma;", "run",
         "Chains validated, 100k q&sup2; scans: 59% efficiency, peak 106 MeV RMS; SM B<sub>s</sub> yield ~32 events. Measured Zbb background: 2&times;10<sup>&minus;4</sup> fakes per Z&rarr;b&#772;b event, ~10<sup>6</sup> more rejection needed (BDT next)."),
        ("bgammagamma.html", "B<sub>s</sub> vs B<sup>0</sup>&rarr;&gamma;&gamma;", "run", gg_txt + ". v3 100k shapes and SM reach with measured Z&rarr;bb/cc/ss/ud backgrounds (2026-12-10)."),
        ("bkstgamma.html", "B<sub>s</sub> vs B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma;", "run", ks_txt + "."),
        ("b2pill.html", "B<sup>0</sup>&rarr;&pi;<sup>0</sup>&ell;&ell;, B<sup>+</sup>&rarr;&pi;<sup>+</sup>&ell;&ell;: R(&pi;) and CP", "run",
         "New mode (2026-12-06). Best limits B(&pi;<sup>0</sup>&mu;&mu;) &lt; 6.9&times;10<sup>&minus;8</sup> (BaBar); SM &asymp; 0.94&times;10<sup>&minus;8</sup>. "
         "Rough look (1k pilots, no selection): ~4.4k &mu;&mu; + 4.2k ee reconstructable at Tera-Z, R(&pi;<sup>0</sup>) stat ~2% overall, ~5% per wide q&sup2; bin; "
         "B<sup>+</sup> A<sub>CP</sub> to &plusmn;0.015 against SM &minus;0.14."),
        ("calo_designs.html", "Calorimeter designs across the modes", "run",
         "Truth-level emulation incl. &pi;<sup>0</sup> merging, closes on Delphes IDEA (79 vs 79 MeV); signal widths, separation, vetoes per design."),
        ("mva.html", "Per-mode BDTs vs Z&rarr;b&#772;b", "run",
         "&gamma;&gamma; (final, 440 Zbb files): test AUC 0.99994, score &gt; 0.05 keeps 99.96% of signal and 0.66% of Zbb candidates; "
         "&mu;&mu;&gamma; and K<sup>*0</sup>&gamma; preliminary. A soft BDT cut in the Stage 1 job makes the full Zbb sample ~15 GB instead of ~110 GB."),
        ("detector_setups.html", "Detector setups: new Delphes, upstream IDEA, ALFA", "run",
         "Preliminary (1k signal events): the new Delphes alone changes nothing; the upstream IDEA photon pointing narrows the B peaks ~3&times;; "
         "ALFA loses ~25% of &Lambda;<sub>b</sub> (no tracking layers at 4&ndash;77 cm) and has a worse photon energy resolution above a few GeV."),
        ("inputs.html", "Inputs and assumptions", "done", "Samples, detector card, normalisation, branching fractions (PDG 2026 and labelled assumptions), statistics methods."),
    ]
    status = {"done": ("done", "frozen"), "run": ("run", "in progress"), "todo": ("todo", "planned")}
    c = "".join(f'<div class="card"><h3>{t}</h3><span class="tag {status[s][0]}">{status[s][1]}</span>'
                f'<p>{h}</p><a class="go" href="{f}">open &rarr;</a></div>' for f, t, s, h in cards)
    body = (block("The programme", "<p>Radiative b-hadron decays at the Z pole with the IDEA detector (Delphes): "
                  "the photon polarisation in &Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;, the rare twins B<sub>s</sub>/B<sup>0</sup>&rarr;&mu;&mu;&gamma;, "
                  "&gamma;&gamma; and K<sup>*0</sup>&gamma;, and how the choice of electromagnetic calorimeter changes them. One page per task; every page has the same blocks "
                  "<i>Question, Inputs, Method, Results, Assumptions and limitations, Reproduce, Status</i>. "
                  '<b><a href="summary.html">Summary page</a></b>: ongoing work and slide-ready results.</p>')
            + f'<div class="cards">{c}</div>'
            + pending_block(compact=True)
            + block("Slides", '<ul><li><a href="slides/b0_gammagamma_feasibility_20261211.pdf">B<sup>0</sup>/B<sub>s</sub>&rarr;&gamma;&gamma; feasibility (2026-12-11)</a>: full measured Z&rarr;bb/cc/ss/ud background, B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> fakes, per-design mass resolution and named &pi;<sup>0</sup>/&eta; veto scenario; expected Asimov significance, not an observation</li>'
                    '<li><a href="slides/calo_designs_20261205.pdf">Calorimeter options for the radiative-b programme (2026-12-05)</a></li>'
                    '<li><a href="slides/lb2lgamma_v5_sensitivity_20261007.pdf">&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;: v5 selection and &alpha;<sub>&gamma;</sub> sensitivity (2026-10-07)</a>; '
                    'Overleaf source <a href="https://github.com/qgl90/Fccee_presentation">github.com/qgl90/Fccee_presentation</a></li></ul>'))
    return page("index.html", "FCC-ee radiative b-hadron decays: overview", body)


# (area, action, state, link): state is "run" (in progress), "todo" (planned) or "check" (to verify)
PENDING = [
    ("Background samples", "Zbb v5 full statistics for the four modes done: training slice (files 0-439) unfiltered; files 440-4397 with the soft BDT cut in the Stage 1 job (Lambda_b v5 > 0.4, K* gamma > 0.05, gamma gamma > 0.05; mu mu gamma unfiltered); on EOS lbdt3", "done", "mva.html"),
    ("Background samples", "Zcc, Zss, Zud 10% (500 files each, ~50M events per flavour) for the four modes with the same storage cuts: 6,000 jobs all done 2026-12-07/08, 500/500 files per flavour and mode on EOS lbdt3; used in the gamma gamma SM reach with per-flavour weights (Zud = uubar + ddbar = 0.272)", "done", "bgammagamma.html"),
    ("Signal samples", "100k v3 signal Stage 1 of mu mu gamma, K* gamma and gamma gamma (+ B0 -> pi0 pi0) and Lambda_b Stage 2 done; v3 width/separation refresh and limit reach frozen in presentations/calo_designs_v3_20261206; 16 Bs -> K* gamma Stage 0 chunks to regenerate (lost to the AFS quota)", "run", "calo_designs.html"),
    ("Peaking backgrounds", "100k samples per design: B -> pi0 pi0, pi0 eta, eta eta (gamma gamma); B0 -> K*0 pi0, eta K*0, Bs -> phi gamma, B0 -> rho0 gamma (K* gamma); 1k pilots done", "todo", "bkstgamma.html"),
    ("MVA", "Per-mode XGBoost (studies/mva/train_mode_bdt.py) on signal vs the Zbb training slice: flavour tagging, vertex and displacement, isolation, energy/momentum balance, hemisphere multiplicities; no mass inputs; mu mu gamma first. K* gamma: scan the displacement preselection (flight significance 2-3, K/pi d0 significance) at fixed Zbb rejection on the training slice. Then working points by expected S/sqrt(S+B) (later + Zcc, Zss, Zqq)", "run", "bmumugamma.html"),
    ("Lambda_b", "Lambda_b Stage 2 (frozen BDT) on the Zbb v5 campaign; per-design combinatorial; per-design sigma(alpha_gamma) with the Lambda eta component and the per-design background", "todo", "lb2lgamma.html"),
    ("Projections", "Per design, PID scenario and eps_eff: expected limits/significance and sigma(B) for B -> gamma gamma, K* gamma, mu mu gamma; sigma(A_CP) for K* gamma (self-tagged) and B0 -> gamma gamma (tagged, eps_eff 23.6-50%)", "todo", "inputs.html#ft"),
    ("Calorimetry", "Photon-threshold axis (1.0, 0.5 GeV) on the signal side, and the private re-Delphes cards under config/delphes for the background side", "todo", "calo_primer.html"),
    ("Inputs to verify", "SM B(Bs/B0 -> gamma gamma) and their CP observables (arXiv:2009.02723 Sec. 6.3); HFLAV A_CP(B0 -> K*0 gamma) average; any Bs -> anti-K*0 gamma measurement or prediction", "check", "inputs.html"),
    ("Inputs to verify", "Z-pole f_d, f_s, f(Lambda_b) against PDG/HFLAV; GRAiNITA resolution targets with the GRAiNITA group; LHCb Upgrade II projections", "check", "inputs.html"),
    ("Inputs to verify", "Lambda_b residual background: confirm the Lambda* gamma (not Sigma0 gamma) origin from the stored ancestry; fix the label in the October material", "check", "inputs.html"),
    ("Physics models", "Physics decay model for B -> mu mu gamma (BTOSLLBALL-type) instead of phase space", "todo", "bmumugamma.html"),
    ("Detector setups", "New Delphes (PR #226) stack built locally; 1k signal comparison of original / new Delphes / 3 T / upstream IDEA / ALFA done (preliminary). reference = our IDEA card (central samples, PI 2026-12-06); upstream IDEA and ALFA are rerun-Delphes variants. PI to decide: 10k samples, private Zbb with the new cards", "run", "detector_setups.html"),
    ("Inputs to verify", "GRAiNITA emulation row (11%/sqrt(E), 3 mrad) vs the ALFA card: an ALFA-card row now exists (config/calo_designs_v2.json, closes 47 vs 44 MeV on Lambda_b); revise the GRAiNITA row; re-base the design table on the upstream IDEA photon pointing", "check", "calo_designs.html"),
    ("Delivery", "v3 site blocks published 2026-12-10; next: a presentation of inputs and assumptions from the site blocks", "todo", "index.html"),
]


def pending_block(compact=False):
    tag = {"run": ("run", "in progress"), "todo": ("todo", "planned"), "check": ("todo", "to verify"), "done": ("done", "done")}
    items = PENDING if not compact else [p for p in PENDING if p[2] == "run"] + [p for p in PENDING if p[2] != "run"][:5]
    rows = "".join(f'<tr><td>{a}</td><td style="text-align:left">{t.replace("->", "&rarr;")}</td><td><span class="tag {tag[st][0]}">{tag[st][1]}</span></td>'
                   f'<td><a href="{l}">page</a></td></tr>' for a, t, st, l in items)
    more = '<p class="upd">Full list on the <a href="status.html#pending">status page</a>.</p>' if compact else ""
    return block("Pending actions and next studies", f"<table><tr><th>area</th><th>action</th><th>state</th><th></th></tr>{rows}</table>{more}", anchor=None if compact else "pending")


def ft_block(ref):
    ft, mx, cp = ref.get("flavour_tagging", {}), ref.get("mixing", {}), ref.get("cp_observables", {})
    if not ft:
        return ""
    def pct(v):
        return v if isinstance(v, str) else f"{100 * v:.1f}%"
    refs = "".join(f"<tr><td>{k.replace('_', ' ')}</td><td>{pct(v['eps_eff'])}</td><td>{v['source']}</td></tr>"
                   for k, v in ft["references"].items())
    xd, xs = mx["x_d"]["value"], mx["x_s"]["value"]
    dd, ds = 1 / (1 + xd * xd), 1 / (1 + xs * xs)
    scen = ", ".join(f"{100 * e:.0f}%" if abs(100 * e - round(100 * e)) < 0.05 else f"{100 * e:.1f}%" for e in ft["scan"])
    return block("Flavour tagging and CP measurements", f"""<p>A flavour-tagged measurement needs to know whether the decaying meson was produced as a B or a B&#772;.
Taggers use the rest of the event (mostly the other b hadron); their quality is the <b>effective tagging power</b> &epsilon;<sub>eff</sub> = &epsilon;<sub>tag</sub>(1 &minus; 2&omega;)<sup>2</sup>,
where &epsilon;<sub>tag</sub> is the fraction of events tagged and &omega; the mistag rate. The statistical precision of a tagged asymmetry scales as 1/&radic;(&epsilon;<sub>eff</sub> N).</p>
<h3>Reference values (literature check of 2026-12-05)</h3>
<table><tr><th>source</th><th>&epsilon;<sub>eff</sub></th><th>reference</th></tr>{refs}</table>
<p>No FCC-ee-specific tagging-power assumption was found in the literature searched. The only full-simulation value at a Z factory is the CEPC Tera-Z study
(23.6%); Belle II reaches 37.4% at the &Upsilon;(4S), where the B pair is produced coherently; hadron-collider values (LHCb, 2&ndash;6%) are not comparable.</p>
<table><tr><th>scenario used here</th><th>&epsilon;<sub>eff</sub></th></tr>
<tr><td>baseline (Z-pole full simulation, CEPC)</td><td>{100 * ft['baseline_eps_eff']:.1f}%</td></tr>
<tr><td>optimistic (Belle II-like)</td><td>{100 * ft['optimistic_eps_eff']:.1f}%</td></tr>
<tr><td>upper (PI scenario)</td><td>{100 * ft['upper_eps_eff']:.0f}%</td></tr>
<tr><td>scan</td><td>{scen}</td></tr></table>
<h3>Which CP asymmetries survive</h3>
<ul><li><b>Time-integrated tagged asymmetries</b> of neutral B mesons are diluted by mixing by 1/(1 + x<sup>2</sup>): with x<sub>d</sub> = {xd:.4f} and x<sub>s</sub> = {xs:.2f} (PDG 2026, HFLAV)
this is <b>{dd:.3f} for B<sup>0</sup></b> and <b>{ds:.4f} for B<sub>s</sub></b>. Recovering the B<sub>s</sub> asymmetry needs the decay time.</li>
<li><b>B&rarr;&gamma;&gamma; has no charged tracks, hence no decay vertex and no decay time</b>: B<sub>s</sub>&rarr;&gamma;&gamma; CP asymmetries are out of reach (dilution {ds:.4f}); B<sup>0</sup>&rarr;&gamma;&gamma; keeps a time-integrated tagged asymmetry with dilution {dd:.2f} and precision &prop; 1/({dd:.2f}&radic;(&epsilon;<sub>eff</sub>N)).</li>
<li><b>B<sup>0</sup>&rarr;K<sup>*0</sup>(&rarr;K<sup>+</sup>&pi;<sup>&minus;</sup>)&gamma; and B<sub>s</sub>&rarr;K&#772;<sup>*0</sup>&gamma; are self-tagging</b> (the kaon charge gives the b flavour): their direct A<sub>CP</sub> needs no flavour tagging.
A swapped K/&pi; assignment flips the tag and dilutes A<sub>CP</sub> by (1 &minus; 2w); without PID w &asymp; 25% of matched candidates (pilot), with the perfect-PID scenario w &asymp; 0.</li>
<li><b>Photon polarisation S</b> in B<sup>0</sup>&rarr;K<sup>*0</sup>(&rarr;K<sub>S</sub>&pi;<sup>0</sup>)&gamma; needs flavour tagging and the decay time (not in this round). SM: S = {cp['S_B0_Kst0gamma_SM']['value']} &plusmn; {cp['S_B0_Kst0gamma_SM']['error']}
({cp['S_B0_Kst0gamma_SM']['source']}); measured: Belle 2005 {cp['S_B0_Kst0gamma_Belle2005']['value']} (+{cp['S_B0_Kst0gamma_Belle2005']['error_up']}/&minus;{cp['S_B0_Kst0gamma_Belle2005']['error_down']}).</li>
<li>Measured direct asymmetry: A<sub>CP</sub>(B&rarr;K<sup>*</sup>&gamma;) = {cp['ACP_B_Kstgamma_Belle2004']['value']} &plusmn; {cp['ACP_B_Kstgamma_Belle2004']['stat']} &plusmn; {cp['ACP_B_Kstgamma_Belle2004']['syst']} ({cp['ACP_B_Kstgamma_Belle2004']['source']}).</li></ul>
<p class="upd">Values and sources: <code>config/radiative_bf_reference.json</code> (<code>flavour_tagging</code>, <code>mixing</code>, <code>cp_observables</code>). Still open: SM predictions of B(B<sub>s</sub>/B<sup>0</sup>&rarr;&gamma;&gamma;) and their CP observables, and the HFLAV A<sub>CP</sub>(K<sup>*0</sup>&gamma;) average.</p>""", anchor="ft")


def inputs(ref, fit):
    m = ref["modes"]
    y = fit["lambda3_arm_narrow"]["yields_fit_range"] if "lambda3_arm_narrow" in fit else fit[next(iter(fit))]["yields_fit_range"]
    bfrows = []
    for k, v in m.items():
        val = (f"({v['value']:.3g} &plusmn; {v['error']:.2g})" if "error" in v else f"{v['value']:.3g}") if "value" in v else \
              (f"&lt; {v['limit']:.2g} (90% CL)" if "limit" in v else f"{v['assumed']:.2g} (assumed)")
        bfrows.append(f"<tr><td>{k.replace('_', ' &rarr; ', 1).replace('_', ' ')}</td><td>{val}</td><td>{v['source']}</td></tr>")
    body = block("Detector and simulation", """<ul>
<li>Key4hep stack 2023-04-08; Pythia 8 Z&rarr;b&#772;b card <code>cards/p8_ee_Zbb_ecm91_EVTGEN.cmd</code> with EvtGen forced decays; Delphes IDEA card <code>cards/card_IDEA.tcl</code>.</li>
<li>ECAL: &sigma;<sub>E</sub> = &radic;((0.005E)<sup>2</sup> + (0.03&radic;E)<sup>2</sup> + 0.002<sup>2</sup>) GeV (|&eta;| &le; 3); 0.02 &times; 0.02 &eta;&ndash;&phi; towers, object direction uniform inside the tower (8.2 mrad effective);
photon and electron efficiency 0 below 2 GeV.</li>
<li>No K/&pi; identification in IDEA Delphes (both mass assignments kept for K<sup>*0</sup>); muons from the Delphes Muon collection (perfect identification).</li>
<li>Caveat: the card fixes <code>RandomSeed 123</code>, so all Delphes chunks share the detector seed.</li></ul>""") + \
        block("Samples", f"""<table><tr><th>sample</th><th>generated</th><th>model</th><th>use</th></tr>
<tr><td>&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma; (HELAMP), PHSP, &Lambda;&eta;, &Lambda;&pi;<sup>0</sup></td><td>4 &times; 10<sup>6</sup></td><td>EvtGen forced, <code>evtgen/Lb2Lambda*.dec</code></td><td>signal, acceptance, feed-down</td></tr>
<tr><td>Winter2023 IDEA Z&rarr;b&#772;b / c&#772;c / s&#772;s</td><td>4.24 / 5.00 / 5.00 &times; 10<sup>8</sup> processed</td><td>central production</td><td>background (Zbb 1163/1200 chunks)</td></tr>
<tr><td>B<sub>s</sub>, B<sup>0</sup>&rarr;&mu;&mu;&gamma;</td><td>10<sup>5</sup> each</td><td>PHSP</td><td>signal (q&sup2; scan, designs)</td></tr>
<tr><td>B<sub>s</sub>, B<sup>0</sup>&rarr;&gamma;&gamma;; B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup></td><td>10<sup>5</sup> each (B<sup>0</sup> modes in production)</td><td>PHSP, &pi;<sup>0</sup>&rarr;&gamma;&gamma; forced</td><td>signal, peaking fakes</td></tr>
<tr><td>B<sub>s</sub>/B<sup>0</sup>&rarr;&pi;<sup>0</sup>&eta;, &eta;&eta;, B<sub>s</sub>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup></td><td>10<sup>3</sup> each (pilot)</td><td>PHSP, forced &gamma;&gamma;</td><td>peaking fakes</td></tr>
<tr><td>B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma;, B<sub>s</sub>&rarr;K&#772;<sup>*0</sup>&gamma;</td><td>10<sup>5</sup> each (in production; 10<sup>3</sup> pilot)</td><td>EvtGen, K<sup>*0</sup>&rarr;K&pi; forced</td><td>signal twins</td></tr></table>
<p class="upd">Stage 0 outputs on <code>/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/</code>; full record of the &Lambda;<sub>b</sub> chain in <code>docs/agents/V5_NOMINAL_CHAIN.md</code>.</p>""") + \
        block("Normalisation", f"""<table><tr><th>quantity</th><th>value</th><th>source</th></tr>
<tr><td>N<sub>Z</sub></td><td>6&times;10<sup>12</sup></td><td>Tera-Z assumption</td></tr>
<tr><td>B(Z&rarr;b&#772;b), c&#772;c, s&#772;s</td><td>0.15, 0.1203, 0.156</td><td><code>config/stage1_v5_weighted_comparison.json</code></td></tr>
<tr><td>f(&Lambda;<sub>b</sub>), f<sub>d</sub>, f<sub>s</sub> per b quark</td><td>0.10, 0.40, 0.10</td><td>repository convention; not re-checked against PDG Z-pole averages</td></tr>
<tr><td>B(&Lambda;&rarr;p&pi;), B(K<sup>*0</sup>&rarr;K<sup>+</sup>&pi;<sup>&minus;</sup>), B(&pi;<sup>0</sup>&rarr;&gamma;&gamma;), B(&eta;&rarr;&gamma;&gamma;)</td><td>0.639, 2/3, 0.988, 0.394</td><td>PDG; isospin for K<sup>*0</sup></td></tr>
<tr><td>B(&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;), &Lambda;&eta;, &Lambda;&pi;<sup>0</sup></td><td>7.1&times;10<sup>&minus;6</sup>, 9.3&times;10<sup>&minus;6</sup>, 1.58&times;10<sup>&minus;8</sup></td><td>LHCb; LHCb 2015 evidence; theory benchmark (not measured)</td></tr>
</table>
<p class="upd">&Lambda;<sub>b</sub> fit range 4.7&ndash;6.5 GeV: S = {y['signal']:,.0f}, combinatorial {y['background_total_conservative']:,.0f}, &Lambda;&eta; {y['feed_down_not_in_model']['lambda_eta']:,.0f}, &Lambda;&pi;<sup>0</sup> {y['feed_down_not_in_model']['lambda_pi0']:,.0f}
(<code>{FIT.relative_to(REPO)}/fit_inputs_summary.json</code>).</p>""") + \
        block("Branching fractions for the B twins", f"""<table><tr><th>mode</th><th>value</th><th>source</th></tr>{''.join(bfrows)}</table>
<p class="upd"><code>config/radiative_bf_reference.json</code>. Limits are PDG 2026 (90% CL); 'assumed' values are not measurements and are scanned.</p>""") + \
        ft_block(ref) + \
        block("Conventions and statistical methods", """<ul>
<li>Candidates are built without MC identity; truth labels are attached afterwards and used only to label, never to select. Both charge conjugates are included.</li>
<li>Efficiencies are per generated decay unless stated; MC counts, events and candidates are counted separately.</li>
<li>&Lambda;<sub>b</sub>: 2D unbinned mass &times; cos&theta;<sub>p</sub> RooFit toy fits (macro of M.-H. Schune), 64&ndash;128 toys per configuration; no systematics.</li>
<li>B twins: expected 95% CL upper limits with the asymptotic CLs (Asimov) approximation; per-design double-sided Crystal Ball signal shapes; flat combinatorial scanned; no systematics.</li>
<li>Perfect charged PID (named scenario, flag <code>charged_pid_flag</code>): each candidate carries <code>pid_ok</code> from the true species of its tracks (p/&pi;, K/&pi;, &mu;/&mu;);
nothing is selected on it in Stage 1. No-PID results use all candidates, perfect-PID results require <code>pid_ok</code> offline. Neutrals and the &Lambda; origin are labelled offline from truth.</li>
<li>Calorimeter designs: truth-level emulation of the candidate photon (<a href="calo_designs.html">calorimeter designs</a>); not a regenerated Delphes sample.</li></ul>""") + \
        block("Known caveats", """<ul>
<li>The residual &Lambda;<sub>b</sub> background with a photon from the &Lambda;<sub>b</sub> and a &Lambda; from a &Sigma;<sup>0</sup> was labelled &Lambda;<sub>b</sub>&rarr;&Sigma;<sup>0</sup>&gamma; in the October material;
<code>evtgen/DECAY.DEC</code> has no such mode, so it is most likely &Lambda;<sub>b</sub>&rarr;&Lambda;(1520)&gamma; or &Lambda;(1670)&gamma; followed by &Lambda;<sup>*</sup>&rarr;&Sigma;<sup>0</sup>&pi;<sup>0</sup> (to be confirmed from the stored ancestry).</li>
<li><code>DECAY.DEC</code> sets B(&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;) = 6.5&times;10<sup>&minus;5</sup>, about 9&times; the measured value; inclusive Zbb is weighted with the generic table.</li>
<li>The October toy outputs were in <code>/tmp</code> and are lost; the &sigma;(&alpha;<sub>&gamma;</sub>) values survive in the slides and frozen JSON summaries.</li></ul>""") + \
        block("Open rechecks", """<ul>
<li>The 2026-11-29 &gamma;&gamma; section quotes an SM B<sub>s</sub>&rarr;&gamma;&gamma; of &asymp;3&times;10<sup>&minus;10</sup>, which looks copied from B<sub>s</sub>&rarr;&mu;&mu;&gamma;; SM predictions are of order 10<sup>&minus;7</sup>&ndash;10<sup>&minus;6</sup>. Needs a cited value; the limit reach assumes 3&times;10<sup>&minus;7</sup> and scans it.</li>
<li>SM B<sub>s</sub>&rarr;&mu;&mu;&gamma; &asymp; 3&times;10<sup>&minus;10</sup> and B<sup>0</sup> &asymp; 5&times;10<sup>&minus;12</sup>: add the citation (arXiv:1712.07926 quoted in the working notes).</li>
<li>Z-pole f<sub>d</sub>, f<sub>s</sub>, f(&Lambda;<sub>b</sub>): repository convention, to check against the PDG/HFLAV Z-pole averages.</li>
<li>The 2026-11-30 design matrix used an IDEA angular term of 7.5 mrad (Gaussian, &ldquo;26 mrad pitch/&radic;12&rdquo;): the Delphes towers are 0.02 rad and the object direction is uniform inside the tower (8.2 mrad effective). That matrix over-smears IDEA; it is superseded by the emulation on <a href="calo_designs.html">calorimeter designs</a>.</li>
<li>LHCb Upgrade II projections (&radic;L scaling) and the GRAiNITA resolution targets are indicative; confirm with the LHCb projections and the ALFA/GRAiNITA group.</li>
<li>&Lambda;<sub>b</sub> residual background ancestry: confirm the &Lambda;<sup>*</sup>&gamma; (not &Sigma;<sup>0</sup>&gamma;) origin from the stored truth.</li></ul>""")
    return page("inputs.html", "Inputs and assumptions", body)


def lb_design_toys():
    t = design_toys()
    if not t:
        return "<p>&sigma;(&alpha;<sub>&gamma;</sub>) per design: in progress.</p>"
    head = "".join(f"<th>{LAB[d]}</th>" for d in t)
    r1 = "".join(f"<td>{t[d]['mean_error']:.5f}</td>" for d in t)
    r2 = "".join(f"<td>{t[d]['mean_fit']:.4f}</td>" for d in t)
    r3 = "".join(f"<td>{t[d]['pull_width']:.2f}</td>" for d in t)
    return (f"<h3>&sigma;(&alpha;<sub>&gamma;</sub>) per calorimeter design (configuration A, &alpha;<sub>&gamma;</sub> = 0.82, 64 toys)</h3>"
            f"<table><tr><th></th>{head}</tr><tr><td>&sigma;(&alpha;<sub>&gamma;</sub>)</td>{r1}</tr><tr><td>&lang;&alpha;&#770;<sub>&gamma;</sub>&rang;</td>{r2}</tr>"
            f"<tr><td>pull width</td>{r3}</tr></table>"
            "<p class='upd'>Per-design signal DSCB (and &Lambda;&eta; shape) refitted on the same 28k held-out candidates (<code>derive_design_inputs.py</code>); combinatorial, acceptance and BDT nominal; &Lambda;&eta; not in configuration A.</p>")


def lb_page(fom, fit, scale, cal, cal_v3):
    c = fom["scenarios"]["lambda3_arm_narrow"]["chosen_on_validation"]; t = c["test"]
    y = fit["lambda3_arm_narrow"]["yields_fit_range"]
    srows = "".join(f"<tr><td>{p['k']:g}</td><td>{6 * p['k']:g}</td><td>{p['sigma']:.4f}</td><td>{100 * p['sigma'] / p['generated']:.2f}%</td></tr>" for p in scale)
    wl = cal["modes"]["lb2lgamma"]["designs"]
    wrow = "".join(f"<td>{mev(wl[d]['width_gev'])}</td>" for d in ["nominal"] + MAIN)
    whead = "".join(f"<th>{LAB[d]}</th>" for d in ["nominal"] + MAIN)
    body = (block("Question", "<p>How precisely can FCC-ee measure the photon polarisation &alpha;<sub>&gamma;</sub> in &Lambda;<sub>b</sub>&rarr;&Lambda;(&rarr;p&pi;)&gamma; from the proton helicity angle cos&theta;<sub>p</sub>, and how does the calorimeter change it?</p>")
            + block("Inputs", '<p>Forced &Lambda;<sub>b</sub> samples (HELAMP signal, PHSP acceptance, &Lambda;&eta;, &Lambda;&pi;<sup>0</sup>; 10<sup>6</sup> each) and Winter2023 Z&rarr;b&#772;b, c&#772;c, s&#772;s; normalisation and branching fractions on <a href="inputs.html">inputs</a>.</p>')
            + block("Method", """<ol><li>Stage 1 v5: &Lambda;&rarr;p&pi; displaced vertex, &Lambda; window &plusmn;12.5 MeV, photon, E(&Lambda;<sub>b</sub>) &ge; 10.5 GeV, Weaver flavour tagging of the two jets.</li>
<li>Stage 2: XGBoost BDT, 27 features, physically weighted Zbb+Zcc+Zss, event-hash split 30/35/35, test AUC 0.99976.</li>
<li>Working point on validation, quoted on test: S/&radic;(S+B) in 5.4&ndash;5.9 GeV &rarr; BDT &gt; 0.99684, |&Delta;m(p&pi;)| &le; 3 MeV, narrow Armenteros K<sup>0</sup><sub>S</sub> veto.</li>
<li>Toys: signal DSCB &times; (1 &minus; &alpha;<sub>&gamma;</sub>&alpha;<sub>&Lambda;</sub>cos&theta;<sub>p</sub>) &times; PHSP acceptance; combinatorial exponential &times; poly4; &Lambda;&eta; feed-down as a third component.</li></ol>""")
            + block("Results", f"""<table><tr><th>test partition, 5.4&ndash;5.9 GeV</th><th>signal</th><th>Zbb</th><th>Zcc</th><th>Zss</th></tr>
<tr><td>expected (N<sub>Z</sub>=6&times;10<sup>12</sup>)</td><td>{t['signal']['expected']:,.0f}</td><td>{t['zbb']['expected']:,.0f}</td><td>{t['zcc']['expected']:,.0f}</td><td>{t['zss']['conservative']:,.0f} (floor)</td></tr>
<tr><td>raw MC rows</td><td>{t['signal']['raw']:,}</td><td>{t['zbb']['raw']}</td><td>{t['zcc']['raw']}</td><td>{t['zss']['raw']}</td></tr></table>
<p>Signal efficiency per generated decay {c['signal_efficiency_per_generated_decay']:.3f}; FoM {c['test_fom_conservative']:.0f} (test, 3-event floor), {c['test_fom_conservative_with_feeddown']:.0f} with feed-down.
Fit range 4.7&ndash;6.5 GeV: S {y['signal']:,.0f}, combinatorial {y['background_total_conservative']:,.0f}, &Lambda;&eta; {y['feed_down_not_in_model']['lambda_eta']:,.0f}.</p>
<ul><li><b>&sigma;(&alpha;<sub>&gamma;</sub>) = 0.0042</b> (0.51%) at the LHCb value &alpha;<sub>&gamma;</sub> = 0.82, 64 toys, pulls 1.06 &plusmn; 0.09; 0.0043 with the combinatorial angle and signal mass/width also floating;
0.0044&ndash;0.0040 for generated &alpha;<sub>&gamma;</sub> from 0 to 1.</li>
<li><b>&Lambda;&eta; feed-down</b>: ignoring it biases &alpha;<sub>&gamma;</sub> by &minus;0.050 (&asymp;12&sigma;); as a fitted component the bias vanishes and &sigma; rises to 0.0044 (128 toys per configuration).</li></ul>
<table><tr><th>dataset scale k</th><th>N<sub>Z</sub> [10<sup>12</sup>]</th><th>&sigma;(&alpha;<sub>&gamma;</sub>)</th><th>relative</th></tr>{srows}</table>
{img('plots/lb/fom_lambda3_arm_narrow_mass_with_feeddown.png', 'Expected m(p&pi;&gamma;) at the working point, with feed-down.', 760)}
{img('plots/lb/toy_fit_example.png', 'One toy fit at &alpha;<sub>&gamma;</sub> = 0.82.', 900)}
{img('plots/lb/sigma_vs_dataset_size.png', '&sigma;(&alpha;<sub>&gamma;</sub>) against dataset size: 1/&radic;N<sub>Z</sub>.', 640)}
{img('plots/lb/feeddown_model_components.png', 'Toy model with the &Lambda;&eta; feed-down component.', 900)}
<h3>Per calorimeter design (signal width, IQR/1.35 in MeV)</h3><table><tr>{whead}</tr><tr>{wrow}</tr></table>
{lb_design_toys()}
<p>Details on <a href="calo_designs.html">calorimeter designs</a>.</p>""")
            + block("Assumptions and limitations", """<ul><li>Statistical precision only; the same PDF generates and fits the toys (no mis-modelling test); shapes fixed.</li>
<li>Zcc and Zss in the signal window rest on 3 and 1 raw MC rows (3-event floor); Zbb is 1163/1200 chunks.</li>
<li>The signal DSCB describes the selected peak only approximately (&chi;<sup>2</sup>/ndf &asymp; 40); &Lambda;<sub>b</sub> and anti-&Lambda;<sub>b</sub> merged; &alpha;<sub>&Lambda;</sub> = 0.754 in the fit PDF.</li>
<li>Residual-background label: see the caveat on <a href="inputs.html">inputs</a> (&Lambda;<sup>*</sup>&gamma;, not &Sigma;<sup>0</sup>&gamma;).</li></ul>""")
            + v3_block(cal_v3, "lb2lgamma", "plots/calov3/lb_signal_designs.png", "&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma; 100k v3 signal per design.")
            + block("Reproduce", f"""<pre>scripts/fccstudy.py config/studies/lbgamma_v5_production.yaml yields          # reproduces the yields above
rootfit_mh/studies/fccee_v5_shapes/README.md                                  # fit inputs, toys, feed-down</pre>
<p class="upd">Numbers: <code>{(STRAT / 'fom_scan_20261007.json').relative_to(REPO)}</code>, <code>{FIT.relative_to(REPO)}/fit_inputs_summary.json</code>,
<code>{(TALK / 'figures/sigma_vs_dataset_size.json').relative_to(REPO)}</code>, slides <a href="slides/lb2lgamma_v5_sensitivity_20261007.pdf">2026-10-07</a>; chain record <code>docs/agents/V5_NOMINAL_CHAIN.md</code>.</p>""")
            + block("Status", '<p><span class="tag done">frozen</span> v5 result (2026-10-07). <span class="tag run">in progress</span> per-design sensitivity, Zbb reprocessing per design.</p>'))
    return page("lb2lgamma.html", "&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma; photon polarisation", body)


def sep_table(cal, pair):
    sp = cal.get(f"separation_{pair}")
    if not sp:
        return "<p><i>pending</i></p>"
    head = "".join(f"<th>{LAB[d]}</th>" for d in ["nominal"] + MAIN)
    r1 = "".join(f"<td>{sp[d]['nsigma']:.2f}</td>" for d in ["nominal"] + MAIN)
    r2 = "".join(f"<td>{sp[d]['bs_in_bs_window']:.2f}</td>" for d in ["nominal"] + MAIN)
    r3 = "".join(f"<td>{sp[d]['b0_in_bs_window']:.2f}</td>" for d in ["nominal"] + MAIN)
    return (f"<table><tr><th></th>{head}</tr><tr><td>&Delta;&mu;/&sigma;&#772;</td>{r1}</tr><tr><td>B<sub>s</sub> in &plusmn;44 MeV</td>{r2}</tr>"
            f"<tr><td>B<sup>0</sup> in the B<sub>s</sub> window</td>{r3}</tr></table>")


def limit_table(lr, pair, twin):
    p = lr.get("pairs", {}).get(pair)
    if not p:
        return "<p><i>pending</i></p>"
    head = "".join(f"<th>{LAB[d]}</th>" for d in ["nominal"] + MAIN)
    rows = []
    for f in (1.0, 100.0, 1e4):
        rows.append(f"<tr><td>flat {f:g} / 100 MeV</td>" + "".join(
            f"<td>{sci({x['flat_per_100mev']: x for x in p['designs'][d]['scan'][twin]}[f]['ul_bf'])}</td>" for d in ["nominal"] + MAIN) + "</tr>")
    eff = "".join(f"<td>{100 * p['designs'][d]['eff_rare']:.0f}%</td>" for d in ["nominal"] + MAIN)
    return f"<table><tr><th>expected 95% CL UL</th>{head}</tr><tr><td>rare-mode efficiency</td>{eff}</tr>{''.join(rows)}</table>"


def source_note(cal, modes):
    out = []
    for m in modes:
        s = cal["modes"].get(m, {}).get("source")
        if s:
            st = s.get("study", "")
            out.append(f"{m}: {'100k' if '100k' in st else '1k pilot'}, {s.get('candidates', 0):,} truth-matched candidates")
    return "; ".join(out)


def sm_reach_block(sm):
    """Compact provenance block; the per-design result lives in feasibility_block."""
    if not sm:
        return ""
    inp = sm["inputs"]
    zqq = inp.get("zqq_effective_events", {})
    ev = inp["meta"]["events"]; w = inp.get("zqq_weight_per_candidate", {})
    raw_zbb = ev['zbb_slice|zbb'] + ev['zbb_soft|zbb']
    counts = (f"Zbb {raw_zbb:,} raw input events ({ev['zbb_slice|zbb']:,} slice + {ev['zbb_soft|zbb']:,} soft), "
              f"{inp['zbb_effective_events']:,.0f} effective normalisation events (soft + 0.25 &times; slice test split); "
              f"Zcc {zqq.get('zcc', 0):,}, Zss {zqq.get('zss', 0):,}, Zud {zqq.get('zud', 0):,}; "
              f"weights per candidate: Zbb {inp['zbb_weight_per_candidate']:.2e}, "
              + ", ".join(f"{k} {v:.2e}" for k, v in w.items()))
    return block("Frozen SM-reach fit: background composition and bookkeeping (2026-12-10)",
                 "<p>Binned Poisson fit in m(&gamma;&gamma;) = 4.6&ndash;6.0 GeV: B<sup>0</sup>&rarr;&gamma;&gamma; (SM 1.35&times;10<sup>&minus;8</sup>), "
                 "B<sub>s</sub>&rarr;&gamma;&gamma; (2.96&times;10<sup>&minus;7</sup>), fixed B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> fakes and measured inclusive Z&rarr;qq&#772; "
                 "background (one weighted exponential per flavour, total normalisation free). BDT cut chosen per design on the B<sup>0</sup> significance with the named veto. "
                 "The per-design result and the interpretation are in <a href='#feasibility'>B<sup>0</sup>&rarr;&gamma;&gamma; feasibility</a> below.</p>"
                 + img("plots/gg/gg_sm_reach.png", "Frozen expected &gamma;&gamma; reach per design with measured Z&rarr;bb, cc, ss, ud backgrounds.", 980)
                 + "<p>Z&rarr;ud dominates the expected background. The Z&rarr;bb-only collection gives 24.9/43.1 for best at its own best cut (0.9998): "
                   "the light flavours change the physics conclusion and must stay in the reference background. Tight-cut shapes have few raw events per flavour, "
                   "so the extrapolation carries an unquantified MC-shape uncertainty.</p>"
                 + f"<p class='upd'>Inputs: {counts}. B(Z&rarr;cc) = 0.1203, B(Z&rarr;ss) = 0.156, B(Z&rarr;ud) = 0.272 (uubar + ddbar, equal-down-type assumption). "
                   "Frozen <code>docs/data/gg_sm_reach_20261210.json</code>; Zbb-only comparison "
                   "<code>docs/data/gg_sm_reach_comparison_20261210.json</code>; review <code>docs/GG_SM_REACH_REVIEW_2026-12-10.md</code>. "
                   "Veto: <code>pi0_0p2_eta_1p0</code>; light-flavour veto efficiency is assumed equal to Zbb by factorisation.</p>")


def feasibility_block(sm, cal_v3, feas):
    """Accessible B0/Bs -> gamma gamma method, weights and per-design answer."""
    if not sm:
        return ""
    designs = ["nominal"] + MAIN
    fk = cal_v3["bd2pi0pi0_fake_rate_per_generated"]
    sep = cal_v3["separation_gammagamma"]
    rows = []
    for d in designs:
        r = sm["designs"][d]
        c = r["best_cut_B0"]; cut = r["cuts"][str(c)]
        n = cut["none"]; v = cut["pi0_0p2_eta_1p0"]
        width = 1000 * cal_v3["modes"]["bd2gammagamma"]["designs"][d]["width_gev"]
        rows.append(
            f"<tr><td>{LAB.get(d, d)}</td><td>{c:g}</td><td>{width:.1f}</td><td>{sep[d]['nsigma']:.2f}</td>"
            f"<td>{cut['info']['bd2gammagamma']['sigma_mev']:.1f}</td><td>{n['Z_B0']:.3f}</td><td>{v['Z_B0']:.3f}</td>"
            f"<td>{sci(v['ul_bf_B0'])}</td><td>{100 * v['rel_prec']['Bs']:.1f}%</td></tr>")
    reach_table = ("<table><tr><th>design</th><th>BDT cut</th><th>B<sup>0</sup> width<br>(IQR/1.35) [MeV]</th>"
                   "<th>B<sub>s</sub>/B<sup>0</sup> separation [&Delta;&mu;/&sigma;&#772;]</th><th>DSCB &sigma; [MeV]</th>"
                   "<th>Z(B<sup>0</sup>), no veto</th><th>Z(B<sup>0</sup>), veto</th><th>expected B<sup>0</sup> UL, veto</th>"
                   "<th>&sigma;(B<sub>s</sub>)/B<sub>s</sub>, veto</th></tr>" + "".join(rows) + "</table>")
    fake_table = ("<table><tr><th>B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> diagnostic</th>" + "".join(f"<th>{LAB[d]}</th>" for d in designs) + "</tr>"
                  "<tr><td>in B<sub>s</sub> window (&plusmn;100 MeV)</td>" + "".join(f"<td>{100 * fk['designs'][d]['bs_window']:.3f}%</td>" for d in designs) + "</tr>"
                  "<tr><td>in B<sup>0</sup> window</td>" + "".join(f"<td>{100 * fk['designs'][d]['b0_window']:.3f}%</td>" for d in designs) + "</tr></table>")
    veto_rows = []
    for d in designs:
        v = feas["veto_kept"][d]
        veto_rows.append(f"<tr><td>{LAB.get(d, d)}</td><td>{v['B0']:.4f}</td><td>{v['Bs']:.4f}</td><td>{v['Zbb']:.4f}</td></tr>")
    veto_table = ("<table><tr><th>design</th><th>B<sup>0</sup> kept (measured)</th><th>B<sub>s</sub> kept (measured)</th>"
                  "<th>Zbb kept (measured) = assumed Zcc/Zss/Zud</th></tr>" + "".join(veto_rows) + "</table>")
    best = sm["designs"]["best"]
    b9999 = best["cuts"]["0.9999"]["info"]["zbb"]
    b99995 = best["cuts"]["0.99995"]["info"]["zbb"]
    zraw = ", ".join(f"{f} {b9999['raw_by_flavour'][f]}" for f in ("zbb", "zcc", "zss", "zud"))
    zexp = ", ".join(f"{f} {b9999['expected_by_flavour'][f]/1e6:.3f}M" for f in ("zbb", "zcc", "zss", "zud"))
    zraw2 = ", ".join(f"{f} {b99995['raw_by_flavour'][f]}" for f in ("zbb", "zcc", "zss", "zud"))
    zexp2 = ", ".join(f"{f} {b99995['expected_by_flavour'][f]/1e6:.3f}M" for f in ("zbb", "zcc", "zss", "zud"))
    return block("B<sup>0</sup>&rarr;&gamma;&gamma; feasibility: full method and answer (100k v3, 2026-12-11)",
                 "<p class='note'><b>Expected Asimov discovery significance, not an observation.</b> Under the frozen full-background model, "
                 "only the idealised <b>best</b> design crosses the 5&sigma; benchmark: <b>5.89</b> with the named &pi;<sup>0</sup>/&eta; veto scenario. "
                 "IDEA crystal is nearest at <b>4.73</b>. Without the veto no design reaches 5&sigma; (best 3.13). This is not by itself proof of a feasible measurement.</p>"
                 + img("plots/gg/gg_feas_significance_scan.png", "Expected Asimov B0 discovery significance versus BDT cut per design, with and without the veto.", 1100)
                 + "<h3>Per-design answer at each selected BDT working point</h3>" + reach_table
                 + "<p>DSCB &sigma; is the Gaussian-core width in the frozen fit; the IQR/1.35 column is the v3 summary diagnostic. "
                   "Only the best design crosses 5&sigma;, and only with the veto. The best-design vetoed expected 95% CL upper limit is 4.49&times;10<sup>&minus;9</sup>. "
                   "All selected profile fits converged; no systematics are included.</p>"
                 + "<h3>Samples and denominators</h3>"
                 + "<ol><li><b>Forced 100k v3 signal and feed-down</b>: 100 files each of B<sub>s</sub>&rarr;&gamma;&gamma;, B<sup>0</sup>&rarr;&gamma;&gamma; and B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> "
                   "(both &pi;<sup>0</sup>&rarr;&gamma;&gamma; forced); denominator = 100,000 generated decays per mode, numerator = distinct (file,event entry) pairs after the actual BDT and fit-range requirements. "
                   "The BDT uses this same production for training: not an independent signal test.</li>"
                 + "<li><b>Inclusive Z&rarr;qq&#772;</b>: Zbb central 43,959,184 slice events + 394,779,453 soft events, Zcc/Zss/Zud 500 central files per flavour "
                   "(49,963,005 / 49,863,503 / 49,824,226 processed events). Slice = files 0&ndash;439, test split only, weight &times;4; other samples = BDT &gt;0.05 storage with weight &times;1.</li>"
                 + "<li><b>Collected candidate rows</b>: 1,330,816 before analysis requirements; 90,849 B<sup>0</sup>, 90,276 B<sub>s</sub>, 33,476 &pi;<sup>0</sup>&pi;<sup>0</sup>, "
                   "211,231 Zbb, 226,349 Zcc, 303,342 Zss and 508,221 Zud. Candidate rows, candidate-bearing events, truth-matched candidates, generated decays and expected physical yields are distinct.</li></ol>"
                 + "<h3>Candidate construction, truth and calorimeter scenarios</h3>"
                 + "<p>Two Delphes Photon objects in the same original-thrust hemisphere, 4.0&ndash;6.5 GeV storage (4.6&ndash;6.0 GeV fit), perfect photon ID and no misID yet. "
                   "Candidate construction precedes truth labelling; |parent PDG| = 511/531 is attached afterwards for efficiency and composition only, never as an observable cut. "
                   "No decay vertex, &pi;<sup>0</sup>/&eta; mass, opening angle, merged-cluster flag or veto enters the candidate definition.</p>"
                 + "<p>The nominal 25-input BDT has photon energies/angles, isolation, event balance, hemisphere multiplicities and ten associated/other-jet Weaver scores. "
                   "<b>There is no explicit b-jet requirement or rectangular b-tag veto</b>: the scores are BDT inputs and the classifier was trained against Z&rarr;bb candidates only, "
                   "so Z&rarr;cc/ss/ud are not removed as b-tagged. It has no candidate mass, no explicit &pi;<sup>0</sup>&rarr;&gamma;&gamma;/&gamma; classifier and is not retrained per design; the fake-Z mass shape stays nominal for every design. "
                   "Per-design effects instead come from truth-level ECAL emulation: own-parent photon/sibling merging, one energy smearing, energy-weighted direction or uniform tower position, "
                   "2 GeV cluster threshold and the resolved partner cluster for veto studies. It is not regenerated Delphes.</p>"
                 + img("plots/gg/gg_feas_mass_and_fakes.png", "v3 100k mass widths, B_s/B0 separation and pi0pi0 fake diagnostic per design.", 1100)
                 + "<h3>B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> fakes and the rest of the fit</h3>"
                 + fake_table
                 + f"<p class='upd'>v3 100k: {fk['generated']:,} generated B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> decays, both &pi;<sup>0</sup>&rarr;&gamma;&gamma; forced. Fraction with at least one candidate in the stated &plusmn;100 MeV window, before the BDT; not the fit-yield denominator. "
                   "The older v1 1k tables remain below as frozen history and are not the current result.</p>"
                 + "<p>Fit components: 70-bin Poisson fit with 20 MeV bins over 4.6&ndash;6.0 GeV; per-design DSCB B<sup>0</sup>/B<sub>s</sub> shapes (internal 5 MeV fit bins, 1 MeV integration grid), KDE &pi;<sup>0</sup>&pi;<sup>0</sup> shape, and one weighted exponential per measured Z flavour. "
                   "B<sup>0</sup>, B<sub>s</sub> and total Z normalisations float; &pi;<sup>0</sup>&pi;<sup>0</sup> is <b>fixed</b>. The profile likelihood gives expected Z = &radic;(2&Delta;NLL), the Fisher matrix the yield precision, "
                   "and the B<sup>0</sup> limit is the expected 95% CL bound with its yield set to zero. The BDT cut is selected per design on Z(B<sup>0</sup>) with the veto.</p>"
                 + "<p>The inclusive Z collections include other radiative B-hadron fakes insofar as they occur; there is no separate exhaustive physics-cocktail decomposition, no photon-misID scenario and no non-Z background set. "
                   "Forced &pi;<sup>0</sup>&pi;<sup>0</sup> counts are not an inclusive Z&rarr;bb yield.</p>"
                 + img("plots/gg/gg_feas_component_yields.png", "Expected physical component yields and significance at the selected BDT points.", 1100)
                 + "<h3>Physical normalisation and MC weights</h3>"
                 + "<p>N<sub>Z</sub> = 6&times;10<sup>12</sup>; B(Z&rarr;bb/cc/ss/ud) = 0.15 / 0.1203 / 0.156 / 0.272. Repository conventions f<sub>d</sub> = 0.4, f<sub>s</sub> = 0.1 and two b hadrons per Z&rarr;bb give "
                   "N(B<sup>0</sup>) = 7.2&times;10<sup>11</sup>, N(B<sub>s</sub>) = 1.8&times;10<sup>11</sup>. Assumed B(B<sup>0</sup>&rarr;&gamma;&gamma;) = 1.352&times;10<sup>&minus;8</sup>, "
                   "B(B<sub>s</sub>&rarr;&gamma;&gamma;) = 2.964&times;10<sup>&minus;7</sup>. Z&rarr;ud combines uubar + ddbar under the equal-down-type assumption; Z&rarr;ss uses the corresponding convention, not a strange-only measurement.</p>"
                 + "<p>For &pi;<sup>0</sup>&pi;<sup>0</sup>, B(B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup>) = 1.46&times;10<sup>&minus;6</sup> and B(&pi;<sup>0</sup>&rarr;&gamma;&gamma;) = 0.98823, so the effective product is 1.425833858&times;10<sup>&minus;6</sup>. "
                   "Expected yield = N(B<sup>0</sup>) &times; product &times; distinct accepted event pairs / 100,000 generated. This yield is fixed in the fit and is not scaled by the veto.</p>"
                 + "<p>Zbb effective normalisation = 394,779,453 soft + 0.25 &times; 43,959,184 slice = 405,769,249; w<sub>bb</sub> = 9&times;10<sup>11</sup> / 405,769,249 = 2218.009 per candidate. "
                   "Slice candidates get 4w<sub>bb</sub> = 8872.038. Zcc/Zss/Zud weights are 14,446.689 / 18,771.244 / 32,755.150. Expected flavour yield at a cut = raw surviving rows in the fit range &times; weight. "
                   "The total Z normalisation then floats.</p>"
                 + img("plots/gg/gg_feas_zflavour.png", "Raw and expected Z-flavour composition at BDT 0.9999 and 0.99995.", 1050)
                 + f"<p>At BDT 0.9999: raw {zraw}; expected {zexp}. At 0.99995: raw {zraw2}; expected {zexp2}. Z&rarr;ud dominates. "
                   "The 0.99998 point is MC-limited and is not a working point.</p>"
                 + "<h3>Named &pi;<sup>0</sup>/&eta; veto scenario and factorisation</h3>"
                 + "<p><code>pi0_0p2_eta_1p0</code> means a resolved partner cluster with mass in the &pi;<sup>0</sup> window and E &gt; 0.2 GeV, or the &eta; window and E &gt; 1.0 GeV. "
                   "Signal and Zbb efficiencies are measured; Zcc/Zss/Zud are assumed equal to Zbb. Factors are measured at BDT &gt; 0.4 and factorised to the tighter selected cut. "
                   "Only B<sup>0</sup>, B<sub>s</sub> and total Z are scaled; &pi;<sup>0</sup>&pi;<sup>0</sup> stays exactly unchanged. PI endorsement is pending.</p>"
                 + veto_table
                 + img("plots/gg/gg_feas_veto_factors.png", "Measured veto scale factors and net significance gain per design.", 1050)
                 + "<h3>Interpretation and PI decision</h3>"
                 + "<p>Fine energy and angular resolution separates the twin peaks, reduces the high-mass background under B<sup>0</sup>, and resolves the soft partner of fake &pi;<sup>0</sup>/&eta; photons. "
                   "The veto improves significance because fake rejection outweighs signal loss. CLD shows why granularity alone is insufficient: its stochastic term and broad response leave it near 1&sigma;. "
                   "No design reaches 5&sigma; without the veto.</p>"
                 + "<p class='warn'>Before a measurement proposal: direct light-flavour veto measurement or endorsement of factorisation; larger tight-cut background MC and shape-uncertainty treatment; independent signal production; "
                   "per-design fake-shape strategy; defined cluster builder with resource estimate and acceptance criteria; systematics, fit-model, photon-misID and non-Z background studies. "
                   "A larger Zbb cluster-prototype run is not justified without those definitions. See <code>docs/GG_B0_FEASIBILITY_REVIEW_2026-12-11.md</code>.</p>"
                 + "<p class='upd'>Review deck: <a href='slides/b0_gammagamma_feasibility_20261211.pdf'>B<sup>0</sup>/B<sub>s</sub>&rarr;&gamma;&gamma; feasibility, 2026-12-11</a> (PDF). "
                   "Figures generated from the frozen JSON by <code>studies/calo_designs/gg_b0_feasibility.py</code>; full method, source hashes and reproduction in the deck README. "
                   "No generation, reconstruction, BDT training, veto measurement or frozen reach fit was rerun.</p>", anchor="feasibility")


def gg_page(orig, cal, lr, ref, cal_v3, lr_v3, sm, feas):
    body = (block("Question", "<p>Can FCC-ee separate B<sub>s</sub>&rarr;&gamma;&gamma; from B<sup>0</sup>&rarr;&gamma;&gamma; (87 MeV apart), how far below the current limits can it go, and how much do merged &pi;<sup>0</sup> from B&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> pollute the peaks, per calorimeter design?</p>")
            + block("Inputs", '<p>Forced PHSP B<sub>s</sub>&rarr;&gamma;&gamma; (10<sup>5</sup>), B<sup>0</sup>&rarr;&gamma;&gamma;, B<sup>0</sup>/B<sub>s</sub>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup>, &pi;<sup>0</sup>&eta;, &eta;&eta; (&pi;<sup>0</sup>/&eta; forced to &gamma;&gamma;); branching fractions on <a href="inputs.html">inputs</a>.</p>')
            + block("First look (2026-11-29)", '<p class="warn">Correction: the SM value quoted below for B<sub>s</sub>&rarr;&gamma;&gamma; (&asymp;3&times;10<sup>&minus;10</sup>) appears copied from B<sub>s</sub>&rarr;&mu;&mu;&gamma;; SM predictions are of order 10<sup>&minus;7</sup>&ndash;10<sup>&minus;6</sup> (to cite, see <a href="inputs.html">open rechecks</a>). The current limits are B<sub>s</sub>&rarr;&gamma;&gamma; &lt; 3.1&times;10<sup>&minus;6</sup> and B<sup>0</sup>&rarr;&gamma;&gamma; &lt; 6.4&times;10<sup>&minus;8</sup> (PDG 2026).</p>' + orig.get("7b", "").split("</h2>", 1)[-1])
            + block("CP measurements", '<p class="note">B&rarr;&gamma;&gamma; has no decay vertex, so no decay time: B<sub>s</sub>&rarr;&gamma;&gamma; CP asymmetries are washed out by the fast B<sub>s</sub> oscillation (dilution 0.0014); '
                    'only B<sup>0</sup>&rarr;&gamma;&gamma; keeps a time-integrated flavour-tagged asymmetry (dilution 0.63), with &epsilon;<sub>eff</sub> = 23.6% (baseline) to 50%. See <a href="inputs.html#ft">flavour tagging</a>.</p>')
            + block("Method", "<p>Diphoton candidates in the same hemisphere; each photon rebuilt per design with the calorimeter emulation (merged &pi;<sup>0</sup> included). Limit: binned two-peak fit with the twin mode, B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> fakes (PDG rate) and a flat combinatorial; asymptotic CLs.</p>")
            + block("Frozen v1 results (2026-12-05; historical)", f"<h3>Separation</h3>{sep_table(cal, 'gammagamma')}" + img("plots/calo/gammagamma_bs_b0_designs.png", "Frozen v1 B<sub>s</sub> and B<sup>0</sup> peaks per design, unit-normalised.", 980)
                    + "<h3>Limit reach on B(B<sup>0</sup>&rarr;&gamma;&gamma;)</h3><p>B<sub>s</sub>&rarr;&gamma;&gamma; at an assumed 3&times;10<sup>&minus;7</sup>; current limit &lt; 6.4&times;10<sup>&minus;8</sup> (PDG 2026, 90% CL).</p>"
                    + limit_table(lr, "gammagamma", "3e-07") + img("plots/calo/limit_reach_gammagamma.png", "Frozen v1 expected limit vs flat background; B<sub>s</sub> yield precision.", 980)
                    + f"<p class='upd'>Frozen v1 samples: {source_note(cal, ['bs2gammagamma', 'bd2gammagamma'])}. The v1 flat-combinatorial limit scan is historical; the full measured-background answer is in the feasibility section.</p>")
            + sm_reach_block(sm)
            + feasibility_block(sm, cal_v3, feas)
            + v3_block(cal_v3, "bs2gammagamma", "plots/calov3/gammagamma_bs_b0_designs.png", "B<sub>s</sub> and B<sup>0</sup>&rarr;&gamma;&gamma; 100k v3 signal per design.")
            + v3_limit_block(lr_v3, "gammagamma", "3e-07", "plots/calov3/limit_reach_gammagamma.png", "v3 100k expected limit vs flat background; B<sub>s</sub> yield precision.")
            + block("Assumptions and limitations", "<ul><li>PHSP decays; the limit-reach scan above has no BDT and a flat combinatorial; the SM reach block uses the measured Z&rarr;qq&#772; background with the per-mode BDT.</li><li>BDT inputs and the fake background mass are nominal Delphes for every design. The BDT uses associated/opposite-jet flavour tags and opposite-hemisphere activity, but no explicit &pi;<sup>0</sup>/&gamma; classifier or &pi;<sup>0</sup>-mass input.</li><li>Per-design energy/angular resolution and granularity determine merged versus resolved &pi;<sup>0</sup> topology, the signal mass shapes and efficiencies, and the measured &pi;<sup>0</sup>/&eta; veto factors. The &pi;<sup>0</sup>/&eta; veto on Z&rarr;cc/ss/ud is assumed to equal the measured Z&rarr;bb efficiency (factorisation, not measured); veto factors measured at BDT &gt; 0.4 are factorised to the tighter working points.</li><li>No systematics; shapes assumed known; emulation is truth-level, not a regenerated Delphes sample.</li></ul>")
            + block("Reproduce", """<pre>myenv/run python studies/calo_designs/gg_sm_reach.py collect --zqq --out /tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet --workers 24
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 myenv/run python studies/calo_designs/gg_sm_reach.py analyze --cands /tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet --out docs/data/gg_sm_reach_20261210.json --fig studies/calo_designs/figures/gg_sm_reach.png
# Zbb-only comparison: collect without --zqq into cands.parquet, then the same analyze command with --cands cands.parquet
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 myenv/run python studies/calo_designs/gg_sm_reach.py analyze --cands /tmp/rquaglia@cern.ch/gg_sm_reach/cands.parquet --out /tmp/rquaglia@cern.ch/gg_sm_reach/zbb_only_20261210.json --fig /tmp/rquaglia@cern.ch/gg_sm_reach/zbb_only_20261210.png
 bash presentations/calo_designs_20261205/build.sh     # v1 signal_designs.py, limit_reach.py, deck
 tools/radiative_site/build_site.py</pre>""")
            + block("Status", '<p><span class="tag run">in progress</span> B<sup>0</sup>&rarr;&gamma;&gamma; and &pi;<sup>0</sup>&pi;<sup>0</sup> at 10<sup>5</sup>; v3 100k shapes and limit reach done; SM reach with measured Z&rarr;bb/cc/ss/ud backgrounds done 2026-12-10. Named veto scenario <code>pi0_0p2_eta_1p0</code> (signal and Z&rarr;bb measured; light-flavour efficiency assumed equal to Z&rarr;bb); PI endorsement pending.</p>'))
    return page("bgammagamma.html", "B<sub>s</sub> vs B<sup>0</sup>&rarr;&gamma;&gamma;", body)


def pid_block():
    p = pid_summary()
    rows = []
    for key, lab in (("pid_pilot_kst/bd2kstgamma", "B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma;"), ("pid_pilot_kst/bs2kstgamma", "B<sub>s</sub>&rarr;K&#772;<sup>*0</sup>&gamma;"),
                     ("pid_pilot_kst/zbb", "Z&rarr;b&#772;b (K<sup>*</sup>&gamma; selection)"), ("pid_pilot_lb/signal_physics", "&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;"),
                     ("pid_pilot_mumu/bs2mumugamma", "B<sub>s</sub>&rarr;&mu;&mu;&gamma;")):
        v = p.get(key)
        if not v:
            continue
        sig = f"{v['events_truth_matched_pid_ok']}/{v['events_truth_matched']}" if v["events_truth_matched"] else "&ndash;"
        rows.append(f"<tr><td>{lab}</td><td>{v['candidates']}</td><td>{100 * v['pid_ok_fraction']:.0f}%</td><td>{sig}</td>"
                    f"<td>{v['nonmatched_5_6']} &rarr; {v['nonmatched_5_6_pid_ok']}</td></tr>")
    if not rows:
        return ""
    return block("Perfect charged PID scenario (1k pilots)", "<table><tr><th>sample</th><th>candidates</th><th>pid_ok</th><th>signal events kept</th>"
                 "<th>non-matched in 5&ndash;6 GeV: all &rarr; pid_ok</th></tr>" + "".join(rows) + "</table>"
                 "<p>Without PID about a quarter of the matched K<sup>*0</sup>&gamma; candidates carry the swapped K/&pi; assignment; perfect PID keeps 98% of the signal events and removes "
                 "~85% of the Z&rarr;b&#772;b fakes in the K<sup>*</sup>&gamma; selection (1k-event pilot). Muons already come from the Delphes Muon collection (truth-based).</p>"
                 "<p class='upd'><code>config/studies/pid_pilot_*.yaml</code> &rarr; <code>studies/calo_designs/pid_pilot_summary.py</code>.</p>")


def kst_page(cal, lr, ref, cal_v3, lr_v3):
    k_twin = f"{ref['modes']['B0_Kst0gamma']['value']:.3g}"
    body = (block("Question", "<p>Can FCC-ee isolate the b&rarr;d mode B<sub>s</sub>&rarr;K&#772;<sup>*0</sup>&gamma; next to the ~30&times; more abundant B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma;, per calorimeter design, and what does it give for the ratio, A<sub>CP</sub> and polarisation observables?</p>")
            + block("Inputs", '<p>Forced B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma; and B<sub>s</sub>&rarr;K&#772;<sup>*0</sup>&gamma; (K<sup>*0</sup>&rarr;K&pi; forced); B(B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma;) = 4.21&times;10<sup>&minus;5</sup> (PDG 2026); B<sub>s</sub>&rarr;K&#772;<sup>*0</sup>&gamma; not in PDG 2026, U-spin estimate ~1.5&times;10<sup>&minus;6</sup> (assumption).</p>')
            + block("CP measurements", '<p class="note">B<sup>0</sup>&rarr;K<sup>*0</sup>(&rarr;K<sup>+</sup>&pi;<sup>&minus;</sup>)&gamma; and B<sub>s</sub>&rarr;K&#772;<sup>*0</sup>&gamma; tag themselves through the kaon charge: the direct A<sub>CP</sub> needs no flavour tagging, '
                    'but a swapped K/&pi; assignment flips the tag (dilution 1 &minus; 2w, w &asymp; 25% without PID, &asymp; 0 with perfect PID). The photon polarisation S (K<sup>*0</sup>&rarr;K<sub>S</sub>&pi;<sup>0</sup>) would need flavour tagging and the decay time. See <a href="inputs.html#ft">flavour tagging</a>.</p>')
            + block("Method", "<p>Two opposite-charge tracks from a common vertex with m(K&pi;) within &plusmn;100 MeV of the K<sup>*0</sup> mass, both K/&pi; assignments kept (no PID in IDEA Delphes); photon rebuilt per design. Limit as for &gamma;&gamma;, with B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma; as the twin.</p>")
            + block("Results", f"<h3>Separation</h3>{sep_table(cal, 'kstgamma')}" + img("plots/calo/kstgamma_bs_b0_designs.png", "B<sub>s</sub> and B<sup>0</sup> peaks per design, unit-normalised.", 980)
                    + "<h3>Limit reach on B(B<sub>s</sub>&rarr;K&#772;<sup>*0</sup>&gamma;)</h3>" + limit_table(lr, "kstgamma", k_twin)
                    + img("plots/calo/limit_reach_kstgamma.png", "Expected limit vs flat background; B<sup>0</sup> yield precision.", 980)
                    + f"<p class='upd'>Samples: {source_note(cal, ['bd2kstgamma', 'bs2kstgamma'])}. About 25% of truth-matched candidates have the K/&pi; assignment swapped.</p>")
            + pid_block()
            + v3_block(cal_v3, "bs2kstgamma", "plots/calov3/kstgamma_bs_b0_designs.png", "B<sub>s</sub> and B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma; 100k v3 signal per design.")
            + v3_limit_block(lr_v3, "kstgamma", k_twin, "plots/calov3/limit_reach_kstgamma.png", "v3 100k expected limit vs flat background; B<sup>0</sup> yield precision.")
            + block("Assumptions and limitations", "<ul><li>The reach is set by the fitted (DSCB) tail of the ~10<sup>7</sup>-event B<sup>0</sup> peak under the B<sub>s</sub> peak: poorly constrained by 10<sup>3</sup>-event shapes.</li><li>Bs&rarr;&phi;&gamma; with K&harr;&pi; misidentification and K<sup>*</sup>&pi;<sup>0</sup>/K<sup>*</sup>&eta; merged backgrounds not yet included; no combinatorial measured; no systematics.</li><li>Polarisation observables (A<sub>&Delta;</sub>, S from flavour-tagged decay times) not yet studied.</li></ul>")
            + block("Reproduce", "<pre>config/studies/bkstgamma_v5_calo_pilot.yaml, bkstgamma_v5_calo_100k.yaml\nbash presentations/calo_designs_20261205/build.sh\ntools/radiative_site/build_site.py</pre>")
            + block("Status", '<p><span class="tag run">in progress</span> 10<sup>5</sup> per mode in production; figures above from the 10<sup>3</sup> pilot until then.</p>'))
    return page("bkstgamma.html", "B<sub>s</sub> vs B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma;", body)


def design_toys():
    """Per-design alpha_gamma toy summaries (rootfit_mh/studies/fccee_v5_shapes/out_designs_20261205/<design>)."""
    out = {}
    base = REPO / "rootfit_mh/studies/fccee_v5_shapes/out_designs_20261205"
    for d in ["nominal"] + MAIN:
        f = base / d / "toy_summary.json"
        if f.exists():
            out[d] = load(f)["alphaG"] | {"toys": load(f)["toys"]}
    return out


def pid_summary():
    f = DECK / "pid_pilot_summary.json"
    return load(f) if f.exists() else {}


def comparative(cal, lr, ref, toys):
    """Observable x design table relative to the emulated IDEA towers, plus generated findings."""
    ds = ["nominal"] + MAIN
    def width(mode, d):
        v = cal["modes"].get(mode, {}).get("designs", {}).get(d, {}).get("width_gev")
        return None if v is None or v != v else 1000 * v
    def sep(pair, d):
        return cal.get(f"separation_{pair}", {}).get(d, {}).get("nsigma")
    def veto(mode, key, d):
        v = cal["modes"].get(mode, {}).get("designs", {}).get(d, {}).get(key)
        return None if v is None else 100 * v
    def fake(d):
        v = cal.get("bd2pi0pi0_fake_rate_per_generated", {}).get("designs", {}).get(d, {}).get("bs_window")
        return None if v is None else 100 * v
    def ul(pair, twin, d):
        p = lr.get("pairs", {}).get(pair, {}).get("designs", {}).get(d)
        return None if not p else {x["flat_per_100mev"]: x for x in p["scan"][twin]}[100.0]["ul_bf"]
    k_twin = f"{ref['modes']['B0_Kst0gamma']['value']:.3g}"
    rows = [("&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma; mass width [MeV]", lambda d: width("lb2lgamma", d), "{:.0f}", "low"),
            ("&Lambda;<sub>b</sub>: &sigma;(&alpha;<sub>&gamma;</sub>) at 0.82 (64 toys)", lambda d: toys.get(d, {}).get("mean_error"), "{:.5f}", "low"),
            ("B<sub>s</sub>&rarr;&mu;&mu;&gamma; width [MeV]", lambda d: width("bs2mumugamma", d), "{:.0f}", "low"),
            ("B<sub>s</sub>&rarr;&gamma;&gamma; width [MeV]", lambda d: width("bs2gammagamma", d), "{:.0f}", "low"),
            ("B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma; width [MeV]", lambda d: width("bd2kstgamma", d), "{:.0f}", "low"),
            ("B<sub>s</sub>/B<sup>0</sup> separation &mu;&mu;&gamma; [&Delta;&mu;/&sigma;&#772;]", lambda d: sep("mumugamma", d), "{:.2f}", "high"),
            ("B<sub>s</sub>/B<sup>0</sup> separation &gamma;&gamma;", lambda d: sep("gammagamma", d), "{:.2f}", "high"),
            ("B<sub>s</sub>/B<sup>0</sup> separation K<sup>*0</sup>&gamma;", lambda d: sep("kstgamma", d), "{:.2f}", "high"),
            ("&pi;<sup>0</sup> veto on &Lambda;&pi;<sup>0</sup> [%]", lambda d: veto("lambda_pi0", "pi0_veto", d), "{:.0f}", "high"),
            ("&eta; veto on &Lambda;&eta; [%]", lambda d: veto("lambda_eta", "eta_veto", d), "{:.0f}", "high"),
            ("B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> faking &gamma;&gamma; in B<sub>s</sub> window [% of gen.]", fake, "{:.2f}", "low"),
            ("expected UL B(B<sup>0</sup>&rarr;&gamma;&gamma;), flat 100/100 MeV", lambda d: ul("gammagamma", "3e-07", d), "{:.1e}", "low"),
            ("expected UL B(B<sub>s</sub>&rarr;K&#772;<sup>*0</sup>&gamma;)", lambda d: ul("kstgamma", k_twin, d), "{:.1e}", "low")]
    head = "".join(f"<th>{LAB[d]}</th>" for d in ds)
    body = []
    for name, f, fmt, better in rows:
        vals = {d: f(d) for d in ds}
        if all(v is None for v in vals.values()):
            continue
        ref_v = vals.get("idea_delphes")
        cells = []
        for d in ds:
            v = vals[d]
            if v is None:
                cells.append("<td>&ndash;</td>"); continue
            txt = fmt.format(v)
            if d not in ("nominal", "idea_delphes") and ref_v:
                r = v / ref_v - 1
                good = (r < -0.02 and better == "low") or (r > 0.02 and better == "high")
                bad = (r > 0.02 and better == "low") or (r < -0.02 and better == "high")
                col = "#2e7d32" if good else ("#c62828" if bad else "#444")
                txt += f' <span style="color:{col};font-size:.85em">({100 * r:+.0f}%)</span>'
            cells.append(f"<td>{txt}</td>")
        body.append(f"<tr><td>{name}</td>{''.join(cells)}</tr>")
    table = f"<table><tr><th>observable</th>{head}</tr>{''.join(body)}</table>"
    # findings, generated from the same numbers
    f = []
    wl = {d: width("lb2lgamma", d) for d in ds}
    if all(wl.get(d) for d in ("idea_delphes", "best", "cld")):
        f.append(f"&Lambda;<sub>b</sub> peak: {wl['best']:.0f} MeV (best) to {wl['cld']:.0f} MeV (CLD), against {wl['idea_delphes']:.0f} MeV for the IDEA towers.")
    if toys.get("idea_delphes") and len(toys) >= 3:
        sv = {d: toys[d]["mean_error"] for d in toys}
        lo, hi = min(sv, key=sv.get), max(sv, key=sv.get)
        f.append(f"&sigma;(&alpha;<sub>&gamma;</sub>) moves only from {sv[lo]:.5f} ({LAB[lo]}) to {sv[hi]:.5f} ({LAB[hi]}): "
                 f"{100 * (sv[hi] / sv['idea_delphes'] - 1):+.0f}% / {100 * (sv[lo] / sv['idea_delphes'] - 1):+.0f}% around IDEA. The polarisation information is in cos&theta;<sub>p</sub>; "
                 "the mass resolution only sharpens the signal/background separation (combinatorial and BDT kept nominal).")
    gs = {d: sep("gammagamma", d) for d in ds}
    if gs.get("best") and gs.get("idea_delphes"):
        f.append(f"Twin-peak separation needs the best-case ECAL: &gamma;&gamma; {gs['idea_delphes']:.2f} &rarr; {gs['best']:.2f} &sigma;&#772;"
                 + (f", K<sup>*0</sup>&gamma; {sep('kstgamma', 'idea_delphes'):.2f} &rarr; {sep('kstgamma', 'best'):.2f}" if sep("kstgamma", "best") else "") + ".")
    vp = {d: veto("lambda_pi0", "pi0_veto", d) for d in ds}
    if vp.get("cld") and vp.get("idea_delphes"):
        f.append(f"Angular resolution, not the stochastic term, sets the &pi;<sup>0</sup>/&eta; vetoes: CLD (17%/&radic;E, 2 mrad) vetoes {vp['cld']:.0f}% of &Lambda;&pi;<sup>0</sup> against {vp['idea_delphes']:.0f}% for the IDEA towers.")
    fk = {d: fake(d) for d in ds}
    if fk.get("best") is not None and fk.get("idea_delphes"):
        f.append(f"Fine cells resolve the &pi;<sup>0</sup>: B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> fakes in the B<sub>s</sub> window {fk['idea_delphes']:.2f}% (IDEA towers) vs {fk['best']:.2f}% (best).")
    return table + ("<ul>" + "".join(f"<li>{x}</li>" for x in f) + "</ul>" if f else "") + \
        "<p class='upd'>Relative change with respect to the emulated IDEA towers; green = better, red = worse (&gt;2%). Sample sizes per mode are given in the sections below.</p>"


def calo_page(orig, cal, cal_v3):
    rows = []
    for d in cal["designs"]:
        if d["name"].startswith("scan_") and d["name"] not in ("scan_d5", "scan_d45"):
            continue
        ang = "uniform in 0.02 tower" if d["angular"] < 0 else f"{1000 * d['angular']:.1f} mrad"
        merge = "same 0.02 &eta;&ndash;&phi; tower" if d["merge_mode"] == "tower" else f"{d['merge_size']:.0f} mm"
        rows.append(f"<tr><td>{LAB.get(d['name'], d['name'])}</td><td>{100 * d['stochastic']:.1f}%</td><td>{ang}</td><td>{merge}</td></tr>")
    modes = [(m, l) for m, l in (("lb2lgamma", "&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;"), ("bs2mumugamma", "B<sub>s</sub>&rarr;&mu;&mu;&gamma;"),
                                 ("bd2mumugamma", "B<sup>0</sup>&rarr;&mu;&mu;&gamma;"), ("bs2gammagamma", "B<sub>s</sub>&rarr;&gamma;&gamma;"),
                                 ("bd2gammagamma", "B<sup>0</sup>&rarr;&gamma;&gamma;"), ("bd2kstgamma", "B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma;"),
                                 ("bs2kstgamma", "B<sub>s</sub>&rarr;K&#772;<sup>*0</sup>&gamma;")) if m in cal["modes"] and "width_gev" in next(iter(cal["modes"][m]["designs"].values()))]
    wt = "<table><tr><th>design</th>" + "".join(f"<th>{l}</th>" for _, l in modes) + "</tr>" + "".join(
        f"<tr><td>{LAB[d]}</td>" + "".join(f"<td>{mev(cal['modes'][m]['designs'][d]['width_gev'])}</td>" for m, _ in modes) + "</tr>" for d in ["nominal"] + MAIN) + "</table>"
    body = (block("Question", "<p>How do alternative ECAL designs change the signal peaks of the radiative modes, and the photons from &pi;<sup>0</sup>/&eta; that fake or feed down into them?</p>"
                  '<p class="note">New to calorimetry? Start with the <a href="calo_primer.html">calorimetry primer</a>: what each design changes physically, and why.</p>')
            + block("Inputs", "<p>The forced signal and feed-down samples of every task (Stage 1 outputs), the design set below, and the Delphes IDEA card as reference.</p>"
                    + f"<table><tr><th>design</th><th>stochastic</th><th>angular</th><th>&pi;<sup>0</sup> merge rule</th></tr>{''.join(rows)}</table>"
                    + "<p class='upd'>Constant 0.5%, noise 2 MeV, threshold 2 GeV for all; indicative concept values; merge distance scanned 2&ndash;45 mm (<code>config/calo_designs_v1.json</code>).</p>")
            + block("Method", """<ol><li>Rebuild each candidate neutral from <em>all</em> its MC links plus the photons of its &pi;<sup>0</sup>/&eta; parent (<code>analysis/studies/calo_emulation.h</code>).</li>
<li>Merge if in the same 0.02 &eta;&ndash;&phi; tower (Delphes IDEA) or closer than the design's distance on the ECAL front face (r = 2250 mm, |z| = 2500 mm).</li>
<li>Smear each cluster: &sigma;<sub>E</sub><sup>2</sup> = s<sup>2</sup>E + c<sup>2</sup>E<sup>2</sup> + n<sup>2</sup>; direction with Gaussian noise, or uniform inside the tower as Delphes; 2 GeV threshold.</li>
<li>The resolved sibling gives the mass a &pi;<sup>0</sup>/&eta; veto would see.</li></ol>
<p class="note">Earlier method (2026-11-29, below) rebuilt only photons with a unique MC match; Delphes-merged &pi;<sup>0</sup> have two links and were dropped.</p>""")
            + block("Comparative summary: what each design changes", comparative(cal, LR_CACHE, REF_CACHE, design_toys()))
            + block("Validation against Delphes", "<p>Same-tower rule = Delphes merging for 99.7% of &pi;<sup>0</sup> (1k &Lambda;<sub>b</sub>&rarr;&Lambda;&pi;<sup>0</sup>, 8,470 &pi;<sup>0</sup>); Delphes merges 0% below 15 GeV, 8/17/31% at 15&ndash;20/20&ndash;30/30&ndash;50 GeV.</p>"
                    + img("plots/calo/closure_idea_delphes.png", "Emulated IDEA towers vs nominal Delphes reconstruction.", 980))
            + block("Results", "<h3>Signal mass width (IQR/1.35, MeV)</h3>" + wt + f"<p class='upd'>{source_note(cal, [m for m, _ in modes])}.</p>"
                    + img("plots/calo/summary_width_designs.png", "Signal width per mode and design.", 900)
                    + img("plots/calo/lb_signal_designs.png", "&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma; signal per design.", 980)
                    + img("plots/calo/mumugamma_bs_b0_designs.png", "B<sub>s</sub>/B<sup>0</sup>&rarr;&mu;&mu;&gamma; per design.", 980)
                    + "<h3>Merged &pi;<sup>0</sup> and vetoes</h3>" + img("plots/calo/merging_scan.png", "&Lambda;&pi;<sup>0</sup> merging, own-sibling veto and median mass vs merge distance; B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> fakes.", 980)
                    + img("plots/calo/veto_designs.png", "&pi;<sup>0</sup>/&eta; vetoes on the &Lambda;<sub>b</sub> feed-down per design: set by the angular resolution.", 760)
                    + '<p>Bs/B<sup>0</sup> separation and limit reach: <a href="bgammagamma.html">&gamma;&gamma;</a>, <a href="bkstgamma.html">K<sup>*0</sup>&gamma;</a>.</p>')
            + v3_block(cal_v3, "bd2gammagamma", "plots/calov3/summary_width_designs.png", "100k v3 signal width per mode and design.")
            + block("Assumptions and limitations", "<ul><li>Truth-level emulation of the candidate's own &pi;<sup>0</sup>/&eta; photons: no overlaps with unrelated photons, no shower shapes, leakage or dead regions; not a regenerated Delphes sample.</li><li>BDT inputs stay nominal; Z&rarr;q&#772;q backgrounds per design need the Zbb reprocessing (not yet run).</li></ul>")
            + block("Reproduce", "<pre>config/studies/lbgamma_v5_calo_100k.yaml, bmumugamma_v5_calo_100k.yaml, b2gammagamma_v5_calo_100k.yaml, bkstgamma_v5_calo_100k.yaml\nbash presentations/calo_designs_20261205/build.sh\ntools/radiative_site/build_site.py</pre><p class='upd'>Review note <code>docs/CALO_EMULATION_REVIEW_2026-12-05.md</code>; slides <a href='slides/calo_designs_20261205.pdf'>2026-12-05</a>; branch <code>rquaglia/calo-plugin-v5</code>.</p>")
            + block("Earlier truth-rebuild smearing (2026-11-29)", '<p class="warn">Superseded. This method drops Delphes-merged &pi;<sup>0</sup> (non-unique MC links) and models IDEA with a 7.5 mrad Gaussian; Delphes places the object uniformly inside the 0.02 tower (8.2 mrad effective), so its &ldquo;idea&rdquo; row is wider than Delphes (&Lambda;<sub>b</sub>: 103 vs 84 MeV on the same events). Kept for the record.</p>' + orig.get("7c", "").split("</h2>", 1)[-1])
            + block("Status", '<p><span class="tag run">in progress</span> 10<sup>5</sup>-event shapes for all modes; per-design &sigma;(&alpha;<sub>&gamma;</sub>); Zbb per design.</p>'))
    return page("calo_designs.html", "Calorimeter designs across the radiative modes", body)


def v3_block(cal, mode, fig, caption):
    """100k v3 signal shapes for one mode: widths, source, figure and the frozen table."""
    m = cal.get("modes", {}).get(mode)
    if not m or not m.get("designs"):
        return ""
    src = m["source"]
    head = "".join(f"<th>{LAB[d]}</th>" for d in ["nominal"] + MAIN)
    row = "".join(f"<td>{mev(m['designs'][d]['width_gev'])}</td>" for d in ["nominal"] + MAIN)
    where = src.get("study", "&Lambda;<sub>b</sub> v5 Stage 2")
    return block(f"v3 design table: 100k signal shapes ({where})",
                 f"<table><tr><th>mass width (IQR/1.35, MeV)</th>{head}</tr><tr><td>{mode}</td>{row}</tr></table>"
                 + img(fig, caption, 980)
                 + f"<p class='upd'>{src['files']} files, {src['candidates']:,} truth-matched candidates; energy-dependent angular terms from the cards "
                   "(crystal = upstream IDEA, GRAiNITA = ALFA). Frozen <code>presentations/calo_designs_v3_20261206/signal_designs_summary.json</code>; "
                   "v1 figures and tables are unchanged.</p>")

def v3_limit_block(lr, pair, twin, fig, caption):
    """Frozen v3 100k flat-combinatorial scan, kept separate from the measured-background fit."""
    p = lr.get("pairs", {}).get(pair)
    if not p:
        return ""
    return block("v3 flat-combinatorial limit reach (100k)",
                 "<p>Same two-peak fit as the v1 scan above, now with the 100k v3 signal shapes. "
                 "The combinatorial background is still an assumed flat component, not the measured Z&rarr;qq&#772; sample.</p>"
                 + limit_table(lr, pair, twin) + img(fig, caption, 980)
                 + "<p class='upd'>Generated: " + ", ".join(f"{k} {v:,}" for k, v in p["generated"].items())
                 + ". Frozen <code>presentations/calo_designs_v3_20261206/limit_reach_summary.json</code>.</p>")




def mumu_page(orig, cal_v3):
    secs = "".join(orig.get(k, "") for k in ("1", "2", "3", "4", "5", "6", "7"))
    bj = DECK / "zbb_mumugamma_background.json"
    bkg = ""
    if bj.exists():
        b = load(bj)
        bkg = block("Measured Z&rarr;b&#772;b background (full campaign, 2026-12-05)", f"""<table><tr><th>quantity</th><th>value</th></tr>
<tr><td>Z&rarr;b&#772;b events processed</td><td>{b['events_processed']:,} ({b['chunks']}/{b['chunks_total']} chunks)</td></tr>
<tr><td>fake candidates in 4.5&ndash;6.5 GeV</td><td>{b['fake_candidates_4p5_6p5']:,} (rate {b['rate_per_zbb_event']:.1e} per Z&rarr;b&#772;b event)</td></tr>
<tr><td>within &plusmn;100 MeV of m(B<sub>s</sub>) / m(B<sup>0</sup>)</td><td>{b['in_bs_window_pm100']:,} / {b['in_b0_window_pm100']:,}</td></tr>
<tr><td>genuine B&rarr;&mu;&mu;&gamma; among them</td><td>{b['truth_matched']}</td></tr>
<tr><td>B<sub>s</sub> window scaled to Tera-Z (9&times;10<sup>11</sup> Z&rarr;b&#772;b)</td><td>{sci(b['tera_z_scaled']['in_bs_window_pm100'])}</td></tr></table>
<p>Against &asymp;30 SM B<sub>s</sub>&rarr;&mu;&mu;&gamma; events, the loose Stage-1 selection needs &sim;10<sup>6</sup> more rejection: the per-candidate BDT on these Zbb outputs is the next step.
This replaces the 2026-11-30 partial estimate (1,198 chunks) quoted in the log; the background-free reach numbers in section 7 do not include it.</p>"""
            + img("plots/mumu/zbb_mumugamma_background.png", "Fake m(&mu;&mu;&gamma;) spectrum in the central Z&rarr;b&#772;b campaign.", 640)
            + "<p class='upd'><code>studies/calo_designs/zbb_mumugamma_background.py</code> &rarr; <code>presentations/calo_designs_20261205/zbb_mumugamma_background.json</code>.</p>")
    body = (block("Question", "<p>Can FCC-ee observe B<sub>s</sub>&rarr;&mu;&mu;&gamma; and B<sup>0</sup>&rarr;&mu;&mu;&gamma;, with which efficiency per q&sup2;, and how does it compare with LHCb? (Page of 2026-11-29, sections 1&ndash;7, unchanged below.)</p>")
            + secs + bkg
            + v3_block(cal_v3, "bs2mumugamma", "plots/calov3/mumugamma_bs_b0_designs.png", "B<sub>s</sub>/B<sup>0</sup>&rarr;&mu;&mu;&gamma; 100k v3 signal per design.")
            + block("Calorimeter designs", '<p>Signal width and B<sub>s</sub>/B<sup>0</sup> separation per design: <a href="calo_designs.html">calorimeter designs</a>.</p>')
            + block("Status", '<p><span class="tag run">in progress</span> Zbb background campaign (2,126/2,199 chunks on EOS); BDT on Zbb; physics decay model (BTOSLLBALL).</p>'))
    return page("bmumugamma.html", "B<sub>s</sub>, B<sup>0</sup>&rarr;&mu;&mu;&gamma;", body)


def status_page(orig):
    new = f"""<ul class="upd">
<li><b>2026-12-11</b>: B<sup>0</sup>/B<sub>s</sub>&rarr;&gamma;&gamma; feasibility review (<a href="bgammagamma.html#feasibility">full method and result</a>, <a href="slides/b0_gammagamma_feasibility_20261211.pdf">review deck</a>): measured Z&rarr;bb/cc/ss/ud background, fixed B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> component and calorimeter-dependent mass/merged-&pi;<sup>0</sup> response. Expected Asimov significance only: idealised <code>best</code> reaches 5.89 with the named <code>pi0_0p2_eta_1p0</code> veto, IDEA crystal 4.73; no design reaches 5&sigma; without the veto. Light-flavour veto efficiency is assumed equal to Zbb; PI endorsement pending.</li>
<li><b>2026-12-07</b>: new mode B&rarr;&pi;&ell;&ell; for R(&pi;<sup>0</sup>) and CP (<a href="b2pill.html">page</a>): references (BaBar/Belle limits, LHCb, lattice and HKR SM), 18 decay files and 1k pilots, rough efficiency and yields per q&sup2; bin, CP sensitivity. Calorimeter design table v3 with 100k signal production and limit reach.</li>
<li><b>2026-12-05 (night)</b>: per-mode BDTs: &gamma;&gamma; final, &mu;&mu;&gamma; and K<sup>*0</sup>&gamma; preliminary (<a href="mva.html">BDT page</a>); full Zbb statistics and the 10% Zcc/Zss/Zud campaigns submitted with soft BDT storage cuts. K<sup>*0</sup>&gamma; efficiency drop with upstream IDEA traced to the flight-significance cut.</li>
<li><b>2026-12-05 (evening)</b>: Zbb campaign restructured (PI): files 0&ndash;439 unfiltered as BDT training slice for all modes; the remaining 3,958 files per mode run with a soft BDT cut in the Stage 1 job. &Lambda;<sub>b</sub> (frozen v5 BDT &gt; 0.4) submitted; on a test file 3 of 368 Zbb candidates pass. Signal Stage 1 with MVA features submitted; per-mode BDT trainer and in-job filter committed and tested.</li>
<li><b>2026-12-05</b>: <a href="detector_setups.html">detector setups</a> (preliminary, 1k signal): new Delphes PR #226 built; old Delphes ignores the card field in the tracking; upstream IDEA narrows the B peaks ~3&times;; ALFA &minus;25% &Lambda;<sub>b</sub> efficiency.</li>
<li><b>2026-12-05</b>: calorimeter-design emulation with &pi;<sup>0</sup>/&eta; merging (<code>calo_emulation.h</code>), validated on Delphes IDEA; wired into the &Lambda;<sub>b</sub>, &mu;&mu;&gamma;, &gamma;&gamma; and new K<sup>*0</sup>&gamma; chains.</li>
<li><b>2026-12-05</b>: new decay files B<sup>0</sup>&rarr;&gamma;&gamma;, B<sup>0</sup>/B<sub>s</sub>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup>, &pi;<sup>0</sup>&eta;, &eta;&eta;, B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma;, B<sub>s</sub>&rarr;K&#772;<sup>*0</sup>&gamma;; 1k pilots; 10<sup>5</sup> in production.</li>
<li><b>2026-12-05</b>: B<sup>0</sup>&rarr;&gamma;&gamma; and B<sub>s</sub>&rarr;K&#772;<sup>*0</sup>&gamma; expected-limit reach per design (asymptotic CLs); site reorganised into one page per task.</li>
<li><b>2026-12-05</b>: flavour-tagging assumptions fixed from the literature: baseline &epsilon;<sub>eff</sub> = 23.6% (CEPC Tera-Z full simulation), optimistic 37.4% (Belle II GFlaT), upper 50%; mixing dilutions and the self-tagging of K<sup>*0</sup>&gamma; documented on <a href="inputs.html#ft">inputs</a>.</li>
<li><b>2026-12-05</b>: Zbb v5 campaign for the four modes prepared (outputs on EOS lbdt3); one test job per mode submitted to Condor.</li>
<li><b>2026-12-05</b>: AFS work quota reached; study outputs moved to <code>/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/</code> with local symlinks.</li>
<li><b>2026-11-11</b>: v5 &Lambda;<sub>b</sub> chain snapshot, study driver <code>scripts/fccstudy.py</code>, skills and HTCondor runner.</li>
<li><b>2026-10-07</b>: &Lambda;<sub>b</sub>&rarr;&Lambda;&gamma; v5 selection and &sigma;(&alpha;<sub>&gamma;</sub>) = 0.0042 (toys).</li></ul>"""
    body = pending_block() + block(f"{UPDATED} and earlier", new) + block("2026-11-29 log (B<sub>q</sub>&rarr;&mu;&mu;&gamma;, &gamma;&gamma;)", orig.get("8", "").split("</h2>", 1)[-1])
    return page("status.html", "Status log", body)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--site", type=Path, default=SITE)
    ap.add_argument("--dry-run", action="store_true")
    a = ap.parse_args()
    orig = original_sections(a.site)
    cal = load(DECK / "signal_designs_summary.json")
    lr = load(DECK / "limit_reach_summary.json") if (DECK / "limit_reach_summary.json").exists() else {}
    ref = load(REPO / "config/radiative_bf_reference.json")
    fom = load(STRAT / "fom_scan_20261007.json")
    fit = load(FIT / "fit_inputs_summary.json")
    scale = load(TALK / "figures/sigma_vs_dataset_size.json")
    cal_v3 = load(DECK_V3 / "signal_designs_summary.json")
    lr_v3 = load(DECK_V3 / "limit_reach_summary.json") if (DECK_V3 / "limit_reach_summary.json").exists() else {}
    sm = load(REPO / "docs/data/gg_sm_reach_20261210.json") if (REPO / "docs/data/gg_sm_reach_20261210.json").exists() else None
    feas = load(REPO / "presentations/b0_gammagamma_feasibility_20261211/figures/gg_b0_feasibility_summary.json")
    global LR_CACHE, REF_CACHE
    LR_CACHE, REF_CACHE = lr, ref
    pages = {"index.html": index(cal, lr, ref, fom), "inputs.html": inputs(ref, fit), "lb2lgamma.html": lb_page(fom, fit, scale, cal, cal_v3),
             "bmumugamma.html": mumu_page(orig, cal_v3), "bgammagamma.html": gg_page(orig, cal, lr, ref, cal_v3, lr_v3, sm, feas), "bkstgamma.html": kst_page(cal, lr, ref, cal_v3, lr_v3),
             "calo_designs.html": calo_page(orig, cal, cal_v3), "status.html": status_page(orig),
             "detector_setups.html": detector_setups.page_html(dict(page=page, block=block, load=load), REPO),
             "mva.html": mva_page.page_html(dict(page=page, block=block, img=img), REPO),
             "b2pill.html": b2pill_page.page_html(dict(page=page, block=block, img=img), REPO),
             "summary.html": summary_page.page_html(dict(page=page, block=block), REPO),
             "calo_primer.html": primer.primer_page(dict(page=page, block=block, img=img, load=load, DECK=DECK, LAB=LAB, MAIN=MAIN), cal, design_toys())}
    figs = {"plots/calo": (DECK / "figures", ["primer_energy_resolution.png", "primer_pi0_merging.png", "primer_mass_budget.png", "closure_idea_delphes.png", "summary_width_designs.png", "lb_signal_designs.png",
                                              "mumugamma_bs_b0_designs.png", "gammagamma_bs_b0_designs.png", "kstgamma_bs_b0_designs.png",
                                              "merging_scan.png", "veto_designs.png", "limit_reach_gammagamma.png", "limit_reach_kstgamma.png"]),
            "plots/calov3": (DECK_V3 / "figures", ["lb_signal_designs.png", "mumugamma_bs_b0_designs.png", "gammagamma_bs_b0_designs.png",
                                                   "kstgamma_bs_b0_designs.png", "summary_width_designs.png", "veto_designs.png", "closure_idea_delphes.png",
                                                   "limit_reach_gammagamma.png", "limit_reach_kstgamma.png"]),
            "plots/gg": (REPO / "studies/calo_designs/figures", ["gg_sm_reach.png", "gg_feas_significance_scan.png", "gg_feas_component_yields.png", "gg_feas_zflavour.png", "gg_feas_mass_and_fakes.png", "gg_feas_veto_factors.png"]),
            "plots/mumu": (DECK / "figures", ["zbb_mumugamma_background.png"]),
            "plots/mva": (REPO / "studies/mva/figures", ["mode_bdt_mumu.png", "mode_bdt_kst.png", "mode_bdt_gg.png", "gg_pi0_followups.png", "gg_pi0_veto_cost.png", "gg_pi0_veto_designs.png", "gg_pi0_veto_designs_angular.png"]),
            "plots/b2pill": (REPO / "studies/b2pill/figures", ["b2pill_truth_acceptance.png"]),
            "plots/lb": (TALK / "figures", ["fom_lambda3_arm_narrow_mass_with_feeddown.png", "toy_fit_example.png",
                                            "sigma_vs_dataset_size.png", "feeddown_model_components.png"])}
    slides = {"slides/calo_designs_20261205.pdf": DECK / "calo_designs_20261205.pdf",
              "slides/b0_gammagamma_feasibility_20261211.pdf": REPO / "presentations/b0_gammagamma_feasibility_20261211/b0_gammagamma_feasibility_20261211.pdf",
              "slides/lb2lgamma_v5_sensitivity_20261007.pdf": TALK / "v5_sensitivity_talk_20261007.pdf"}
    if a.dry_run:
        for n, h in pages.items():
            print(f"{n}: {len(h)} bytes")
        return
    manifest = []
    for sub, (src, names) in figs.items():
        (a.site / sub).mkdir(parents=True, exist_ok=True)
        for n in names:
            if (src / n).exists():
                shutil.copyfile(src / n, a.site / sub / n)
                manifest.append(f"{sub}/{n}  {hashlib.sha256((src / n).read_bytes()).hexdigest()[:12]}  {(src / n).relative_to(REPO)}")
    (a.site / "slides").mkdir(exist_ok=True)
    for dst, src in slides.items():
        if src.exists():
            shutil.copyfile(src, a.site / dst)
            manifest.append(f"{dst}  {hashlib.sha256(src.read_bytes()).hexdigest()[:12]}  {src.relative_to(REPO)}")
    for n, h in pages.items():
        (a.site / n).write_text(h)
    (a.site / "MANIFEST.txt").write_text("# generated by tools/radiative_site/build_site.py\n" + "\n".join(manifest) + "\n")
    print(f"wrote {len(pages)} pages, {len(manifest)} assets to {a.site}")


if __name__ == "__main__":
    main()
