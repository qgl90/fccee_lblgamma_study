"""Site page: which detector and calorimeter variants to keep or retire.

All names and parameters are read from config/central_configuration.json,
config/calo_designs_v1.json, config/calo_designs_v2.json,
config/calo_designs_budget.json and config/calo_designs_v3.json.  The
disposition columns are recommendations for PI confirmation; this page never
changes the registry or deletes historical files.
"""
import html
import json
from pathlib import Path

DISPOSITION_CLASS = {"KEEP": "done", "CONDITIONAL": "run", "RETIRE": "todo"}

SCENARIO_DISPOSITION = {
    "reference_idea_2t": (
        "KEEP",
        "Only reference",
        "Central Winter2023 samples and all existing reference forced studies use this card. "
        "No regeneration is needed; every other scenario is a named variant.",
    ),
    "pr226_idea_ourcard_2t": (
        "RETIRE",
        "Validation record only",
        "Code-only Delphes PR #226 check with the reference card; 1k efficiencies and B-mass "
        "widths agreed within errors. No future general scan needs this card once the PR #226 "
        "closure is recorded.",
    ),
    "pr226_idea_ourcard_3t": (
        "CONDITIONAL",
        "Only if 3 T is studied",
        "Field-only scenario: isolates the 3 T tracking change, but B-mass widths are photon "
        "dominated and the small m(p pi) width change is not yet understood. Not a detector "
        "design and not needed in the default comparison set.",
    ),
    "pr226_idea_upstream_2t": (
        "KEEP",
        "Full-detector cross-check",
        "Upstream IDEA card at PR #226: photon direction ~0.4-0.5 mrad, changed tracker/material; "
        "B peaks narrow about 3x. Retain as the full-simulation cross-check and as the source of "
        "the v3 crystal angular model. Do not call it the central reference sample.",
    ),
    "pr226_alfa_grainita_3t": (
        "CONDITIONAL",
        "Composite validation only",
        "ALFA/GRAiNITA card at 3 T, all-silicon tracker, 0.2 GeV threshold. Useful full-detector "
        "proxy, but it changes several things at once; the 1k tests have no Z background. Retain "
        "only if a private ALFA/GRAiNITA production is commissioned.",
    ),
    "idea_gran010_2t": (
        "RETIRE",
        "Archive used probe",
        "0.01-tower probe used by the four fine-ECAL B+ -> l nu gamma samples (legacy _IDEA "
        "output tag). It overlaps the v3 granularity axis; keep only to reproduce those outputs.",
    ),
    "idea_gran040_2t": (
        "RETIRE",
        "Unused probe",
        "0.04-tower probe, never produced. Do not carry forward as a general configuration; "
        "a granularity scan is already represented by the v3 design table and legacy scan rows.",
    ),
    "idea_ecalstoch015_2t": (
        "RETIRE",
        "Unused probe",
        "1.5%/sqrt(E) probe, never produced. Energy-response sensitivity is already covered by "
        "the v3 designs and the resolution-budget table; no general production role.",
    ),
    "idea_ecalstoch060_2t": (
        "RETIRE",
        "Unused probe",
        "6.0%/sqrt(E) probe, never produced. Same diagnostic role as the 1.5% probe; not a "
        "general detector configuration.",
    ),
    "idea_egamma0p5_2t": (
        "CONDITIONAL",
        "Hold for threshold study",
        "0.5 GeV photon-efficiency probe repaired 2026-12-16 but never produced; needs a paired "
        "baseline and validation. Keep only if a dedicated Stage-0 threshold scan is commissioned; "
        "the canonical v3 path cannot emulate below the 2 GeV collection threshold.",
    ),
    "idea_egamma1_2t": (
        "CONDITIONAL",
        "Hold for threshold study",
        "1.0 GeV photon-efficiency probe repaired 2026-12-16 but never produced; same caveat as "
        "the 0.5 GeV card. Not part of the general detector set.",
    ),
}

CARD_ONLY_DISPOSITION = {
    "idea_3t_legacy": (
        "RETIRE",
        "Invalid; source only",
        "Old Delphes (3.5.1pre05) ignores the card field in tracking; a 3 T card produces 2 T "
        "helices and invalid displaced vertices. Keep only as provenance for the PR #226 3 T card; "
        "never run for physics.",
    ),
    "alfa_3t_upstream_source": (
        "CONDITIONAL",
        "Source card only",
        "Upstream Tcl-namespace source card for ALFA/GRAiNITA; must be converted by "
        "scripts/delphes_card_tclns.py before running on PR #226. Keep as the source of the "
        "runnable pr226_alfa_grainita_3t card, not as a separate production scenario.",
    ),
}

DESIGN_DISPOSITION = {
    "idea_delphes": (
        "KEEP",
        "Reference closure row",
        "Reference emulation of our IDEA card (0.02 towers, uniform direction). Closure check "
        "only; it is not the upstream IDEA card.",
    ),
    "idea_crystal": (
        "KEEP",
        "General ECAL design",
        "Emulated 1x1 cm2 crystal ECAL: IDEA energy terms, upstream IDEA photon angular model, "
        "10 mm merge. A truth-level ECAL variant, not a regenerated crystal detector sample.",
    ),
    "cld": (
        "KEEP",
        "General ECAL design",
        "CLD Si-W proxy: 15%/sqrt(E), 5 mm merge. The base angular term is an explicit 2 mrad/"
        "sqrt(E) assumption, not a published resolution.",
    ),
    "cld_ang0p8": (
        "KEEP",
        "Uncertainty bracket",
        "Optimistic CLD angular band. Use only to bracket the unknown CLD photon angular term; "
        "do not count it as a separate detector concept.",
    ),
    "cld_ang4": (
        "KEEP",
        "Uncertainty bracket",
        "Pessimistic CLD angular band. Same role as cld_ang0p8; quote together with cld.",
    ),
    "allegro": (
        "KEEP",
        "General ECAL design",
        "ALLEGRO noble-liquid proxy: 7.5%/sqrt(E), 5 mm merge. The base angular term is an "
        "explicit 2 mrad/sqrt(E) assumption, not a published resolution.",
    ),
    "allegro_ang0p8": (
        "KEEP",
        "Uncertainty bracket",
        "Optimistic ALLEGRO angular band; bracket only, not a separate detector.",
    ),
    "allegro_ang4": (
        "KEEP",
        "Uncertainty bracket",
        "Pessimistic ALLEGRO angular band; bracket only, not a separate detector.",
    ),
    "grainita": (
        "KEEP",
        "ECAL-only GRAiNITA proxy",
        "Uses the ALFA/GRAiNITA ECAL terms (1.7%/sqrt(E) + 1.5%, energy-dependent angle, 0.01 "
        "towers) on the reference sample with a 2 GeV threshold. Not the full ALFA detector: no "
        "3 T, tracker loss or 0.2 GeV threshold.",
    ),
    "best": (
        "KEEP",
        "Idealised benchmark only",
        "Idealised 1.5%/sqrt(E), 5 mm, 0.8 mrad/sqrt(E) target. Keep as an upper-bound benchmark "
        "and label it everywhere; never present it as an achievable detector configuration.",
    ),
}


def _load(root, path):
    return json.loads((Path(root) / path).read_text())


def _esc(value):
    return html.escape(str(value))


def _energy(d):
    parts = [f"{100 * d.get('stochastic', 0):.1f}%/&radic;E"]
    if d.get("constant"):
        parts.append(f"{100 * d['constant']:.1f}%")
    if d.get("electronics"):
        parts.append(f"{1000 * d['electronics']:.0f} MeV")
    return " &oplus; ".join(parts)


def _angle(d):
    if d.get("angular", 0) < 0:
        return "uniform in 0.02 tower (~8.2 mrad)"
    terms = []
    for symbol, power in (("angular_a", "E"), ("angular_b", "E&sup2;"), ("angular_c", "")):
        value = d.get(symbol, 0)
        if value:
            terms.append(f"{value:.2f}&sup2;" + (f"/{power}" if power else ""))
    return "&radic;(" + " + ".join(terms) + ") mrad"


def _merge(d):
    if d.get("merge_mode") == "tower":
        return f"same {d.get('merge_size', 0):g} &eta;&ndash;&phi; tower"
    return f"&lt; {d.get('merge_size', 0):g} mm at ECAL"


def _tag(kind):
    css = DISPOSITION_CLASS.get(kind, "todo")
    return f"<span class='tag {css}'>{ _esc(kind) }</span>"


def _scenario_table(cfg, common):
    scenarios = cfg["generation_scenarios"]
    cards = cfg["detector_cards"]
    rows = ""
    unknown = []
    order = common.get("simulated_production_scenarios", []) + common.get("simulated_probe_scenarios", [])
    for key in order:
        sc = scenarios[key]
        card = cards.get(sc.get("card_key"), {})
        d = SCENARIO_DISPOSITION.get(key)
        if d is None:
            unknown.append(key)
            kind, scope, note = "CONDITIONAL", "Unclassified", "No disposition recorded yet."
        else:
            kind, scope, note = d
        path = sc.get("delphes_card", "&ndash;")
        rows += (f"<tr><td><code>{_esc(key)}</code></td>"
                 f"<td><b>{_esc(scope)}</b><br>{_esc(sc.get('description'))}<br>"
                 f"<span class='upd'>card <code>{_esc(path)}</code>; output <code>{_esc(sc.get('output_tag'))}</code>; "
                 f"B = {_esc(sc.get('field_bz'))} T; central samples: "
                 f"{'yes' if sc.get('compatible_with_central_samples') else 'no'}; "
                 f"photon threshold: {_esc(card.get('photon_threshold_gev', '2'))} GeV</span></td>"
                 f"<td>{_esc(note)}</td><td>{_tag(kind)}</td></tr>")
    return (f"<table class='text' style='font-size:.88em'><tr><th>scenario</th><th>what it changes / is</th>"
            f"<th>evidence and limitation</th><th>proposal</th></tr>{rows}</table>"
            + (f"<p class='warn'>Unclassified scenarios: {', '.join(unknown)}</p>" if unknown else ""))


def _card_only_table(cfg, common):
    cards = cfg["detector_cards"]
    used = {sc.get("card_key") for sc in cfg["generation_scenarios"].values()}
    rows = ""
    for key, card in cards.items():
        if key in used:
            continue
        d = CARD_ONLY_DISPOSITION.get(key)
        if d is None:
            kind, scope, note = "CONDITIONAL", "Unclassified", "No disposition recorded yet."
        else:
            kind, scope, note = d
        rows += (f"<tr><td><code>{_esc(key)}</code></td>"
                 f"<td><b>{_esc(scope)}</b><br>{_esc(card.get('notes', ''))}<br>"
                 f"<span class='upd'>card <code>{_esc(card.get('path'))}</code></span></td>"
                 f"<td>{_esc(note)}</td><td>{_tag(kind)}</td></tr>")
    return (f"<table class='text' style='font-size:.88em'><tr><th>card</th><th>what it is</th>"
            f"<th>evidence and limitation</th><th>proposal</th></tr>{rows}</table>")


def _design_table(table):
    rows = ""
    unknown = []
    for d in table["designs"]:
        key = d["name"]
        disp = DESIGN_DISPOSITION.get(key)
        if disp is None:
            unknown.append(key)
            kind, scope, note = "CONDITIONAL", "Unclassified", "No disposition recorded yet."
        else:
            kind, scope, note = disp
        rows += (f"<tr><td><code>{_esc(key)}</code></td>"
                 f"<td>{_energy(d)}</td><td>{_angle(d)}</td><td>{_merge(d)}</td>"
                 f"<td>{d.get('threshold_gev', 2):g} GeV</td>"
                 f"<td><b>{_esc(scope)}</b><br>{_esc(note)}</td>"
                 f"<td>{_tag(kind)}</td></tr>")
    return (f"<table class='text' style='font-size:.84em'><tr><th>design</th><th>&sigma;(E)/E</th>"
            f"<th>&sigma;(&theta;) [mrad]</th><th>merging</th><th>threshold</th>"
            f"<th>role and recommendation</th><th>proposal</th></tr>{rows}</table>"
            + (f"<p class='warn'>Unclassified designs: {', '.join(unknown)}</p>" if unknown else ""))


def _resolution_terms_table(table):
    rows = ""
    for d in table["designs"]:
        key = d["name"]
        e_s = 100.0 * float(d.get("stochastic", 0.0))
        e_c = 100.0 * float(d.get("constant", 0.0))
        e_n = 1000.0 * float(d.get("electronics", 0.0))
        if d.get("angular", 0) < 0:
            ang = "<td colspan='3'><i>uniform in 0.02 &eta;&ndash;&phi; tower; effective ~8.2 mrad</i></td>"
        else:
            ang = "".join(f"<td>{float(d.get(k, 0.0)):g}</td>"
                          for k in ("angular_a", "angular_b", "angular_c"))
        rows += (f"<tr><td><code>{_esc(key)}</code></td>"
                 f"<td>{e_s:.1f}</td><td>{e_c:.1f}</td><td>{e_n:g}</td>{ang}</tr>")
    return (f"<table class='text' style='font-size:.84em'><tr><th>design</th>"
            f"<th>&sigma;<sub>E</sub> stochastic [%/&radic;E]</th>"
            f"<th>&sigma;<sub>E</sub> constant [%]</th>"
            f"<th>&sigma;<sub>E</sub> noise [MeV]</th>"
            f"<th>&sigma;<sub>&theta;</sub> a</th><th>&sigma;<sub>&theta;</sub> b</th>"
            f"<th>&sigma;<sub>&theta;</sub> c</th></tr>{rows}</table>")


REFERENCE_NOTES = {
    "idea_delphes": (
        "Reference IDEA card <code>cards/card_IDEA.tcl</code> (central winter2023 samples); "
        "see <code>config/central_configuration.json</code>.",
        "Reference closure row. 0.02 &eta;&ndash;&phi; towers with uniform direction as in Delphes; "
        "unchanged from v1. Not upstream IDEA."),
    "idea_crystal": (
        "Energy: reference IDEA card <code>cards/card_IDEA.tcl</code>. Angle: "
        "<code>config/delphes/card_IDEA_pr226_0f85523.tcl</code> "
        "(Delphes PR #226, head <code>0f85523</code>), <code>PhotonThetaResolutionFormula</code> barrel.",
        "Card formulas are sourced. 1&times;1 cm<sup>2</sup> crystals &rarr; 10 mm merge is indicative; "
        "emulated ECAL, not a regenerated crystal detector sample."),
    "cld": (
        "Stochastic 15%/&radic;E: CLD note <a href=\"https://arxiv.org/abs/1911.12230\">arXiv:1911.12230</a>. "
        "Constant/noise: v1 defaults (not sourced). Angle: no published photon angular resolution found.",
        "Partially supported. 0.5% + 2 MeV and the 2/1/0.3 mrad angular coefficients are assumptions; "
        "5 mm from 5&times;5 mm<sup>2</sup> pixels; angular brackets are explicit scans, not references."),
    "cld_ang0p8": (
        "CLD proxy angular bracket (a = 0.8 mrad/&radic;E); same energy/merge as <code>cld</code>.",
        "Optimistic bracket only; not a separate detector reference."),
    "cld_ang4": (
        "CLD proxy angular bracket (a = 4 mrad/&radic;E); same energy/merge as <code>cld</code>.",
        "Pessimistic bracket only; not a separate detector reference."),
    "allegro": (
        "Stochastic 7.5%/&radic;E: FCC Feasibility Study Report Vol. 1, "
        "<a href=\"https://arxiv.org/abs/2505.00272\">arXiv:2505.00272</a>. "
        "Constant/noise: v1 defaults (not sourced). Angle: no published photon angular resolution found.",
        "Partially supported. 0.5% + 2 MeV and the 2/1/0.3 mrad angular coefficients are assumptions; "
        "5 mm effective merge is indicative; angular brackets are explicit scans, not references."),
    "allegro_ang0p8": (
        "ALLEGRO proxy angular bracket (a = 0.8 mrad/&radic;E); same energy/merge as <code>allegro</code>.",
        "Optimistic bracket only; not a separate detector reference."),
    "allegro_ang4": (
        "ALLEGRO proxy angular bracket (a = 4 mrad/&radic;E); same energy/merge as <code>allegro</code>.",
        "Pessimistic bracket only; not a separate detector reference."),
    "grainita": (
        "ALFA/GRAiNITA card <code>config/delphes/card_ALFA_pr226_0f85523.tcl</code> "
        "(Delphes PR #226, head <code>0f85523</code>): <code>ECalResolutionFormula</code> "
        "(1.7%/&radic;E + 1.5%), <code>PhotonThetaResolutionFormula</code> barrel, 0.01 &eta;&ndash;&phi; towers.",
        "Card values are sourced. Card photon threshold 0.2 GeV is not applied in v3 (all rows use 2 GeV); "
        "proxy for GRAiNITA/ALFA ECAL, not a full ALFA detector simulation."),
    "best": (
        "Idealised benchmark: 1.5%/&radic;E, 5 mm cells, angular coefficients 0.8/0.6/0.1. "
        "No detector reference.",
        "Benchmark only; never a detector recommendation or achievable design claim."),
}


def _reference_table(table):
    rows = ""
    for d in table["designs"]:
        key = d["name"]
        ref, status = REFERENCE_NOTES.get(key, ("No reference recorded.", "Unclassified."))
        rows += (f"<tr><td><code>{_esc(key)}</code></td><td>{ref}</td>"
                 f"<td>{status}</td></tr>")
    return (f"<table class='text' style='font-size:.84em'><tr><th>design</th>"
            f"<th>reference / source</th><th>status and caveat</th></tr>{rows}</table>")


PI0_ENERGY_LABELS = {
    "Zbb": "Z&rarr;b b&#772;",
    "Zcc": "Z&rarr;c c&#772;",
    "Zss": "Z&rarr;s s&#772;",
    "Zud": "Z&rarr;u u&#772; / d d&#772;",
    "cocktail": "Z&rarr;q q&#772; cocktail (BF-weighted)",
    "B0->pi0pi0": "B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> (forced)",
    "Lb->Lambda pi0": "&Lambda;<sub>b</sub>&rarr;&Lambda;&pi;<sup>0</sup> (forced)",
}


def _pi0_energy_table(data):
    rows = ""
    for s in data["sample_summary"]:
        key = s["key"]
        label = PI0_ENERGY_LABELS.get(key, _esc(s["label"]))
        if s["kind"] == "central Z->qq":
            p = Path(s["files"][0])
            origin = f"<code>{_esc(p.parent.name)}/{_esc(p.name)}</code>"
            events = f"{s['events']:,}"
        elif s["kind"] == "forced B decay":
            nfiles = len(s["files"])
            origin = f"forced sample, {nfiles} chunk" + ("s" if nfiles != 1 else "")
            events = f"{s['events']:,}"
        else:
            origin = "BF-weighted sum of four central samples"
            events = f"{s['events']:,}"
        rows += (f"<tr><td>{label}</td><td>{origin}</td><td>{events}</td>"
                 f"<td>{s['n_pi0']:,}</td><td>{s['median_E_GeV']:.2f}</td>"
                 f"<td>{100 * s['fraction_gt_16GeV']:.2f}%</td>"
                 f"<td>{100 * s['fraction_gt_33GeV']:.2f}%</td></tr>")
    return (f"<table class='text' style='font-size:.78em'><tr>"
            f"<th>sample</th><th>origin / input file</th><th>events read</th>"
            f"<th>N &pi;<sup>0</sup></th><th>median E [GeV]</th>"
            f"<th>E &gt; 16 GeV</th><th>E &gt; 33 GeV</th></tr>{rows}</table>")


MODE_HTML = {
    "Lambda_b->Lambda gamma": "&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;",
    "B0->K*0 gamma": "B<sup>0</sup>&rarr;K*<sup>0</sup>&gamma;",
    "Bs->mumu gamma": "B<sub>s</sub>&rarr;&mu;&mu;&gamma;",
    "Bs->gamma gamma": "B<sub>s</sub>&rarr;&gamma;&gamma;",
}

MERGE_COLS = [
    ("idea_delphes", "ref 0.02 tower"),
    ("grainita", "GRAiNITA 0.01 tower"),
    ("idea_crystal", "crystal 10 mm"),
    ("fine5", "5 mm (CLD/ALLEGRO/best)"),
]


def _fmt_pct(v):
    if v is None:
        return "n/a"
    if v == 0:
        return "0"
    if v < 0.001:
        return f"{100 * v:.2f}%"
    return f"{100 * v:.1f}%"


def _zbb_merging_modes_table(data):
    rows = ""
    for m in data["mode_photon_proxy"]:
        label = MODE_HTML.get(m["name"], _esc(m["name"]))
        cells = "".join(f"<td>{_fmt_pct(m['proxy_pi0_merged'].get(k))}</td>"
                        for k, _ in MERGE_COLS)
        rows += (f"<tr><td>{label}</td><td>{m['n_photons']:,}</td>"
                 f"<td>{m['q10_GeV']:.1f}&ndash;{m['q90_GeV']:.1f}</td>"
                 f"<td>{m['median_GeV']:.1f}</td>{cells}</tr>")
    heads = "".join(f"<th>&pi;<sup>0</sup> proxy: {lab}</th>" for _, lab in MERGE_COLS)
    return ("<table class='text' style='font-size:.76em'><tr>"
            "<th>mode</th><th>N truth-matched photons (10 files)</th><th>E<sub>&gamma;</sub> 10&ndash;90% [GeV]</th>"
            "<th>median [GeV]</th>" + heads + f"</tr>{rows}</table>")


def _zbb_merging_summary_table(data):
    rows = ""
    names = {"pi0": "&pi;<sup>0</sup>&rarr;&gamma;&gamma;", "eta": "&eta;&rarr;&gamma;&gamma;"}
    for key in ("pi0", "eta"):
        s = data["zbb_summary"][key]
        cells = ""
        for k, _ in MERGE_COLS:
            d = s["merged_above_2GeV"][k]
            pct = "" if d["k"] == 0 else f" ({100 * d['fraction']:.2f}%)"
            cells += f"<td>{d['k']} / {d['n']:,}{pct}</td>"
        rows += (f"<tr><td>{names[key]}</td><td>{s['n_all']:,} / {s['n_above_2GeV']:,}</td>"
                 f"<td>{s['median_E_GeV']:.2f}</td><td>{s['max_E_GeV']:.1f}</td>{cells}</tr>")
    heads = "".join(f"<th>merged: {lab}</th>" for _, lab in MERGE_COLS)
    return ("<table class='text' style='font-size:.76em'><tr>"
            "<th>truth species (Z&rarr;b&#772;b, first 1,000 events)</th><th>N all / N &gt;2 GeV</th>"
            "<th>median E &gt;2 GeV [GeV]</th><th>max E [GeV]</th>" + heads + f"</tr>{rows}</table>")


def _neutral_veto_summary(data):
    """Tables for the Z->bb pi0/eta rate and mass-window veto-power block."""
    names = {"pi0": "&pi;<sup>0</sup>&rarr;&gamma;&gamma;", "eta": "&eta;&rarr;&gamma;&gamma;"}
    rate_rows = ""
    for sp in ("pi0", "eta"):
        r = data["rates"][sp]
        rate_rows += (
            f"<tr><td>{names[sp]}</td><td>{r['n']:,}</td><td>{r['per_zbb_event']:.2f}</td>"
            f"<td>{r['expected_tera_z']:.2e}</td><td>{r['median_E_GeV']:.2f}</td>"
            f"<td>{r['energy_thresholds']['2.0']['per_zbb_event']:.2f}</td>"
            f"<td>{r['energy_thresholds']['5.0']['per_zbb_event']:.2f}</td>"
            f"<td>{r['energy_thresholds']['10.0']['per_zbb_event']:.3f}</td>"
            f"<td>{_fmt_pct(r['fraction_leading_photon_gt_2GeV'])}</td></tr>")
    rates = ("<table class='text' style='font-size:.78em'><tr>"
             "<th>truth species (first 1,000 central Z&rarr;b&#772;b events)</th><th>N</th>"
             "<th>per Z&rarr;b&#772;b event</th><th>Tera-Z expected</th><th>median E [GeV]</th>"
             "<th>N(E&gt;2 GeV)/event</th><th>N(E&gt;5 GeV)/event</th><th>N(E&gt;10 GeV)/event</th>"
             "<th>leading photon &gt;2 GeV</th></tr>" + rate_rows + "</table>")
    labels = {
        "idea_delphes": "IDEA ref (0.02 tower)", "idea_crystal": "IDEA crystal (10 mm)",
        "cld": "CLD (5 mm)", "allegro": "ALLEGRO (5 mm)",
        "grainita": "GRAiNITA (0.01 tower)", "best": "best (benchmark)",
    }
    veto_tables = ""
    for sp in ("pi0", "eta"):
        ws = sorted(data["designs"]["idea_delphes"][sp]["windows"], key=int)
        head = "".join(f"<th>W = &plusmn;{w} MeV: vetoed % (cond. %)</th>" for w in ws)
        rows = ""
        for name in ("idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"):
            d = data["designs"][name][sp]
            cells = ""
            for w in ws:
                x = d["windows"][w]
                cells += (f"<td>{_fmt_pct(x['veto_fraction_all'])} "
                          f"({_fmt_pct(x['veto_fraction_among_vetoable'])})</td>")
            label = f"<i>{labels[name]}</i>" if name == "best" else f"<code>{name}</code>"
            rows += (f"<tr><td>{label}</td><td>{100*d['pair_reconstructed_fraction_all']:.1f}%</td>"
                     f"<td>{100*d['vetoable_fraction_all']:.1f}%</td>{cells}</tr>")
        veto_tables += (
            f"<table class='text' style='font-size:.74em'><tr><th>{names[sp]} design</th>"
            f"<th>pair reconstructed % all</th><th>vetoable % all</th>{head}</tr>{rows}</table>")
    return rates, veto_tables


def _signal_table(signals):
    rows_spec = [
        ("idea_delphes", "IDEA reference"),
        ("idea_crystal", "IDEA crystal"),
        ("cld", "CLD"),
        ("allegro", "ALLEGRO"),
        ("grainita", "GRAiNITA"),
        ("best", "best (benchmark)"),
    ]
    mode_keys = ["lb2lgamma", "bs2mumugamma", "bs2gammagamma", "bs2kstgamma"]
    headers = ["design", "&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;", "B<sub>s</sub>&rarr;&mu;&mu;&gamma;",
               "B<sub>s</sub>&rarr;&gamma;&gamma;", "B<sub>s</sub>&rarr;K*<sup>0</sup>&gamma;"]
    rows = ""
    for key, label in rows_spec:
        cells = ""
        missing = False
        for k in mode_keys:
            d = signals["modes"][k]["designs"].get(key)
            if not d:
                missing = True
                break
            cells += f"<td>{1000 * d['width_gev']:.0f}</td>"
        if missing:
            continue
        name = f"<i>{_esc(label)}</i>" if key == "best" else f"<code>{_esc(key)}</code>"
        rows += f"<tr><td>{name}</td>{cells}</tr>"
    return (f"<table class='text' style='font-size:.88em'><tr>{''.join(f'<th>{h}</th>' for h in headers)}</tr>"
            f"{rows}</table>")


def _counts(table):
    names = [d["name"] for d in table["designs"]]
    return (f"{len(names)} v3 rows: 1 reference closure, 4 general detector proxies "
            f"(idea_crystal, cld, allegro, grainita), 4 angular brackets (CLD and ALLEGRO), "
            f"1 idealised benchmark (best).")


def page_html(h, repo):
    page, block, img = h["page"], h["block"], h["img"]
    root = Path(repo)
    cfg = _load(root, "config/central_configuration.json")
    v1 = _load(root, "config/calo_designs_v1.json")
    v2 = _load(root, "config/calo_designs_v2.json")
    budget = _load(root, "config/calo_designs_budget.json")
    v3 = _load(root, "config/calo_designs_v3.json")
    signals = _load(root, "presentations/calo_designs_v3_20261206/signal_designs_summary.json")
    pi0_energy_data = _load(root, "docs/data/calo_pi0_energy_spectra_20261216.json")
    zbb_merging_data = _load(root, "docs/data/calo_zbb_neutral_merging_20261216.json")
    neutral_veto_data = _load(root, "docs/data/gg_neutral_veto_power_20261216.json")
    common = cfg.get("calo_production_recipes", {}).get("common", {})

    q = block("Question", "<p>Which detector cards, calorimeter designs and scan tables should be carried "
              "forward as general configurations, and which should be kept only to reproduce a named "
              "historical result? This page is a decision catalogue; it does not change the registry "
              "or delete any file.</p>"
              "<div class='note'><b>Proposed general set (for PI confirmation)</b><ul>"
              "<li><b>Reference:</b> <code>reference_idea_2t</code> at Stage 0 and <code>idea_delphes</code> "
              "as the v3 closure row. Nothing else is the reference to the central Z samples.</li>"
              "<li><b>General ECAL comparison:</b> four alternative v3 detector proxies <code>idea_crystal</code>, "
              "<code>cld</code>, <code>allegro</code>, <code>grainita</code> (with the reference "
              "<code>idea_delphes</code> as the fifth baseline row), always with the "
              "<code>cld_ang0p8</code>/<code>cld_ang4</code> and <code>allegro_ang0p8</code>/"
              "<code>allegro_ang4</code> brackets when quoting CLD/ALLEGRO precision.</li>"
              "<li><b>Benchmark only:</b> <code>best</code>. Never count it as an achievable detector.</li>"
              "<li><b>Full-detector cross-checks:</b> keep <code>pr226_idea_upstream_2t</code> and "
              "<code>pr226_alfa_grainita_3t</code> as named validation scenarios, not as the default "
              "production baseline.</li>"
              "<li><b>Retire from the general menu:</b> the code-only/field-only Delphes cards, the "
              "invalid legacy 3 T card, the unused probes, and all v1/v2/scan/budget tables as production "
              "configurations. Keep their files as provenance.</li></ul></div>", "answer")

    layers = block("The four layers: do not mix them", (
        "<table class='text' style='font-size:.92em'><tr><th>layer</th><th>what it is</th>"
        "<th>items in this repository</th><th>intended use</th></tr>"
        "<tr><td>A. Stage-0 detector</td><td>New Delphes card/stack producing new EDM4hep events; "
        "changes tracking, field, material, acceptance and threshold as well as the ECAL.</td>"
        "<td>5 production scenarios + 6 probes</td><td>Named private detector simulations; only the "
        "reference card matches central Z samples.</td></tr>"
        "<tr><td>B. Stage-1 ECAL emulation</td><td>Rebuilds only the candidate neutral from its MC links "
        "and same-parent &pi;<sup>0</sup>/&eta; photons; applies energy, direction, merging and threshold "
        "rules.</td><td>10 rows of <code>config/calo_designs_v3.json</code></td>"
        "<td>General ECAL comparison on existing Stage-0 events; not a regenerated detector sample.</td></tr>"
        "<tr><td>C. Analysis axes and benchmark</td><td>One-dimensional bands, threshold scans and an "
        "idealised point; not additional detectors.</td><td>angular brackets, threshold axis "
        "(0.2/0.5/1/2 GeV), <code>best</code></td><td>Systematic brackets and benchmarks, always labelled.</td></tr>"
        "<tr><td>D. Historical and diagnostic tables</td><td>Earlier response recipes kept for exact "
        "reproduction.</td><td>v1, v2, v3, budget, scan_d rows</td><td>Reproduce named historical outputs; "
        "only v3 is canonical for new scans.</td></tr></table>"), "layers")

    sel = block("Proposed set to carry forward", (
        "<table class='text'><tr><th>role</th><th>keep</th><th>rule</th></tr>"
        "<tr><td>Reference</td><td><code>reference_idea_2t</code> + <code>idea_delphes</code></td>"
        "<td>The only comparison to central Z samples; closure row is not upstream IDEA.</td></tr>"
        "<tr><td>General detector comparison</td><td><code>idea_crystal</code>, <code>cld</code>, "
        "<code>allegro</code>, <code>grainita</code></td><td>Use v3; quote CLD/ALLEGRO with their "
        "angular brackets.</td></tr>"
        "<tr><td>Angular uncertainty brackets</td><td><code>cld_ang0p8</code>, <code>cld_ang4</code>, "
        "<code>allegro_ang0p8</code>, <code>allegro_ang4</code></td><td>Not separate designs; bracket "
        "the unpublished angular resolution.</td></tr>"
        "<tr><td>Idealised benchmark</td><td><code>best</code></td><td>Upper-bound only; never a detector "
        "recommendation.</td></tr>"
        "<tr><td>Full-detector validation</td><td><code>pr226_idea_upstream_2t</code>, "
        "<code>pr226_alfa_grainita_3t</code></td><td>Named cross-checks; need private Z samples for "
        "background claims.</td></tr>"
        "<tr><td>Threshold and diagnostic tools</td><td>v3 threshold axis; offline whole-event path; "
        "<code>calo_designs_budget.json</code></td><td>Analysis axes/diagnostics, not production detector "
        "configurations.</td></tr></table>"), "keep-set")

    scen = block("Stage-0 scenarios: what to keep and what to retire", (
        "<p>Order follows the central production recipes: 5 production scenarios first, then 6 probes. "
        "The proposal is to keep one reference, two named validation scenarios, and conditional access "
        "to a threshold probe; retire the rest from the general menu.</p>"
        + _scenario_table(cfg, common)
        + "<p class='upd'>Cards are hashed in <code>config/central_configuration.json</code>; use "
        "<code>scripts/fccstudy.py</code> with a named scenario rather than passing a card path by hand.</p>"),
        "scenarios")

    card_only = block("Cards that are not production scenarios", _card_only_table(cfg, common), "source-cards")

    emu = block("v3 emulated designs: what each row means", (
        "<p>" + _counts(v3) + " Only the four detector proxies are general comparison rows; the "
        "reference, brackets and benchmark have distinct roles. Parameters are split into explicit "
        "columns below; the figures after this table show the response curves and the effect in the "
        "frozen v3 signal samples.</p>" + _design_table(v3)),
        "emulated")

    terms = block("Resolution terms per design (review table)", (
        _resolution_terms_table(v3)
        + "<p class='upd'><b>Energy:</b> &sigma;(E)/E = &radic;((a<sub>E</sub>/&radic;E)&sup2; + "
        "c<sub>E</sub>&sup2; + (n<sub>E</sub>/E)&sup2;), with E in GeV; stochastic and constant terms "
        "are percentages, noise is MeV. <b>Angular:</b> &sigma;(&theta;) = 10<sup>&minus;3</sup> "
        "&radic;(a<sub>&theta;</sub>&sup2;/E + b<sub>&theta;</sub>&sup2;/E&sup2; + "
        "c<sub>&theta;</sub>&sup2;) rad, i.e. the same numerical expression in mrad for E in GeV; "
        "a<sub>&theta;</sub>, b<sub>&theta;</sub>, c<sub>&theta;</sub> are the raw v3 coefficients. "
        "<code>idea_delphes</code> has no formula: its direction is uniform in the 0.02 &eta;&ndash;&phi; "
        "tower (~8.2 mrad effective). All rows use the 2 GeV candidate threshold; merge rules are in the "
        "table above. Values are read directly from <code>config/calo_designs_v3.json</code>.</p>"),
        "resolution-terms")

    refs = block("References and evidence for each design", (
        _reference_table(v3)
        + "<p class='upd'>References are given for every card-backed row; where no published photon "
        "angular resolution was found, the table says so explicitly and the angular bracket rows are "
        "scans, not detector claims. The crystal and GRAiNITA rows use card response formulas on the "
        "reference samples; they are not full regenerated detector simulations.</p>"),
        "design-references")

    param = block("Response parameters of the kept v3 designs", (
        img("plots/config/config_choices_parameters_20261216.png",
            "Energy resolution (left) and photon angular resolution (right) computed from "
            "<code>config/calo_designs_v3.json</code>. The reference towers and the crystal row share the same "
            "energy terms. CLD and ALLEGRO use the same assumed central angular term in v3; the shaded "
            "band is the 0.8&ndash;4 mrad/&radic;E bracket. <code>best</code> is the idealised benchmark.", 980)
        + "<p class='upd'>Energy curves use &sigma;(E)/E = &radic;((a/&radic;E)&sup2; + c&sup2; + "
        "(n/E)&sup2;); angular curves use &sigma;(&theta;) = &radic;((a/&radic;E)&sup2; + "
        "(b/E)&sup2; + c&sup2;) mrad. The reference <code>idea_delphes</code> row is a uniform 0.02&nbsp;"
        "tower, plotted at its ~8.2 mrad effective value. Tower merging is two-dimensional bin "
        "membership, not a radial distance.</p>"),
        "response-parameters")

    pi0 = block("&pi;<sup>0</sup>&rarr;&gamma;&gamma; separation versus granularity", (
        img("plots/config/config_choices_pi0_merging_20261216.png",
            "Truth &pi;<sup>0</sup>&rarr;&gamma;&gamma; geometry. Sample: first 3,000 events from "
            "each of <code>bd2pi0pi0_nev100000_chunk0_IDEA_edm4hep.root</code>, "
            "<code>bd2pi0pi0_nev100000_chunk10_IDEA_edm4hep.root</code> (forced "
            "B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup>) and "
            "<code>Lb2LambdaPi0Physics_nev1000000_chunk0_IDEA_edm4hep.root</code> (forced "
            "&Lambda;<sub>b</sub>&rarr;&Lambda;&pi;<sup>0</sup>); no detector response applied. "
            "Left: each hexbin is the number of truth &pi;<sup>0</sup>&rarr;&gamma;&gamma; pairs in "
            "that (E<sub>&pi;<sup>0</sup></sub>, &theta;<sub>&gamma;&gamma;</sub>) bin; colour is on a "
            "log count scale (colourbar). Each horizontal line is that scenario's merge scale in "
            "opening angle: above the line the two photons are separated (resolved), below the line "
            "they are inside the merge scale (one cluster). Right: fraction of &pi;<sup>0</sup> pairs "
            "whose separation at the ECAL front face is below the scenario's merge scale; green band "
            "(&lt;50%) is mostly resolved, orange band (&gt;50%) is mostly merged/unresolved. The "
            "legend quotes the truth-sample E<sub>50</sub>, the energy above which the majority of "
            "&pi;<sup>0</sup> in that bin are merged. Tower designs use the equivalent "
            "R&times;tower-width scale; actual tower merging is 2D &eta;&ndash;&phi; bin membership.",
            980)
        + "<p class='upd'>Merge scales: 5&nbsp;mm for CLD/ALLEGRO/<code>best</code>, 10&nbsp;mm for "
        "the IDEA crystal, ~22.5&nbsp;mm equivalent for the GRAiNITA 0.01 tower, and ~45&nbsp;mm "
        "equivalent for the reference 0.02 tower. This is a truth-level geometry diagnostic, not a "
        "regenerated detector sample. E<sub>50</sub> is a majority threshold for this sample, not a "
        "sharp boundary: at fixed &pi;<sup>0</sup> energy the opening angle still has a distribution.</p>"),
        "pi0-merging")

    forced_names = sorted({
        Path(f).name
        for s in pi0_energy_data["sample_summary"]
        if s["kind"] == "forced B decay"
        for f in s["files"]
    })
    pi0_energy = block("Typical &pi;<sup>0</sup> energy spectra in the input samples", (
        img("plots/config/config_choices_pi0_energy_spectrum_20261216.png",
            "Truth &pi;<sup>0</sup> energy spectra. Left: normalized density of truth "
            "&pi;<sup>0</sup>&rarr;&gamma;&gamma; energy from the first 1,000 events per flavour in the "
            "central Winter2023 IDEA Z&rarr;b&#772;b, c&#772;c, s&#772;s and ud samples, plus the "
            "forced B-decay samples from the separation figure; no detector response applied. The "
            "black curve is the Z&rarr;q&#772;q cocktail weighted by BF(Z&rarr;qq) from "
            "<code>config/radiative_bf_reference.json</code> (bb 0.150, cc 0.1203, ss 0.156, ud 0.272). "
            "Right: fraction of truth &pi;<sup>0</sup> above an energy threshold E<sub>cut</sub>. "
            "Vertical dotted lines mark the majority-merged E<sub>50</sub> values from the separation "
            "figure (reference &asymp;16 GeV; GRAiNITA &asymp;33 GeV); the 5 mm and 10 mm designs stay "
            "below 50% merged up to 60 GeV (off scale).", 980)
        + "<p class='upd'>Central source files: first file in each "
        "<code>p8_ee_Z{bb,cc,ss,ud}_ecm91</code> directory (shown in the table); forced B-decay "
        "files: " + ", ".join(f"<code>{_esc(n)}</code>" for n in forced_names) +
        ". Forced spectra use the first 3,000 events per chunk. These are truth-level sample "
        "fractions, not detector-merged probabilities; values are read from "
        "<code>docs/data/calo_pi0_energy_spectra_20261216.json</code>.</p>"
        + _pi0_energy_table(pi0_energy_data)
        + "<p class='upd'>Median energies are around 1.1&ndash;1.2 GeV; only 0.9% of the BF-weighted "
        "Z&rarr;qq cocktail lies above 16 GeV and 0.02% above 33 GeV, whereas the forced "
        "B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> and &Lambda;<sub>b</sub>&rarr;&Lambda;&pi;<sup>0</sup> "
        "samples have 10.2% and 5.9% above 16 GeV. The high-energy region relevant for merged "
        "&pi;<sup>0</sup> showers is therefore a small tail of the inclusive Z&rarr;qq input, which is "
        "why the separation figure uses a forced B-decay sample to make the geometry visible.</p>"),
        "pi0-energy")

    zbb_modes = block("Granularity, merged &pi;<sup>0</sup>/&eta; in Z&rarr;b&#772;b and the mode-photon proxy", (
        img("plots/config/config_choices_zbb_neutral_merging_modes_20261216.png",
            "Top: 10&ndash;90% energy range (bar) and median (tick) of truth-matched reconstructed signal "
            "photons in the frozen v3 stage-1 samples (first 10 files per mode; &Lambda;<sub>b</sub>&rarr;"
            "&Lambda;&gamma; 54,728; B<sup>0</sup>&rarr;K*<sup>0</sup>&gamma; 9,642; "
            "B<sub>s</sub>&rarr;&mu;&mu;&gamma; 5,859; B<sub>s</sub>&rarr;&gamma;&gamma; 16,772). "
            "Bottom left: conditional fraction of truth &pi;<sup>0</sup>&rarr;&gamma;&gamma; pairs whose "
            "two photons fall in one cluster versus &pi;<sup>0</sup> energy; bottom right: same for "
            "&eta;&rarr;&gamma;&gamma;. Curves use high-stat forced Stage-0 truth samples (44,663 "
            "&pi;<sup>0</sup> pairs; 3,929 &eta; pairs) with the exact v3 merge rules: 2D &eta;&ndash;&phi; "
            "tower membership for 0.02 (reference) and 0.01 (GRAiNITA), and 5/10 mm distance at the ECAL "
            "face for CLD/ALLEGRO/<code>best</code> and the crystal. Error bars are 68% Wilson binomial "
            "intervals; bins with fewer than 20 pairs are not drawn. The inset boxes give the direct "
            "Z&rarr;b&#772;b result from the first 1,000 central events. No detector response, shower "
            "shape or &pi;<sup>0</sup> reconstruction is applied.", 1000)
        + "<p class='upd'><b>How to read the proxy.</b> The curves give the conditional probability "
        "that a spin-0 neutral with energy E decays to two photons inside one cluster. The forced samples "
        "supply the shape at high energy; the Z&rarr;b&#772;b sample supplies the physical spectrum and "
        "the weighted result. At fixed E the isotropic two-body decay distribution is the same, so the "
        "conditional curve is a kinematic truth proxy, not a detector efficiency. The top strip overlays "
        "where our signal photons actually sit; it does not mean those photons are &pi;<sup>0</sup>s, and "
        "E<sub>neutral</sub> = E<sub>&gamma;</sub> is not a background rate.</p>"
        + "<p><b>Granularity versus energy/angular resolution.</b> A single photon is one electromagnetic "
        "shower; its reconstructed energy and direction are set by the energy and angular response. A "
        "&pi;<sup>0</sup> or &eta; gives two photons whose opening angle scales as "
        "&theta;<sub>&gamma;&gamma;</sub> &asymp; 2m/E. If the two showers fall inside the clustering "
        "scale they merge into one cluster carrying the full neutral energy and can mimic a single "
        "photon; if they are resolved, the pair invariant mass can veto the neutral. Fine granularity "
        "raises the energy up to which this separation works, independently of the stochastic energy "
        "resolution. Here the v3 tower rows are two-dimensional &eta;&ndash;&phi; bins, not radial "
        "distances: the 0.02 reference tower starts merging &pi;<sup>0</sup> above ~10&ndash;15 GeV, "
        "reaching 11&ndash;19% at 20&ndash;30 GeV and ~25% at 30&ndash;40 GeV, while the 0.01 "
        "GRAiNITA tower is about 4&times; smaller in area and stays at 0.3&ndash;2.9% over the same "
        "range. The 10 mm crystal and 5 mm CLD/ALLEGRO/<code>best</code> distance rules have zero "
        "observed merging for &pi;<sup>0</sup> up to 50 GeV in this truth geometry (5 mm is "
        "kinematically below the minimal &pi;<sup>0</sup> opening angle until ~120 GeV; 10 mm until "
        "~60 GeV at R = 2.25 m).</p>"
        + "<p><b>Z&rarr;b&#772;b weighting and the &eta; case.</b> In the first 1,000 central "
        "Z&rarr;b&#772;b events, the neutral spectrum is soft: 10,191 &pi;<sup>0</sup> (3,003 above "
        "2 GeV, median 3.53 GeV) and 432 &eta; (251 above 2 GeV, median 4.11 GeV). Only 2 of 3,003 "
        "&pi;<sup>0</sup> above 2 GeV merge in the reference 0.02 tower (0.07%); all other kept "
        "granularities give 0/3,003, and all four give 0/251 &eta;. The &eta; is much heavier than "
        "the &pi;<sup>0</sup> (m<sub>&eta;</sub>/m<sub>&pi;<sup>0</sup></sub> = 4.06), so its two "
        "photons are wider by the same factor at fixed energy: the forced sample has 0 merged &eta; "
        "out of 3,269 above 2 GeV up to 41 GeV, and the 0.02-tower kinematic merging scale is only "
        "~55 GeV, far above the signal-photon 90% range. &eta;&rarr;&gamma;&gamma; is therefore not "
        "a merged-cluster problem for any kept design in this energy range (it still enters if one "
        "photon is lost or the pair is partially reconstructed).</p>"
        + _zbb_merging_modes_table(zbb_merging_data)
        + "<p class='upd'>Mode proxy: conditional merged probability averaged over the truth-matched "
        "signal-photon energy distribution of each frozen v3 mode; <b>&eta; proxy is 0 for every mode "
        "and design</b>. This is the quantity shown by the top-strip overlay. The Z&rarr;b&#772;b "
        "spectrum is much softer than the signal photons, so its overall merged fraction is small "
        "(0.07% for the reference), but the signal energies sit in the region where a coarse tower "
        "would merge a &pi;<sup>0</sup> of that energy.</p>"
        + _zbb_merging_summary_table(zbb_merging_data)
        + "<p class='upd'>Direct Z&rarr;b&#772;b truth summary from central "
        "<code>p8_ee_Zbb_ecm91/events_*.root</code>, first 1,000 events (AGENTS.md development cap); "
        "values and provenance are in <code>docs/data/calo_zbb_neutral_merging_20261216.json</code>. "
        "Zero observed counts are sample statements: the 68% Wilson upper bound is 0.033% for "
        "0/3,003 &pi;<sup>0</sup> and 0.40% for 0/251 &eta;. A full detector-response/shower-shape "
        "study is still required for a background-yield claim.</p>"),
        "zbb-merging-modes")

    neutral_rates_table, neutral_veto_tables = _neutral_veto_summary(neutral_veto_data)
    neutral_veto = block("&pi;<sup>0</sup>/&eta; rates and veto power per detector scenario", (
        img("plots/config/gg_neutral_veto_power_20261216.png",
            "Top: &pi;<sup>0</sup> and &eta; mass resolution (&sigma;<sub>68</sub> = half the "
            "16&ndash;84% interval of the reconstructed &gamma;&gamma; mass) versus truth neutral "
            "energy, from forced high-statistics truth pairs smeared with the v3 energy/angular terms "
            "and resolved with the v3 merge rules. Bottom: fraction of all truth Z&rarr;b&#772;b "
            "neutrals vetoed by a mass window versus window half-width, for the first 1,000 central "
            "events; curves are the overall fraction of all truth pairs, and the legend gives the "
            "fraction that is vetoable (leading smeared photon &gt;2 GeV, partner &gt;0.2 GeV for "
            "&pi;<sup>0</sup> or &gt;1.0 GeV for &eta;). Error bars are 68% Wilson intervals. "
            "Truth-level pair response; no random-coincidence signal loss, shower shape or "
            "reconstruction inefficiency.", 1000)
        + "<p class='upd'>The first 1,000 central Winter2023 Z&rarr;b&#772;b events contain "
        "10,191 truth &pi;<sup>0</sup>&rarr;&gamma;&gamma; pairs (10.19 per Z&rarr;b&#772;b event) "
        "and 432 &eta;&rarr;&gamma;&gamma; pairs (0.432 per event). At Tera-Z "
        "(N<sub>Z</sub> = 6&times;10<sup>12</sup>, B(Z&rarr;b&#772;b) = 0.15) this is "
        "9.17&times;10<sup>12</sup> &pi;<sup>0</sup>&rarr;&gamma;&gamma; and "
        "3.89&times;10<sup>11</sup> &eta;&rarr;&gamma;&gamma;. The sample is dominated by soft "
        "neutrals: median E is 1.12 GeV for &pi;<sup>0</sup> and 2.36 GeV for &eta;, and only "
        "20.9% of &pi;<sup>0</sup> and 44.0% of &eta; have a truth leading photon above 2 GeV. "
        "For candidate-like neutrals with a leading photon &gt;2 GeV, there are 3.003 "
        "&pi;<sup>0</sup>/event and 0.251 &eta;/event (2.70&times;10<sup>12</sup> and "
        "2.26&times;10<sup>11</sup> at Tera-Z).</p>"
        + neutral_rates_table
        + "<p class='upd'>Counting is truth-level; the sample selection requires both daughters "
        "to be final-state photons, so &pi;<sup>0</sup>/&eta; Dalitz and other decays are not "
        "included. The 1,000-event Z&rarr;b&#772;b sample gives &asymp;1% statistical precision "
        "on the inclusive &pi;<sup>0</sup> rate and &asymp;4.8% on &eta;; the high-energy "
        "threshold rows have only a few events and are shown as sample counts, not precise rates.</p>"
        + "<p><b>What can be paired and vetoed.</b> A pair is reconstructed when both photons "
        "are accepted (|&eta;|&le;3), fall in different v3 clusters, and both smeared energies "
        "exceed 0.2 GeV. Across the kept designs this is 53.9&ndash;54.7% of all &pi;<sup>0</sup> "
        "and 84.0&ndash;85.0% of all &eta;; the &eta; is easier because its opening angle is 4.06 "
        "times larger at fixed energy. The smaller <code>vetoable</code> fraction (17.5&ndash;17.8% "
        "for &pi;<sup>0</sup>, 22.0&ndash;23.6% for &eta;) additionally requires a &gt;2 GeV "
        "leading cluster and a partner above the named threshold. The table below quotes the "
        "fraction of <i>all</i> truth neutrals vetoed by the mass window (overall) and, in "
        "parentheses, the fraction of vetoable pairs passing the same window. Narrow windows "
        "separate the calorimeter scenarios most clearly: for W = &plusmn;10 MeV, the reference "
        "0.02 tower keeps 49.9% of vetoable &pi;<sup>0</sup> while CLD keeps 57.1%, ALLEGRO 77.6%, "
        "IDEA crystal 99.0%, and GRAiNITA 99.6% (conditional). A &plusmn;50 MeV window recovers "
        "96.4% even in the reference tower but has four times more phase space for random "
        "coincidences with signal photons; the candidate-level signal loss is not included in "
        "this truth-pair efficiency and must come from the existing named veto scenario.</p>"
        + neutral_veto_tables
        + "<p class='upd'>The resolution curves in the top panels use the forced high-statistics "
        "truth samples (two 3,000-event B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> "
        "chunks = 6,000 events, plus 3,000 Lambda<sub>b</sub>&rarr;&Lambda;&pi;<sup>0</sup>, and 3,000 "
        "Lambda<sub>b</sub>&rarr;&Lambda;&eta; events; 2&ndash;50 GeV bins with at least 20 "
        "pairs). For the reference 0.02 tower the &pi;<sup>0</sup> width grows from 11 MeV at "
        "3 GeV to 108 MeV at 39 GeV because the fixed tower angular uncertainty becomes larger "
        "than the shrinking two-photon opening angle; the crystal and GRAiNITA remain at "
        "&asymp;3&ndash;6 MeV over the same range. CLD shows the competition between improving "
        "stochastic energy resolution and degrading angular resolution: its &pi;<sup>0</sup> width "
        "falls from 14 MeV at 3 GeV to &asymp;11 MeV around 10&ndash;15 GeV and then rises to "
        "14 MeV at 39 GeV. The Z&rarr;b&#772;b spectrum is much softer than the forced signal-like "
        "sample, so in the integrated veto the detailed energy-dependent widths are weighted by "
        "the low-energy neutral spectrum; the vetoable fractions above 2 GeV are therefore the "
        "more relevant numbers for a candidate veto. These are expected truth-level rates and "
        "efficiencies, not a measured background yield.</p>"
        "Source: <code>docs/data/gg_neutral_veto_power_20261216.json</code>; "
        "script: <code>studies/calo_designs/gg_neutral_veto_power.py</code>. Merge rules, smearing "
        "and thresholds are the v3 configuration. Design parameters and references are in "
        "<a href='#design-references'>References and evidence for each design</a> and "
        "<a href='detector_setups.html#emulated'>the central emulated-design table</a>. Zero or tiny "
        "high-energy counts are sample statements, not physical zeros; no shower-shape, overlap or "
        "random-coincidence model is applied.</p>"),
        "neutral-veto-power")

    counts = []
    for k in ["lb2lgamma", "bs2mumugamma", "bs2gammagamma", "bs2kstgamma"]:
        s = signals["modes"][k]["source"]
        counts.append(f"{s['candidates']:,}")
    effect = block("Effect in the frozen v3 simulated signal samples", (
        img("plots/config/config_choices_signal_effect_20261216.png",
            "Signal mass width (IQR/1.35) per kept setup for the four frozen v3 signal channels; "
            "each channel uses 100k generated decays. <code>best</code> is the idealised benchmark. These are "
            "truth-matched truth-level ECAL emulations, not regenerated Delphes samples.", 980)
        + "<p class='upd'>Table: IQR/1.35 width in MeV; processed candidate counts before "
        f"design-specific losses are &Lambda;<sub>b</sub>&rarr;&Lambda;&gamma; {counts[0]}, "
        f"B<sub>s</sub>&rarr;&mu;&mu;&gamma; {counts[1]}, "
        f"B<sub>s</sub>&rarr;&gamma;&gamma; {counts[2]}, "
        f"B<sub>s</sub>&rarr;K*<sup>0</sup>&gamma; {counts[3]}. Angular bracket rows are not "
        "separate designs and are not repeated in the table. Source: "
        "<code>presentations/calo_designs_v3_20261206/signal_designs_summary.json</code>.</p>"
        + _signal_table(signals)),
        "signal-effect")

    legacy = block("Historical tables, scans and code paths", (
        "<table class='text' style='font-size:.9em'><tr><th>item</th><th>what it is</th><th>proposal</th></tr>"
        f"<tr><td><code>calo_designs_v1.json</code></td><td>{len(v1['designs'])} rows: v1 constant angular terms plus "
        "<code>scan_d2</code> ... <code>scan_d45</code> merge scans.</td><td>ARCHIVE for frozen "
        "2026-12-05 results; not for new scans.</td></tr>"
        f"<tr><td><code>calo_designs_v2.json</code></td><td>{len(v2['designs'])} rows: v1 plus an <code>alfa_card</code> row.</td>"
        "<td>ARCHIVE; transitional table replaced by v3 <code>grainita</code>.</td></tr>"
        f"<tr><td><code>calo_designs_budget.json</code></td><td>{len(budget['designs'])} rows: each design with full response, "
        "energy-only (<code>_E</code>) and direction-only (<code>_A</code>).</td><td>KEEP as a "
        "resolution-budget diagnostic; not detector configurations.</td></tr>"
        "<tr><td><code>calo_designs_v3.json</code></td><td>Canonical 10-row table with energy-dependent "
        "angles and threshold axis.</td><td>KEEP as the only table for new emulated comparisons.</td></tr>"
        "<tr><td><code>scan_d2</code> ... <code>scan_d45</code></td><td>Merge-distance scan embedded in "
        "v1/v2.</td><td>SCAN ONLY; not separate detector designs and not carried into v3.</td></tr>"
        "<tr><td>Stage-1 candidate neutral<br><code>calo_emulation.h</code></td><td>Canonical design-table "
        "emulation on existing Stage-0 events; limited to the 2 GeV candidate collection.</td>"
        "<td>KEEP as canonical ECAL comparison path.</td></tr>"
        "<tr><td>Offline whole-event photons<br><code>gg_pi0_veto_designs.py</code></td><td>Whole-event "
        "MC-photon clustering and veto/threshold scan; uses v1 constants or the angular scan; not a "
        "second general design table.</td><td>KEEP for veto systematics and sub-2 GeV threshold studies "
        "only; unify with Stage 1 later.</td></tr>"
        "<tr><td>Parametric signal scan<br><code>calorimeter_resolution_scan.py</code></td><td>Analytic "
        "truth-level response/migration scan; no shower merging, efficiency or selection.</td>"
        "<td>KEEP as a diagnostic; never label as a full detector simulation.</td></tr>"
        "<tr><td>Old reco configs<br><code>*_calo_designs.json</code>, <code>*_calo_budget.json</code>, "
        "<code>*_calo_designs_v2.json</code></td><td>Configs pointing to historical tables.</td>"
        "<td>ARCHIVE; new runs point to <code>*_calo_v3.json</code> and the canonical table path.</td></tr>"
        "</table>"), "legacy")

    traps = block("Labels that must not be confused", (
        "<ul>"
        "<li><b><code>idea_delphes</code> is not upstream IDEA.</b> It emulates our central reference "
        "card with 0.02 towers (~8 mrad). Upstream IDEA (<code>pr226_idea_upstream_2t</code>) has "
        "~0.4-0.5 mrad and a changed tracker; it is a separate simulation cross-check.</li>"
        "<li><b><code>idea_crystal</code> is an emulated ECAL variant.</b> Its photon direction comes "
        "from the upstream IDEA angular model, but the sample is the reference IDEA sample; it is not "
        "a full crystal detector simulation.</li>"
        "<li><b><code>grainita</code> is not the full ALFA detector.</b> The emulated row applies ALFA "
        "ECAL terms to the reference sample at 2 GeV; <code>pr226_alfa_grainita_3t</code> also changes "
        "field, tracker and threshold to 0.2 GeV.</li>"
        "<li><b><code>best</code> is a benchmark, not a design.</b> Keep it in plots only with the "
        "idealised label; do not include it in a detector-choice ranking.</li>"
        "<li><b>Angular bracket rows are not extra detectors.</b> <code>cld_ang0p8</code>/"
        "<code>cld_ang4</code> and the ALLEGRO pair bracket an unpublished angular term.</li>"
        "<li><b><code>idea_gran010_2t</code> is not v3 <code>grainita</code>.</b> It is a 0.01-tower "
        "Stage-0 probe used by one legacy B<sup>+</sup>&rarr;&ell;&nu;&gamma; sample; the v3 row is a "
        "Stage-1 ECAL emulation with ALFA/GRAiNITA terms.</li>"
        "<li><b>Two emulation paths are not two configuration sets.</b> The Stage-1 candidate path is "
        "canonical for detector comparisons; the whole-event path is for vetoes and threshold scans. "
        "Do not mix their numbers as if they used the same response definition.</li>"
        "</ul>"), "traps")

    decision = block("PI decisions and next cleanup", (
        "<ol>"
        "<li>Confirm the general set: reference <code>reference_idea_2t</code> + four v3 detector "
        "proxies, with brackets and <code>best</code> labelled as such.</li>"
        "<li>Confirm retirement from the general menu of <code>idea_2t_pr226_ourcard</code> (code-only "
        "closure), <code>idea_3t_legacy</code> (invalid), unused probes and historical tables; keep "
        "their files and frozen outputs as provenance.</li>"
        "<li>Decide whether to retain the two full-detector validation scenarios for a future private "
        "Z&rarr;b&#772;b production: <code>pr226_idea_upstream_2t</code> and "
        "<code>pr226_alfa_grainita_3t</code>. Without that production they stay 1k signal-only "
        "cross-checks.</li>"
        "<li>Keep CLD/ALLEGRO angular bands until a published or detector-group angular resolution "
        "replaces the 2 mrad/&radic;E assumption.</li>"
        "<li>Decide whether a dedicated photon-threshold Stage-0 scan justifies keeping the repaired "
        "<code>egamma0p5</code>/<code>egamma1</code> probe cards; otherwise use the offline whole-event "
        "path and retire them from the menu.</li>"
        "<li>Approve a later registry edit adding <code>role</code>/<code>disposition</code> metadata "
        "so retired probes disappear from default production helpers without deleting provenance.</li>"
        "</ol>"
        "<p class='upd'>No registry entry, card or table was changed or deleted by this page.</p>"),
        "decisions")

    rep = block("Reproduce", (
        "<pre>myenv/bin/python tools/radiative_site/build_site.py\n"
        "env -u PYTHONPATH -u PYTHONHOME myenv/bin/python studies/calo_designs/plot_variant_choices.py\n"
        "config/central_configuration.json          # cards, scenarios, operations, recipes\n"
        "config/calo_designs_v3.json                # canonical emulated designs\n"
        "config/calo_designs_v1.json                # historical v1\n"
        "config/calo_designs_v2.json                # historical v2\n"
        "config/calo_designs_budget.json            # resolution budget diagnostic\n"
        "presentations/calo_designs_v3_20261206/signal_designs_summary.json  # frozen v3 signal widths\n"
        "docs/data/calo_pi0_energy_spectra_20261216.json  # pi0 energy spectra and sample summary\n"
        "docs/data/calo_zbb_neutral_merging_20261216.json # Zbb pi0/eta merging + mode-photon proxy\n"
        "docs/data/gg_neutral_veto_power_20261216.json # Zbb pi0/eta rates + mass-window veto power\n"
        "docs/CALO_STUDY_STATUS_REVIEW_2026-12-06.md  # D1/D2 and validation evidence\n"
        "docs/DELPHES_SETUPS_REVIEW_2026-12-05.md      # 1k signal setup comparison\n"
        "docs/FIELD_B3T_REVIEW_2026-12-05.md           # invalid old 3 T card</pre>"), "reproduce")

    st = block("Status", "<p><b>Decision catalogue proposed 2026-12-16.</b> The registry and published "
               f"tables are unchanged. v3 contains {len(v3['designs'])} rows; the central registry "
               f"contains {len(cfg['detector_cards'])} cards and {len(cfg['generation_scenarios'])} "
               "scenarios. Resolution-term breakdown, per-design references, response-parameter, "
               "&pi;<sup>0</sup>-merging, &pi;<sup>0</sup> energy spectra, Z&rarr;b&#772;b neutral "
               "merging with the mode-photon proxy, Z&rarr;b&#772;b &pi;<sup>0</sup>/&eta; rates and "
               "mass-window veto power, and frozen-v3 signal-width "
               "figures were added on 2026-12-16. Full-detector scenarios remain 1k signal-only until "
               "a private background production exists.</p>", "status")

    return page("variant_choices.html", "Configuration catalogue: what to keep and what to retire",
                q + layers + sel + scen + card_only + emu + terms + refs + param + pi0 + pi0_energy + zbb_modes + neutral_veto + effect + legacy + traps + decision + rep + st)
