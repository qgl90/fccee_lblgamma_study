"""Site page: detector setups and calorimeter variations.

The live tables are generated from config/central_configuration.json and
config/calo_designs_v3.json. The 2026-12-05 1k signal comparison is kept as a
frozen validation section; its numbers come only from
docs/data/delphes_setups_compare_20261205.json and
docs/data/delphes_setups_compare_kst_gg_20261205.json.
"""
import html
from pathlib import Path

DATA = "docs/data/delphes_setups_compare_20261205.json"
DATA_KG = "docs/data/delphes_setups_compare_kst_gg_20261205.json"   # K*gamma, gamma gamma
SETUPS = [("s0_original", "original<br>Delphes 3.5.1pre05, our IDEA, 2 T"),
          ("s1_new_ourcard", "new Delphes<br>our IDEA, 2 T"),
          ("s2_new_ourb3t", "new Delphes<br>our IDEA, 3 T"),
          ("s3_new_idea", "new Delphes<br>upstream IDEA, 2 T"),
          ("s4_new_alfa", "new Delphes<br>ALFA, 3 T")]
ROWS = {"lb": [("events_with_candidate", "events with a candidate", "eff"),
               ("events_with_truth_matched", "events with a truth-matched candidate", "eff"),
               ("candidates_per_event_with_candidate", "candidates per event (with a candidate)", "num"),
               ("lb_mass_truth_matched", "m(&Lambda;&gamma;) width [MeV]", "mev"),
               ("lb_lambda_mass_truth_matched", "m(p&pi;) width [MeV]", "mev2"),
               ("photon_dE_over_E", "photon &delta;E/E [%]", "pct"),
               ("photon_deta_mrad", "photon &delta;&eta; [mrad]", "w"),
               ("charged_dp_over_p", "charged &delta;p/p [%]", "pct3")],
        "mumu": [("events_with_candidate", "events with a candidate", "eff"),
                 ("events_with_truth_matched", "events with a truth-matched candidate", "eff"),
                 ("candidates_per_event_with_candidate", "candidates per event (with a candidate)", "num"),
                 ("bs_mass_truth_matched", "m(&mu;&mu;&gamma;) width [MeV]", "mev"),
                 ("photon_dE_over_E", "photon &delta;E/E [%]", "pct"),
                 ("photon_deta_mrad", "photon &delta;&eta; [mrad]", "w"),
                 ("photon_E_median_GeV", "median photon energy [GeV]", "num"),
                 ("charged_dp_over_p", "charged &delta;p/p [%]", "pct3")],
        "kst": [("events_with_candidate", "events with a candidate", "eff"),
                ("events_with_truth_matched", "events with a truth-matched candidate", "eff"),
                ("candidates_per_event_with_candidate", "candidates per event (with a candidate)", "num"),
                ("bk_mass_truth_matched", "m(K&pi;&gamma;) width [MeV]", "mev"),
                ("kst_mass_truth_matched", "m(K&pi;) width [MeV] (natural width dominated)", "mev"),
                ("photon_E_median_GeV", "median photon energy [GeV]", "num")],
        "gg": [("events_with_candidate", "events with a candidate", "eff"),
               ("events_with_truth_matched", "events with a truth-matched candidate", "eff"),
               ("candidates_per_event_with_candidate", "candidates per event (with a candidate)", "num"),
               ("gg_mass_truth_matched", "m(&gamma;&gamma;) width [MeV]", "mev"),
               ("photon_E_median_GeV", "median photon energy [GeV]", "num")]}

ROLE = {
    "idea_delphes": "reference IDEA card; closure check only",
    "idea_crystal": "upstream IDEA photon angular model; 1&times;1 cm<sup>2</sup> crystals",
    "cld": "CLD Si-W; 15%/&radic;E; angle is an explicit assumption",
    "cld_ang0p8": "CLD angular band (optimistic)",
    "cld_ang4": "CLD angular band (pessimistic)",
    "allegro": "ALLEGRO noble liquid; 7.5%/&radic;E; angle is an assumption",
    "allegro_ang0p8": "ALLEGRO angular band (optimistic)",
    "allegro_ang4": "ALLEGRO angular band (pessimistic)",
    "grainita": "ALFA/GRAiNITA card proxy; 0.01 towers",
    "best": "idealised target"
}


def _num(value, digits=1):
    return f"{value:.{digits}f}"


def _esc(value):
    return html.escape(str(value))


def _energy(d):
    parts = [f"{100 * d['stochastic']:.1f}%/&radic;E"]
    if d.get("constant"):
        parts.append(f"{100 * d['constant']:.1f}%")
    if d.get("electronics"):
        parts.append(f"{1000 * d['electronics']:.0f} MeV")
    return " &oplus; ".join(parts)


def _angle(d):
    if d.get("angular", 0) < 0:
        return "uniform inside 0.02 &eta;&ndash;&phi; tower (Delphes; ~8.2 mrad effective)"
    terms = []
    for symbol, power in (("angular_a", "E"), ("angular_b", "E&sup2;"), ("angular_c", "")):
        value = d.get(symbol, 0)
        if value:
            terms.append(f"{value:.2f}&sup2;" + (f"/{power}" if power else ""))
    return "&radic;(" + " + ".join(terms) + ") mrad"


def _merge(d):
    if d.get("merge_mode") == "tower":
        size = d.get("merge_size")
        return f"same {size:g} &eta;&ndash;&phi; tower"
    return f"{d.get('merge_size', 0):g} mm on ECAL face"


def _cell(x, kind):
    if x is None:
        return "&ndash;"
    if kind == "eff":
        return f"{x['eff']:.3f} &plusmn; {x['err']:.3f}"
    if kind == "num":
        return f"{x:.2f}" if x < 5 else f"{x:.1f}"
    v = x["half68"]
    return {"mev": f"{1000 * v:.0f}", "mev2": f"{1000 * v:.2f}", "pct": f"{100 * v:.2f}",
            "pct3": f"{100 * v:.3f}", "w": f"{v:.2f}"}[kind]


def _table(d, mode):
    setups = [(s, lab) for s, lab in SETUPS if s in d[mode]]
    head = "".join(f"<th>{lab}</th>" for _, lab in setups)
    rows = ""
    for key, lab, kind in ROWS[mode]:
        cells = "".join(f"<td>{_cell(d[mode][s].get(key), kind)}</td>" for s, _ in setups)
        rows += f"<tr><td>{lab}</td>{cells}</tr>"
    return f"<table><tr><th></th>{head}</tr>{rows}</table>"


def _simulated_table(cfg, recipes):
    scenarios = cfg.get("generation_scenarios", {})
    cards = cfg.get("detector_cards", {})
    stacks = cfg.get("software", {}).get("generation", {}).get("stacks", {})
    common = recipes.get("common", {})
    order = common.get("simulated_production_scenarios", []) + common.get("simulated_probe_scenarios", [])
    rows = ""
    notes = ""
    for name in order:
        sc = scenarios.get(name, {})
        card = cards.get(sc.get("card_key"), {})
        stack = stacks.get(sc.get("stack"), {})
        stack_txt = f"{_esc(sc.get('stack'))}"
        if stack.get("delphes"):
            stack_txt += f"<br>Delphes {_esc(stack['delphes'])}"
        elif stack.get("delphes_commit"):
            stack_txt += f"<br>PR #{stack.get('delphes_pr', '226')} {_esc(stack['delphes_commit'][:7])}"
        central = "yes" if sc.get("compatible_with_central_samples") else "no (private)"
        threshold = card.get("photon_threshold_gev", "&ndash;")
        rows += (f"<tr><td>{_esc(name)}<br><span class='upd'>tag {_esc(sc.get('output_tag'))}</span></td>"
                 f"<td>{_esc(sc.get('delphes_card'))}</td><td>{stack_txt}</td>"
                 f"<td>{_esc(sc.get('field_bz'))}</td><td>{_esc(threshold)}</td>"
                 f"<td>{central}</td><td>{_esc(card.get('status', sc.get('status')))}</td></tr>")
        notes += f"<li><code>{_esc(name)}</code>: {_esc(sc.get('description'))}</li>"
    return ("<table class='text'><tr><th>scenario / output tag</th><th>card</th><th>stack / code</th>"
            "<th>B [T]</th><th>photon threshold [GeV]</th><th>central Z samples</th><th>status</th>"
            f"</tr>{rows}</table><details><summary>Scenario descriptions</summary><ul>{notes}</ul></details>")


def _emulated_table(table):
    rows = ""
    notes = ""
    for d in table.get("designs", []):
        name = d.get("name", "")
        threshold = f"{d.get('threshold_gev', 0):g} GeV"
        if name == "grainita":
            threshold += " emulated (card 0.2 GeV)"
        rows += (f"<tr><td><code>{_esc(name)}</code></td><td>{_energy(d)}</td><td>{_angle(d)}</td>"
                 f"<td>{_merge(d)}</td><td>{threshold}</td><td>{ROLE.get(name, '')}</td></tr>")
        notes += f"<li><code>{_esc(name)}</code>: {_esc(d.get('note', ''))}</li>"
    return ("<table class='text'><tr><th>design</th><th>&sigma;<sub>E</sub>/E</th><th>direction &sigma;<sub>&theta;</sub> "
            "(E in GeV)</th><th>&pi;<sup>0</sup>/&eta; merge rule</th><th>candidate threshold</th>"
            f"<th>role</th></tr>{rows}</table><details><summary>Exact design notes and provenance</summary>"
            f"<ul>{notes}</ul></details>")


def _recipes(recipes):
    modes = recipes.get("modes", {})
    common = recipes.get("common", {})
    out = ""
    kst = modes.get("kstgamma", {})
    kst_sigs = "".join(f"<li><code>{_esc(s.get('sample'))}</code>: {_esc(s.get('role'))} "
                       f"(<code>{_esc(s.get('decay_file'))}</code>)</li>" for s in kst.get("signals", []))
    kst_ref = kst.get("reference_outputs", {})
    kst_counts = kst_ref.get("stage0_counts", {})
    kst_cfg = kst.get("emulation", {}).get("reco_configs", {})
    kst_recos = "".join(f"<li><code>{_esc(k)}</code> &rarr; <code>{_esc(v)}</code></li>" for k, v in kst_cfg.items())
    out += (f"<h3>B<sup>0</sup>/B<sub>s</sub>&rarr;K<sup>*0</sup>&gamma; (K&pi;)</h3>"
            f"<p><b>Status:</b> <code>{_esc(kst.get('status'))}</code></p>"
            f"<p><b>Signals:</b></p><ul>{kst_sigs}</ul>"
            f"<ul><li>Reference Stage 0: {_esc(kst_counts.get('bd2kstgamma_chunks'))} B<sup>0</sup> chunks + "
            f"{_esc(kst_counts.get('bs2kstgamma_chunks'))} B<sub>s</sub> chunks plus "
            f"{_esc(kst_ref.get('stage0_recovery_chunks'))} recovered B<sub>s</sub> chunks in "
            f"<code>{_esc(kst_ref.get('stage0_recovery'))}</code>; total 100 B<sup>0</sup> + 100 B<sub>s</sub>.</li>"
            f"<li>Reference v3 Stage 1: <code>{_esc(kst_ref.get('stage1'))}</code> and recovery "
            f"<code>{_esc(kst_ref.get('stage1_recovery'))}</code>. {_esc(kst_ref.get('stage1_note'))}</li>"
            f"<li>Emulated designs: all rows of <code>{_esc(kst.get('emulation', {}).get('design_table'))}</code>, "
            f"using the same Stage-0 inputs.<ul>{kst_recos}</ul></li>"
            f"<li>Simulated scenarios not yet run for K<sup>*0</sup>&gamma;: "
            f"{_esc(', '.join(n for n, v in kst.get('simulated_scenarios', {}).items() if 'not run' in v))}. "
            "Stage 0 can be launched with <code>generation.detector_scenario</code>; Stage 1 needs a scenario-tagged "
            "input glob and output directory.</li></ul>")
    phi = modes.get("phigamma", {})
    phi_sigs = "".join(f"<li><code>{_esc(s.get('sample'))}</code>: {_esc(s.get('role'))} "
                       f"(<code>{_esc(s.get('decay_file'))}</code>). {_esc(s.get('normalisation', ''))}</li>"
                       for s in phi.get("signals", []))
    blockers = "".join(f"<li>{_esc(x)}</li>" for x in phi.get("blockers", []))
    required = "".join(f"<li>{_esc(x)}</li>" for x in phi.get("required_before_stage1", []))
    pilot = phi.get("existing_pilot", {})
    out += (f"<h3>B<sub>s</sub>&rarr;&phi;&gamma; (K<sup>+</sup>K<sup>&minus;</sup>)</h3>"
            f"<p><b>Status:</b> <code>{_esc(phi.get('status'))}</code></p>"
            f"<p><b>Signals:</b></p><ul>{phi_sigs}</ul>"
            f"<div class='warn'><b>Superseded on 23 December: the selection now exists</b> (<code>config/bs2phigamma_reco_v6.json</code>, 1,000-event samples; <a href='review_2026_12.html#phigamma'>results</a>). Registry entry of 16 December, kept for the record: the decay file exists and Stage 0 can be produced for any "
            f"named scenario, but no dedicated &phi;&rarr;K<sup>+</sup>K<sup>&minus;</sup> candidate builder or reco config exists. "
            f"The only existing sample is the 1k pilot <code>{_esc(pilot.get('sample'))}</code> in "
            f"<code>{_esc(pilot.get('study_config'))}</code>, used as {_esc(pilot.get('role'))}."
            f"<ul>{blockers}</ul><b>Required before a &phi;&gamma; signal run:</b><ul>{required}</ul></div>")
    launch = ("<pre># Stage 0: choose one named detector scenario in the study YAML\n"
              "generation:\n  detector_scenario: pr226_idea_upstream_2t\n\n"
              "# Stage 1 calorimeter emulation: point the reco config at the canonical table\n"
              "stage1:\n  reco_config: config/bkstgamma_reco_v5_mva_calo_v3.json\n"
              "  # config/calo_designs_v3.json supplies all emulated design rows</pre>")
    return out + launch + (
        f"<p class='upd'>Production scenarios: <code>{_esc(', '.join(common.get('simulated_production_scenarios', [])))}</code>. "
        f"Probes: <code>{_esc(', '.join(common.get('simulated_probe_scenarios', [])))}</code>. "
        f"{_esc(common.get('launch_rule'))} {_esc(common.get('threshold_rule'))}</p>")


def _container_table(twins):
    def get_pair(key):
        s = twins.get("samples", {}).get(key, {})
        n = s.get("nominal", {})
        e = s.get("designs", {}).get("idea_delphes", {})
        return n, e, e.get("counts", {})

    bsn, bse, bsc = get_pair("Bs2gg")
    bdn, bde, bdc = get_pair("Bd2gg")

    def nf(v):
        return "&ndash;" if v is None else f"{v:,}"

    def pval(e, path):
        v = e
        for k in path:
            v = v.get(k, {}) if isinstance(v, dict) else {}
        return f"{v:.2f}" if isinstance(v, (int, float)) else "&ndash;"

    def two(label, fn):
        b = fn(bsn, bse, bsc)
        d = fn(bdn, bde, bdc)
        return f"<tr><td>{label}</td><td>{b[0]}</td><td>{b[1]}</td><td>{d[0]}</td><td>{d[1]}</td></tr>"

    def sel(n, e, c):
        diff = c.get("selected_photons_difference")
        ratio = c.get("selected_photons_ratio", 1.0)
        return (nf(n.get("selected_photons")),
                f"{nf(c.get('emulated_selected_photons'))} ({diff:+d}, {(ratio - 1) * 100:+.2f}%)")

    def phot(n, e, c):
        return nf(n.get("type22_photons")), nf(c.get("emulated_type22_photons"))

    def merged(n, e, c):
        return "&ndash;", nf(c.get("emulated_merged_clusters"))

    def unmatched(n, e, c):
        return "&ndash;", nf(c.get("emulated_unmatched_reco_photons"))

    def pre(n, e, c):
        return nf(n.get("candidates_before_mass_window")), nf(c.get("candidates_before_mass_window"))

    def ngg(n, e, c):
        return nf(n.get("diphoton_candidates_n_gg")), nf(c.get("diphoton_candidates_n_gg"))

    def evt(n, e, c):
        return nf(n.get("events_with_diphoton_candidate")), nf(c.get("events_with_diphoton_candidate"))

    def mass(n, e, c):
        a = n.get("candidate_mass_gev", {})
        b = e.get("candidate_mass_gev", {})
        return (f"{a.get('mean', 0):.4f} &plusmn; {a.get('std', 0):.4f}",
                f"{b.get('mean', 0):.4f} &plusmn; {b.get('std', 0):.4f}")

    def mass_ks(n, e, c):
        return "&ndash;", pval(e, ("candidate_mass_ks", "pvalue"))

    def energy_ks(n, e, c):
        return "&ndash;", pval(e, ("closure_comparison", "relative_energy_residual_ks", "pvalue"))

    def angle_ks(n, e, c):
        return "&ndash;", pval(e, ("closure_comparison", "angular_residual_mrad_ks", "pvalue"))

    def pull(n, e, c):
        v = e.get("closure_comparison", {}).get("relative_energy_residual_mean_difference_pull")
        return "&ndash;", f"{v:.2f}" if isinstance(v, (int, float)) else "&ndash;"

    rows = "".join([
        two("Selected photons", sel),
        two("Type-22 photons", phot),
        two("Merged clusters", merged),
        two("Unmatched input photons", unmatched),
        two("Pairs before mass window", pre),
        two("Diphoton candidates <code>n_gg</code>", ngg),
        two("Events with a candidate", evt),
        two("Candidate mass mean &plusmn; std [GeV]", mass),
        two("Candidate-mass KS p", mass_ks),
        two("Relative-energy residual KS p", energy_ks),
        two("Angular-residual KS p", angle_ks),
        two("Energy-residual mean diff. pull", pull),
    ])
    return ("<table><tr><th>quantity</th><th>B<sub>s</sub> card</th><th>B<sub>s</sub> rebuilt</th>"
            f"<th>B<sup>0</sup> card</th><th>B<sup>0</sup> rebuilt</th></tr>{rows}</table>")


def _multi_design_table(multi):
    samples = multi.get("samples", {})
    bs = samples.get("Bs2gg_reference", {})
    bd = samples.get("Bd2gg_reference", {})
    def num(d, key):
        v = d.get(key)
        return "&ndash;" if v is None else f"{v:,}"
    def half(d):
        v = d.get("candidate_mass_gev", {}).get("half68")
        return "&ndash;" if v is None else f"{v * 1000.0:.1f}"
    nbs = bs.get("nominal", {})
    nbd = bd.get("nominal", {})
    rows = (f"<tr><td>card input (idea_delphes)</td><td>{num(nbs, 'selected_photons')}</td>"
            f"<td>{num(nbs, 'diphoton_candidates_n_gg')}</td><td>{half(nbs)}</td>"
            f"<td>{num(nbd, 'selected_photons')}</td>"
            f"<td>{num(nbd, 'diphoton_candidates_n_gg')}</td>"
            f"<td>{half(nbd)}</td></tr>")
    for name in multi.get("design_order", []):
        b = bs.get("designs", {}).get(name, {})
        d = bd.get("designs", {}).get(name, {})
        rows += (f"<tr><td><code>{_esc(name)}</code></td>"
                 f"<td>{num(b, 'selected_photons')}</td>"
                 f"<td>{num(b, 'diphoton_candidates_n_gg')}</td><td>{half(b)}</td>"
                 f"<td>{num(d, 'selected_photons')}</td>"
                 f"<td>{num(d, 'diphoton_candidates_n_gg')}</td><td>{half(d)}</td></tr>")
    return ("<table class='text'><tr><th>design</th><th>Bs selected</th><th>Bs n<sub>gg</sub></th>"
            "<th>Bs half68 [MeV]</th><th>B0 selected</th><th>B0 n<sub>gg</sub></th>"
            f"<th>B0 half68 [MeV]</th></tr>{rows}</table>")


def _card_compare_table(multi):
    samples = multi.get("samples", {})
    def pair(sample_key, design):
        s = samples.get(sample_key, {})
        n = s.get("nominal", {})
        d = s.get("designs", {}).get(design, {})
        def half(x):
            v = x.get("candidate_mass_gev", {}).get("half68")
            return "&ndash;" if v is None else f"{v * 1000.0:.1f}"
        return (f"<tr><td><code>{_esc(sample_key)}</code></td><td><code>{_esc(design)}</code></td>"
                f"<td>{n.get('selected_photons', 0):,}</td><td>{n.get('diphoton_candidates_n_gg', 0):,}</td>"
                f"<td>{half(n)}</td><td>{d.get('selected_photons', 0):,}</td>"
                f"<td>{d.get('diphoton_candidates_n_gg', 0):,}</td><td>{half(d)}</td></tr>")
    rows = pair("Bs2gg_upstream_idea_card", "idea_crystal")
    rows += pair("Bs2gg_alfa_card", "grainita")
    return ("<table class='text'><tr><th>card sample</th><th>matching row</th>"
            "<th>card selected</th><th>card n<sub>gg</sub></th><th>card half68 [MeV]</th>"
            "<th>rebuilt selected</th><th>rebuilt n<sub>gg</sub></th><th>rebuilt half68 [MeV]</th>"
            f"</tr>{rows}</table>")


def _audit_table(audit):
    samples = audit.get("samples", {})
    bs = samples.get("Bs2gg", {})
    bd = samples.get("Bd2gg", {})
    def row(label, fn):
        return (f"<tr><td>{label}</td><td>{fn(bs)}</td><td>{fn(bd)}</td></tr>")
    def i(s, k):
        return f"{s.get('inputs', {}).get(k, 0):,}"
    def sel(s, k):
        return f"{s.get('selected', {}).get(k, 0):,}"
    rows = "".join([
        row("Input reco photons", lambda s: i(s, "input_reco_photons")),
        row("Matched / unmatched reco photons", lambda s: f"{i(s, 'matched_reco_photons')} / {i(s, 'unmatched_reco_photons')}"),
        row("pi0/eta sibling truth photons added", lambda s: i(s, "pi0_eta_sibling_truth_photons")),
        row("Sibling truth photons above 2 GeV", lambda s: i(s, "sibling_truth_above_threshold")),
        row("Rebuilt selected photons", lambda s: sel(s, "emulated")),
        row("Linked-truth / sibling-only selected", lambda s: f"{sel(s, 'linked_truth')} / {sel(s, 'sibling_only')}"),
        row("Card selected, truth / no truth", lambda s: f"{sel(s, 'nominal_truth_matched')} / {sel(s, 'nominal_without_truth')}"),
        row("Net rebuilt minus card selected", lambda s: f"{s.get('selected', {}).get('difference_emu_minus_nominal', 0):+d}"),
    ])
    return ("<table class='text'><tr><th>quantity</th><th>Bs</th><th>B0</th></tr>"
            f"{rows}</table>")


def _fixed_card_tables(inv):
    def esc(v):
        return _esc(v)

    ref = inv.get("reference_card", {})
    cs = inv.get("central", {})
    central_rows = ""
    for s in cs.get("samples", []):
        central_rows += (
            f"<tr><td>{esc(s['label'])}</td><td><code>{esc(s['dataset'])}</code></td>"
            f"<td>{s['files']:,}</td><td>{s['events_per_file']:,}</td><td>{s['events']:,}</td>"
            f"<td>{esc(s.get('note', ''))}</td></tr>"
        )
    central = (
        f"<h3>1. Central Z samples: one fixed card, no new production</h3>"
        f"<p>Base: <code>{esc(cs.get('base', ''))}</code>. All five samples use "
        f"<code>{esc(ref.get('card'))}</code> at {ref.get('field_bz', 2):g} T; "
        f"same EDM4hep schema as the forced samples. Reusable for photon-response container emulation and "
        f"background/flavour studies; non-photon response stays reference IDEA.</p>"
        f"<table class='text sample-table'><tr><th>sample</th><th>dataset directory</th><th>files</th>"
        f"<th>events/file</th><th>events</th><th>note</th></tr>{central_rows}</table>"
    )

    forced_rows = ""
    for s in inv.get("forced_reference", []):
        forced_rows += (
            f"<tr><td>{esc(s['mode'])}</td><td><code>{esc(s['sample'])}</code><br>"
            f"<span class='upd'>{esc(s['study'])}</span></td><td>{s['events']:,}<br>"
            f"<span class='upd'>{esc(s.get('chunks', ''))}</span></td>"
            f"<td><code>{esc(s['path'])}</code></td><td>{esc(s.get('note', ''))}</td></tr>"
        )
    forced = (
        f"<h3>2. Reference-card forced samples: high-stat inputs</h3>"
        f"<p>Same fixed card <code>{esc(ref.get('card'))}</code>, {ref.get('field_bz', 2):g} T. "
        f"These are the samples that can be passed directly to <code>cce.attach</code> for design scans; "
        f"they are already on disk and do not require regeneration. The 100k subset of a 1M sample is "
        f"chunks 0&ndash;9 (10 chunks &times; 10k).</p>"
        f"<table class='text sample-table'><tr><th>mode</th><th>sample / study</th><th>events</th>"
        f"<th>path</th><th>note</th></tr>{forced_rows}</table>"
    )

    other = inv.get("other_cards", {})
    pilot_rows = ""
    for s in other.get("samples", []):
        pilot_rows += (
            f"<tr><td><code>{esc(s['scenario'])}</code><br><span class='upd'><code>{esc(s['card'])}</code></span></td>"
            f"<td>{s['field_bz']:g}</td><td>{esc(s['modes'])}</td><td>{s['events_per_mode']:,}</td>"
            f"<td><code>{esc(s['where'])}</code></td></tr>"
        )
    pilot = (
        f"<h3>3. Other-card pilots: closure only</h3>"
        f"<p>{esc(other.get('note', ''))}</p>"
        f"<table class='text sample-table'><tr><th>scenario / card</th><th>B [T]</th><th>modes</th>"
        f"<th>events/mode</th><th>where</th></tr>{pilot_rows}</table>"
    )

    probes = other.get("probes", [])
    probe_html = ""
    if probes:
        pr = "".join(
            f"<tr><td><code>{esc(p['scenario'])}</code><br><span class='upd'><code>{esc(p['card'])}</code></span></td>"
            f"<td>{p['field_bz']:g}</td><td>{esc(p['modes'])}</td><td>{p['events']:,}</td>"
            f"<td><code>{esc(p['where'])}</code><br><span class='upd'>{esc(p.get('note', ''))}</span></td></tr>"
            for p in probes
        )
        probe_html = (
            "<h3>Probe card with existing fixed-seed sample</h3>"
            "<table class='text sample-table'><tr><th>scenario / card</th><th>B [T]</th><th>modes (events)</th>"
            f"<th>events</th><th>where / note</th></tr>{pr}</table>"
        )

    missing = "".join(f"<li>{esc(x)}</li>" for x in inv.get("missing", []))
    also = "".join(f"<li>{esc(x)}</li>" for x in inv.get("also_available", []))
    return (
        central + forced + pilot + probe_html
        + f"<h3>Not available / do not confuse</h3><ul>{missing}</ul>"
        + (f"<h3>Other existing reference-card forced samples</h3><ul>{also}</ul>" if also else "")
        + "<p class='upd'>Inventory: <a href='data/fixed_card_samples_20261217.json'>"
        "fixed_card_samples_20261217.json</a>. The emulator reads Stage-0 EDM4hep only; card identity is "
        "recorded for interpretation and closure, not used to choose the design response.</p>"
    )


def page_html(h, repo):
    page, block, load = h["page"], h["block"], h["load"]
    img = h.get("img")
    root = Path(repo)
    cfg = load(root / "config/central_configuration.json")
    table = load(root / "config/calo_designs_v3.json")
    recipes = cfg.get("calo_production_recipes", {})
    design_cfg = cfg.get("calorimeter_designs", {})
    reuse = cfg.get("central_samples_reuse", {})
    ops = cfg.get("emulation_operations", {})

    d = load(root / DATA)
    d.update({k: v for k, v in load(root / DATA_KG).items() if k in ("kst", "gg")})
    twins = load(root / "docs/data/calo_container_closure_twins_20261217.json")
    multi = load(root / "docs/data/calo_container_multi_design_20261217.json")
    audit = load(root / "docs/data/calo_container_closure_audit_20261217.json")
    multi18 = load(root / "docs/data/calo_container_multi_design_20261218.json")
    upstream18 = load(root / "docs/data/calo_container_closure_upstream_20261218.json")
    alfa18 = load(root / "docs/data/calo_container_closure_alfa_20261218.json")
    fixed_inv = load(root / "docs/data/fixed_card_samples_20261217.json")

    q = (block("Question", "<p>Which detector setups exist, what does each one change, and how are the signal studies "
              "launched? This page is the central live registry. The two axes are independent:</p><ul>"
              "<li><b>Simulated Stage-0 detectors</b> (Delphes card/stack): tracking, field, material, acceptance, "
              "photon threshold and photon direction; this is a new EDM4hep sample.</li>"
              "<li><b>Emulated Stage-1 calorimeter designs</b> (<code>config/calo_designs_v3.json</code>): candidate "
              "photon energy, direction, same-parent &pi;<sup>0</sup>/&eta; merging and partner threshold on an existing "
              "Stage-0 sample; not a new Delphes simulation.</li></ul>"
              f"<p class='note'>Reference for central Z samples and existing forced studies: "
              f"<code>{_esc(design_cfg.get('reference_name'))}</code> on <code>{_esc(reuse.get('reference_scenario'))}</code> "
              "(our IDEA card, 2 T). All other scenarios are named private productions; all other designs are named emulations.</p>"
              "<p class='upd'>Retention and retirement recommendation for every card, scenario and design row: "
              "<a href='variant_choices.html'>configuration choices</a>.</p>",
              "overview"))

    sim = block("Simulated detector scenarios (Stage 0)", _simulated_table(cfg, recipes)
                + "<p class='upd'><code>generation_scenarios</code> and <code>detector_cards</code> in "
                  "<code>config/central_configuration.json</code>. Cards are hashed and checked; "
                  "use <code>scripts/fccstudy.py</code> so stack, card, setup and output tag resolve together. "
                  "Probe cards are not production scenarios.</p>", "simulated")

    emu = block("Emulated calorimeter designs (Stage 1, v3)", _emulated_table(table)
                + "<p class='upd'>Canonical table <code>config/calo_designs_v3.json</code>; "
                  "v1/v2/budget tables are frozen for historical outputs only. "
                  "Stage-1 candidate emulation starts from the 2 GeV Photon collection; sub-2 GeV thresholds require the "
                  "separate whole-event MC-photon path with a new output name and paired baseline.</p>", "emulated")

    scope_rows = ""
    for key, op in ops.items():
        scope_rows += (f"<tr><td><code>{_esc(key)}</code></td><td>{_esc(op.get('inputs'))}</td>"
                       f"<td><ul>{''.join(f'<li>{_esc(x)}</li>' for x in op.get('modifies', []))}</ul></td>"
                       f"<td><ul>{''.join(f'<li>{_esc(x)}</li>' for x in op.get('does_not_modify', []))}</ul></td>"
                       f"<td>{_esc(op.get('rule'))}</td></tr>")
    scope = block("What each operation changes and does not change", (
        "<table class='text'><tr><th>operation</th><th>inputs</th><th>modifies</th><th>does not modify</th>"
        f"<th>rule</th></tr>{scope_rows}</table>"
        + "<ul>" + "".join(f"<li>{_esc(x)}</li>" for x in design_cfg.get("emulation_scope", []))
        + "</ul><p class='upd'>" + " ".join(_esc(x) for x in design_cfg.get("rules", [])) + "</p>"), "scope")

    cards = (
        "<table class='text'><tr><th>Delphes card</th><th>matching emulation row</th><th>what is modelled</th>"
        "<th>scope / caveat</th></tr>"
        "<tr><td><code>cards/card_IDEA.tcl</code></td><td><code>idea_delphes</code></td>"
        "<td>3%/&radic;E &oplus; 0.5% &oplus; 2 MeV; 0.02 &eta;-&phi; towers; 2 GeV threshold; "
        "uniform-in-tower photon direction</td><td>Reference row; exact card-vs-container closure is the 1k twin result below.</td></tr>"
        "<tr><td><code>config/delphes/card_IDEA_pr226_0f85523.tcl</code></td><td>v3 proxy <code>idea_crystal</code>; exact row <code>idea_upstream_card</code></td>"
        "<td>v3: upstream theta formula, isotropic, 10 mm merge. Exact row: separate eta/energy-dependent theta and phi, impact-point ray, 0.02 towers, 2 GeV, 99%, significance 2</td>"
        "<td>Exact 1k card closure: selected 3,443 vs 3,455 (+0.35%), n<sub>γγ</sub> 940 vs 939, mass KS p = 0.93, energy/angle KS p = 0.30/0.60. Photon response only; tracking/material not closed.</td></tr>"
        "<tr><td><code>config/delphes/card_ALFA_pr226_0f85523_tclns.tcl</code></td><td>v3 proxy <code>grainita</code>; exact row <code>alfa_card</code></td>"
        "<td>v3: 2 GeV, eta_max 3.0, single theta term. Exact row: 0.2 GeV, eta_max 2.4, 0.01 towers, 99%, significance 2, separate theta/phi around impact-point ray</td>"
        "<td>Exact 1k card closure: selected 13,902 vs 13,940 (+0.27%), n<sub>γγ</sub> 1,538 vs 1,550, mass KS p = 0.43, energy/angle KS p = 0.90/0.65. Photon response only; tracker/3 T/material not closed.</td></tr></table>")

    trace = (
        "<table class='text'><tr><th>raw EDM4hep column</th><th>scenario output for design &lt;name&gt;</th>"
        "<th>meaning</th></tr>"
        "<tr><td><code>ReconstructedParticles</code></td><td><code>ReconstructedParticles_&lt;name&gt;</code> "
        "(legacy <code>calo_particles_&lt;name&gt;</code>)</td><td>Non-photon input particles copied; "
        "input photons removed and rebuilt clusters appended; used for downstream object loops.</td></tr>"
        "<tr><td><code>Photon#0.index</code></td><td><code>SelectedPhotons_&lt;name&gt;</code> "
        "(legacy <code>calo_photons_&lt;name&gt;</code>)</td><td>Indices into the rebuilt particle collection "
        "passing the design threshold.</td></tr>"
        "<tr><td><code>Electron#0.index</code></td><td><code>Electrons_&lt;name&gt;</code> "
        "(legacy <code>calo_electrons_&lt;name&gt;</code>)</td><td>Electron indices remapped into the "
        "rebuilt particle collection; electron four-momenta are preserved.</td></tr>"
        "<tr><td><code>MCRecoAssociations#0.index</code>, <code>#1.index</code></td>"
        "<td><code>AssocReco_&lt;name&gt;</code>, <code>AssocMC_&lt;name&gt;</code></td>"
        "<td>Association pairs remapped; rebuilt photon clusters link to all merged truth photons.</td></tr>"
        "<tr><td>emulated pointing arrays</td><td><code>calo_pointing_&lt;field&gt;_&lt;name&gt;</code></td>"
        "<td>Per-particle pointing &theta;/&phi;, &sigma;<sub>&theta;</sub>/&sigma;<sub>&phi;</sub>, "
        "hit position and validity, aligned with <code>ReconstructedParticles_&lt;name&gt;</code>; "
        "B&rarr;&gamma;&gamma; candidates expose <code>gg_mass_pointing</code> and per-photon diagnostics.</td></tr>"
        "<tr><td><code>Particle</code>, <code>Particle#0.index</code>, <code>Particle#1.index</code></td>"
        "<td>unchanged shared truth</td><td>Truth pool and &pi;<sup>0</sup>/&eta; parent/daughter links used "
        "to find sibling photons; truth labels stay out of selection inputs.</td></tr>"
        "<tr><td><code>EFlowPhoton</code>, <code>Photon#0</code>, <code>Electron#0</code></td>"
        "<td>not rebuilt</td><td>Raw card outputs; do not use them downstream when applying an emulated design.</td></tr>"
        "</table>")

    glance = (
        "<p class='note'><b>At a glance:</b> one fixed Stage-0 card &rarr; scenario-suffixed photon containers for every design. "
        "No new Delphes sample; photon response only.</p>"
        "<table class='text'><tr><th>Question</th><th>Answer</th></tr>"
        "<tr><td>What does the code rebuild?</td><td>Complete photon collection from truth links and same-parent "
        "&pi;<sup>0</sup>/&eta; siblings; selected-photon indices; remapped electron indices and associations.</td></tr>"
        "<tr><td>What changes per design?</td><td>Photon energy, direction, granularity/merging, threshold, "
        "&eta;<sub>max</sub> acceptance and PR226 photon pointing.</td></tr>"
        "<tr><td>What stays the input card?</td><td>Non-photon objects and truth; tracking, vertexing, material/conversions, "
        "PID, electron response, photon efficiency/isolation.</td></tr>"
        "<tr><td>Validated where?</td><td>1k B<sub>s</sub>/B<sup>0</sup>&rarr;&gamma;&gamma; old IDEA vs "
        "<code>idea_delphes</code>: candidate-mass KS p = 0.90 / 0.50; energy residual p = 0.19 / 0.058; "
        "angle residual p = 0.46 / 0.46.</td></tr>"
        "<tr><td>Wired downstream?</td><td>B&rarr;&gamma;&gamma; via <code>container_design=name</code>; other modes "
        "still need the small builder switch.</td></tr>"
        "<tr><td>Which fixed-card samples can be reused?</td><td>Central Z&rarr;qq/&tau;&tau; and high-stat forced "
        "reference-card samples are listed in <a href='#fixed-card-samples'>fixed-card samples below</a>; no new "
        "Delphes sample is needed for a photon-response design scan.</td></tr></table>"
    )
    container = block("Truth-based complete ECAL-container emulation and closure (2026-12-17)", (
        glance
        + (img("plots/gg/calo_container_emulation_flow_20261217.svg",
               "Code flow: fixed Stage-0 inputs &rarr; truth photon pool and design response &rarr; scenario containers "
               "&rarr; downstream use.", 980) if img else "")
        + (img("plots/gg/calo_photon_truth_vectors_20261217.svg",
               "Simplified sketch of the photon truth-to-reconstruction step: truth photons define the cluster energy and "
               "flight direction; the reco momentum is built from the smeared energy and the impact-ray direction; "
               "photon pointing is a separate, optional direction estimate.", 980) if img else "")
        + "<h3>Detailed description</h3>"
        + "<p>The 2026-12-05 candidate-level operation <code>calo_emulation.h</code> rebuilds only a "
        "candidate photon and its resolved &pi;<sup>0</sup>/&eta; sibling. The 2026-12-17 "
        "<code>calo_container_emulation.h</code> / <code>calo_container_emulation.py</code> path rebuilds "
        "the <em>whole</em> photon collection and selected-photon indices per design from truth links. "
        "Run <code>cce.attach(df, designs, prefix=\"calo\", eta_max=...)</code> in a Define chain, then read "
        "the scenario columns below. It is a truth-level photon response rebuild, not a new Delphes sample.</p>"
        + cards
        + "<h3>Containers forwarded downstream</h3>" + trace
        + "<p><b>Rebuild order:</b> remove input photon entries; build the truth photon pool from all final-state "
        "truth photons inside the design acceptance (<code>truth_pool='all'</code>, the 2026-12-18 default; "
        "legacy <code>truth_pool='linked'</code> keeps only linked reco photons plus same-parent &pi;<sup>0</sup>/&eta; "
        "siblings); order by true energy; cluster by the design merge rule; smear each cluster once with the deterministic seed "
        "<code>(event_entry, seed MC photon, design tag)</code>; apply the design threshold; copy non-photon "
        "objects and remap associations/electron indices.</p>"
        + "<p><b>Tunables:</b> acceptance <code>eta_max</code> (default 3.0; use 2.4 for ALFA); low threshold "
        "<code>threshold_gev</code> (2.0 in v3; ALFA card 0.2; threshold-scan cards 0.5/1.0); energy terms "
        "<code>stochastic</code>, <code>constant</code>, <code>electronics</code> in "
        "&sigma;<sub>E</sub>/E = &radic;(s<sup>2</sup>/E + c<sup>2</sup> + n<sup>2</sup>/E<sup>2</sup>); "
        "granularity/merging <code>merge_mode</code> (<code>tower</code> or ECAL-face <code>distance</code>) "
        "and <code>merge_size</code>; angular <code>angular_model</code> / <code>angular_a/b/c</code>; "
        "high-energy cut <code>energy_max_gev</code> (optional, no upper cut in the cards); ECAL significance "
        "<code>ecal_min_significance</code>; photon efficiency <code>efficiency</code>; impact geometry "
        "<code>geometry_r_mm/z_mm</code>. The two exact card rows use 99% efficiency, significance 2, and "
        "separate theta/phi card formulas; the isolation block (<code>PTRatioMax=9999</code>) is inert. "
        "Photon pointing follows Delphes PR226: <code>PositionError/DecayPosition</code> give the "
        "vertex-agnostic pointing direction and resolutions; the emulator rebuilds them for "
        "<code>pointing_model</code> 1/2 and writes per-photon arrays. The impact-point ray is used by "
        "angular smearing. Pointing is not a photon four-momentum input; card samples need the official "
        "k4SimDelphes Cluster mapping, otherwise old pilots return <code>-999</code>.</p>"
        + "<h3>Energy smearing: exact sequence and what is replaced</h3>"
        + "<p>For each design, the emulator does <b>one</b> smearing per truth cluster, not one per input "
        "photon or per candidate:</p>"
        "<ol><li>Build the truth photon pool: by default all final-state MC photons in acceptance; "
        "<code>truth_pool='linked'</code> restores the old linked-plus-sibling pool. This recovers sub-threshold "
        "and unlinked photons, which can contribute to a design at a lower threshold or merge into a cluster. "
        "Order by true energy.</li>"
        "<li>Group the pool into clusters with the design merge rule: same &eta;&ndash;&phi; tower of size "
        "<code>merge_size</code> (tower mode) or within <code>merge_size</code> mm on the ECAL front face (distance mode).</li>"
        "<li>For each cluster sum the truth photon four-momenta and energies: "
        "<code>E_true = &Sigma; E_i</code>, <code>p_true = &Sigma; p_i</code>.</li>"
        "<li>Smear the <b>cluster energy once</b> with the design resolution: "
        "<code>&sigma;<sub>E</sub>(E) = &radic;(s<sup>2</sup>E + c<sup>2</sup>E<sup>2</sup> + n<sup>2</sup>)</code>, "
        "<code>E_rec = E_true + G(0,1)&nbsp;&sigma;<sub>E</sub>(E_true)</code>. The terms are the stochastic, "
        "constant and electronics/noise terms; there is no second card smearing on top.</li>"
        "<li>Build the reconstructed direction as described below; set "
        "<code>p_rec = E_rec&nbsp;u_rec</code>, mass 0. Apply the design threshold and optional photon efficiency "
        "only when filling <code>SelectedPhotons_&lt;name&gt;</code>.</li></ol>"
        + "<p><b>Containers written:</b> the emulator does not mutate the input card collections. It returns a new "
        "<code>ReconstructedParticleData</code> collection per design; non-photon input particles are copied "
        "unchanged, input photon entries are removed, and rebuilt photon clusters are appended. The table in "
        "&ldquo;Containers forwarded downstream&rdquo; lists the scenario-suffixed columns; the unmodified raw "
        "<code>EFlowPhoton</code>, <code>Photon#0</code> and <code>Electron#0</code> remain available only for "
        "diagnostics.</p>"
        + "<h3>Reconstructed direction versus photon pointing</h3>"
        + "<p><b>Reconstructed momentum direction</b> is the direction used in candidate kinematics and therefore "
        "in the default <code>m<sub>&gamma;&gamma;</sub></code>. In the card path (<code>angular_model</code> 1/2) "
        "the emulator first computes the energy-weighted straight-line impact point on the ECAL face from the "
        "truth production vertex, forms the impact-point ray from the origin, and smears &theta; and &phi; around "
        "that ray with the card photon angular resolution. In the generic/tower path it either draws a uniform "
        "point in the &eta;&ndash;&phi; tower or applies the configured Gaussian angular term around the "
        "energy-weighted truth direction.</p>"
        + "<p><b>Photon pointing</b> is a different, optional observable. Conceptually it is the cluster-level "
        "ability to infer where the shower started and where its direction points inside/through the cell and "
        "cluster (at first order, the intra-cluster shower-position/shape information). It is not the tower "
        "granularity itself: granularity controls transverse segmentation, while pointing requires shower-shape, "
        "depth or longitudinal information. In this simplified emulator we do <b>not</b> build a cell hit map or "
        "fit a shower shape. We parameterise the result: the pointing direction is drawn around the "
        "energy-weighted truth flight direction with the card pointing resolution "
        "<code>&sigma;<sub>point</sub>(E,&eta;,&delta;)</code>, where &delta; is the angle between the truth "
        "flight vector and the impact vector; the energy-weighted impact point is stored as the line anchor. "
        "Pointing is written to separate arrays and is <b>not</b> used to build <code>p_rec</code>; default v3 "
        "designs have <code>pointing_model = 0</code> (off), while the exact PR226 closure rows enable models 1/2. "
        "Consequently the current emulator can test the impact of a changed pointing resolution, but cannot derive "
        "pointing from a changed cell size or shower-shape model.</p>"
        + "<h3>Pointing in the official code and downstream B&rarr;&gamma;&gamma; fields</h3>"
        + "<p>Delphes <code>SmearPhotonDirection</code> computes the impact vector at the ECAL face, the "
        "constituent flight direction and <code>delta</code>, smears the reco photon around the IP ray, and "
        "smears the pointing direction around the true flight with "
        "<code>PointingTheta/PhiResolutionFormula</code>. The values land in "
        "<code>Candidate::PositionError</code> and <code>DecayPosition</code> and are written to the "
        "<code>Tower</code> fields. Official k4SimDelphes (<code>d1fdf5a</code>, "
        "<code>processClusters</code>) stores them in <code>Cluster.iTheta/phi</code>, "
        "<code>Cluster.directionError</code> and <code>Cluster.position</code>; our "
        "<code>b2gammagamma_pointing.h</code> reads that card path via "
        "<code>ReconstructedParticles#0.index</code>, or the emulator arrays when a scenario container is "
        "used.</p>"
        + "<table class='text'><tr><th>B&rarr;&gamma;&gamma; branch</th><th>meaning</th></tr>"
        "<tr><td><code>gg_mass_pointing</code></td><td>Diphoton invariant mass from the two photon energies "
        "and pointing directions; <code>-999</code> if either pointing is unavailable.</td></tr>"
        "<tr><td><code>gg_pointing_opening_angle</code></td><td>Opening angle between the two pointing directions.</td></tr>"
        "<tr><td><code>gg_photon1/2_pointing_{theta,phi,sigma_theta,sigma_phi}</code></td>"
        "<td>Per-photon pointing direction and Gaussian resolution.</td></tr>"
        "<tr><td><code>gg_photon1/2_pointing_reco_angle_mrad</code></td><td>Angle between reco photon momentum "
        "and pointing direction.</td></tr>"
        "<tr><td><code>gg_photon1/2_pointing_ip3d_mm</code>, <code>...ipxy_mm</code></td>"
        "<td>Pointing-line impact parameter through the hit, relative to the origin. Diagnostic only: no "
        "PV fit and no uncertainty scaling.</td></tr>"
        "<tr><td><code>gg_pointing_valid</code>, <code>gg_photon1/2_pointing_valid</code></td>"
        "<td>Availability flags; false on old card pilots with zero Cluster pointing fields.</td></tr></table>"
        + "<p><b>Electrons, &pi;<sup>0</sup> and bremsstrahlung:</b> electron indices are remapped; electron "
        "four-momenta are preserved, not re-smeared. The twin samples have 182 B<sub>s</sub> and 147 "
        "B<sup>0</sup> electrons, all truth-linked, with relative momentum residual std 1.48%/1.52% "
        "(card-level baseline). No brem-recovery emulation is implemented. No separate &pi;<sup>0</sup> "
        "collection exists in the EDM4hep Delphes output; &pi;<sup>0</sup> candidates come from pairing the "
        "rebuilt photons, with sibling pooling controlling merge/resolve.</p>"
        + "<h3>Twin-peak closure: B<sub>s</sub> and B<sup>0</sup> &rarr; &gamma;&gamma;</h3>"
        "<p>Both 1k samples were generated with the reference <code>cards/card_IDEA.tcl</code> and compared "
        "with <code>idea_delphes</code> on the same events (card output vs rebuilt container). The comparison "
        "is statistical, not event-by-event.</p>"
        + _container_table(twins)
        + (img("plots/gg/calo_container_closure_twins_20261217.png",
               "Card vs truth-rebuilt container on the 1k B<sub>s</sub> and B<sup>0</sup>&rarr;&gamma;&gamma; "
               "twins: photon response, residuals and candidate mass. Statistical closure; 4&ndash;6.5 GeV broad window.", 980)
           if img else "")
        + (img("plots/gg/calo_container_closure_upstream_20261217.png",
               "Upstream IDEA PR226 card vs exact truth-rebuilt container on the 1k B_s pilot.", 980)
           if img else "")
        + (img("plots/gg/calo_container_closure_alfa_20261217.png",
               "ALFA PR226 card vs exact truth-rebuilt container on the 1k B_s pilot.", 980)
           if img else "")
        + "<p class='warn'><b>Closure interpretation:</b> photon response and candidate-mass distributions "
        "are consistent at 1k. The positive selected-photon offset (+52 B<sub>s</sub>, +22 B<sup>0</sup>) "
        "has three known sources in the audit below: the card applies 99% photon efficiency and the rebuild "
        "does not; the rebuild adds same-parent &pi;<sup>0</sup>/&eta; sibling photons; and the rebuild "
        "drops unmatched input photons. Independent smearing seeds, tower boundaries and threshold crossings "
        "supply the remainder. The small energy-residual mean shift (-1.76 / -2.42 pull) is reported, not "
        "hidden. Candidate-mass KS tests use the full 4&ndash;6.5 GeV broad window; they are not a twin-peak "
        "resolution measurement.</p>"
        + "<h3>Selected-photon discrepancy audit</h3>"
        + "<p>Same samples, truth-link decomposition from "
        "<code>studies/calo_designs/audit_calo_container_closure.py</code>:</p>"
        + _audit_table(audit)
        + "<p class='upd'>Expected 1% card-efficiency loss on the rebuilt counts is 34.7 (B<sub>s</sub>) / "
        "35.1 (B<sup>0</sup>). Sibling-only selected clusters are +10 / +8; card-selected photons without a "
        "truth link are 4 / 2. The audit JSON is <a href='data/calo_container_closure_audit_20261217.json'>"
        "calo_container_closure_audit_20261217.json</a>.</p>"
        + "<h3>Same-event candidate building over the kept layouts</h3>"
        + "<p><code>config/calo_container_multi_design_zbb.json</code> runs the kept v3 layout "
        "(reference IDEA towers, IDEA crystal, CLD, ALLEGRO, GRAiNITA, idealised best) in one RDF pass on "
        "the same events. The table is the 1k B<sub>s</sub>/B<sup>0</sup>&rarr;&gamma;&gamma; reference "
        "sample; all rows except the card input are rebuilt containers on those same events.</p>"
        + _multi_design_table(multi)
        + (img("plots/gg/calo_container_multi_design_20261217.png",
               "Same-event candidate mass and width for the kept v3 calorimeter layouts on the 1k "
               "B_s and B0 -> gamma gamma reference samples.", 980) if img else "")
        + "<p><b>Comparison to card-injected pilots.</b> No ALLEGRO or CLD Delphes card exists in the "
        "repository; those designs are emulation-only. The available upstream IDEA and ALFA card pilots "
        "were rebuilt on the same events:</p>"
        + _card_compare_table(multi)
        + "<p class='upd'><b>Exact card closure now implemented</b> in "
        "<code>config/calo_designs_card_closure.json</code>: "
        "<code>idea_upstream_card</code> (selected +0.35%, n<sub>γγ</sub> 940 vs 939, mass KS p=0.93) and "
        "<code>alfa_card</code> (selected 13,902 vs 13,940, n<sub>γγ</sub> 1,538 vs 1,550, mass KS p=0.43); "
        "energy/angle residual KS p = 0.30/0.60 and 0.90/0.65. These are photon-response statistical closures "
        "on 1k card pilots, not full detector/event closure. "
        "Sources: <a href='data/calo_container_closure_upstream_20261217.json'>upstream JSON</a>, "
        "<a href='data/calo_container_closure_alfa_20261217.json'>ALFA JSON</a>, "
        "<a href='data/calo_container_multi_design_20261217.json'>multi-design JSON</a>.</p>"
        + "<p><b>Points still open:</b> (i) the truth pool is seeded from input reco photons, so recovering "
        "ALFA 0.2&ndash;2 GeV photons from the 2 GeV central Zbb sample needs all final-state truth photons; "
        "(ii) unrelated neutral/track overlaps in one tower are not modelled; (iii) tracking, vertexing, "
        "magnetic field, material/conversions and electron/brem remain the input card. Full ALFA/upstream "
        "detector closure therefore needs dedicated card samples for those pieces, while fixed-card central Zbb "
        "is valid for photon/ECAL response only.</p>"
        + "<p><b>Is it automatically reproducible for any decay using a fixed card?</b> "
        "The rebuild is decay-agnostic at the photon level: any Stage-0 EDM4hep sample with truth links and "
        "the raw columns above can call <code>cce.attach</code> and produce all design variants without "
        "regenerating Delphes. But a mode's candidate builder must explicitly read the scenario-suffixed "
        "columns and be validated. Currently only <code>b2gammagamma_reco.build_dataframe(..., "
        "container_design=name)</code> is wired; &Lambda;<sub>b</sub>, K<sup>*0</sup>&gamma;, &phi;&gamma;, "
        "B&rarr;&pi;&ell;&ell; and B<sup>+</sup>&rarr;&ell;<sup>+</sup>&nu;&gamma; still use the candidate-level "
        "<code>calo_designs</code> path on the input Stage-1 photons. Non-photon detector response (tracking, "
        "vertices, magnetic field, material/conversions, unrelated overlaps, PID, electron/brem, photon "
        "efficiency/isolation) remains the card sample. So the answer is: <b>yes for photon-response design "
        "scans on a fixed-card sample after a small per-mode builder switch and closure; not a full detector "
        "re-simulation and not automatically validated for every mode.</b></p>"
        + "<p><b>Can it be compared to dedicated cards with calorimeter changes?</b> Yes, for the photon "
        "response: old IDEA card vs <code>idea_delphes</code> is closed on the twins; upstream IDEA and ALFA "
        "are now closed statistically with their exact rows on the 1k pilots (mass KS p = 0.93 and 0.43). "
        "ALLEGRO and CLD have no card-injected sample in this repository, so their rows are emulation-only. "
        "Non-photon card changes (tracker, field, material, electron response) remain outside the emulator "
        "and use the dedicated card sample.</p>"
        + "<p class='upd'>Sources: <a href='data/calo_container_closure_twins_20261217.json'>closure JSON</a>, "
        "<a href='data/calo_container_closure_audit_20261217.json'>audit JSON</a>, "
        "<a href='data/calo_container_multi_design_20261217.json'>multi-design JSON</a>, "
        "<code>docs/CALO_CONTAINER_EMULATION_2026-12-17.md</code>, "
        "<code>analysis/studies/calo_container_emulation.{h,py}</code>. "
        "Reproduce: <code>check_calo_container_closure.py</code>, "
        "<code>check_calo_container_closure_twins.py</code>, "
        "<code>audit_calo_container_closure.py</code>, "
        "<code>compare_calo_container_designs.py</code>.</p>"
        + "<h3>2026-12-18 update: all-truth pool closure and MVA wiring</h3>"
        + "<p>The final emulator now defaults to <code>truth_pool='all'</code>. On the same 1k samples the "
        "reference selected-photon counts are unchanged (+0 within rounding); the reference card output is "
        f"{_num(multi18['samples']['Zbb_reference']['nominal']['selected_photons'], 0)} in Z&rarr;bb, "
        f"{_num(multi18['samples']['Bs2gg_reference']['nominal']['selected_photons'], 0)} in B<sub>s</sub>&rarr;&gamma;&gamma; "
        f"and {_num(multi18['samples']['Bd2gg_reference']['nominal']['selected_photons'], 0)} in B<sup>0</sup>&rarr;&gamma;&gamma;. "
        "Rebuilt <code>idea_delphes</code> selected counts are +1.9% / +1.7% / +0.7% before the 99% efficiency "
        "loss, with the same statistical mass closure. Upstream IDEA card vs exact row: "
        f"{upstream18['designs']['idea_upstream_card']['counts']['emulated_selected_photons']} selected "
        f"vs {upstream18['nominal']['selected_photons']} input; ALFA: "
        f"{alfa18['designs']['alfa_card']['counts']['emulated_selected_photons']} vs "
        f"{alfa18['nominal']['selected_photons']}. All-truth adds low-energy/unlinked truth photons "
        "(e.g. 20,155 vs 19,700 MC photons in the upstream IDEA ntuple) while keeping the photon-response "
        "and candidate-mass KS tests consistent.</p>"
        + "<p>The <code>mva_features</code> attach now accepts the scenario particle collection "
        "(<code>particles=calo_particles_design</code> in <code>b2gammagamma_reco.py</code>), so isolation and "
        "hemisphere multiplicity can be evaluated on rebuilt photons without using the input card collection. "
        "Non-photon objects are still copied unchanged: neutral-hadron response, tracking, vertices, PID, "
        "material/conversions and electron bremsstrahlung remain the card sample. This is a photon-response "
        "container emulator, not a full detector re-simulation; neutral-hadron re-smearing is an explicit gap.</p>"
        + "<p class='upd'>2026-12-18 sources: "
        "<a href='data/calo_container_multi_design_20261218.json'>multi-design closure JSON</a>, "
        "<a href='data/calo_container_closure_upstream_20261218.json'>upstream IDEA card closure JSON</a>, "
        "<a href='data/calo_container_closure_alfa_20261218.json'>ALFA card closure JSON</a>, "
        "<a href='data/calo_container_closure_zbb_20261218.json'>Zbb closure JSON</a>. "
        "Figures: "
        "<a href='plots/gg/calo_container_multi_design_20261218.png'>multi-design closure</a>, "
        "<a href='plots/gg/calo_container_closure_upstream_20261218.png'>upstream IDEA closure</a>, "
        "<a href='plots/gg/calo_container_closure_alfa_20261218.png'>ALFA closure</a>.</p>"),
        "container-emulation")

    fixed_samples = block("Fixed-card Stage-0 samples available for reuse", (
        "<p>These are existing Stage-0 EDM4hep samples, already produced with a fixed Delphes card. "
        "The whole-event photon container emulator reads the truth links and raw photon/particle columns; it "
        "does not require a new card or a new Delphes run. Reference-card samples cover the central Z yields "
        "and the high-stat forced modes; other-card samples are 1k closure pilots only.</p>"
        + _fixed_card_tables(fixed_inv)), "fixed-card-samples")

    zbb_emu = block("Can central Z&rarr;b&#772;b be re-emulated from truth containers?", (
        "<p><b>Yes for the photon/ECAL neutral response, at analysis level; not by rewriting the central "
        "files.</b> The 2026-12-17 container emulator rebuilds the complete <code>ReconstructedParticles</code> "
        "photon collection, <code>SelectedPhotons_&lt;name&gt;</code>, remapped electron indices and "
        "association tables from truth links and same-parent &pi;<sup>0</sup>/&eta; photons. It is "
        "decay-agnostic at the photon level and can be run on central Winter2023 Z&rarr;b&#772;b without "
        "changing a card; the 1k twin closure validates the old IDEA card against <code>idea_delphes</code> "
        "(<a href='#container-emulation'>details above</a>).</p>"
        "<p><b>What is not yet done.</b> The large central Z&rarr;b&#772;b campaign has not been reprocessed "
        "event-by-event with the container emulator; the existing campaign uses the historical candidate-level "
        "v1/v3 emulation and per-mode selection. Only <code>b2gammagamma_reco</code> is wired to read the "
        "scenario columns; other mode builders still need an explicit switch and validation. The closed "
        "closure is photon-only; tracking, vertices, material/conversions, unrelated overlaps, PID, electron "
        "response and photon efficiency/isolation stay nominal.</p>"
        "<p><b>Boundary.</b> The emulator changes photon energy, direction, same-parent merging, cluster "
        "threshold and the photon/electron index maps. It cannot reproduce tracks, vertices, magnetic field, "
        "material, PID, detector inefficiencies or non-photon response; for those a regenerated card sample "
        "remains the reference. Rewriting central EDM4hep files would require a podio/EDM4hep writer, which "
        "is not part of the current FCCAnalyses workflow; the practical route is a derived tuple with "
        "scenario-suffixed collections/columns and truth labels kept out of selection inputs.</p>"),
        "zbb-emulation")

    rec = block("Production recipes: what is ready for K*&gamma; and &phi;&gamma;", _recipes(recipes), "recipes")

    reuse_html = ("<p>Base: <code>" + _esc(cfg.get("central_samples", {}).get("base")) + "</code>. "
                  + _esc(reuse.get("format_note")) + "</p><h3>Directly usable</h3><ul>"
                  + "".join(f"<li>{_esc(x)}</li>" for x in reuse.get("directly_usable_for", []))
                  + "</ul><h3>Requires new private production</h3><ul>"
                  + "".join(f"<li>{_esc(x)}</li>" for x in reuse.get("requires_new_private_production", []))
                  + "</ul><h3>Known difficulties</h3><ul>"
                  + "".join(f"<li>{_esc(x)}</li>" for x in reuse.get("difficulties", [])) + "</ul>")
    reuse_block = block("Central samples: reuse and production boundary", reuse_html, "central-samples")

    res = block("Validation on signal modes (2026-12-05, 1k events; frozen)", (
        "<p class='warn'><b>Preliminary historical validation</b>: 1,000 generated events per setup, comparison not "
        "event-by-event; selections tuned on the old card; no background sample with the new setups.</p>"
        "<p>Inputs: &Lambda;<sub>b</sub>&rarr;&Lambda;&gamma; (<code>Lb2LambdaGamma_trpol.dec</code>, seed 72601) and "
        "B<sub>s</sub>&rarr;&mu;&mu;&gamma; (phase space, seed 75101), 1,000 events per setup, all five setups; "
        "B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma; (seed 84101) and B<sub>s</sub>&rarr;&gamma;&gamma; (phase space, seed 78501) "
        "for original, upstream IDEA and ALFA only. Original: production chunk 0; new Delphes: PR #226 head "
        "<code>0f85523</code>. Stage 1 on a field-aware FCCAnalyses copy (<code>FCCANA_BZ</code>), whose 2 T closure "
        "reproduces production exactly.</p>"
        "<p>Efficiencies are per generated event (binomial errors). Widths are half of the central 68% interval of "
        "truth-matched candidates; photon terms compare the candidate photon with its MC photon. Truth is read after "
        "candidate building, as a label only.</p>"
        "<h3>&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;</h3>" + _table(d, "lb")
        + "<h3>B<sub>s</sub>&rarr;&mu;&mu;&gamma;</h3>" + _table(d, "mumu")
        + "<h3>B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma;</h3>" + _table(d, "kst")
        + "<h3>B<sub>s</sub>&rarr;&gamma;&gamma;</h3>" + _table(d, "gg")
        + "<ul>"
        "<li><b>New Delphes code alone</b> (original &rarr; new, same card): efficiencies and B-mass widths agree within errors. "
        "The existing production, including the central Z&rarr;b&#772;b samples, remains a valid baseline for the old card at 2 T.</li>"
        "<li><b>Upstream IDEA card</b>: photon angular smearing (~0.4&ndash;0.5 mrad instead of ~8.5 mrad from the 0.02 "
        "calorimeter towers) narrows the B peaks about 3&times; (&Lambda;<sub>b</sub> 89&rarr;28 MeV, "
        "B<sub>s</sub> 69&rarr;23 MeV); track momentum resolution is somewhat worse (new vertex-detector geometry). "
        "The v3 <code>idea_crystal</code> angular model uses this upstream card response.</li>"
        "<li><b>ALFA</b>: all-silicon tracker with no layers between ~4 and ~77 cm where most &Lambda; decays happen: "
        "&Lambda;<sub>b</sub> efficiency &minus;25% (relative) and 2&times; worse momentum resolution. Its photon energy "
        "resolution is worse than IDEA above a few GeV (1.5% constant term); direction is as good as upstream IDEA. "
        "The 0.2 GeV photon threshold raises the &mu;&mu;&gamma; efficiency but doubles candidates per event; the "
        "background consequence needs a Z&rarr;b&#772;b sample.</li>"
        "<li><b>K<sup>*0</sup>&gamma; and &gamma;&gamma;</b>: the same pattern. B peaks narrow ~3&times; with upstream IDEA "
        "(K<sup>*0</sup>&gamma; 96&rarr;32 MeV, &gamma;&gamma; 127&rarr;43 MeV) and ~2&ndash;2.3&times; with ALFA "
        "(43, 56 MeV), against B<sub>s</sub>&minus;B<sup>0</sup> = 87 MeV. ALFA raises the &gamma;&gamma; efficiency "
        "(0.86&rarr;0.95, 0.2 GeV threshold) with 1.6 candidates per event. The K<sup>*0</sup>&gamma; efficiency drop "
        "with upstream IDEA (0.76&rarr;0.71) is the flight-significance &ge; 3 cut: K<sup>*0</sup> flight uncertainty is "
        "53 &mu;m (original), 79 &mu;m (upstream IDEA), 63 &mu;m (ALFA); the displacement requirement stays and the BDT "
        "uses it as a continuous input. Cutflow: <code>docs/data/kst_cutflow_setups_20261205.json</code>.</li>"
        "<li><b>Emulation closure</b>: the 2026-12-05 ALFA comparison gave a 47 MeV &Lambda;<sub>b</sub> width against "
        "44 MeV in the full ALFA Delphes (photon side only; tracker loss not emulated). The current canonical v3 table "
        "retains the ALFA/GRAiNITA energy and angular formulas as the <code>grainita</code> row; v1/v2 remain frozen.</li>"
        "</ul>"), "validation")

    field = block("3 T field: what had to be fixed", "<ul>"
                  "<li>Delphes 3.5.1pre05 ignores the card field in tracking (<code>SolGeom</code> fixes 2 T; "
                  "<code>TrackCovariance</code> never sets it): a 3 T card gives 2 T helices with 3 T curvature labels. "
                  "Displaced &Lambda; daughters collapse (&Lambda;<sub>b</sub> 530 &rarr; 29 events with a candidate). "
                  "Fixed in the new Delphes.</li>"
                  "<li>FCCAnalyses <code>VertexingUtils</code> (5 places) and Delphes <code>VertexMore</code> also hard-code "
                  "2 T; a field-aware copy reads <code>FCCANA_BZ</code> (selected per study with <code>field_bz</code>).</li>"
                  "<li>The same seed does not give the same events across cards (EvtGen shares the random stream with "
                  "Delphes): 881/1000 identical &Lambda;<sub>b</sub> events, 83/1000 for B<sub>s</sub>&rarr;&mu;&mu;&gamma;.</li>"
                  "</ul>", "field")

    lim = block("Assumptions and limitations", "<ul><li>The 2026-12-05 validation is 1k events, statistical comparison "
                "only; selections tuned on the old card; not understood yet is the slight m(p&pi;) width growth "
                "(0.29 &rarr; 0.38 &rarr; 0.45 MeV) including at 3 T; needs 10k events.</li>"
                "<li>Stage-1 candidate-level calorimeter emulation does not change tracking, magnetic field, material, photon "
                "conversions, unrelated-neutral overlaps, PID or acceptance; it is not a regenerated Delphes sample. "
                "The whole-event container path (2026-12-17) rebuilds the photon collection and electron indices but has the "
                "same non-photon boundaries; the twin closure is photon-level on 1k events, and central Z&rarr;b&#772;b has "
                "not been reprocessed with it.</li>"
                "<li>The 2 GeV candidate threshold is a dataset limit, not a performance choice; the ALFA card's 0.2 GeV "
                "threshold is only available in a private Stage-0 production or the offline whole-event path.</li>"
                "<li>No Z&rarr;b&#772;b sample exists with the new setups; no background claim with those cards.</li>"
                "<li>No central ALFA/upstream-IDEA samples exist; central Z samples are reference IDEA only.</li></ul>")

    rep = block("Reproduce", "<pre>myenv/bin/python scripts/check_central_configuration.py\n"
                "myenv/bin/python tools/radiative_site/build_site.py\n"
                "config/studies/delphes_setups_{lb,mumu,kst,gg}.yaml   (frozen 1k validation)\n"
                "myenv/bin/python studies/field_scan/compare_setups.py [--modes kst,gg]\n"
                "env -u PYTHONPATH -u PYTHONHOME myenv/bin/python studies/calo_designs/check_calo_container_closure.py \\\n"
                "  --input outputs/analysis/studies/calo_container_closure_bs_1000.root \\\n"
                "  --config config/calo_container_closure_bs2gg.json \\\n"
                "  --out docs/data/calo_container_closure_bs2gg_20261217.json\n"
                "env -u PYTHONPATH -u PYTHONHOME myenv/bin/python studies/calo_designs/check_calo_container_closure_twins.py\n"
                "env -u PYTHONPATH -u PYTHONHOME myenv/bin/python studies/calo_designs/audit_calo_container_closure.py\n"
                "CALO_CONTAINER_CLOSURE_CONFIG=$PWD/config/calo_container_multi_design_zbb.json fccanalysis run \\\n"
                "  analysis/studies/calo_container_closure_zbb.py --files-list <stage0.root> --output <multi.root> --nevents 1000\n"
                "env -u PYTHONPATH -u PYTHONHOME myenv/bin/python studies/calo_designs/compare_calo_container_designs.py\n"
                "card closure: config/calo_designs_card_closure.json, config/calo_container_closure_bs_upstream.json,\n"
                "              config/calo_container_closure_bs_alfa.json\n"
                "card closure outputs: docs/data/calo_container_closure_upstream_20261217.json,\n"
                "                      docs/data/calo_container_closure_alfa_20261217.json\n"
                f"frozen validation: {DATA}, {DATA_KG}\n"
                "container closure: docs/data/calo_container_closure_twins_20261217.json\n"
                "feature/audit/multi-design: docs/data/calo_container_closure_audit_20261217.json, docs/data/calo_container_multi_design_20261217.json\n"
                "fixed-card inventory: docs/data/fixed_card_samples_20261217.json\n"
                "live registry: config/central_configuration.json, config/calo_designs_v3.json\n"
                "notes: docs/DELPHES_SETUPS_REVIEW_2026-12-05.md, docs/FIELD_B3T_REVIEW_2026-12-05.md,\n"
                "       docs/CALO_CONTAINER_EMULATION_2026-12-17.md</pre>", "reproduce")

    st = block("Status", "<p><b>Registry updated 2026-12-17.</b> The whole-event container emulator is implemented "
               "and closed on the 1k B<sub>s</sub>/B<sup>0</sup>&rarr;&gamma;&gamma; IDEA twins; the selected-photon "
               "offset is audited (99% card efficiency, sibling pooling, unmatched input photons) and the six kept "
               "layouts were rebuilt on the same events. Only B&rarr;&gamma;&gamma; is wired to the scenario columns so far. "
               "Exact card-closure rows now close photon response on the 1k upstream IDEA and ALFA pilots "
               "(mass KS p = 0.93 and 0.43; selected +0.35%/+0.27%); this is photon-response closure, not full "
               "tracker/material/field closure. No ALLEGRO/CLD cards exist. Fixed-card Stage-0 inventory added: five central Z samples "
               "and the high-stat reference-card forced samples for B<sub>s</sub>/B<sup>0</sup>&rarr;&gamma;&gamma;, "
               "B<sup>0</sup>/B<sub>s</sub>&rarr;K<sup>*0</sup>&gamma;, B<sub>s</sub>/B<sup>0</sup>&rarr;&mu;&mu;&gamma; "
               "and &Lambda;<sub>b</sub> modes, plus the 1k new-card closure pilots. The live registry, frozen 2026-12-16, records five "
               "simulated production scenarios (reference + four PR #226 variants) and six probes; ten v3 emulated "
               "designs are canonical. "
               "B<sup>0</sup>/B<sub>s</sub>&rarr;K<sup>*0</sup>&gamma; has 100k/species reference Stage 0 and v3 Stage 1 "
               "complete, including the 16 recovered B<sub>s</sub> chunks. B<sub>s</sub>&rarr;&phi;&gamma; has the Stage-0 "
               "decay recipe, and its selection was built on 23 December. "
               "Next PI decisions: 10k signal samples for upstream IDEA/ALFA, and private Z&rarr;b&#772;b with new cards."
               "</p>", "status")

    return page("detector_setups.html", "Detector setups and calorimeter variations",
                q + sim + emu + scope + container + fixed_samples + zbb_emu + rec + reuse_block + res + field + lim + rep + st)
