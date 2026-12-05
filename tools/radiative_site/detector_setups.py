"""Site page: detector setups (new Delphes, 3 T field, upstream IDEA card, ALFA card) on the signal modes.

Numbers come only from docs/data/delphes_setups_compare_20261205.json (studies/field_scan/compare_setups.py);
the text follows docs/DELPHES_SETUPS_REVIEW_2026-12-05.md and docs/FIELD_B3T_REVIEW_2026-12-05.md.
"""
from pathlib import Path

DATA = "docs/data/delphes_setups_compare_20261205.json"
DATA_KG = "docs/data/delphes_setups_compare_kst_gg_20261205.json"   # K*gamma, gamma gamma (s0, s3, s4)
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


def page_html(h, repo):
    page, block, load = h["page"], h["block"], h["load"]
    d = load(Path(repo) / DATA)
    d.update({k: v for k, v in load(Path(repo) / DATA_KG).items() if k in ("kst", "gg")})
    q = block("Question", "<p>Where should we expect differences if we move from our current setup "
              "(key4hep 2023-04-08, Delphes 3.5.1pre05, our IDEA card at 2 T) to the new Delphes with the updated "
              "upstream IDEA card or with the ALFA card (Delphes PR #226, GRAiNITA ECAL, 3 T)? The central Z&rarr;b&#772;b "
              "samples were produced with the old setup and have not been regenerated, so this is checked first on the signal modes.</p>"
              '<p class="warn"><b>Preliminary</b>: 1,000 generated events per setup, comparison not event-by-event; '
              "selections tuned on the old card; no background sample with the new setups yet.</p>")
    inp = block("Inputs", "<ul>"
                "<li>&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma; (<code>Lb2LambdaGamma_trpol.dec</code>, seed 72601) and "
                "B<sub>s</sub>&rarr;&mu;&mu;&gamma; (phase space, seed 75101), 1,000 events per setup, all five setups.</li>"
                "<li>B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma; (seed 84101) and B<sub>s</sub>&rarr;&gamma;&gamma; (phase space, seed 78501): "
                "original, upstream IDEA and ALFA only; these chains store no MC kinematics, so no photon/track resolution rows.</li>"
                "<li>Original: production chunk 0 (events &lt; 1000). New Delphes: PR #226 head <code>0f85523</code>, built locally "
                "(<code>tools/delphes_pr226_stack</code>); cards in <code>config/delphes/</code>, converted for the new Tcl namespace "
                "(<code>scripts/delphes_card_tclns.py</code>, no physics change).</li>"
                "<li>Stage 1 unchanged (<code>lb_reco_v5_calo_designs.json</code>, <code>bs_reco_v5_calo_designs.json</code>) on a field-aware "
                "FCCAnalyses copy (<code>FCCANA_BZ</code>), whose 2 T closure reproduces production exactly.</li></ul>")
    meth = block("Method", "<p>Efficiencies are per generated event (binomial errors). Widths are half of the central 68% interval "
                 "of truth-matched candidates; the photon terms compare the candidate photon with its MC photon. "
                 "Truth is read after candidate building, as a label only.</p>")
    res = block("Results", "<h3>&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;</h3>" + _table(d, "lb")
                + "<h3>B<sub>s</sub>&rarr;&mu;&mu;&gamma;</h3>" + _table(d, "mumu")
                + "<h3>B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma;</h3>" + _table(d, "kst")
                + "<h3>B<sub>s</sub>&rarr;&gamma;&gamma;</h3>" + _table(d, "gg")
                + "<ul>"
                "<li><b>New Delphes code alone</b> (original &rarr; new, same card): efficiencies and B-mass widths agree within errors. "
                "The existing production, including the central Z&rarr;b&#772;b samples, remains a valid baseline for the old card at 2 T.</li>"
                "<li><b>Upstream IDEA card</b>: the largest effect. Its photon angular smearing (~0.4&ndash;0.5 mrad, instead of ~8.5 mrad from the "
                "0.02 calorimeter towers) narrows the B peaks about 3&times; (&Lambda;<sub>b</sub> 89&rarr;28 MeV, B<sub>s</sub> 69&rarr;23 MeV); "
                "track momentum resolution is somewhat worse (new vertex-detector geometry). The <i>IDEA towers</i> row of the "
                '<a href="calo_designs.html">calorimeter-design table</a> describes the old card.</li>'
                "<li><b>ALFA</b>: all-silicon tracker with no layers between ~4 and ~77 cm, where most &Lambda; decays happen: "
                "&Lambda;<sub>b</sub> efficiency &minus;25% (relative) and 2&times; worse momentum resolution. Its photon energy resolution is "
                "<i>worse</i> than IDEA above a few GeV (1.5% constant term); photon direction as good as upstream IDEA. "
                "The 0.2 GeV photon threshold raises the &mu;&mu;&gamma; efficiency but doubles the candidates per event; "
                "the background consequence needs a Z&rarr;b&#772;b sample.</li>"
                "<li><b>K<sup>*0</sup>&gamma; and &gamma;&gamma;</b>: the same pattern. The B peaks narrow ~3&times; with upstream IDEA "
                "(K<sup>*0</sup>&gamma; 96&rarr;32 MeV, &gamma;&gamma; 127&rarr;43 MeV) and ~2&ndash;2.3&times; with ALFA (43, 56 MeV), against a "
                "B<sub>s</sub>&minus;B<sup>0</sup> mass difference of 87 MeV: the twin separation and the limits of the design table, built on the old card, "
                "are conservative. ALFA raises the &gamma;&gamma; efficiency (0.86&rarr;0.95, 0.2 GeV threshold) with 1.6 candidates per event. "
                "The K<sup>*0</sup>&gamma; efficiency drop with upstream IDEA (0.76&rarr;0.71) is entirely the flight-significance &ge; 3 cut: "
                "up to that step the three setups agree within 9 events; the K<sup>*0</sup> flight uncertainty is 53 &mu;m (original), "
                "79 &mu;m (upstream IDEA), 63 &mu;m (ALFA) for the same flight distance (soft K/&pi;, new vertex-detector geometry). "
                "The displacement requirement stays (the signal comes from a B; it removes prompt K&pi; pairs, whose significance does not depend on the resolution): "
                "the loss is the cost of the worse vertexing at fixed background rejection. The threshold will be chosen against Z&rarr;b&#772;b, "
                "with the BDT using the displacement variables as continuous inputs. "
                "Cutflow: <code>docs/data/kst_cutflow_setups_20261205.json</code>.</li>"
                "<li><b>Emulation closure</b>: the ALFA row of the calorimeter emulation (<code>config/calo_designs_v2.json</code>) gives a 47 MeV "
                "&Lambda;<sub>b</sub> width against 44 MeV in the full ALFA Delphes (photon side only; the tracker loss is not emulated).</li></ul>")
    field = block("3 T field: what had to be fixed", "<ul>"
                  "<li>Delphes 3.5.1pre05 ignores the card field in the tracking (<code>SolGeom</code> fixes 2 T; <code>TrackCovariance</code> "
                  "never sets it): a 3 T card gives 2 T helices with 3 T curvature labels. Displaced &Lambda; daughters collapse "
                  "(&Lambda;<sub>b</sub> 530 &rarr; 29 events with a candidate). Fixed in the new Delphes.</li>"
                  "<li>FCCAnalyses <code>VertexingUtils</code> (5 places) and Delphes <code>VertexMore</code> also hard-code 2 T; "
                  "a field-aware copy reads <code>FCCANA_BZ</code> (selected per study with <code>field_bz</code>).</li>"
                  "<li>The same seed does not give the same events across cards (EvtGen shares the random stream with Delphes): "
                  "881/1000 identical &Lambda;<sub>b</sub> events, 83/1000 for B<sub>s</sub>&rarr;&mu;&mu;&gamma;.</li></ul>")
    lim = block("Assumptions and limitations", "<ul><li>1k events, statistical comparison only.</li>"
                "<li>Stage 1 selections tuned on the old card (photon energy and multiplicity cuts not re-optimised for the 0.2 GeV threshold); "
                "flavour tagger trained at 2 T on the old card.</li>"
                "<li>Not understood yet: the m(p&pi;) width grows slightly at each step (0.29 &rarr; 0.38 &rarr; 0.45 MeV), including at 3 T; "
                "needs 10k events.</li><li>No Z&rarr;b&#772;b with the new setups: no background statement.</li></ul>")
    rep = block("Reproduce", "<pre>config/studies/delphes_setups_{lb,mumu}.yaml   (scripts/fccstudy.py ... stage0|stage1 local)\n"
                "config/studies/delphes_setups_{kst,gg}.yaml\n"
                "myenv/bin/python studies/field_scan/compare_setups.py [--modes kst,gg]\n"
                f"frozen: {DATA}, {DATA_KG}\n"
                "notes:  docs/DELPHES_SETUPS_REVIEW_2026-12-05.md, docs/FIELD_B3T_REVIEW_2026-12-05.md</pre>")
    st = block("Status", "<p>Preliminary. Decisions for the PI: adopt the upstream IDEA card (new Delphes) as reference and re-base the "
               "design table on its photon direction; 10k samples for upstream IDEA and ALFA (&Lambda;<sub>b</sub> sensitivity, "
               "m(p&pi;) width); private Z&rarr;b&#772;b with these cards.</p>")
    return page("detector_setups.html", "Detector setups: new Delphes, 3 T, upstream IDEA, ALFA",
                q + inp + meth + res + field + lim + rep + st)
