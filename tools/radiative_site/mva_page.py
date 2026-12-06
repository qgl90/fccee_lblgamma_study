"""Site page: per-mode BDTs (signal vs inclusive Zbb) and the soft-cut Zbb / light-flavour campaigns.

Numbers come only from the frozen training summaries docs/data/mode_bdt_<mode>_20261205.json
(copies of training_summary.json written by studies/mva/train_mode_bdt.py) and config/mva_features_v1.json.
"""
import json
from pathlib import Path

MODES = [("mumu", "B<sub>s</sub>, B<sup>0</sup>&rarr;&mu;&mu;&gamma;", "full 440-file slice (background-limited: retrain on all 4,398 unfiltered files)",
          "B<sub>s</sub>&rarr;&mu;&mu;&gamma; and B<sup>0</sup>&rarr;&mu;&mu;&gamma; (phase space), 100 &times; 1,000 events each",
          "none: all Zbb files are stored unfiltered (0.3 MB per file) so the model can be retrained on ~10&times; more background"),
         ("kst", "B<sup>0</sup>, B<sub>s</sub>&rarr;K<sup>*0</sup>&gamma;", "final on the full 440-file slice (2026-12-06)",
          "B<sup>0</sup>&rarr;K<sup>*0</sup>&gamma; 100 &times; 1,000 events; B<sub>s</sub>&rarr;K&#772;<sup>*0</sup>&gamma; 84 &times; 1,000 (16 chunks lost to the AFS quota)",
          "score &gt; 0.05 in the Stage 1 job for Zbb files 440&ndash;4397 and the light-flavour 10%, applied with the <i>preliminary</i> 41-file model (the campaign had started; that cut keeps 99.98% of signal). The final model (<code>.../zbb_v5_bdt_kst/model_full_slice_20261206</code>) is applied offline on top"),
         ("gg", "B<sub>s</sub>, B<sup>0</sup>&rarr;&gamma;&gamma;", "final on the full 440-file slice",
          "B<sub>s</sub>&rarr;&gamma;&gamma; and B<sup>0</sup>&rarr;&gamma;&gamma; (phase space), 100 &times; 1,000 events each",
          "score &gt; 0.05 in the Stage 1 job for Zbb files 440&ndash;4397 and the light-flavour 10%")]
EXISTING = {"photon_energy": "photon energy", "photon1_energy": "leading-photon energy", "photon2_energy": "second-photon energy",
            "thrust_cos": "cos(B candidate, thrust axis)", "photon_thrust_cos": "cos(photon, thrust axis)",
            "dimuon_thrust_cos": "cos(dimuon, thrust axis)", "photon1_thrust_cos": "cos(leading photon, thrust axis)",
            "photon2_thrust_cos": "cos(second photon, thrust axis)"}
GROUP = [("ft_", "flavour tagging"), ("mva_vertex", "vertex / displacement"), ("mva_flight", "vertex / displacement"),
         ("mva_track", "vertex / displacement"), ("mva_pointing", "vertex / displacement"), ("mva_iso", "isolation"),
         ("mva_delta", "Z closure (energy / momentum balance)"), ("mva_n_", "hemisphere multiplicity"),
         ("thrust_cos", "event shape"), ("energy", "kinematics"), ("eta", "kinematics"), ("mva_b_p", "kinematics")]


def _group(short):
    for key, g in GROUP:
        if key in short:
            return g
    return "kinematics"


def _defs(repo):
    d = json.loads((Path(repo) / "config/mva_features_v1.json").read_text())
    out = {}
    for m in d["modes"].values():
        for a in m.get("added", []):
            out[a["name"].split("_", 1)[1]] = a["definition"] + (f" [{a['unit']}]" if a.get("unit") else "")
    return out


def _feature_table(summ, defs):
    gain = summ.get("gain", {}); tot = sum(gain.values()) or 1.0
    rows = ""
    for f in sorted(summ["features"], key=lambda f: -gain.get(f, 0.0)):
        short = f.split("_", 1)[1]
        txt = defs.get(short) or EXISTING.get(short, short)
        rows += (f"<tr><td><code>{f}</code></td><td>{_group(short)}</td><td style='text-align:left'>{txt}</td>"
                 f"<td>{100 * gain.get(f, 0.0) / tot:.1f}</td></tr>")
    return ("<table><tr><th>input</th><th>group</th><th>definition</th><th>gain share [%]</th></tr>" + rows + "</table>")


def _perf_table(summ):
    rows = "".join(f"<tr><td>&gt; {c}</td><td>{100 * v['signal_candidates']:.2f}</td><td>{100 * v['zbb_candidates']:.3f}</td>"
                   f"<td>{v['zbb_candidates_pass']}</td></tr>" for c, v in summ["efficiency_vs_cut"].items()
                   if c in ("0.05", "0.1", "0.2", "0.4", "0.7", "0.9", "0.99"))
    return ("<table><tr><th>score cut</th><th>signal candidates kept [%]</th><th>Zbb candidates kept [%]</th>"
            "<th>Zbb test candidates passing</th></tr>" + rows + "</table>")


def page_html(h, repo):
    page, block, img = h["page"], h["block"], h["img"]
    defs = _defs(repo)
    S = {m: json.loads((Path(repo) / f"docs/data/mode_bdt_{m}_20261205.json").read_text()) for m, *_ in MODES}
    x = S["gg"]["xgboost"]
    q = block("Question and approach",
              "<p>Can a simple per-mode classifier reject the inclusive Z&rarr;b&#772;b background of the B&rarr;&mu;&mu;&gamma;, "
              "K<sup>*0</sup>&gamma; and &gamma;&gamma; candidates, as the v5 BDT does for &Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;, "
              "and can a loose cut on it make the full central Zbb sample (4,398 files, 4.4&times;10<sup>8</sup> events) cheap to store?</p>"
              "<ol><li><b>Training slice</b>: Zbb files 0&ndash;439 (10%) with the full Stage 1 output, all modes.</li>"
              "<li><b>Training</b>: truth-matched signal candidates from the 100k signal samples vs all Zbb slice candidates without a truth match.</li>"
              "<li><b>Soft cut</b>: files 440&ndash;4397 (and the light-flavour samples) run with the BDT applied in the Stage 1 job "
              "(<code>stage1.bdt_filter</code>); kept events retain all their candidates and the score.</li></ol>"
              '<p class="warn"><b>Preliminary</b>: the K<sup>*0</sup>&gamma; model is trained on 41 slice files and the &mu;&mu;&gamma; model is background-limited; '
              "only Zbb is in the training (Zcc, Zss, Zud are being processed); no working point is chosen.</p>")
    samples = "".join(f"<tr><td>{t}</td><td style='text-align:left'>{sig}</td><td>{s['inputs']['zbb_files']}</td>"
                      f"<td>{s['counts']['train']['signal']:,} / {s['counts']['train']['zbb']:,}</td>"
                      f"<td>{s['counts']['validation']['signal']:,} / {s['counts']['validation']['zbb']:,}</td>"
                      f"<td>{s['counts']['test']['signal']:,} / {s['counts']['test']['zbb']:,}</td><td>{st}</td></tr>"
                      for (m, t, st, sig, _), s in ((mm, S[mm[0]]) for mm in MODES))
    inp = block("Training samples",
                "<table><tr><th>mode</th><th>signal samples (Stage 0 reused, Stage 1 <code>sig_v5_mva_*</code>)</th><th>Zbb files</th>"
                "<th>train sig / Zbb</th><th>validation</th><th>test</th><th>model</th></tr>" + samples + "</table>"
                "<ul><li>Signal: truth-matched candidates (truth attached after candidate building, label only); both B species of each mode together.</li>"
                "<li>Background: winter2023 IDEA <code>p8_ee_Zbb_ecm91</code>, all candidates without a truth match.</li>"
                "<li>Split per event: sha1(seed 20261205, sample, file, event_entry) &rarr; 50% train, 25% validation, 25% test; "
                "Zbb files 440&ndash;4397 are a further independent sample.</li>"
                "<li>Stage 1 configs: <code>config/bs_reco_v5_mva.json</code>, <code>bkstgamma_reco_v5_mva.json</code>, "
                "<code>b2gammagamma_reco_v5_mva.json</code> (calorimeter designs + perfect-PID flag + MVA features).</li></ul>")
    meth = block("Method",
                 f"<p>XGBoost {x['version']}: {x['n_estimators']} trees, depth {x['max_depth']}, learning rate {x['learning_rate']}, "
                 f"subsample {x['subsample']}, column sample {x['colsample_bytree']}, binary logistic; the Zbb class is reweighted to the signal count. "
                 "Exported to ROOT TMVA RBDT (agrees with XGBoost to 6&times;10<sup>&minus;8</sup>). Missing values are &minus;999, as in Stage 1.</p>"
                 "<p><b>Excluded on purpose</b>: the candidate mass, the dimuon and K&pi; masses, and any set that rebuilds the mass "
                 "(B energy together with |p|; for &gamma;&gamma; both photon energies with |p| or the opening angle); the perfect-PID flag "
                 "is a scenario, not an input. The mass-sculpting check compares the Zbb mass shape before and after the cut.</p>")
    var = "".join(f"<h3>{t}</h3>{_feature_table(S[m], defs)}" for m, t, *_ in MODES)
    var = block("Input variables (ranked by gain)", "<p>Definitions from <code>config/mva_features_v1.json</code>; "
                "selection in <code>config/mode_bdt_features.json</code>.</p>" + var)
    perf = ""
    for m, t, st, _, cut in MODES:
        s = S[m]
        perf += (f"<h3>{t} &mdash; {st}</h3><p>AUC train / validation / test: {s['auc']['train']:.5f} / {s['auc']['validation']:.5f} / "
                 f"{s['auc']['test']:.5f}. Soft cut: {cut}.</p>" + _perf_table(s)
                 + img(f"plots/mva/mode_bdt_{m}.png", f"{t}: test-sample score distributions and the Zbb mass shape before/after the cut"))
    perf = block("Performance (test sample)", perf + "<p>Efficiencies are per candidate, on the test split.</p>")
    lb = block("&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;", "<p>Uses the frozen v5 BDT (27 inputs, XGBoost 900 trees, depth 3; "
               'see <a href="lb2lgamma.html">&Lambda;<sub>b</sub> page</a>) unchanged, with the v5 storage cut score &gt; 0.4 in the Stage 1 job: '
               "on the first Zbb file 3 of 368 candidates pass. The v5 model was trained on parts of these central files, so the rescored "
               "events carry split &minus;1; their v5 train/test membership is recovered from the v5 Stage 2 outputs before any yield.</p>")
    gd = json.loads((Path(repo) / "docs/data/gg_pi0_followups_20261206.json").read_text())
    cls = ["lost", "resolved", "merged", "direct", "Dalitz"]
    rows = "".join(f"<tr><td>{dn}</td><td>{v['candidates']:,}</td>" + "".join(
        f"<td>{100 * v['classes'].get(c, 0) / max(1, v['candidates']):.1f}</td>" for c in cls)
        + f"<td>{100 * gd['unrelated_overlap'][dn]['of_which_unrelated'] / max(1, v['candidates']):.2f}</td></tr>"
        for dn, v in gd["nominal_2gev"].items())
    ts = list(gd["threshold_scan"]["idea_delphes"])
    trows = "".join(f"<tr><td>{dn}</td>" + "".join(
        f"<td>{100 * sc[t]['resolved'] / max(1, sum(sc[t].values())):.0f} / {100 * sc[t]['lost'] / max(1, sum(sc[t].values())):.0f}</td>" for t in ts)
        + "</tr>" for dn, sc in gd["threshold_scan"].items())
    bc = gd["bdt_cut_scan"]["idea_delphes"]
    brows = "".join(f"<tr><td>{'none' if float(c) < 0 else '&gt; ' + c}</td><td>{v['candidates']:,}</td>" + "".join(
        f"<td>{100 * v['classes'][k] / max(1, v['candidates']):.1f}</td>" for k in ("resolved", "lost", "merged")) + "</tr>"
        for c, v in bc.items())
    hi = gd["inputs"]["high"]
    ggd = block("&gamma;&gamma;: Z&rarr;b&#772;b fakes by &pi;<sup>0</sup> topology per design",
                "<p><b>Corrected 2026-12-06.</b> The first version of this table (with &ldquo;30% not a photon in MC&rdquo;) read the truth "
                "from the wrong input events: <code>event_entry</code> is not the input entry in multithreaded Stage 1 jobs "
                "(<code>docs/EVENT_ENTRY_MT_REVIEW_2026-12-06.md</code>). The truth is now read through <code>studies/mva/entry_map.py</code> "
                f"({hi['entry_map'].get('unique', 0):,} of {hi['entry_map'].get('unique', 0):,} events matched uniquely and validated).</p>"
                f"<p>Candidates with &gamma;&gamma; BDT &gt; {hi['cut']} and emulated m(&gamma;&gamma;) in 4.9&ndash;5.7 GeV, "
                f"{hi['effective_zbb_events']:.2g} effective Z&rarr;b&#772;b events (slice test split + all soft-cut files). "
                "Per photon: <i>lost</i> = the &pi;<sup>0</sup>/&eta; partner is below the veto threshold t (2 GeV, the common photon threshold); "
                "<i>resolved</i> = the partner is separate and above t (upper bound on what a &pi;<sup>0</sup>/&eta; veto removes); "
                "<i>merged</i> = same cell or within the merge distance of the design; <i>direct</i> = the photon's parent is not a "
                "&pi;<sup>0</sup>/&eta; (shower photons, radiative hadron decays such as &omega;&rarr;&pi;<sup>0</sup>&gamma;, B decays); "
                "<i>Dalitz</i> = no partner photon. Candidate priority: resolved &gt; merged &gt; lost &gt; Dalitz &gt; direct. Fractions in %.</p>"
                "<table><tr><th>design</th><th>candidates</th><th>lost partner</th><th>resolved</th><th>merged</th><th>direct</th>"
                "<th>Dalitz</th><th>unrelated overlap (photon 1)</th></tr>" + rows + "</table>"
                "<p>No candidate photon lacks an MC photon. Merged &pi;<sup>0</sup> are 0.4&ndash;2.2% (largest for the 0.02 Delphes towers); "
                "the classes are almost design-independent.</p>"
                "<h3>Veto-partner threshold scan (BDT &gt; 0.4)</h3><p>Candidate photons keep 2 GeV; the &pi;<sup>0</sup>/&eta; partner counts "
                "as resolved above t. Entries: resolved / lost, in %.</p><table><tr><th>design</th>"
                + "".join(f"<th>t = {t} GeV</th>" for t in ts) + "</tr>" + trows + "</table>"
                "<p>Lowering the partner threshold from 2 to 0.5 GeV moves the vetoable share from ~23% to ~63%, and to ~81% at 0.2 GeV, "
                "for all designs. The cost on signal (random veto from soft photons) is not yet measured.</p>"
                "<h3>Before and after the BDT (idea_delphes, t = 2 GeV, first 20 slice files, test split)</h3>"
                "<table><tr><th>BDT cut</th><th>candidates</th><th>resolved</th><th>lost</th><th>merged</th></tr>" + brows + "</table>"
                "<p>Already before the BDT merged &pi;<sup>0</sup> are 0.1%: at 2&ndash;10 GeV photon energies the two photons are rarely "
                "closer than one cell. The BDT removes the resolved topology preferentially (photon isolation sees the partner): "
                "38% &rarr; 11% at 0.4 (small statistics after the cut).</p>"
                + img("plots/mva/gg_pi0_followups.png", "Left: resolved and lost fractions vs veto-partner threshold. Right: classes vs BDT cut")
                + "<p>Source: <code>docs/data/gg_pi0_followups_20261206.json</code> (<code>studies/mva/gg_pi0_records.py</code> &rarr; "
                "<code>gg_pi0_followups.py</code>). The score uses Delphes IDEA photons; only the mass and the merge rule are per design.</p>")
    lim = block("Assumptions and limitations", "<ul><li>&mu;&mu;&gamma;: only ~20 Zbb candidates per file survive Stage 1; the preliminary model "
                "is overfit (train AUC 1.0) and tight-cut Zbb efficiencies rest on a few dozen candidates. All Zbb files are kept unfiltered for the final training.</li>"
                "<li>After tight cuts the surviving Zbb candidates move to low mass (partially reconstructed b-hadron decays); statistics are small.</li>"
                "<li>Signal is private production (key4hep 2023-04-08, our IDEA card), Zbb the central winter2023 production: the card "
                "equivalence is to be confirmed (the same pairing is used by the &Lambda;<sub>b</sub> v5 BDT).</li>"
                "<li>Only Zbb in the training; Zcc, Zss and Zud 10% samples are in production for the background mixture.</li></ul>")
    rep = block("Reproduce", "<pre>config/studies/sig_v5_mva_{mumu,kst,gg}.yaml      signal Stage 1 (Condor)\n"
                "config/studies/zbb_v5_mva_{mumu,kst,gg,lb}.yaml  Zbb training slice (files 0-439) [mumu: all files]\n"
                "myenv/run python studies/mva/train_mode_bdt.py --mode &lt;mode&gt; --out /tmp/...   (--max-bkg-chunk 439)\n"
                "myenv/bin/python studies/mva/plot_mode_bdt.py --model-dir ... --mode &lt;mode&gt; --out studies/mva/figures/mode_bdt_&lt;mode&gt;.png\n"
                "config/studies/zbb_v5_bdt_{kst,gg,lb}.yaml       Zbb files 440-4397 with the soft cut (models in .../zbb_v5_bdt_&lt;mode&gt;/model)\n"
                "config/studies/zqq_v5_{lb,mumu,kst,gg}.yaml      Zcc, Zss, Zud, 500 files each\n"
                "frozen: docs/data/mode_bdt_{mumu,kst,gg}_20261205.json</pre>")
    st = block("Status", "<p>&gamma;&gamma; final; &mu;&mu;&gamma; trained on the full slice (retrain on all files when they are processed); K<sup>*0</sup>&gamma; final on the full slice (soft cut in the campaign from the preliminary model, final model applied offline); then a mixed-flavour "
               "training, working points by expected S/&radic;(S+B), and the K<sup>*0</sup>&gamma; displacement-preselection scan.</p>")
    return page("mva.html", "Per-mode BDTs and the soft-cut background campaigns", q + inp + meth + var + perf + ggd + lb + lim + rep + st)
