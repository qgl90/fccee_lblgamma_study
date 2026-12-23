"""Site page: per-mode BDTs (signal vs inclusive Zbb) and the soft-cut Zbb / light-flavour campaigns.

Numbers come only from the frozen training summaries docs/data/mode_bdt_<mode>_20261205.json
(copies of training_summary.json written by studies/mva/train_mode_bdt.py) and config/mva_features_v1.json.
"""
import json

import numpy as np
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
    reach = json.loads((Path(repo) / "docs/data/gg_sm_reach_20261210.json").read_text())
    bg1 = json.loads((Path(repo) / "docs/data/gg_background_decomposition_20261212.json").read_text())
    flav = json.loads((Path(repo) / "docs/data/gg_flavour_bdt_20261212.json").read_text())
    x = S["gg"]["xgboost"]
    q = block("Question and approach",
              "<p>Can a simple per-mode classifier reject the inclusive Z&rarr;b&#772;b background of the B&rarr;&mu;&mu;&gamma;, "
              "K<sup>*0</sup>&gamma; and &gamma;&gamma; candidates, as the v5 BDT does for &Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;, "
              "and can a loose cut on it make the full central Zbb sample (4,398 files, 4.4&times;10<sup>8</sup> events) cheap to store?</p>"
              "<ol><li><b>Training slice</b>: Zbb files 0&ndash;439 (10%) with the full Stage 1 output, all modes.</li>"
              "<li><b>Training</b>: truth-matched signal candidates from the 100k signal samples vs all Zbb slice candidates without a truth match.</li>"
              "<li><b>Soft cut</b>: files 440&ndash;4397 (and the light-flavour samples) run with the BDT applied in the Stage 1 job "
              "(<code>stage1.bdt_filter</code>); kept events retain all their candidates and the score.</li></ol>"
              '<p class="warn"><b>Scope.</b> The &mu;&mu;&gamma; model is background-limited. <b>All three per-mode models use only '
              "Z&rarr;bb in the training background.</b> Zcc, Zss and Zud are not training inputs: their 10% samples are independent "
              "application samples used in the measured-background &gamma;&gamma; reach. A separate all-flavour &gamma;&gamma; model now exists as a named scenario and is documented below. The working points are mode-specific: the "
              "frozen &gamma;&gamma; reach selects BDT &gt; 0.9999 or 0.99995 per design.</p>")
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
                 "is a scenario, not an input. The mass-sculpting check compares the Zbb mass shape before and after the cut.</p>"
                 "<p><b>&gamma;&gamma; inputs and &pi;<sup>0</sup> separation.</b> The 25 trained inputs contain ten Weaver scores: "
                 "<code>associated</code> is the nearest jet to the candidate; <code>other</code> is the maximum score among all other jets, "
                 "normally the opposite jet with two exclusive jets. The five <code>other</code> scores are therefore genuine "
                 "opposite-hemisphere flavour-tagging inputs. The opposite hemisphere also enters through <code>delta_e</code>, "
                 "<code>delta_p</code> and <code>n_opp_hemi</code>. <b>There is no explicit b-jet requirement or rectangular b-tag veto.</b> "
                 "These scores are classifier inputs. The frozen &gamma;&gamma; classifier was trained against Z&rarr;bb candidates only; "
                 "the all-flavour model below trains on Z&rarr;cc/ss/ud as well, and the application cut is optimized on the physical cocktail. There is no &pi;<sup>0</sup>/&eta; mass, opening angle, merged-cluster "
                 "label or veto observable among the inputs, and no dedicated &pi;<sup>0</sup>&rarr;&gamma;&gamma;/&gamma; classifier. "
                 "Resolved fakes can be rejected indirectly through photon isolation. Explicit merged/resolved &pi;<sup>0</sup> separation "
                 "is instead emulated per calorimeter design and applied through the offline &pi;<sup>0</sup>/&eta; veto below; the BDT "
                 "inputs are not recomputed per design.</p>")
    zz = reach["designs"]["nominal"]["cuts"]["0.9999"]["info"]["zbb"]
    raw = zz["raw_by_flavour"]; exp = zz["expected_by_flavour"]
    stored = {f: bg1["by_sample"][f]["cache_rows"] for f in ("zbb", "zcc", "zss", "zud")}
    w = {"zbb": reach["inputs"]["zbb_weight_per_candidate"],
         **reach["inputs"]["zqq_weight_per_candidate"]}
    role = {"zbb": "training background", "zcc": "application only", "zss": "application only", "zud": "application only"}
    rows = "".join(
        f"<tr><td>Z&rarr;{ {'zbb':'b&#772;b','zcc':'c&#772;c','zss':'s&#772;s','zud':'u&#772;u+d&#772;d'}[f] }</td>"
        f"<td>{role[f]}</td><td>{w[f]:,.0f}</td><td>{stored[f]:,}</td><td>{raw.get(f, 0):,}</td>"
        f"<td>{100 * raw.get(f, 0) / stored[f]:.3f}</td><td>{exp.get(f, 0) / 1e6:.2f}M</td></tr>"
        for f in ("zbb", "zcc", "zss", "zud"))
    train_app = block(
        "Historical Zbb-only model versus the frozen all-flavour reference",
        f"<p><b>Historical Zbb-only model (2026-12-05).</b> The &gamma;&gamma; classifier was trained on "
        f"{S['gg']['counts']['train']['signal']:,} truth-matched signal candidates and {S['gg']['counts']['train']['zbb']:,} "
        f"Z&rarr;b&#772;b candidates from the 440-file central Zbb slice. It did <b>not</b> train on Z&rarr;cc, Z&rarr;ss or "
        f"Z&rarr;ud. The 10% light-flavour campaigns are scored afterwards with the same frozen model and enter the measured "
        f"background; they are application samples, not training inputs. A mixed-flavour retraining is a new named scenario and "
        f"was not part of the frozen model. The separate all-flavour retraining is documented in the next block.</p>"
        f"<p>At BDT &gt; 0.9999 the measured light-flavour survival is not zero, and Z&rarr;ud dominates the expected "
        f"background because its per-candidate normalisation is 14.8&times; the Zbb one, not because the classifier was trained "
        f"on Z&rarr;ud. In the stored samples below, Z&rarr;ud actually survives less often than Zbb (0.152% vs 0.254%); "
        f"Z&rarr;cc and Z&rarr;ss are smaller still. The physical yield is the raw count times the flavour weight. The Zbb weight "
        f"is 2,218 per candidate (4&times; for the slice); Zcc/Zss/Zud are 14,447/18,771/32,755.</p>"
        "<table><tr><th>component</th><th>role</th><th>weight/candidate</th><th>stored candidates</th>"
        "<th>raw pass &gt;0.9999</th><th>fraction [%]</th><th>expected yield</th></tr>" + rows + "</table>"
        "<p class='upd'>Raw pass is in the 4.6&ndash;6.0 GeV fit range; stored candidates are the candidate rows retained by the "
        "collection (score &gt;0.05 for the soft/Zqq samples). The fractions are conditional on that stored sample and are not "
        "absolute Z branching ratios. Zbb is the only training background; the light-flavour fractions test generalisation. "
        "The explicit <code>gg_ft_B_other &gt; 0.5</code> scenario, which does suppress Zud below Zbb, is a separate measured "
        "selection on <a href='gg_systematics.html#tag-scenario'>the systematics page</a>.</p>"
        + img("plots/mva/gg_bdt_training_application_20261212.png",
              "Left: test-sample score distributions for the training classes (signal, dashed Zbb) and the independent Zcc/Zss/Zud "
              "application samples. Right: fraction above each cut for the stored candidates. The light flavours never enter training.",
              1050),
        anchor="training-application")
    flav_rows = ""
    for fl in ("zbb", "zcc", "zss", "zud"):
        a = flav["auc_signal_vs_flavour"][fl]
        e99 = flav["matched_signal_efficiency"]["0.99"]["background"][fl]
        o99 = flav["matched_signal_efficiency"]["0.99"]["old_background"][fl]
        e95 = flav["matched_signal_efficiency"]["0.95"]["background"][fl]
        flav_rows += (f"<tr><td>{fl}</td><td>{a:.5f}</td><td>{100*e99['eff']:.3f}</td>"
                      f"<td>{100*e95['eff']:.3f}</td><td>{100*o99['eff']:.2f}</td></tr>")
    tag_rows = "".join(
        f"<tr><td>&gt; {t}</td><td>{100*v['signal']:.1f}</td><td>{100*v['zbb']:.1f}</td>"
        f"<td>{100*v['zcc']:.2f}</td><td>{100*v['zss']:.2f}</td><td>{100*v['zud']:.2f}</td></tr>"
        for t, v in flav["tag_only_gg_ft_B_other"].items())
    c = flav["training"]["counts"]
    mixed = block(
        "All-flavour retraining: Zcc, Zss and Zud in the background",
        f"<p><b>Current frozen reference (2026-12-12).</b> The 2026-12-05 Zbb-only model is historical; this model is the full-information "
        f"retraining on the same Stage-1 candidates with all four Z&rarr;q&#772;q final states in the background. It contains "
        f"<b>{sum(c['train'].values()):,}</b> training candidates: "
        f"{c['train']['bd2gammagamma']:,} + {c['train']['bs2gammagamma']:,} truth-matched signal, "
        f"{c['train']['zbb']:,} Zbb, {c['train']['zcc']:,} Zcc, {c['train']['zss']:,} Zss and {c['train']['zud']:,} Zud. "
        f"The event-hash test split contains {c['test']['zbb']:,} Zbb, {c['test']['zcc']:,} Zcc, "
        f"{c['test']['zss']:,} Zss and {c['test']['zud']:,} Zud candidates. The ROC is held out; the reach uses the full "
        f"Zcc/Zss/Zud samples, which include training events.</p>"
        f"<p>Training gives each Z flavour <b>equal total weight</b>, so Zud does not dominate the loss; the signal total weight "
        "equals the background total. Per design, the application cut minimizes the projected BF-ratio error on "
        "the physical Z cocktail among cuts giving Z(B<sup>0</sup>) &ge; 5. The model has 25 inputs: "
        "five flavour scores for the associated jet and five for the other jet (normally in the opposite hemisphere). "
        "Training composition and weights: <code>docs/data/gg_flavour_bdt_20261212.json</code>.</p>"
        "<table><tr><th>flavour</th><th>test AUC vs signal</th><th>background kept at 99% signal [%]</th>"
        "<th>background kept at 95% signal [%]</th><th>frozen model at 99% signal [%]</th></tr>"
        + flav_rows + "</table>"
        "<p>The new model reduces the light-flavour background at matched signal efficiency by two orders of magnitude relative "
        "to the frozen Zbb-only model. Zbb remains the largest irreducible class because a true b&#772;b event can contain the "
        "same opposite-hemisphere b tag and closure topology as signal. Zero surviving MC candidates at a tight cut "
        "do not imply zero physical light-flavour background.</p>"
        "<h3>Flavour tag alone (no BDT cut)</h3>"
        "<table><tr><th><code>gg_ft_B_other</code></th><th>signal [%]</th><th>Zbb [%]</th><th>Zcc [%]</th><th>Zss [%]</th><th>Zud [%]</th></tr>"
        + tag_rows + "</table>"
        "<p class='upd'>The tag alone keeps 93% of signal at 0.5 but only 0.27% of Zud; the BDT adds the closure and isolation "
        "information. The tag is not independent of the other classifier inputs and no data/MC scale factor is applied. The "
        "figures above are not relabelled: they are the old Zbb-only model; the all-flavour model is the frozen reference used for the "
        "updated BF-ratio projection.</p>"
        + img("plots/mva/gg_flavour_bdt_20261212.png",
              "All-flavour model: test ROC for the four Z flavours, efficiency at matched signal, and training gain. "
              "Zbb remains the dominant irreducible background; the light flavours are suppressed by the tag and closure inputs.", 1100)
        + "<h3>Inputs and definitions (new model, ranked by gain)</h3>"
        + _feature_table(flav, defs)
        + "<p class='upd'>Definitions: <code>config/mva_features_v1.json</code>; selection: "
          "<code>config/mode_bdt_features.json</code>. The two leading gains are the energy/momentum closure (<code>delta_p</code>) "
          "and the leading-photon energy; <code>gg_ft_B_other</code> and <code>gg_ft_Q_associated</code> follow. No candidate mass "
          "or mass-reconstructing pair is an input.</p>"
          "<p><b>Group ablation, thrust and energy asymmetry:</b> the bounded test on the nominal-IDEA Stage-1 "
          "candidates is in <a href='b2gg_study.html#discriminants'>Step 4b of the B<sup>0</sup>/B<sub>s</sub> "
          "study</a>. Removing flavour tagging costs the most among the available groups; the energy asymmetry "
          "is redundant with the two photon energies and is not a 25-input BDT variable.</p>",
        anchor="all-flavour")
    var = "".join(f"<h3>{t}</h3>{_feature_table(S[m], defs)}" for m, t, *_ in MODES)
    var = "".join(f"<h3>{t}</h3>{_feature_table(S[m], defs)}" for m, t, *_ in MODES)
    var = block("Input variables (ranked by gain)", "<p>Definitions from <code>config/mva_features_v1.json</code>; "
                "selection in <code>config/mode_bdt_features.json</code>. Gain is the frozen training-summary share of total gain. "
                "For &gamma;&gamma;, the ten flavour-tagging inputs together carry "
                f"{100 * sum(v for k, v in S['gg']['gain'].items() if '_ft_' in k) / sum(S['gg']['gain'].values()):.1f}% of the gain; "
                f"<code>gg_ft_Q_associated</code> alone carries "
                f"{100 * S['gg']['gain']['gg_ft_Q_associated'] / sum(S['gg']['gain'].values()):.1f}%.</p>" + var)
    perf = ""
    for m, t, st, _, cut in MODES:
        s = S[m]
        extra = (" Training background is Zbb only; the light-flavour curves are application samples." if m == "gg" else "")
        perf += (f"<h3>{t} &mdash; {st}</h3><p>AUC train / validation / test: {s['auc']['train']:.5f} / {s['auc']['validation']:.5f} / "
                 f"{s['auc']['test']:.5f}. Soft cut: {cut}.</p>" + _perf_table(s)
                 + img(f"plots/mva/mode_bdt_{m}.png", f"{t}: test-sample score distributions and the Zbb mass shape before/after the cut.{extra}"))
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
    vc = json.loads((Path(repo) / "docs/data/gg_pi0_veto_cost_20261206.json").read_text())
    vrows = "".join(f"<tr><td>{t}</td>" + "".join(
        f"<td>{100 * r[k]:.1f}</td>" for lab in ("pi0", "pi0+eta") for r in [row[lab]]
        for k in ("signal_vetoed_bd2gammagamma", "signal_vetoed_bs2gammagamma", "zbb_vetoed"))
        + f"<td>{100 * row['pi0']['zbb_true_partner_reco_above_t']:.0f}</td></tr>" for t, row in vc["scan"].items())
    crows = "".join(f"<tr><td>{c['pi0_t']}</td><td>{c['eta_t'] if c['eta_t'] else 'none'}</td>"
                    f"<td>{100 * c['signal_kept']['bd2gammagamma']:.1f}</td><td>{100 * c['signal_kept']['bs2gammagamma']:.1f}</td>"
                    f"<td>{100 * c['zbb_kept']:.1f}</td><td>{c['fom_mean_signal']:.2f}</td></tr>" for c in vc["combined"])
    vw = vc["windows_gev"]
    vd = json.loads((Path(repo) / "docs/data/gg_pi0_veto_designs_20261206.json").read_text())["configs"]
    _sl = lambda r, t: 100 * (r["pi0_veto"][t]["signal_lost_bd2gammagamma"] + r["pi0_veto"][t]["signal_lost_bs2gammagamma"]) / 2  # noqa: E731
    drows = ""
    for lab, r in vd.items():
        if r["noise_mev"] != 2:
            continue
        cz = r["classes"]["0.2"]; nz = sum(cz.values()); b = r["best"]
        drows += (f"<tr><td>{r['design']}</td><td>{r['windows_gev']['pi0'][0]:.3f}&ndash;{r['windows_gev']['pi0'][1]:.3f}</td>"
                  f"<td>{100 * cz['merged'] / nz:.1f}</td><td>{100 * cz['resolved'] / nz:.0f}</td>"
                  + "".join(f"<td>{_sl(r, t):.1f} / {100 * r['pi0_veto'][t]['zbb_removed']:.0f}</td>" for t in ("0.1", "0.2", "0.5"))
                  + f"<td>&pi;<sup>0</sup> {b['pi0_t']}, &eta; {b['eta_t']}: {100 * np.mean(list(b['signal_kept'].values())):.0f} / "
                  f"{100 * b['zbb_kept']:.1f} ({b['fom']:.2f})</td></tr>")
    nrows = "".join(f"<tr><td>{d}</td>" + "".join(f"<td>{_sl(vd[f'{d}|noise{n}MeV'], '0.2'):.1f}</td>" for n in (2, 20, 50)) + "</tr>"
                    for d in dict.fromkeys(r["design"] for r in vd.values()))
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
                "for all designs. The signal cost of a real veto is measured below.</p>"
                "<h3>Before and after the BDT (idea_delphes, t = 2 GeV, first 20 slice files, test split)</h3>"
                "<table><tr><th>BDT cut</th><th>candidates</th><th>resolved</th><th>lost</th><th>merged</th></tr>" + brows + "</table>"
                "<p>Already before the BDT merged &pi;<sup>0</sup> are 0.1%: at 2&ndash;10 GeV photon energies the two photons are rarely "
                "closer than one cell. The BDT removes the resolved topology preferentially (photon isolation sees the partner): "
                "38% &rarr; 11% at 0.4 (small statistics after the cut).</p>"
                + img("plots/mva/gg_pi0_followups.png", "Left: resolved and lost fractions vs veto-partner threshold. Right: classes vs BDT cut")
                + "<h3>&pi;<sup>0</sup>/&eta; veto: signal cost vs partner threshold (Delphes IDEA)</h3>"
                f"<p>Veto: the candidate is removed if either photon forms m(&gamma;, partner) in the &pi;<sup>0</sup> window "
                f"{vw['pi0'][0]:.3f}&ndash;{vw['pi0'][1]:.3f} GeV or the &eta; window {vw['eta'][0]:.3f}&ndash;{vw['eta'][1]:.3f} GeV "
                "(5&ndash;95% of the true pairs in Z&rarr;b&#772;b) with a partner above t. Partners are all type-22 reconstructed neutrals "
                "(the Delphes Photon collection stops at 2 GeV; the neutrals below are MC photons). Same selection as above (BDT &gt; 0.4, "
                f"idea_delphes mass 4.9&ndash;5.7 GeV, test split): {vc['inputs']['n_signal']['bd2gammagamma']:,} truth-matched "
                f"B<sup>0</sup>&rarr;&gamma;&gamma; and {vc['inputs']['n_signal']['bs2gammagamma']:,} B<sub>s</sub>&rarr;&gamma;&gamma; "
                f"candidates, {vc['inputs']['n_zbb']:,} Z&rarr;b&#772;b candidates. Vetoed fractions in %.</p>"
                "<table><tr><th rowspan=2>t [GeV]</th><th colspan=3>&pi;<sup>0</sup> veto</th><th colspan=3>&pi;<sup>0</sup> + &eta; veto</th>"
                "<th rowspan=2>Z&rarr;b&#772;b bound (true partner reco above t)</th></tr><tr>"
                + "<th>B<sup>0</sup> lost</th><th>B<sub>s</sub> lost</th><th>Z&rarr;b&#772;b removed</th>" * 2 + "</tr>" + vrows + "</table>"
                "<p>The &pi;<sup>0</sup> veto is cheap: 3% signal loss at 0.5 GeV (removing 47% of the fakes), 9% at 0.2 GeV (67%), "
                "12% at 0.1 GeV (77%). The &eta; window costs much more signal at a low threshold (random pairs near 0.55 GeV), "
                "so it should keep its own, higher threshold:</p>"
                "<table><tr><th>&pi;<sup>0</sup> t</th><th>&eta; t</th><th>B<sup>0</sup> kept</th><th>B<sub>s</sub> kept</th>"
                "<th>Z&rarr;b&#772;b kept</th><th>&epsilon;<sub>s</sub>/&radic;&epsilon;<sub>b</sub></th></tr>" + crows + "</table>"
                "<p>&epsilon;<sub>s</sub>/&radic;&epsilon;<sub>b</sub> (mean of B<sup>0</sup> and B<sub>s</sub>) keeps rising down to 0.1 GeV; "
                "a &pi;<sup>0</sup> veto at 0.1&ndash;0.2 GeV with an &eta; veto at 0.5&ndash;1 GeV gives 1.8&ndash;2.2. The BDT cut was not "
                "re-optimised together with the veto. Not per design: partner energies and pair masses are Delphes IDEA, and the "
                "Delphes neutral photons go down to 0.05 GeV with full efficiency and no noise, so below ~0.5 GeV the result is optimistic: "
                "in a real calorimeter the noise threshold, soft-photon efficiency and resolution set the lowest usable t.</p>"
                + img("plots/mva/gg_pi0_veto_cost.png", "Left: signal lost and Zbb fakes removed vs partner threshold (common threshold). Right: veto windows on the true pairs")
                + "<p>Source: <code>docs/data/gg_pi0_veto_cost_20261206.json</code> (<code>studies/mva/gg_pi0_veto.py</code>).</p>"
                + "<h3>&pi;<sup>0</sup>/&eta; veto per calorimeter design: soft-photon cutoff, resolution terms, granularity</h3>"
                "<p>The whole photon content of the event is emulated per design with the candidate-photon model "
                "(<code>config/calo_designs_v1.json</code>, as in <code>calo_emulation.h</code>):</p><ul>"
                "<li>all final-state MC photons with |&eta;| &le; 3, clustered with the design granularity (same tower, or within the "
                "merge distance at the ECAL face): this sets <i>merged</i> (partner in the candidate's own cluster) against "
                "<i>resolved</i>;</li><li>each cluster smeared with the design's stochastic, constant and noise terms and its angular "
                "resolution;</li><li>the soft-photon cutoff t on the smeared cluster energy is the scan handle;</li>"
                "<li>windows per design from its own true pairs (5&ndash;95%);</li><li>every design also with 20 and 50 MeV noise "
                "(the config has 2 MeV for all).</li></ul><p>Closure: idea_delphes reproduces the Delphes-partner signal loss "
                "(13.8 / 8.9 / 2.6% against 13.2 / 9.2 / 3.2% at 0.1 / 0.2 / 0.5 GeV). Same selection per design (its own mass window). "
                "Entries: signal lost (mean of B<sup>0</sup> and B<sub>s</sub>) / Z&rarr;b&#772;b removed, in %, for the &pi;<sup>0</sup> "
                "veto; noise 2 MeV.</p>"
                "<table><tr><th>design</th><th>&pi;<sup>0</sup> window [GeV]</th><th>merged at 0.2 [%]</th><th>resolved at 0.2 [%]</th>"
                "<th>t = 0.1</th><th>t = 0.2</th><th>t = 0.5</th><th>best &pi;<sup>0</sup>+&eta; [GeV]: signal kept / Z&rarr;b&#772;b kept "
                "(&epsilon;<sub>s</sub>/&radic;&epsilon;<sub>b</sub>)</th></tr>" + drows + "</table>"
                "<p>The Z&rarr;b&#772;b rejection at a given cutoff is design-independent (the partner is resolved and above t in the "
                "same events); the signal cost is not. It follows the &pi;<sup>0</sup> mass resolution, which for a soft partner at "
                "small opening angle is set by the angular resolution more than by the energy resolution: idea_crystal "
                "(3%/&radic;E, 7.5 mrad) has a wider window and a higher cost than cld (17%/&radic;E, 2 mrad). Merged partners stay "
                "at most 2.2% for all granularities. The best &epsilon;<sub>s</sub>/&radic;&epsilon;<sub>b</sub> is at the lowest "
                "cutoff scanned and is 2.3&ndash;2.5 for all designs, because the windows adapt.</p>"
                "<p>Noise term: signal lost by the &pi;<sup>0</sup> veto at t = 0.2 GeV, in %.</p>"
                "<table><tr><th>design</th><th>2 MeV</th><th>20 MeV</th><th>50 MeV</th></tr>" + nrows + "</table>"
                "<p>Not modelled: fake clusters from noise (only smearing), charged-hadron and electron showers and their overlaps, "
                "conversions, cluster splitting. With a 50 MeV noise term, a cutoff below ~0.15 GeV (3&sigma;) is therefore not "
                "credible. The design angular terms are indicative (the crystal 7.5 mrad drives its result).</p>"
                + img("plots/mva/gg_pi0_veto_designs.png", "Left: pi0 veto per design vs cutoff. Middle: partner resolved/merged. Right: signal cost at 0.2 GeV vs noise term")
                + "<p>Source: <code>docs/data/gg_pi0_veto_designs_20261206.json</code> (<code>studies/mva/gg_pi0_veto_designs.py</code>).</p>"
                + "<p>Source: <code>docs/data/gg_pi0_followups_20261206.json</code> (<code>studies/mva/gg_pi0_records.py</code> &rarr; "
                "<code>gg_pi0_followups.py</code>). The score uses Delphes IDEA photons; only the mass and the merge rule are per design.</p>")
    va = json.loads((Path(repo) / "docs/data/gg_pi0_veto_designs_angular_20261206.json").read_text())["configs"]
    arows = "".join(f"<tr><td>{r['design']}</td><td>{r['variant']}</td>"
                    f"<td>{1000 * (r['windows_gev']['pi0'][1] - r['windows_gev']['pi0'][0]):.0f}</td>"
                    + "".join(f"<td>{_sl(r, t):.1f} / {100 * r['pi0_veto'][t]['zbb_removed']:.0f}</td>" for t in ("0.1", "0.2", "0.5"))
                    + "</tr>" for r in va.values())
    pc = json.loads((Path(repo) / "docs/data/gg_cluster_builder_proto_20261206.json").read_text())
    pres = pc["samples"]
    mnames = [m[0] for m in pc["masks"]]
    def _eff(smp, lab, m):
        n = pres[smp]["results"][lab][m].get("events_with_signal_window", 0)
        return n / pres[smp]["results"][lab][m]["events"]
    prow = ""
    for lab in pc["windows"]:
        prow += f"<tr><td>{lab}</td>" + "".join(
            f"<td>{100 * (_eff('bd2gammagamma', lab, m) + _eff('bs2gammagamma', lab, m)) / 2:.1f} / {pres['zbb']['results'][lab][m].get('cand_window', 0)}</td>"
            for m in mnames) + "</tr>"
    d0 = pres["bd2gammagamma"]["results"]["delphes_photons"]["none"]; s0 = pres["bs2gammagamma"]["results"]["delphes_photons"]["none"]
    z0 = pres["zbb"]["results"]["delphes_photons"]["none"]
    ggx = block("&gamma;&gamma;: exploratory ECAL studies (truth-level emulation; full simulation may be needed)",
                "<p>These two studies are exploratory. The sections above are unchanged and keep their frozen inputs.</p>"
                "<h3>Energy-dependent angular term (PI 2026-12-06)</h3><p>The constant angular terms of "
                "<code>calo_designs_v1.json</code> are replaced by &sigma;<sub>&theta;</sub> = &radic;(a&sup2;/E + b&sup2;/E&sup2; + c&sup2;) mrad. "
                "Card values: upstream IDEA (0.78, 0.68, 0.07) for idea_crystal and ALFA (0.80, 0.52, 0.15) for GRAiNITA (Delphes PR #226 cards). "
                "The other designs are scanned with a = 0.8, 2 and 4 mrad (b = 0.6, 1, 2; c = 0.1, 0.3, 0.5). idea_delphes keeps its tower "
                "model (closure). Noise 2 MeV. Entries: &pi;<sup>0</sup> veto signal lost (mean B<sup>0</sup>, B<sub>s</sub>) / Z&rarr;b&#772;b removed, in %.</p>"
                "<table><tr><th>design</th><th>angular term</th><th>&pi;<sup>0</sup> window width [MeV]</th><th>t = 0.1</th><th>t = 0.2</th><th>t = 0.5</th></tr>"
                + arows + "</table>"
                "<p>With the card angular term the IDEA crystal ECAL goes from the most expensive design (10.6% at 0.2 GeV with a constant 7.5 mrad) "
                "to one of the cheapest (1.5%, a 15 MeV window). With an angular term near 1 mrad/&radic;E the energy resolution takes over: "
                "CLD (17%/&radic;E) stays highest at ~6%. The Z&rarr;b&#772;b rejection stays design-independent.</p>"
                + img("plots/mva/gg_pi0_veto_designs_angular.png", "Signal cost and pi0 window width per design and angular term")
                + "<p>Source: <code>docs/data/gg_pi0_veto_designs_angular_20261206.json</code> (<code>gg_pi0_veto_designs.py --scan angular</code>).</p>"
                "<h3>Cluster-based photon candidates with a &pi;<sup>0</sup>/&eta; mask (prototype, 1,000 events per sample)</h3>"
                "<p>PI concept: every ECAL cluster is a photon candidate unless masked as a member of a resolved &pi;<sup>0</sup>/&eta; pair; "
                "a merged &pi;<sup>0</sup> cluster stays a photon candidate. Deposits are the final-state MC photons plus K0L at 30% of their "
                "energy (card fraction; K0S and &Lambda; are decayed by the generator, and neutrons have no ECAL fraction in the card). "
                "Clusters are built per design (angular term from the card, else a = 2). Mask: exclusive best pairs by |m &minus; m<sub>&pi;0</sub>|, "
                "then &eta;, each cluster used once. Photons: unmasked clusters above 2 GeV. Pairs: 4.0&ndash;6.5 GeV, same thrust hemisphere. "
                "No BDT. Entries: signal efficiency (events with a truth-matched candidate in 4.9&ndash;5.7 GeV, mean B<sup>0</sup>/B<sub>s</sub>, in %) / "
                "Z&rarr;b&#772;b candidates in the window, out of 1,000 events each.</p>"
                "<table><tr><th>configuration</th>" + "".join(f"<th>mask: {m}</th>" for m in mnames) + "</tr>" + prow + "</table>"
                f"<p>Delphes Photon builder on the same events: {100 * (d0['events_with_signal_window'] + s0['events_with_signal_window']) / 2000:.1f}% / "
                f"{z0['cand_window']} Z&rarr;b&#772;b. Without a mask the emulated clusters give 85.2&ndash;86.9% (CLD 81.9&ndash;83.6%: its 17%/&radic;E moves signal out of the window) against 83.7%. "
                "The mask removes about 2.2 clusters above 2 GeV per Z&rarr;b&#772;b event. The signal cost of the &pi;<sup>0</sup> 0.2 + &eta; 1.0 GeV mask "
                "before any BDT is 1.4&ndash;1.9% for idea_crystal and best, 3.7&ndash;7.2% for the others. "
                "With 11 Z&rarr;b&#772;b candidates in 1,000 events, the background reduction is not measured yet (more events need PI approval).</p>"
                "<p>Source: <code>docs/data/gg_cluster_builder_proto_20261206.json</code> (<code>studies/mva/gg_cluster_builder.py</code>).</p>")
    lim = block("Assumptions and limitations", "<ul><li>&mu;&mu;&gamma;: only ~20 Zbb candidates per file survive Stage 1; the preliminary model "
                "is overfit (train AUC 1.0) and tight-cut Zbb efficiencies rest on a few dozen candidates. All Zbb files are kept unfiltered for the final training.</li>"
                "<li>After tight cuts the surviving Zbb candidates move to low mass (partially reconstructed b-hadron decays); statistics are small.</li>"
                "<li>Signal is private production (key4hep 2023-04-08, our IDEA card), Zbb the central winter2023 production: the card "
                "equivalence is to be confirmed (the same pairing is used by the &Lambda;<sub>b</sub> v5 BDT).</li>"
                "<li>The frozen model uses only Zbb in training; Zcc, Zss and Zud are application samples. The separate all-flavour 2026-12-12 model now includes all four flavours as a named scenario; it is not the frozen baseline and still lacks data/MC tag scale factors.</li></ul>")
    rep = block("Reproduce", "<pre>config/studies/sig_v5_mva_{mumu,kst,gg}.yaml      signal Stage 1 (Condor)\n"
                "config/studies/zbb_v5_mva_{mumu,kst,gg,lb}.yaml  Zbb training slice (files 0-439) [mumu: all files]\n"
                "myenv/run python studies/mva/train_mode_bdt.py --mode &lt;mode&gt; --out /tmp/...   (--max-bkg-chunk 439)\n"
                "myenv/bin/python studies/mva/plot_mode_bdt.py --model-dir ... --mode &lt;mode&gt; --out studies/mva/figures/mode_bdt_&lt;mode&gt;.png\n"
                "myenv/bin/python studies/mva/plot_gg_training_application.py --out studies/mva/figures/gg_bdt_training_application_20261212.png\n"
                "config/studies/zbb_v5_bdt_{kst,gg,lb}.yaml       Zbb files 440-4397 with the soft cut (models in .../zbb_v5_bdt_&lt;mode&gt;/model)\n"
                "config/studies/zqq_v5_{lb,mumu,kst,gg}.yaml      Zcc, Zss, Zud, 500 files each\n"
                "frozen: docs/data/mode_bdt_{mumu,kst,gg}_20261205.json</pre>")
    st = block("Status", "<p>&gamma;&gamma; final; &mu;&mu;&gamma; trained on the full slice (retrain on all files when they are processed); K<sup>*0</sup>&gamma; final on the full slice (soft cut in the campaign from the preliminary model, final model applied offline). "
               "The frozen &gamma;&gamma; SM reach selects 0.9999/0.99995 per calorimeter design; the all-flavour 2026-12-12 model and its BF-ratio projection are a separate named scenario. Other mode working points and the K<sup>*0</sup>&gamma; displacement-preselection scan remain open.</p>")
    return page("mva.html", "Per-mode BDTs and the soft-cut background campaigns", q + inp + meth + train_app + mixed + var + perf + ggd + ggx + lb + lim + rep + st)
