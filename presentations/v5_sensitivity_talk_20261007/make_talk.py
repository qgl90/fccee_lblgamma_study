#!/usr/bin/env python3
"""Build the v5 Lb -> Lambda gamma sensitivity talk (talk.tex) from the frozen JSON outputs.

Numbers are substituted into talk_template.tex (@@KEY@@ markers); figures are
looked up in figures/ and in ../v5_analysis_strategy_20261007/figures/, and a
missing figure is drawn as a labelled placeholder so the talk always builds.
Run: python3 make_talk.py && bash build.sh
"""
import csv
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
DECK = HERE.parent / "v5_analysis_strategy_20261007"
SH = REPO / "rootfit_mh/studies/fccee_v5_shapes"
TOYS = Path("/tmp/rquaglia/fccee_lblgamma_study/toys_v5_20261007")
VETO = REPO / "outputs/plots/stage2_v5_veto_diagnostics_20261007"


def load(p):
    return json.loads(Path(p).read_text())


def sci(x, d=2):
    if x == 0:
        return "0"
    m, e = f"{x:.{d - 1}e}".split("e")
    return f"${m}\\times10^{{{int(e)}}}$"


def pct(x, d=1):
    return f"{100 * x:.{d}f}\\%"


def main():
    K = {}
    geo = load(REPO / "outputs/plots/reconstruction/v5_geometric_acceptance/physics_chunk0_10000.json")
    gc = geo["cumulative_fraction"]
    K["GEO_TRACKS"], K["GEO_PHOTON"], K["GEO_VOLUME"] = (pct(gc[k]) for k in (
        "p and pi in tracking acceptance", "+ photon in acceptance", "+ Lambda decays inside the drift chamber"))
    K["GEO_M_VOLUME"] = pct(geo["marginal_fraction"]["volume"])
    K["GEO_N"] = f"{geo['decays']:,}".replace(",", "{,}")
    K["LDEC_MED"] = f"{geo['lambda_decay_rxy_quantiles_mm'][1] / 1000:.2f}"

    au = load(DECK / "v5_signal_loss_audit_10000.json")
    st = {s["name"]: s for s in au["stages"]}
    for key, name in (("CF_TRACKS", "both_tracks"), ("CF_PHOTON", "selected_photon"), ("CF_SV", "vertex_fit_valid"),
                      ("CF_CHI2", "vertex_chi2"), ("CF_LAMBDA", "candidate_lambda_window"), ("CF_FINAL", "lb_energy")):
        K[key] = pct(st[name]["cumulative_efficiency"])
    K["CF_CHI2_COND"] = pct(st["vertex_chi2"]["conditional_efficiency"])

    eff = load(DECK / "figures/stage1_stage2_efficiency_summary.json")["samples"]
    rows = []
    for name, lab in (("signal_physics", r"HELAMP $\Lambda\gamma$"), ("signal_phsp", r"PHSP $\Lambda\gamma$"),
                      ("lambda_eta", r"$\Lambda\eta$"), ("lambda_pi0", r"$\Lambda\pi^0$"),
                      ("zbb", r"$Z\to b\bar b$"), ("zcc", r"$Z\to c\bar c$"), ("zss", r"$Z\to s\bar s$")):
        e = eff[name]; c = e["counts"]
        rows.append(f"{lab} & {c['eventsProcessed']:,} & {pct(e['stage1_event_efficiency'], 2)} & "
                    f"{pct(e['stage2_event_retention'], 2)} & {pct(e['cumulative_event_efficiency'], 3)}\\\\".replace(",", "{,}"))
    K["EFF_ROWS"] = "\n".join(rows)

    ts = load(DECK / "figures/training_summary.json")
    K["AUC_TEST"] = f"{ts['weighted_auc']['test']:.5f}"
    for f_ in ("zbb", "zcc", "zss"):
        K[f"AUC_{f_.upper()}"] = f"{ts['weighted_auc_signal_vs_each_background'][f_]:.5f}"
    imp = {r["feature"]: float(r["gain_importance"]) for r in csv.DictReader(open(DECK / "figures/feature_importance.csv"))}
    aucs = {r["feature"]: float(r["auc_best_orientation"]) for r in csv.DictReader(open("/tmp/rquaglia/v5_bdt_all_20261007/feature_comparisons/feature_binned_auc.csv"))}
    iso = [f for f in imp if "iso" in f]; ft = [f for f in imp if f.startswith("ft_")]
    K["GAIN_ISO"] = pct(sum(imp[f] for f in iso), 0); K["GAIN_FT"] = pct(sum(imp[f] for f in ft), 0)
    K["GAIN_E"] = pct(imp["lb_energy"], 0); K["GAIN_Z"] = pct(imp["deltaP"] + imp["deltaE"], 0)
    K["AUC_ISO_G"] = f"{aucs['iso_R02_all_energy_over_gamma_E']:.2f}"; K["AUC_FT_BOTHER"] = f"{aucs['ft_B_other']:.2f}"
    K["AUC_FT_SASSOC"] = f"{aucs['ft_S_associated']:.2f}"; K["AUC_E"] = f"{aucs['lb_energy']:.2f}"
    top = sorted(imp, key=imp.get, reverse=True)[:8]
    K["IMP_ROWS"] = "\n".join(f"\\texttt{{{f.replace('_', chr(92) + '_')}}} & {pct(imp[f])} & {aucs.get(f, float('nan')):.2f}\\\\" for f in top)

    fom = load(DECK / "fom_scan_20261007.json")
    cf = fom["test_cutflow"]
    labels = [r"Stage 2 (score $>0.4$), $E(\Lb)\geq10.5$ GeV", r"+ score $>0.99684$", r"+ $|\Delta m(p\pi)|\leq3$ MeV",
              r"+ narrow Armenteros veto", r"\quad + $\pi^0$ veto (option)", r"\quad + $\eta$ veto (option)", r"\textit{alt.: broad Armenteros}"]
    K["CUTFLOW_ROWS"] = "\n".join(
        f"{lab} & {sci(r['signal']['expected'])} & {sci(r['zbb']['conservative'])} ({r['zbb']['raw']}) & "
        f"{sci(r['zcc']['conservative'])} ({r['zcc']['raw']}) & {sci(r['zss']['conservative'])} ({r['zss']['raw']}) & "
        f"{sci(r['lambda_eta']['expected'])} & {r['lambda_pi0']['expected']:.0f} & {r['fom_conservative']:.0f}\\\\"
        for lab, r in zip(labels, cf))
    base = fom["scenarios"]["lambda3_arm_narrow"]["chosen_on_validation"]
    K["BASE_S"] = sci(base["test"]["signal"]["expected"]); K["BASE_FOM"] = f"{base['test_fom_conservative']:.0f}"
    K["BASE_EFF"] = pct(base["signal_efficiency_per_generated_decay"])
    K["BASE_ETA"] = sci(base["feed_down_all_events"]["lambda_eta"]["expected"])

    acc = load(SH / "out_score0p99684/acceptance_by_stage/acceptance_by_stage.json")
    K["ACC_ROWS"] = "\n".join(f"{s['step'].replace('|Δm(pπ)| ≤ 3 MeV', '$|\\Delta m(p\\pi)|\\leq3$ MeV')} & {pct(s['total_efficiency'])} & {s['max_over_min']:.2f}\\\\" for s in acc["steps"])
    K["GEN_CHI2"] = f"{acc['generated_check']['chi2_flat_ndf']:.2f}"

    gi = load(SH / "out_score0p99684_gaussian_bkgangle0p9/fit_inputs_summary.json")
    ch = gi["lambda3_arm_narrow"]; y = ch["yields_fit_range"]; a = ch["acceptance"]; cl = ch["closure_helamp"]
    K["FIT_S"] = sci(y["signal"]); K["FIT_B"] = sci(y["background_total_conservative"]); K["FIT_FSIG"] = f"{y['fSig']:.3f}"
    K["FIT_NDATA"] = f"{y['nData']:,.0f}".replace(",", "{,}")
    K["FIT_FEED"] = sci(sum(y["feed_down_not_in_model"].values()))
    K["ACC_C"] = ", ".join(f"{a[f'c{i}P'][0]:+.3f}" for i in range(1, 5))
    K["CLOSURE"] = f"{cl['alphaG'][0]:.4f}\\pm{cl['alphaG'][1]:.4f}"; K["CLOSURE_EXP"] = f"{cl['expected_abs']:.3f}"
    K["GAUSS_SIGMA"] = f"{ch['signal_mass_gaussian']['sigma'][0]:.0f}"; K["GAUSS_MEAN"] = f"{ch['signal_mass_gaussian']['mean'][0]:.0f}"
    K["SLOPE"] = f"{1000 * ch['background_shape']['CombSlopenCombBkg_per_MeV'][0]:.2f}"
    K["BKG_MC"] = str(sum(ch["background_shape"]["raw_mc"].values())); K["BKG_MC_ANGLE"] = str(sum(ch["background_shape"]["raw_mc_angle"].values()))
    bc = load(SH / "out_score0p99684_gaussian_bkgangle0p9/background_checks/background_shape_vs_score.json")
    K["SLOPE_ROWS"] = "\n".join(f"$>{r['score_cut']}$ & {r['raw_mc']} & ${r['slope_per_gev']:+.2f}\\pm{r['error']:.2f}$\\\\" for r in bc["mass_slope_vs_score"])
    p4 = load(SH / "out_score0p99684_gaussian_bkgangle0p9/background_checks/poly4_vs_background.json")
    K["P4_FINAL"] = f"{p4['zbb+zcc+zss@0.99684']['chi2']:.1f}/{p4['zbb+zcc+zss@0.99684']['ndf']}"
    K["P4_ZBB"] = f"{p4['zbb@0.99684']['chi2']:.1f}/{p4['zbb@0.99684']['ndf']}"

    names = {"baseline": r"baseline ($\pm12.5$ MeV)", "lambda3": r"$\Lambda^0\pm3$ MeV", "lambda3_arm_narrow": r"\textbf{baseline: $\pm3$ MeV + narrow Arm.}",
             "lambda3_arm_broad": r"$\pm3$ MeV + broad Arm.", "lambda3_arm_narrow_pi0": r"baseline + $\pi^0$ veto",
             "lambda3_arm_narrow_pi0eta": r"baseline + $\pi^0$ + $\eta$ veto"}
    trows = []
    for s, lab in names.items():
        t = TOYS / f"gaussian_{s}/toy_summary.json"
        yy = gi[s]["yields_fit_range"]
        if t.exists():
            tt = load(t); al = tt["alphaG"]
            res = (f"{al['mean_error']:.4f} & {pct(al['mean_error'] / al['generated'], 2)} & "
                   f"${al['pull_mean']:+.2f}\\pm{al['pull_mean_error']:.2f}$ & ${al['pull_width']:.2f}\\pm{al['pull_width_error']:.2f}$ & {tt['toys']}")
        else:
            res = r"\multicolumn{5}{c}{\textit{placeholder: toys pending}}"
        trows.append(f"{lab} & {sci(yy['signal'])} & {sci(yy['background_total_conservative'])} & {yy['fSig']:.3f} & {res}\\\\")
    K["TOY_ROWS"] = "\n".join(trows)
    tn = load(TOYS / "gaussian_lambda3_arm_narrow/toy_summary.json")["alphaG"]
    K["SIGMA_AG"] = f"{tn['mean_error']:.4f}"; K["SIGMA_AG_REL"] = pct(tn["mean_error"], 1)
    td = TOYS / "dscb_lambda3_arm_narrow/toy_summary.json"
    K["SIGMA_AG_DSCB"] = f"{load(td)['alphaG']['mean_error']:.4f}" if td.exists() else "pending"
    tfe = load(DECK / "toy_fit_example_lambda3_arm_narrow.json")
    K["TFE_OURS"] = f"{tfe['fitted']['alphaG'][0]:.5f}"; K["TFE_MACRO"] = f"{tfe['macro_fit_same_toy']['alphaG'][0]:.5f}"

    cats = ["Lb -> Sigma0(*) gamma", "other Lb partial", "photon from pi0", "photon from eta", "K0S pair", "Lambda + other photon", "other"]
    clab = {"Lb -> Sigma0(*) gamma": r"$\Lb\to\Sigma^{0(*)}(\to\Lambda\gamma)\gamma$", "other Lb partial": r"other partial $\Lb$ decays",
            "photon from pi0": r"$\gamma$ from $\pi^0$", "photon from eta": r"$\gamma$ from $\eta$", "K0S pair": r"$K^0_S\to\pi\pi$ pair",
            "Lambda + other photon": r"genuine $\Lambda$ + other $\gamma$", "other": "other / unmatched"}
    rb = {v: load(VETO / f"residual_background_{v}.json") for v in ("lambda3_arm_narrow", "lambda3_arm_narrow_pi0", "lambda3_arm_narrow_pi0eta")}
    rrows = []
    for c in cats:
        cells = [clab[c]]
        for v in rb:
            tot = sum(rb[v]["samples"][s][c]["expected_window"] for s in ("zbb", "zcc", "zss"))
            raw = sum(rb[v]["samples"][s][c]["raw_window"] for s in ("zbb", "zcc", "zss"))
            totf = sum(rb[v]["samples"][s][c]["raw_fit_range"] for s in ("zbb", "zcc", "zss"))
            cells.append(f"{sci(tot) if tot else '0'} ({raw}) & {totf}")
        rrows.append(" & ".join(cells) + "\\\\")
    K["RESID_ROWS"] = "\n".join(rrows)
    zr = rb["lambda3_arm_narrow"]["samples"]
    K["RESID_ZBB_SIG0"] = str(zr["zbb"]["Lb -> Sigma0(*) gamma"]["raw_fit_range"])
    K["RESID_TOTAL"] = str(sum(v["raw_fit_range"] for s in zr.values() for v in s.values()))

    gcl = load(SH / "out_score0p99684_gaussian_bkgangle0p9/generator_closure/generator_level_closure.json")
    gp, gs = gcl["generator_level"]["physics"], gcl["generator_level"]["phsp"]
    K["GEN_PHYS"] = f"{gp['all']['alphaG'][0]:.4f}\\pm{gp['all']['alphaG'][1]:.4f}"
    K["GEN_PHYS_LB"] = f"{gp['Lb']['alphaG'][0]:.4f}"; K["GEN_PHYS_ALB"] = f"{gp['antiLb']['alphaG'][0]:.4f}"
    K["GEN_PHSP"] = f"{gs['all']['alphaG'][0]:+.4f}\\pm{gs['all']['alphaG'][1]:.4f}"
    K["GEN_N"] = f"{gp['all']['n']:,}".replace(",", "{,}")
    K["GEN_EXP"] = f"{gcl['expected_abs_physics']:.4f}"
    rl = gcl["reconstruction_level"]
    K["CLOSURE_ROWS"] = "\n".join(f"{names[s_]} & ${r['alphaG'][0]:.4f}\\pm{r['alphaG'][1]:.4f}$ & ${r['difference_to_generator'][0]:+.4f}$ & ${r['difference_to_generator'][2]:+.2f}\\sigma$\\\\" for s_, r in rl.items())

    fi = load(SH / "out_score0p99684_gaussian_bkgangle0p9/acceptance_fisher_information.json")
    flab = {"flat": "flat", "lambda3": r"after $\Lambda^0\pm3$ MeV", "lambda3_arm_narrow": r"+ narrow Armenteros",
            "lambda3_arm_broad": r"+ broad Armenteros"}
    K["FISHER_ROWS"] = "\n".join(f"{flab[k]} & {v['max_over_min']:.2f} & {v['sigma_sqrtN']:.3f} & {v['relative_to_flat']:.3f}\\\\" for k, v in fi.items())
    srows = []
    nom = load(TOYS / "gaussian_lambda3_arm_narrow/toy_summary.json")["alphaG"]["mean_error"]
    for v, lab in (("lambda3_arm_narrow", r"nominal: narrow-Armenteros (sculpted) acceptance"),
                   ("lambda3_arm_narrow_acclambda3", r"same yields, acceptance before Armenteros"),
                   ("lambda3_arm_narrow_accflat", r"same yields, flat acceptance"),
                   ("lambda3", r"full $\Lambda^0\pm3$ MeV scenario (more $S$, more $B$)")):
        t = TOYS / f"gaussian_{v}/toy_summary.json"
        if t.exists():
            e = load(t)["alphaG"]["mean_error"]
            srows.append(f"{lab} & {e:.5f} & {100 * (e / nom - 1):+.1f}\\%\\\\")
        else:
            srows.append(f"{lab} & \\multicolumn{{2}}{{c}}{{placeholder}}\\\\")
    K["SCULPT_ROWS"] = "\n".join(srows)

    # Literature-value toys (DSCB signal, alpha_gamma(gen) = 0.82, LHCb) and the alpha_gamma scan.
    T2 = Path("/tmp/rquaglia/fccee_lblgamma_study/toys_v5_alpha0p82_20261007")
    dsc = load(SH / "out_score0p99684_dscb_bkgangle0p9_alpha0p82/fit_inputs_summary.json")["lambda3_arm_narrow"]["signal_mass"]
    K["DSCB_MU"] = f"{dsc['massBCB'][0]:.0f}"; K["DSCB_SIGMA"] = f"{dsc['sigmaCB'][0]:.1f}"
    K["DSCB_AL"] = f"{dsc['alphaLCB'][0]:.2f}"; K["DSCB_AR"] = f"{dsc['alphaRCB'][0]:.2f}"

    def toyline(d, label, gen="0.82"):
        t = T2 / d / "toy_summary.json"
        if not t.exists():
            return f"{label} & {gen} & \\multicolumn{{5}}{{c}}{{\\textit{{pending}}}}\\\\", None
        tt = load(t); al = tt["alphaG"]
        rel = f"{100 * al['mean_error'] / al['generated']:.2f}\\%" if al["generated"] else "--"
        return (f"{label} & {al['generated']:.2f} & {al['mean_fit']:.4f} & {al['mean_error']:.4f} & {rel} & "
                f"${al['pull_mean']:+.2f}\\pm{al['pull_mean_error']:.2f}$ / ${al['pull_width']:.2f}\\pm{al['pull_width_error']:.2f}$ & {tt['toys']}\\\\"), tt
    lines = []
    for d, lab in (("dscb_lambda3_arm_narrow", r"\textbf{(A) $\alpha_\gamma$, $f_{\rm sig}$, $k$ free}"),
                   ("dscb_lambda3_arm_narrow_floatshapes", r"(B) + comb.\ angle, signal $\mu$, $\sigma$ free")):
        l, tt = toyline(d, lab); lines.append(l)
        if d == "dscb_lambda3_arm_narrow" and tt:
            K["SIGMA_LIT"] = f"{tt['alphaG']['mean_error']:.4f}"; K["SIGMA_LIT_REL"] = pct(tt["alphaG"]["mean_error"] / tt["alphaG"]["generated"], 1)
        if d == "dscb_lambda3_arm_narrow_floatshapes":
            K["SIGMA_B"] = f"{tt['alphaG']['mean_error']:.4f}" if tt else "pending"
    sa, sb = K.get("SIGMA_LIT"), K.get("SIGMA_B")
    if sa and sb and sb != "pending":
        K["B_VS_A"] = (f"Floating the background angle and the signal mass and width (B) changes $\\sigma(\\alpha_\\gamma)$ "
                       f"from {sa} to {sb} ({100 * (float(sb) / float(sa) - 1):+.0f}\\%).")
    else:
        K["B_VS_A"] = "Configuration B (background angle and signal mass and width also floating): pending."
    K.setdefault("SIGMA_LIT", "pending"); K.setdefault("SIGMA_LIT_REL", "pending")
    K["LIT_ROWS"] = "\n".join(lines)
    scan = []
    for a in ("0p0", "0p5", None, "1p0"):
        d = "dscb_lambda3_arm_narrow" if a is None else f"dscb_lambda3_arm_narrow_alphagen{a}"
        l, _ = toyline(d, "(A)", "0.82" if a is None else a.replace("p", "."))
        scan.append(l)
    K["SCAN_ROWS"] = "\n".join(scan)

    # Macro fit of the alpha_gamma = 0.82 example toy (fig_toys.py cache).
    tfe2 = Path("/tmp/rquaglia/fccee_lblgamma_study/talk_plot_cache/toy_fit_example.json")
    if tfe2.exists():
        a = load(tfe2)["macro_fit"]["alphaG"]; K["TFE2"] = f"{a[0]:.4f}\\pm{a[1]:.4f}"
    else:
        K["TFE2"] = "pending"
    # Statistics scan (plot_yield_scan.py).
    ys = HERE / "figures/sigma_vs_dataset_size.json"
    if ys.exists():
        pts = load(ys)
        K["SCALE_ROWS"] = "\n".join(
            f"{p['k']:g} & {p['k'] * 6:g} & {p['sigma']:.4f} & {100 * p['sigma'] / p['generated']:.2f}\\% & "
            f"{p['sigma'] * p['k'] ** 0.5:.5f} & {p['pull_width']:.2f}\\\\" for p in pts)
        K["SCALE_CONST"] = f"{min(p['sigma'] * p['k'] ** 0.5 for p in pts):.5f}--{max(p['sigma'] * p['k'] ** 0.5 for p in pts):.5f}"
    else:
        K["SCALE_ROWS"] = r"\multicolumn{6}{c}{\textit{pending}}\\"; K["SCALE_CONST"] = "pending"
    # Lambda eta feed-down shapes and toys (derive_feeddown_template.py, toys_with_feeddown.py).
    fdj = load(REPO / "rootfit_mh/studies/fccee_v5_shapes/out_score0p99684_dscb_bkgangle0p9_alpha0p82/lambda3_arm_narrow/feeddown/feeddown_lambda_eta.json")
    K["FD_YIELD"] = sci(fdj["expected_yield"]); K["FD_WIN"] = sci(fdj["expected_yield_signal_window_5400_5900"])
    K["FD_RAW"] = f"{fdj['raw_candidates']:,}".replace(",", r"\,"); K["FD_CORR"] = f"{fdj['corr_m_ctp']:+.4f}"
    K["FD_CHI_M"] = f"{fdj['parametric']['mass']['chi2_ndf']:.2f}"; K["FD_CHI_C"] = f"{fdj['parametric']['ctp']['chi2_ndf']:.2f}"
    fts = Path("/tmp/rquaglia/fccee_lblgamma_study/toys_v5_feeddown_20261007/lambda3_arm_narrow/feeddown_toy_summary.json")
    desc = {"ref": r"no $\Lambda\eta$ & no $\Lambda\eta$", "eta_ignored": r"with $\Lambda\eta$ & no $\Lambda\eta$",
            "eta_free": r"with $\Lambda\eta$ & $\Lambda\eta$, $f_\eta$ free", "eta_fixed": r"with $\Lambda\eta$ & $\Lambda\eta$, $f_\eta$ fixed",
            "eta_template": r"$\Lambda\eta$ from 2D MC histogram & $\Lambda\eta$ parametric, $f_\eta$ free"}
    rows = []
    if fts.exists():
        cf = load(fts)["configs"]
        for k in desc:
            if k not in cf:
                continue
            a = cf[k]["alphaG"]
            rows.append(f"{desc[k]} & {cf[k]['nData']:,.0f} & {a['mean_fit']:.4f} & ${a['bias']:+.4f}\\pm{a['bias_error']:.4f}$ & "
                        f"{a['mean_error']:.4f} & ${a['pull_mean']:+.2f}$ / ${a['pull_width']:.2f}$ & {cf[k]['status0']}/{cf[k]['toys']}\\\\".replace(",", r"\,"))
        r0, ri, rf = cf.get("ref"), cf.get("eta_ignored"), cf.get("eta_free")
        K["FD_BIAS"] = (f"${ri['alphaG']['bias']:+.3f}$ ({ri['alphaG']['bias'] / ri['alphaG']['mean_error']:+.0f}$\\sigma$)" if ri else "pending")
        K["FD_COST"] = (f"{100 * (rf['alphaG']['mean_error'] / r0['alphaG']['mean_error'] - 1):+.0f}\\%" if (rf and r0) else "pending")
    else:
        rows.append(r"\multicolumn{7}{c}{\textit{pending}}\\"); K["FD_BIAS"] = K["FD_COST"] = "pending"
    K["FD_ROWS"] = "\n".join(rows)

    # Backup gallery: one frame per figure from figures/gallery_<group>.json (plots/fig_<group>.py --gallery).
    uni = {"Λ": r"\Lambda", "λ": r"\lambda", "γ": r"\gamma", "η": r"\eta", "π": r"\pi", "θ": r"\theta", "α": r"\alpha",
           "σ": r"\sigma", "χ": r"\chi", "Σ": r"\Sigma", "Δ": r"\Delta", "μ": r"\mu", "ε": r"\varepsilon", "→": r"\to",
           "±": r"\pm", "×": r"\times", "≤": r"\leq", "≥": r"\geq", "⁰": "^0", "²": "^2", "√": r"\sqrt{}", "−": "-",
           "≈": r"\approx", "ρ": r"\rho", "τ": r"\tau", "ν": r"\nu", "κ": r"\kappa"}
    def tex(t):
        out, math = [], False
        for ch in t:
            if ch == "$":
                math = not math; out.append(ch); continue
            if ch in uni:
                out.append(uni[ch] + " " if math else f"${uni[ch]}$"); continue
            if not math and ch in "&%#_" and not (out and out[-1].endswith("\\")):
                out.append("\\" + ch); continue
            if ch in "–—":
                out.append("--"); continue
            out.append(ch if ord(ch) < 128 else "?")
        return "".join(out).replace("$$", "")
    gal = []
    for g, head in (("bdt", "BDT"), ("selection", "selection"), ("toys", "toys and fit")):
        mf = HERE / f"figures/gallery_{g}.json"
        if not mf.exists():
            continue
        for e in load(mf):
            if not (HERE / "figures" / e["file"]).exists():
                continue
            gal.append(f"\\begin{{frame}}{{Gallery ({head}): {tex(e['title'])}}}\n\\centering\\fig{{{e['file']}}}{{0.74}}\n"
                       f"\\tinyref{{{tex(e['caption'])}}}\n\\end{{frame}}\n")
    K["GALLERY"] = ("\\section{Figure gallery}\n\\begin{frame}\\centering\\Huge Figure gallery\\\\[6pt]\\normalsize all figures in the talk style, "
                    "from \\texttt{plots/fig\\_*.py --gallery}\\end{frame}\n" + "\n".join(gal)) if gal else "% gallery: no manifests yet"

    tpl = (HERE / "talk_template.tex").read_text()
    for k, v in K.items():
        tpl = tpl.replace(f"@@{k}@@", v)
    missing = sorted({part.split("@@")[0] for part in tpl.split("@@")[1::2]}) if "@@" in tpl else []
    if missing:
        raise SystemExit(f"unfilled keys: {missing}")
    (HERE / "talk.tex").write_text(tpl)
    print("wrote talk.tex with", len(K), "values")


if __name__ == "__main__":
    main()
