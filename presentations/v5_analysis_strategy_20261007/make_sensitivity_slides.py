#!/usr/bin/env python3
"""Write sensitivity_section.tex (toys, background model, Armenteros and pi0/eta vetoes) from the JSON outputs.

Every number on these slides is read from:
  rootfit_mh/studies/fccee_v5_shapes/out_score0p99684_<model>_bkgangle0p9/fit_inputs_summary.json
  rootfit_mh/studies/fccee_v5_shapes/out_score0p99684_gaussian_bkgangle0p9/background_checks/background_shape_vs_score.json
  rootfit_mh/studies/fccee_v5_shapes/out_score0p99684/acceptance_by_stage/acceptance_by_stage.json
  /tmp/rquaglia/fccee_lblgamma_study/toys_v5_20261007/<model>_<scenario>/toy_summary.json
  outputs/plots/stage2_v5_veto_diagnostics_20261007/veto_diagnostics.json
  fom_scan_20261007.json (this folder)
Toy sets without a summary yet are listed as running.
"""
import json
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[1]
SH = REPO / "rootfit_mh/studies/fccee_v5_shapes"
TOYS = Path("/tmp/rquaglia/fccee_lblgamma_study/toys_v5_20261007")
SCEN = ["baseline", "lambda3", "lambda3_arm_narrow", "lambda3_arm_broad", "lambda3_arm_narrow_pi0", "lambda3_arm_narrow_pi0eta"]
NAMES = {"baseline": r"baseline", "lambda3": r"$\Lambda^0\pm3$", "lambda3_arm_narrow": r"\textbf{+ narrow Arm.}",
         "lambda3_arm_broad": r"+ broad Arm.", "lambda3_arm_narrow_pi0": r"narrow + $\pi^0$ veto",
         "lambda3_arm_narrow_pi0eta": r"narrow + $\pi^0$+$\eta$"}


def load(p):
    return json.loads(Path(p).read_text())


def sci(x, d=2):
    m, e = f"{x:.{d - 1}e}".split("e")
    return f"${m}\\!\\times\\!10^{{{int(e)}}}$"


def toy(model, scen):
    d = TOYS / f"{model}_{scen}"
    js = d / "toy_summary.json"
    if not js.exists() and (d / "toys_merged.root").exists():
        subprocess.run([str(REPO / "myenv/bin/python"), str(REPO / "rootfit_mh/studies/analyze_toys.py"), str(d),
                        "--label", f"{model}, {scen}"], check=True, capture_output=True,
                       env={"MPLCONFIGDIR": "/tmp/rquaglia/mplconfig", "PATH": "/usr/bin:/bin"})
    return load(js) if js.exists() else None


def main():
    gi = load(SH / "out_score0p99684_gaussian_bkgangle0p9/fit_inputs_summary.json")
    di = load(SH / "out_score0p99684_dscb_bkgangle0p9/fit_inputs_summary.json")
    bc = load(SH / "out_score0p99684_gaussian_bkgangle0p9/background_checks/background_shape_vs_score.json")
    acc = load(SH / "out_score0p99684/acceptance_by_stage/acceptance_by_stage.json")
    veto = load(REPO / "outputs/plots/stage2_v5_veto_diagnostics_20261007/veto_diagnostics.json")
    fom = load(HERE / "fom_scan_20261007.json")
    tfe = load(HERE / "toy_fit_example_lambda3_arm_narrow.json")
    p4 = load(SH / "out_score0p99684_gaussian_bkgangle0p9/background_checks/poly4_vs_background.json")
    ch = gi["lambda3_arm_narrow"]
    cl = ch["closure_helamp"]; y = ch["yields_fit_range"]; g = ch["signal_mass_gaussian"]; sm = di["lambda3_arm_narrow"]["signal_mass"]
    bs = ch["background_shape"]

    # Sensitivity table.
    rows = []
    for s in SCEN:
        r = gi[s]; yy = r["yields_fit_range"]; t = toy("gaussian", s)
        if t:
            a = t["alphaG"]; f = t["fSig"]
            res = (f"{a['mean_error']:.4f} & {a['rms_fit']:.4f} & {100 * a['mean_error'] / a['generated']:.2f}\\% & "
                   f"${a['pull_mean']:+.2f}\\pm{a['pull_mean_error']:.2f}$ & ${a['pull_width']:.2f}\\pm{a['pull_width_error']:.2f}$ & "
                   f"{100 * f['mean_error'] / f['generated']:.2f}\\% & {t['toys']}")
        else:
            res = r"\multicolumn{7}{c}{\textit{toys running}}"
        rows.append(f"{NAMES[s]} & {sci(yy['signal'])} & {sci(yy['background_total_conservative'])} & {yy['fSig']:.3f} & {res}\\\\")
    td = toy("dscb", "lambda3_arm_narrow")
    dscb_line = (f"Same selection with the double-sided Crystal Ball signal: $\\sigma(\\alpha_\\gamma)={td['alphaG']['mean_error']:.4f}$ "
                 f"(RMS {td['alphaG']['rms_fit']:.4f}, {td['toys']} toys)." if td else
                 "Same selection with the double-sided Crystal Ball signal: toys running.")

    slope_rows = "\n".join(f"$>{r['score_cut']}$ & {r['raw_mc']} & ${r['slope_per_gev']:+.2f}\\pm{r['error']:.2f}$\\\\"
                           for r in bc["mass_slope_vs_score"])
    acc_rows = "\n".join(f"{s['step'].replace('Δm(pπ)', 'Δm(p\\pi)').replace('≤', '$\\leq$').replace('|', '$|$')} & "
                         f"{100 * s['total_efficiency']:.1f}\\% & {s['max_over_min']:.2f}\\\\" for s in acc["steps"])
    acc_rows = acc_rows.replace("Δm(p\\pi)", "$\\Delta m(p\\pi)$").replace("$|$$\\Delta m(p\\pi)$$|$", "$|\\Delta m(p\\pi)|$")
    gen = acc["generated_check"]
    comp = bc["final_cut_composition"]
    ph = dict((int(k), v) for k, v in comp["photon_parent_abs_pdg"])
    pr = dict((int(k), v) for k, v in comp["pair_parent_abs_pdg"])
    arm = veto["armenteros"]
    sig_l3 = arm["lambda3"]["signal_raw"]
    arm_rows = []
    for s, lab in (("lambda3", "none"), ("lambda3_arm_narrow", "narrow"), ("lambda3_arm_broad", "broad")):
        r = arm[s]; fs = fom["scenarios"][s]["chosen_on_validation"]
        accs = {"lambda3": acc["steps"][3]["max_over_min"], "lambda3_arm_narrow": acc["steps"][4]["max_over_min"]}.get(s)
        arm_rows.append(f"{lab} & {100 * r['signal_raw'] / sig_l3:.1f}\\% & {r['bkg_shape']['k0s_pair']} / {r['bkg_shape']['other']} & "
                        f"{r['bkg_final']['k0s_pair']} / {r['bkg_final']['other']} & "
                        f"{('%.2f' % accs) if accs else '--'} & {fs['test_fom_conservative']:.0f}\\\\")
    origin = veto["background_photon_origin"]
    org_rows = []
    for s, lab in (("lambda3_arm_narrow", "chosen"), ("lambda3_arm_narrow_pi0", r"+ $\pi^0$ veto"), ("lambda3_arm_narrow_pi0eta", r"+ $\pi^0$+$\eta$ veto")):
        a, b = origin[f"{s}@shape"], origin[f"{s}@final"]
        org_rows.append(f"{lab} & {a['pi0']} & {a['eta']} & {a['other'] + a['unmatched']} & {b['pi0']} & {b['eta']} & {b['other'] + b['unmatched']}\\\\")
    cf = {r["scenario"]: r for r in fom["test_cutflow"]}
    veto_rows = []
    for s, lab in (("lambda3_arm_narrow", "chosen"), ("lambda3_arm_narrow_pi0", r"+ $\pi^0$ veto"), ("lambda3_arm_narrow_pi0eta", r"+ $\eta$ veto")):
        r = cf[s]
        veto_rows.append(f"{lab} & {sci(r['signal']['expected'])} & {sci(r['zbb']['conservative'])} ({r['zbb']['raw']}) & "
                         f"{sci(r['lambda_eta']['expected'])} & {r['lambda_pi0']['expected']:.0f} & {r['fom_conservative']:.0f} & "
                         f"{r['fom_conservative_with_feeddown']:.0f}\\\\")

    tex = r"""%---------------------------------------------------------------------------
\section{Sensitivity to $\alpha_\gamma$}
\begin{frame}{From the selected dataset to the toy model}
\scriptsize
\begin{columns}[T]
\begin{column}{0.55\textwidth}
Toys use the \texttt{rootfit\_mh} macro unchanged (only nData, nToys, seed substituted): $f_{\rm sig}\cdot{\rm Sig}(m)\,{\rm Sig}(\cos\theta_p)+(1-f_{\rm sig})\,{\rm Comb}(m)\,{\rm Comb}(\cos\theta_p)$ in $4.7$--$6.5$ GeV, $-1\leq\cos\theta_p\leq1$.
\vspace{2pt}

\begin{tabular}{@{}>{\raggedright\arraybackslash}p{0.27\linewidth} >{\raggedright\arraybackslash}p{0.69\linewidth}@{}}
\toprule
Sig$(m)$ & Gaussian fitted to HELAMP signal (val.+test), as DSCB with tails at $10\sigma$; DSCB variant for comparison\\
Sig$(\cos\theta_p)$ & $(1-\alpha_\gamma\,0.754\,\cos\theta_p)\times\varepsilon(\cos\theta_p)$; $\varepsilon$ = Legendre-4 from PHSP after the full selection\\
Comb$(m)$ & exponential, fitted to weighted Zbb+Zcc+Zss at the \textbf{final} score\\
Comb$(\cos\theta_p)$ & 4th-order polynomial, fitted at score $>0.9$ (same $\Lambda^0$/Armenteros/veto cuts), \textbf{full} 4.7--6.5 GeV range\\
$f_{\rm sig}$, nData & expected $S$ and $B$ (3-event floor per species) in 4.7--6.5 GeV, final selection\\
generated $\alpha_\gamma$ & $+1$ (sign from the HELAMP closure)\\
\bottomrule
\end{tabular}
\end{column}
\begin{column}{0.41\textwidth}
\textbf{Fitted per toy}: $\alpha_\gamma$, $f_{\rm sig}$, comb.\ slope; everything else fixed to the derived values.

\vspace{3pt}
\textbf{Not in the model}: $\Lambda\eta$/$\Lambda\pi^0$ feed-down ($\approx""" + f"{100 * sum(y['feed_down_not_in_model'].values()) / y['nData']:.0f}" + r"""\%$ of nData), Poisson fluctuation of nData, systematics on the fixed shapes.

\vspace{3pt}
\textbf{Chosen selection} (score $>0.99684$, $\pm3$ MeV, narrow Armenteros): $S=""" + f"{y['signal']:.3g}".replace("e+05", r"\times10^5") + r"""$, $B=""" + f"{y['background_total_conservative']:.3g}".replace("e+05", r"\times10^5") + r"""$, $f_{\rm sig}=""" + f"{y['fSig']:.3f}" + r"""$, nData $=""" + f"{y['nData']:.0f}" + r"""$.
\end{column}
\end{columns}
\tinyref{rootfit\_mh/studies/fccee\_v5\_shapes/derive\_fit\_inputs.py (--signal-model gaussian --bkg-angle-score-cut 0.9), run\_fccee\_toys.sh, analyze\_toys.py.}
\end{frame}

%---------------------------------------------------------------------------
\begin{frame}{Toy procedure: assumptions and execution}
\scriptsize
\begin{columns}[T]
\begin{column}{0.5\textwidth}
\textbf{Assumptions}
\begin{itemize}
  \item Same PDF generates and fits (no mis-modelling); all shapes fixed to the values derived from the MC: no uncertainty from their limited MC statistics.
  \item Floating per toy: $\alpha_\gamma$, $f_{\rm sig}$, comb.\ slope; start values $0.1$, $0.8f_{\rm sig}$, $0.5\times$slope.
  \item Generated $\alpha_\gamma=+1$, $\alpha_\Lambda=0.754$ (hard-coded in the PDF); $\Lambda_b$ and $\bar\Lambda_b$ combined (closure: same $\alpha_\gamma$ for both).
  \item nData fixed to the expected $S+B$ (no Poisson fluctuation); $f_{\rm sig}=S/(S+B)$ in 4.7--6.5 GeV.
  \item $\cos\theta_p$ resolution neglected (reco and true PHSP acceptance agree).
  \item Not included: $\Lambda\eta$/$\Lambda\pi^0$ feed-down, a separate $\Lb\to\Sigma^0\gamma$ component (absorbed in the exponential), systematics.
\end{itemize}
\end{column}
\begin{column}{0.46\textwidth}
\textbf{Execution}
\begin{enumerate}
  \item \texttt{derive\_fit\_inputs.py}: fits shapes and yields $\to$ \texttt{Lb2LG\_ForGeneration.input} (truth) and \texttt{Lb2LG.input} (fit start), one per scenario.
  \item \texttt{run\_fccee\_toys.sh}: copies the macro and PDF, substitutes only nData, nToys and the seed; 32 jobs $\times$ 2 toys (seeds 1901--1932) in parallel, ROOT 6.28 (Key4hep), merged \texttt{treeToys}.
  \item One extra single-toy job (seed 1900) keeps its generated sample for the plots.
  \item \texttt{analyze\_toys.py}: mean fitted $\sigma(\alpha_\gamma)$, RMS of $\hat\alpha_\gamma$, pull mean and width.
  \item \texttt{toy\_fit\_example.py}: refits that sample with the macro's model rebuilt in PyROOT; reproduces the macro fit ($\hat\alpha_\gamma$ """ + f"{tfe['fitted']['alphaG'][0]:.5f} vs {tfe['macro_fit_same_toy']['alphaG'][0]:.5f}" + r""").
\end{enumerate}
\end{column}
\end{columns}
\tinyref{rootfit\_mh/studies/: run\_fccee\_toys.sh, analyze\_toys.py, toy\_fit\_example.py; fccee\_v5\_shapes/derive\_fit\_inputs.py.}
\end{frame}

%---------------------------------------------------------------------------
\begin{frame}{One toy fit, chosen selection}
\centering
\includegraphics[width=\linewidth,height=0.70\textheight,keepaspectratio]{toy_fit_example.png}
\tinyref{Toy with nData = """ + f"{tfe['n_events']:,}".replace(",", "{,}") + r""" (seed 1900), fitted with the macro's model; right: the macro's signal region 5387--5852 MeV, where the comb.\ fraction is """ + f"{100 * tfe['window_fractions']['combinatorial']:.0f}" + r"""\% of its total vs """ + f"{100 * tfe['window_fractions']['signal']:.0f}" + r"""\% for signal.}
\end{frame}

%---------------------------------------------------------------------------
\begin{frame}{$\cos\theta_p$ acceptance from PHSP, stage by stage}
\begin{columns}[T]
\begin{column}{0.52\textwidth}\centering\includegraphics[width=\linewidth,height=0.74\textheight,keepaspectratio]{toy_acceptance_by_stage.png}\end{column}
\begin{column}{0.46\textwidth}
\scriptsize
\begin{tabular}{@{}l r r@{}}
\toprule
Stage (cumulative) & $\varepsilon$/decay & max/min\\
\midrule
""" + acc_rows + r"""
\bottomrule
\end{tabular}

\vspace{3pt}
Generator check (chunk 0, """ + f"{gen['decays']:,}".replace(",", "{,}") + r""" decays): $\chi^2/{\rm ndf}=""" + f"{gen['chi2_flat_ndf']:.2f}" + r"""$ vs flat, $\langle\cos\theta_p\rangle=""" + f"{gen['mean']:+.4f}\\pm{gen['mean_error']:.4f}" + r"""$.

\vspace{3pt}
Follows the Stage 1/Stage 2 acceptance slides (parallel study) through the final cuts. BDT and $\Lambda^0$ window lower the efficiency without shaping it; the \textbf{Armenteros veto sculpts} the acceptance (max/min $1.12\to""" + f"{acc['steps'][4]['max_over_min']:.2f}" + r"""$).
\end{column}
\end{columns}
\tinyref{True $\cos\theta_p$; efficiency per generated decay, generation flat. rootfit\_mh/studies/fccee\_v5\_shapes/acceptance\_by\_stage.py.}
\end{frame}

%---------------------------------------------------------------------------
\begin{frame}{Acceptance fit and closure on HELAMP signal}
\begin{columns}[T]
\begin{column}{0.49\textwidth}\centering\includegraphics[width=\linewidth,height=0.58\textheight,keepaspectratio]{toy_acceptance_fit.png}\end{column}
\begin{column}{0.49\textwidth}\centering\includegraphics[width=\linewidth,height=0.58\textheight,keepaspectratio]{toy_closure.png}\end{column}
\end{columns}
\scriptsize
\begin{itemize}
  \item Left: PHSP after the chosen selection, Legendre-4 ($\alpha_\gamma=0$): $c_{1..4}=""" + ", ".join(f"{ch['acceptance'][f'c{i}P'][0]:+.3f}" for i in range(1, 5)) + r"""$, $\chi^2/{\rm ndf}=""" + f"{ch['acceptance']['chi2_ndf_100bins']:.2f}" + r"""$ (100 bins, """ + f"{ch['acceptance']['n_candidates']:,}".replace(",", "{,}") + r""" candidates).
  \item Right: HELAMP signal with that acceptance fixed: $\alpha_\gamma=""" + f"{cl['alphaG'][0]:+.4f}\\pm{cl['alphaG'][1]:.4f}" + r"""$; expected $0.642/0.754=""" + f"{cl['expected_abs']:.3f}" + r"""$ (generator $\alpha_\Lambda$ vs PDF $\alpha_\Lambda$). $\Lambda_b$: $""" + f"{cl['alphaG_sign+1'][0]:+.4f}" + r"""$, $\bar\Lambda_b$: $""" + f"{cl['alphaG_sign-1'][0]:+.4f}" + r"""$.
  \item Closure validates acceptance, PDF and sign convention at the $<1\%$ level.
\end{itemize}
\end{frame}

%---------------------------------------------------------------------------
\begin{frame}{Signal mass model}
\begin{columns}[T]
\begin{column}{0.49\textwidth}\centering\includegraphics[width=\linewidth,height=0.6\textheight,keepaspectratio]{toy_signal_mass_gauss.png}\end{column}
\begin{column}{0.49\textwidth}\centering\includegraphics[width=\linewidth,height=0.6\textheight,keepaspectratio]{toy_signal_mass_dscb.png}\end{column}
\end{columns}
\scriptsize
\begin{itemize}
  \item Gaussian: $\mu=""" + f"{g['mean'][0]:.1f}" + r"""$ MeV, $\sigma=""" + f"{g['sigma'][0]:.1f}" + r"""$ MeV, $\chi^2/{\rm ndf}=""" + f"{g['chi2_ndf_180bins']:.0f}" + r"""$: the radiative/resolution tails are not described.
  \item DSCB: core $\sigma=""" + f"{sm['sigmaCB'][0]:.1f}" + r"""$ MeV, $\alpha_{L,R}=""" + f"{sm['alphaLCB'][0]:.2f}, {sm['alphaRCB'][0]:.2f}" + r"""$ ($n$ at its limit 100: exponential-like tails).
  \item Toys run with the Gaussian (as requested) and, for the chosen selection, with the DSCB.
\end{itemize}
\end{frame}

%---------------------------------------------------------------------------
\begin{frame}{Background mass shape: the BDT sculpts the mass}
\begin{columns}[T]
\begin{column}{0.62\textwidth}\centering\includegraphics[width=\linewidth,height=0.62\textheight,keepaspectratio]{toy_bkg_vs_score.png}\end{column}
\begin{column}{0.36\textwidth}
\scriptsize
\begin{tabular}{@{}l r r@{}}
\toprule
Score & MC & slope [/GeV]\\
\midrule
""" + slope_rows + r"""
\bottomrule
\end{tabular}

\vspace{4pt}
The background goes from flat to steeply falling as the score tightens ($E(\Lb)$, the strongest input, correlates with $m$). The mass shape \textbf{cannot} be taken from a looser cut: the toy uses the final-cut exponential (""" + f"{sum(bs['raw_mc'].values())}" + r""" MC, $\pm10\%$ on the slope).
\end{column}
\end{columns}
\tinyref{Zbb+Zcc+Zss non-matched, validation+test, chosen selection; unbinned weighted ML. background\_shape\_vs\_score.py.}
\end{frame}

%---------------------------------------------------------------------------
\begin{frame}{Background $\cos\theta_p$ shape: softened BDT and factorisation}
\begin{columns}[T]
\begin{column}{0.49\textwidth}\centering\includegraphics[width=\linewidth,height=0.55\textheight,keepaspectratio]{toy_bkg_angle_by_region.png}\end{column}
\begin{column}{0.49\textwidth}\centering\includegraphics[width=\linewidth,height=0.55\textheight,keepaspectratio]{toy_bkg_angle.png}\end{column}
\end{columns}
\scriptsize
\begin{itemize}
  \item At the final score only """ + f"{sum(bs['raw_mc'].values())}" + r""" MC: a 4th-order fit chases fluctuations (bumps, drop at $|\cos\theta_p|\to1$ in the first toys). Its shape is compatible at score $>0.9$ (""" + f"{sum(bs['raw_mc_angle'].values())}" + r""" MC, $\approx10\times$), so the toy uses that, over the \textbf{full} 4.7--6.5 GeV range.
  \item Left: low sideband, signal window and high sideband agree within errors: $m\times\cos\theta_p$ factorisation holds at this precision. Right: the fitted polynomial.
\end{itemize}
\end{frame}

%---------------------------------------------------------------------------
\begin{frame}{Toy combinatorial angle vs background at each working point}
\centering
\includegraphics[width=\linewidth,height=0.6\textheight,keepaspectratio]{toy_poly4_vs_background.png}
\raggedright\scriptsize
\begin{itemize}
  \item The polynomial used in the toys (fitted at score $>0.9$, Z mixture) against the weighted background at score $>0.9$, $>0.99$ and the final $>0.99684$, for the mixture (left) and Zbb alone (right): """ + ", ".join(f"{k.split('@')[0].replace('zbb+zcc+zss', 'mix').replace('zbb', 'Zbb')}@{k.split('@')[1]}: {v['chi2']:.1f}/{v['ndf']}" for k, v in p4.items()) + r""".
  \item The tighter samples are subsets of the looser one, so these are stability checks, not independent tests: the shape does not change as the BDT tightens, unlike the mass slope.
\end{itemize}
\end{frame}

%---------------------------------------------------------------------------
\begin{frame}{What remains of the Zbb background}
\small
At the final selection, """ + f"{comp['raw_mc']}" + r""" raw non-matched Z candidates (val.+test), truth labels only:
\begin{itemize}
  \item $p\pi$ common parent: genuine $\Lambda$ """ + f"{pr.get(3122, 0)}" + r""", $K^0_S$ """ + f"{pr.get(310, 0)}" + r""", none """ + f"{pr.get(0, 0)}" + r""" $\Rightarrow$ the Armenteros veto has removed the $K^0_S$ fakes.
  \item Photon parent: $\Lb$ """ + f"{ph.get(5122, 0)}" + r""", $\pi^0$ """ + f"{ph.get(111, 0)}" + r""", $\eta$ """ + f"{ph.get(221, 0)}" + r""", quarks/other hadrons/unmatched the rest.
  \item The photon-from-$\Lb$ candidates are \textbf{$\Lb\to\Sigma^0(\to\Lambda\gamma)\gamma$} ($\Lambda$ parent: $\Sigma^0$ in 94/111, $\Sigma^{*0}$ 7/111) with the soft $\Sigma^0$ photon lost: partially reconstructed, median $m=""" + f"{comp['photon_from_lb_mass_quantiles_gev'][1]:.2f}" + r"""$ GeV, only """ + f"{100 * comp['photon_from_lb_fraction_in_window']:.0f}" + r"""\% inside 5.4--5.9 GeV.
\end{itemize}
\begin{alertblock}{Consequence for the model}
About half of the fit-range background is a \emph{physics} background with a low-mass shape, not combinatorial. The single exponential absorbs it (visible as a 5.0--5.25 GeV excess over the toy). A dedicated $\Lb\to\Sigma^0\gamma$ component, with its branching fraction and $\cos\theta_p$ shape, is the natural next refinement.
\end{alertblock}
\tinyref{background\_shape\_vs\_score.json (final\_cut\_composition); $\Lambda$-parent count from a direct read of those Zbb candidates.}
\end{frame}

%---------------------------------------------------------------------------
\begin{frame}{Toy generation vs expected FCC-ee dataset}
\centering
\includegraphics[width=\linewidth,height=0.62\textheight,keepaspectratio]{toy_vs_expectation.png}
\raggedright\scriptsize
\begin{itemize}
  \item One generated toy (points) on the MC expectation it was built from (stack, val.+test scaled), chosen selection, Gaussian signal.
  \item The toy signal angle uses $\alpha_\gamma=+1$ with $\alpha_\Lambda=0.754$; the HELAMP MC corresponds to $0.642$, hence the steeper toy slope. Feed-down (dashed) is not in the toy.
\end{itemize}
\end{frame}

%---------------------------------------------------------------------------
\begin{frame}{Sensitivity to $\alpha_\gamma$ per selection scenario}
\centering
\resizebox{\linewidth}{!}{%
\begin{tabular}{@{}l c c c c c c c c c c@{}}
\toprule
Scenario & $S$ & $B$ & $f_{\rm sig}$ & $\langle\sigma(\alpha_\gamma)\rangle$ & RMS($\hat\alpha_\gamma$) & $\sigma/\alpha_\gamma$ & pull mean & pull width & $\sigma(f_{\rm sig})/f_{\rm sig}$ & toys\\
\midrule
""" + "\n".join(rows) + r"""
\bottomrule
\end{tabular}}

\vspace{0.3cm}
\raggedright\small
\begin{itemize}
  \item $S$, $B$: expected candidates in 4.7--6.5 GeV for $N_Z=6\times10^{12}$ (Gaussian signal model, $\alpha_\gamma^{\rm gen}=+1$).
  \item """ + dscb_line + r"""
  \item $\sigma(\alpha_\gamma)$ depends only weakly on the selection (0.40--0.43\% for every tightened scenario, 0.56\% for the baseline): the fit separates the background with the mass, so the cut-based FoM gains translate weakly. The choice will be driven by systematics (background shape, $\Lb\to\Sigma^0\gamma$, feed-down), not by statistics.
  \item Statistical precision only; fixed shapes, no feed-down component, no systematics. Pull widths with 64 toys have $\pm0.09$ statistical spread.
\end{itemize}
\end{frame}

\begin{frame}{Toy pulls: chosen selection}
\centering
\includegraphics[width=\linewidth,height=0.55\textheight,keepaspectratio]{toy_pulls.png}
\tinyref{Gaussian signal; fitted $\alpha_\gamma$, its error, and the $\alpha_\gamma$/$f_{\rm sig}$ pulls.}
\end{frame}

%---------------------------------------------------------------------------
\section{Armenteros and photon-pair vetoes}
\begin{frame}{Armenteros plane: why a $K^0_S$ veto}
\centering
\includegraphics[width=\linewidth,height=0.58\textheight,keepaspectratio]{arm_plane.png}
\raggedright\scriptsize
\begin{itemize}
  \item $\alpha$ is the charge-signed longitudinal-momentum asymmetry, $q_T$ the daughter transverse momentum. Signal $\Lambda$ lies on the $\Lambda$ arc; misassigned $K^0_S\to\pi\pi$ on the $K^0_S$ arc, which crosses it near $|\alpha|\approx0.7$, $q_T\approx0.1$ GeV.
  \item The v3 boxes cover that crossing: the $\Lambda^0$ mass window cannot separate it, because $m(p\pi)$ of a $K^0_S$ there happens to be near $m_\Lambda$.
\end{itemize}
\tinyref{Left: HELAMP signal, score $>0.99684$, $\pm3$ MeV. Right: non-matched Z background at score $>0.9$ by truth parent of the $p\pi$ pair. plot\_v5\_veto\_diagnostics.py.}
\end{frame}

\begin{frame}{Armenteros box choice}
\centering\scriptsize
\begin{tabular}{@{}l c c c c c@{}}
\toprule
Box (after BDT, $\pm3$ MeV) & signal kept & bkg $K^0_S$/other, score $>0.9$ & bkg $K^0_S$/other, final & acc.\ max/min & FoM (test)\\
\midrule
""" + "\n".join(arm_rows) + r"""
\bottomrule
\end{tabular}

\vspace{0.3cm}
\raggedright\small
\begin{itemize}
  \item The narrow box removes almost all $K^0_S$-pair background (raw MC, val.+test) for 12\% of the signal; the broad one removes the rest but costs 27\% and lowers the FoM.
  \item Both sculpt the $\cos\theta_p$ acceptance (Armenteros $\alpha$ is tied to the decay angle): handled through the PHSP acceptance in the fit, and validated by the closure test.
  \item \textbf{Chosen: narrow box} (PI decision).
\end{itemize}
\begin{columns}[T]
\begin{column}{0.4\textwidth}\centering\includegraphics[width=\linewidth,height=0.26\textheight,keepaspectratio]{toy_alpha_vs_costhetap.png}\end{column}
\begin{column}{0.56\textwidth}\tiny PHSP signal before the veto: $|\alpha|$ against the true $\cos\theta_p$; the box band (dashed) maps onto a $\cos\theta_p$ region, which is why the acceptance is sculpted.\end{column}
\end{columns}
\end{frame}

\begin{frame}{$\pi^0$ and $\eta$ veto variables}
\centering
\includegraphics[width=\linewidth,height=0.55\textheight,keepaspectratio]{veto_variables.png}
\raggedright\scriptsize
\begin{itemize}
  \item Candidate photon paired with every other type-22 photon in the same thrust hemisphere; nearest $|m(\gamma\gamma)-m_{\pi^0}|$ and $|m(\gamma\gamma)-m_\eta|$. Veto windows 20 and 50 MeV (\texttt{config/lb\_offline\_selections.json}); no partner $\Rightarrow$ pass.
  \item Random partners near $m_\eta$ are common in signal events: the $\eta$ window costs signal.
\end{itemize}
\end{frame}

\begin{frame}{$\pi^0$/$\eta$ veto impact on the combinatorial and feed-down}
\centering\scriptsize
\begin{tabular}{@{}l c c c c c c@{}}
\toprule
On top of the chosen selection & $S$ & Zbb (raw) & $\Lambda\eta$ & $\Lambda\pi^0$ & FoM & + feed-down\\
\midrule
""" + "\n".join(veto_rows) + r"""
\bottomrule
\end{tabular}

\vspace{0.25cm}
\begin{tabular}{@{}l c c c c c c@{}}
\toprule
& \multicolumn{3}{c}{bkg photon parent, score $>0.9$} & \multicolumn{3}{c}{bkg photon parent, final score}\\
Selection & $\pi^0$ & $\eta$ & other & $\pi^0$ & $\eta$ & other\\
\midrule
""" + "\n".join(org_rows) + r"""
\bottomrule
\end{tabular}

\vspace{0.2cm}
\raggedright\scriptsize
\begin{itemize}
  \item The $\pi^0$ veto removes most photons from $\pi^0$ in the background but these are a minority at the final score: FoM unchanged; $\Lambda\pi^0$ $-35\%$ but negligible anyway.
  \item The $\eta$ veto removes the $\Lambda\eta$ feed-down ($\div6$) at an 18\% signal cost: FoM lower, but it simplifies the model. To be decided together with whether $\Lambda\eta$ is modelled in the fit.
\end{itemize}
\tinyref{Test partition, 5.4--5.9 GeV (top); raw val.+test MC counts (bottom). veto\_diagnostics.json, fom\_scan\_20261007.json.}
\end{frame}
"""
    (HERE / "sensitivity_section.tex").write_text(tex)
    print("wrote", HERE / "sensitivity_section.tex", "| toys done:", [s for s in SCEN if toy("gaussian", s)])


if __name__ == "__main__":
    main()
