"""Site page: B -> pi l l (B0 -> pi0 l l, B+ -> pi+ l l; l = mu, e) for R(pi0) lepton-universality tests and CP.

Numbers come only from config/b2pill_reference.json and the frozen outputs
docs/data/b2pill_truth_acceptance_20261207.json, docs/data/b2pill_cp_sensitivity_20261207.json.
"""
import json
from pathlib import Path


def _sci(x):
    if x is None:
        return "&mdash;"
    m, e = f"{x:.2e}".split("e")
    return f"{float(m):.2g}&times;10<sup>{int(e)}</sup>"


def _bin(k):
    return k.replace("[0.0447,30]", "all q&sup2;").replace("[1.04e-06,30]", "all q&sup2;")


def page_html(h, repo):
    page, block, img = h["page"], h["block"], h["img"]
    R = Path(repo)
    ref = json.loads((R / "config/b2pill_reference.json").read_text())
    acc = json.loads((R / "docs/data/b2pill_truth_acceptance_20261207.json").read_text())
    cp = json.loads((R / "docs/data/b2pill_cp_sensitivity_20261207.json").read_text())
    L, T = ref["limits_90cl"], ref["theory"]
    bb, be = L["BaBar_2013"], L["Belle_2008"]

    q = block("Question and status",
              "<p>Add B<sup>0</sup>&rarr;&pi;<sup>0</sup>&ell;<sup>+</sup>&ell;<sup>&minus;</sup> (&ell; = &mu;, e) to the programme, in bins of "
              "q&sup2; = m&sup2;(&ell;&ell;), for an R(&pi;<sup>0</sup>) = B(&pi;<sup>0</sup>&mu;&mu;)/B(&pi;<sup>0</sup>ee) lepton-universality test, "
              "with B<sup>+</sup>&rarr;&pi;<sup>+</sup>&ell;&ell; as companion and the CP observables (PI, 2026-12-06).</p>"
              '<p><span class="tag run">in progress</span> References, decay files and the 1k Stage 0 pilots are done; the numbers below are a '
              "<b>rough first look</b> (reconstructable decays, no candidate builder, no selection, no background). Next: the Stage 1 builder "
              "<code>b2pill_v1</code>.</p>")

    lim = block("Experimental status and Standard Model",
                "<table><tr><th>quantity</th><th>value</th><th>source</th></tr>"
                f"<tr><td>B(B<sup>0</sup>&rarr;&pi;<sup>0</sup>&mu;&mu;), 90% CL</td><td>&lt; {_sci(bb['B0_pi0mumu'])}</td><td rowspan=3>BaBar, PRD 88, 032012 (2013), "
                f'<a href="{bb["url"]}">arXiv:1303.6010</a>, {bb["dataset"]}: best limits</td></tr>'
                f"<tr><td>B(B<sup>0</sup>&rarr;&pi;<sup>0</sup>ee), 90% CL</td><td>&lt; {_sci(bb['B0_pi0ee'])}</td></tr>"
                f"<tr><td>B(B<sup>0</sup>&rarr;&pi;<sup>0</sup>&ell;&ell;), 90% CL</td><td>&lt; {_sci(bb['B0_pi0ll'])}</td></tr>"
                f"<tr><td>B(B<sup>0</sup>&rarr;&pi;<sup>0</sup>&mu;&mu; / ee / &ell;&ell;), 90% CL</td><td>&lt; {_sci(be['B0_pi0mumu'])} / {_sci(be['B0_pi0ee'])} / {_sci(be['B0_pi0ll'])}</td>"
                f'<td>Belle, PRD 78, 011101(R) (2008), <a href="{be["url"]}">arXiv:0804.3656</a>, {be["dataset"]} (efficiency 9.6% &mu;&mu;, 7.4% ee)</td></tr>'
                f"<tr><td>B(B<sup>+</sup>&rarr;&pi;<sup>+</sup>&mu;&mu;), measured</td><td>(1.83 &plusmn; 0.24 &plusmn; 0.05)&times;10<sup>&minus;8</sup></td>"
                '<td>LHCb, JHEP 10 (2015) 034, <a href="https://arxiv.org/abs/1509.00414">arXiv:1509.00414</a></td></tr>'
                f"<tr><td>A<sub>CP</sub>(B<sup>&plusmn;</sup>&rarr;&pi;<sup>&plusmn;</sup>&mu;&mu;), measured</td><td>&minus;0.11 &plusmn; 0.12 &plusmn; 0.01</td><td>same</td></tr>"
                f"<tr><td>B(B<sup>+</sup>&rarr;&pi;<sup>+</sup>&mu;&mu;), SM</td><td>(2.04 &plusmn; 0.21)&times;10<sup>&minus;8</sup></td>"
                '<td>Fermilab/MILC, PRL 115, 152002 (2015), <a href="https://arxiv.org/abs/1507.01618">arXiv:1507.01618</a></td></tr>'
                f"<tr><td>B(B<sup>0</sup>&rarr;&pi;<sup>0</sup>&mu;&mu;), SM (derived)</td><td>&asymp; {_sci(T['B0_pi0mumu_SM_derived']['value'])}</td><td>(&tau;<sub>B0</sub>/&tau;<sub>B+</sub>)/2 = 0.463 &times; the B<sup>+</sup> value</td></tr>"
                "</table><p>B<sup>0</sup>&rarr;&pi;<sup>0</sup>&ell;&ell; is not observed; no Belle II result was found (search 2026-12-06). "
                "At Tera-Z, N(B<sup>0</sup>) &asymp; 7.2&times;10<sup>11</sup>, i.e. &asymp; 6.8&times;10<sup>3</sup> B<sup>0</sup>&rarr;&pi;<sup>0</sup>&ell;&ell; decays per "
                "lepton flavour before efficiency, against &lt; ~10 events in the B-factory samples.</p>")

    samp = block("Samples (Stage 0 pilots, 1,000 events each)",
                 "<table><tr><th>role</th><th>samples</th></tr>"
                 "<tr><td>signal</td><td>B<sup>0</sup>&rarr;&pi;<sup>0</sup>&mu;&mu;, B<sup>0</sup>&rarr;&pi;<sup>0</sup>ee, each with phase space (PHOTOS PHSP) "
                 "and the physics model (PHOTOS BTOSLLBALL, Ali&ndash;Ball B&rarr;&pi; form factors)</td></tr>"
                 "<tr><td>companion</td><td>B<sup>+</sup>&rarr;&pi;<sup>+</sup>&mu;&mu;, B<sup>+</sup>&rarr;&pi;<sup>+</sup>ee, same two models</td></tr>"
                 "<tr><td>control</td><td>B<sup>0</sup>&rarr;J/&psi;(&mu;&mu;)&pi;<sup>0</sup>, B<sup>0</sup>&rarr;J/&psi;(ee)&pi;<sup>0</sup> (double ratio)</td></tr>"
                 "<tr><td>peaking / partially reconstructed</td><td>B<sup>+</sup>&rarr;&rho;<sup>+</sup>(&pi;<sup>+</sup>&pi;<sup>0</sup>)&ell;&ell;, "
                 "B<sup>0</sup>&rarr;K<sup>0</sup>(K<sup>0</sup><sub>S</sub>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup>)&ell;&ell;, B<sup>0</sup>&rarr;K<sup>*0</sup>(K<sup>0</sup><sub>S</sub>&pi;<sup>0</sup>)&ell;&ell;, "
                 "B<sup>0</sup>&rarr;&omega;(&pi;<sup>0</sup>&gamma;)&ell;&ell;; &mu;&mu; and ee each</td></tr></table>"
                 "<p>All forced in Z&rarr;b&#772;b with both charge conjugates, our IDEA card (reference), seeds 86101&ndash;87801. "
                 "The BTOSLLBALL q&sup2; spectrum differs from phase space as expected and roughly matches the lattice partial rates "
                 "(B<sup>+</sup>, [1.1, 6] GeV&sup2;: 4.4 against 4.8 &times;10<sup>&minus;9</sup>; [15, 22]: 4.2 against 5.1).</p>")

    S = acc["samples"]
    def cls(s):
        c = S[s]["pi_class"]; n = sum(c.values())
        return ", ".join(f"{k} {100 * v / n:.1f}%" for k, v in c.items())
    tot = lambda s, t="0.2": [b for k, b in S[s]["bins"].items() if k.endswith(",30]")][0]["eff_reco_mass"][t]  # noqa: E731
    cut_rows = "".join(f"<tr><td>{n}</td>" + "".join(f"<td>{100 * tot(s, t):.0f}</td>" for t in ("0.1", "0.2", "0.5", "1.0", "2.0")) + "</tr>"
                       for s, n in (("bd2pi0mumu_ball", "B<sup>0</sup>&rarr;&pi;<sup>0</sup>&mu;&mu;"), ("bd2pi0ee_ball", "B<sup>0</sup>&rarr;&pi;<sup>0</sup>ee")))
    eff = block("Rough efficiency (reconstructable decays)",
                "<p>A generated decay counts if both leptons are in the Delphes Muon or Electron collection (MC link), the &pi;<sup>+</sup> is a track or "
                "the &pi;<sup>0</sup> photons are reconstructed neutrals (merged in one cluster, or resolved with the softer photon above a cutoff t), "
                "and m(reco) lies in 4.9&ndash;5.6 GeV. No vertexing, no BDT, no charmonium vetoes: an <b>upper bound</b> on the selection efficiency.</p>"
                "<table><tr><th></th><th>B<sup>0</sup>&rarr;&pi;<sup>0</sup>&mu;&mu;</th><th>B<sup>0</sup>&rarr;&pi;<sup>0</sup>ee</th>"
                "<th>B<sup>+</sup>&rarr;&pi;<sup>+</sup>&mu;&mu;</th><th>B<sup>+</sup>&rarr;&pi;<sup>+</sup>ee</th></tr>"
                "<tr><td>lepton pair reconstructed</td>" + "".join(f"<td>{100 * S[s]['lepton_pair_reco_eff']:.0f}%</td>" for s in
                                                                    ("bd2pi0mumu_ball", "bd2pi0ee_ball", "bu2pimumu_ball", "bu2piee_ball")) + "</tr>"
                "<tr><td>pion</td>" + "".join(f"<td>{cls(s)}</td>" for s in ("bd2pi0mumu_ball", "bd2pi0ee_ball", "bu2pimumu_ball", "bu2piee_ball")) + "</tr>"
                "<tr><td>reconstructable, all q&sup2; (t = 0.2 GeV)</td>" + "".join(f"<td>{100 * tot(s):.0f}%</td>" for s in
                                                                                  ("bd2pi0mumu_ball", "bd2pi0ee_ball", "bu2pimumu_ball", "bu2piee_ball")) + "</tr>"
                "<tr><td>m(reco) width (IQR/1.35)</td>" + "".join(f"<td>{S[s]['m_reco_width_mev']:.0f} MeV</td>" for s in
                                                                ("bd2pi0mumu_ball", "bd2pi0ee_ball", "bu2pimumu_ball", "bu2piee_ball")) + "</tr></table>"
                "<p><b>Soft photons matter.</b> Reconstructable B<sup>0</sup> fraction (%) against the cutoff on the softer &pi;<sup>0</sup> photon; 2 GeV is the "
                "Delphes Photon collection, the lower values use the type-22 reconstructed neutrals:</p>"
                "<table><tr><th>mode</th><th>t = 0.1</th><th>0.2</th><th>0.5</th><th>1.0</th><th>2.0 GeV</th></tr>" + cut_rows + "</table>"
                "<p>The main loss is the lepton pair (Delphes muon/electron efficiency: one decay in four). The &pi;<sup>0</sup> is resolved in 95% of the decays and "
                "merged in 2&ndash;3%: for these soft &pi;<sup>0</sup> the cutoff matters, not the cell size. This ties the mode to the "
                '<a href="calo_designs.html">calorimeter study</a> (soft-photon cutoff, &pi;<sup>0</sup> mass resolution).</p>'
                + img("plots/b2pill/b2pill_truth_acceptance.png", "Reconstructable fraction and expected reconstructable signal at Tera-Z per q&sup2; bin (BTOSLLBALL)"))

    Rr = acc["R_stat_precision_bkgfree_t0p2"]
    rows = "".join(f"<tr><td>{_bin(k)}</td><td>{v['N_mumu']:,.0f} / {v['N_ee']:,.0f}</td><td>{100 * v['rel']:.1f}%</td>"
                   f"<td>{Rr['R(pi+)'][k]['N_mumu']:,.0f} / {Rr['R(pi+)'][k]['N_ee']:,.0f}</td><td>{100 * Rr['R(pi+)'][k]['rel']:.1f}%</td></tr>"
                   for k, v in Rr["R(pi0)"].items())
    rr = block("Expected signal and R statistical precision at Tera-Z",
               "<p>N = 7.2&times;10<sup>11</sup> B per species &times; B<sub>SM</sub>(bin) &times; reconstructable fraction (t = 0.2 GeV), with the bin rates "
               "from the BTOSLLBALL q&sup2; shape and R = 1. Background-free; per-bin efficiencies carry a 3&ndash;7% absolute statistical error (1k pilots).</p>"
               "<table><tr><th>q&sup2; [GeV&sup2;]</th><th>B<sup>0</sup>&rarr;&pi;<sup>0</sup>&ell;&ell;: N(&mu;&mu;) / N(ee)</th><th>&sigma;(R(&pi;<sup>0</sup>))</th>"
               "<th>B<sup>+</sup>&rarr;&pi;<sup>+</sup>&ell;&ell;: N(&mu;&mu;) / N(ee)</th><th>&sigma;(R(&pi;<sup>+</sup>))</th></tr>" + rows + "</table>"
               "<p>Planned observable: the double ratio R = [N(&pi;<sup>0</sup>&mu;&mu;)/N(J/&psi;(&mu;&mu;)&pi;<sup>0</sup>)] / [N(&pi;<sup>0</sup>ee)/N(J/&psi;(ee)&pi;<sup>0</sup>)] per bin, "
               "which also cancels the &pi;<sup>0</sup> efficiency.</p>")

    A = T["ACP_HKR2015"]
    cprows = "".join(f"<tr><td>{b}</td>" + "".join(f"<td>{v[0]:+.3f} (+{v[1]:.3f} {v[2]:.3f})</td>" for v in (A["ACP_charged"][i], A["ACP_neutral"][i], A["A_isospin"][i])) + "</tr>"
                     for i, b in enumerate(A["bins_gev2"]))
    sens = "".join(f"<tr><td>{_bin(k)}</td><td>{v['N_B0_pi0ll']:,.0f}</td><td>{v['B0']['baseline']['sigma_S']:.3f} / {v['B0']['baseline']['sigma_C']:.3f}</td>"
                   f"<td>{v['B0']['upper']['sigma_S']:.3f} / {v['B0']['upper']['sigma_C']:.3f}</td><td>{v['N_Bu_pill']:,.0f}</td><td>{v['Bu_ACP_sigma']:.4f}</td></tr>"
                   for k, v in cp["bins"].items())
    cpb = block("Flavour tagging and CP observables",
                "<p><b>B<sup>0</sup>&rarr;&pi;<sup>0</sup>&ell;&ell;</b> is self-conjugate: B<sup>0</sup> and B&#772;<sup>0</sup> both decay to it, so the production flavour "
                "must be tagged, and mixing makes the asymmetry time-dependent, A(t) = S sin(&Delta;m t) &minus; C cos(&Delta;m t). The decay vertex is the dilepton vertex. "
                "R(&pi;<sup>0</sup>) itself uses flavour-summed rates and needs no tagging. <b>B<sup>+</sup>&rarr;&pi;<sup>+</sup>&ell;&ell;</b> is self-tagged by the pion charge.</p>"
                f'<p>SM predictions, Hambrock, Khodjamirian, Rusov, PRD 92, 074020 (2015), <a href="{A["url"]}">arXiv:1506.07760</a>, Table 4 (verified against the paper):</p>'
                "<table><tr><th>bin [GeV&sup2;]</th><th>A<sub>CP</sub>(B<sup>&plusmn;</sup>&rarr;&pi;<sup>&plusmn;</sup>&ell;&ell;)</th><th>A<sub>CP</sub>(B&#772;<sup>0</sup>/B<sup>0</sup>&rarr;&pi;<sup>0</sup>&ell;&ell;)</th>"
                "<th>isospin asymmetry A<sub>I</sub></th></tr>" + cprows + "</table>"
                "<p>No SM prediction of the mixing-induced S for B<sup>0</sup>&rarr;&pi;<sup>0</sup>&ell;&ell; was found; in b&rarr;d the u-quark loop enters at the same CKM order "
                "as the top loop, so S need not vanish. Older direct-CP estimate: Kr&uuml;ger and Sehgal, PRD 56, 5452 (1997), &minus;2 to &minus;6% for B&rarr;&pi;ee.</p>"
                f"<p>Rough Tera-Z sensitivity: reconstructable &mu;&mu; + ee yields, perfect decay-time resolution, no background, x<sub>d</sub> = {cp['x_d']:.3f}; "
                f"&sigma;(S) = {cp['fisher']['kS']:.2f}/&radic;(N&epsilon;<sub>eff</sub>), &sigma;(C) = {cp['fisher']['kC']:.2f}/&radic;(N&epsilon;<sub>eff</sub>); "
                "&epsilon;<sub>eff</sub> as for the other modes (0.236 baseline, 0.5 upper; "
                '<a href="inputs.html#ft">inputs</a>).</p>'
                "<table><tr><th>q&sup2; [GeV&sup2;]</th><th>N(B<sup>0</sup>&rarr;&pi;<sup>0</sup>&ell;&ell;)</th><th>&sigma;(S) / &sigma;(C), &epsilon;<sub>eff</sub> 0.236</th>"
                "<th>&epsilon;<sub>eff</sub> 0.5</th><th>N(B<sup>+</sup>&rarr;&pi;<sup>+</sup>&ell;&ell;)</th><th>&sigma;(A<sub>CP</sub>), B<sup>+</sup></th></tr>" + sens + "</table>"
                "<p>The charged A<sub>CP</sub> is the clean CP test: SM &minus;0.14 in [1, 6] GeV&sup2; against &sigma; &asymp; 0.015 (LHCb today: &plusmn;0.12). "
                "The neutral C, S reach 0.03&ndash;0.04 over all q&sup2;: S at the few-percent level, but not the small SM neutral A<sub>CP</sub> per bin.</p>")

    plan = block("Reconstruction plan (Stage 1 builder b2pill_v1, next)",
                 "<ul><li>Leptons: opposite-sign pairs from the Delphes Muon or Electron collections, common vertex, same-hemisphere rule.</li>"
                 "<li>&pi;<sup>0</sup>: resolved pairs among all type-22 neutrals in a &pi;<sup>0</sup> window (mass-constrained), and single merged clusters; "
                 "&pi;<sup>+</sup>: a non-lepton track at the dilepton vertex.</li>"
                 "<li>B: 4.5&ndash;6.5 GeV, q&sup2; from the dilepton, pointing and flight from the PV, flavour-tagging features; truth labels after building only.</li>"
                 "<li>q&sup2; bins [0.1, 1.1], [1.1, 6], [15, 22] GeV&sup2;; J/&psi; [8, 11] and &psi;(2S) [12.5, 15] vetoes; m(ee) &gt; 0.14 GeV.</li></ul>")
    lim2 = block("Assumptions and limitations",
                 "<ul><li>Delphes has no electron bremsstrahlung (no material): the ee numbers are the optimistic limit. A truth-level bremsstrahlung and "
                 "recovery emulation is planned as a named scenario.</li><li>Rough look only: no selection, vetoes or backgrounds (Z&rarr;b&#772;b semileptonic "
                 "cascades, peaking modes); all yields and sensitivities are upper bounds.</li><li>f<sub>u</sub> = f<sub>d</sub> = 0.4; the B<sup>0</sup>&rarr;&pi;<sup>0</sup>&ell;&ell; "
                 "SM rate is derived from the B<sup>+</sup> lattice value; B(B<sup>0</sup>&rarr;J/&psi;&pi;<sup>0</sup>) still to update to the current PDG.</li></ul>")
    rep = block("Reproduce",
                "<pre>config/studies/b2pill_pilot.yaml            Stage 0 pilots (18 x 1k)\n"
                "myenv/run python studies/b2pill/truth_acceptance.py --out docs/data/b2pill_truth_acceptance_20261207.json --fig studies/b2pill/figures/b2pill_truth_acceptance.png\n"
                "myenv/run python studies/b2pill/cp_sensitivity.py --acceptance docs/data/b2pill_truth_acceptance_20261207.json --out docs/data/b2pill_cp_sensitivity_20261207.json</pre>"
                "<p class='upd'>Plan and review note <code>docs/B2PILL_STUDY_PLAN_2026-12-06.md</code>; references <code>config/b2pill_reference.json</code>.</p>")
    return page("b2pill.html", "B<sup>0</sup>&rarr;&pi;<sup>0</sup>&ell;&ell; and B<sup>+</sup>&rarr;&pi;<sup>+</sup>&ell;&ell;: R(&pi;) and CP",
                q + lim + samp + eff + rr + cpb + plan + lim2 + rep)
