"""FCC-ee B+ -> l+ nu gamma channel page from frozen pilot and full inclusive-fit results."""

FILENAME = 'bplus_lnugamma.html'
TITLE = 'B<sup>+</sup>&rarr;&ell;<sup>+</sup>&nu;&gamma;'
SNAPSHOT = 'bplus_lnugamma_pilot_20261213.json'
FIGURE = 'bplus_lnugamma_mass_shapes_20261213.png'
FIT_SNAPSHOT = 'bplus_lnugamma_final_fit_4360_20261213.json'
FIT_FIGURE = 'bplus_lnugamma_fit_inputs_4360_20261213.png'
CALO_SNAPSHOT = 'bplus_lnugamma_calo_scan_20261213.json'
CALO_FIGURE = 'bplus_lnugamma_calo_scan_20261213.png'
RECO_SNAPSHOT = 'bplus_lnugamma_reco_detector_20261213.json'
RECO_FIGURE = 'bplus_lnugamma_reco_detector_20261213.png'
DIFF_E_SNAPSHOT = 'bplus_lnugamma_differential_e_20261213.json'
DIFF_MU_SNAPSHOT = 'bplus_lnugamma_differential_mu_20261213.json'
DIFF_E_FIGURE = 'bplus_lnugamma_differential_e_20261213.png'
DIFF_MU_FIGURE = 'bplus_lnugamma_differential_mu_20261213.png'
GLOBAL_SNAPSHOT = 'bplus_lnugamma_global_lcda_20261213.json'
GLOBAL_FIGURE = 'bplus_lnugamma_global_lcda_20261213.png'
STABILITY_SNAPSHOT = 'bplus_lnugamma_binning_unbinned_20261213.json'
STABILITY_FIGURE = 'bplus_lnugamma_binning_unbinned_20261213.png'
LARGE_STABILITY_SNAPSHOT = 'bplus_lnugamma_binning_larger_20261213.json'
LARGE_STABILITY_FIGURE = 'bplus_lnugamma_binning_larger_20261213.png'
TOY_SNAPSHOT = 'bplus_lnugamma_toy_fit_20261224.json'
TOY_FIGURE = 'bplus_lnugamma_toy_fit_20261224.png'
TAGGED_SNAPSHOT = 'bplus_lnugamma_tagged_missing_mass_20261213.json'
TAGGED_FIGURE = 'bplus_lnugamma_tagged_missing_mass_20261213.png'
FEI_FULL_SNAPSHOT = 'bplus_lnugamma_fei_full_20261214.json'
CONTROL_SNAPSHOT = 'bplus_lnugamma_control_regions_4360_20261213.json'
EXCLUSIVE_SNAPSHOT = 'bplus_lnugamma_exclusive_highstat_20261224.json'
EXCLUSIVE_FIGURE = 'bplus_lnugamma_exclusive_highstat_scores_20261224.png'
COMBINED_SNAPSHOT = 'bplus_lnugamma_combined_fit_20261224.json'


def page_html(h, repo):
    page, block, img, load = (h[k] for k in ('page', 'block', 'img', 'load'))
    pilot = load(repo/'docs/data'/SNAPSHOT)
    fit = load(repo/'docs/data'/FIT_SNAPSHOT)
    control = load(repo/'docs/data'/CONTROL_SNAPSHOT)
    exclusive = load(repo/'docs/data'/EXCLUSIVE_SNAPSHOT)
    combined = load(repo/'docs/data'/COMBINED_SNAPSHOT)
    calo = load(repo/'docs/data'/CALO_SNAPSHOT)
    reco = load(repo/'docs/data'/RECO_SNAPSHOT)
    diff_e = load(repo/'docs/data'/DIFF_E_SNAPSHOT)
    diff_mu = load(repo/'docs/data'/DIFF_MU_SNAPSHOT)
    globalfit = load(repo/'docs/data'/GLOBAL_SNAPSHOT)
    stability = load(repo/'docs/data'/STABILITY_SNAPSHOT)
    large = load(repo/'docs/data'/LARGE_STABILITY_SNAPSHOT)
    toy = load(repo/'docs/data'/TOY_SNAPSHOT)
    tagged = load(repo/'docs/data'/TAGGED_SNAPSHOT)
    fei_full = load(repo/'docs/data'/FEI_FULL_SNAPSHOT)
    d = pilot['denominators']
    cut = pilot['bdt_threshold']
    channels = (('e', 'Electron'), ('mu', 'Muon'))
    body = block('Question', '<p>Can FCC-ee measure the hard-photon branching fractions of '
                 'B<sup>+</sup>&rarr;e<sup>+</sup>&nu;&gamma; and B<sup>+</sup>&rarr;&mu;<sup>+</sup>&nu;&gamma; '
                 'at the Z pole and eventually constrain their spectra? Charge conjugates are included. '
                 'The rate and spectrum depend on the inverse LCDA moment &lambda;<sub>Bu</sub> and |V<sub>ub</sub>|; '
                 'a future joint interpretation can use the <a href="b2gg_study.html">neutral diphoton study</a> and lattice inputs.</p>'
                 '<p class="warn"><b>Feasibility study.</b> No observed branching-fraction or differential precision is claimed. The precision numbers below are expected Asimov/toy sensitivities.</p>'
                 '<p><a href="#interim-fit">Full inclusive fit and plots</a> &middot; '
                 '<a href="#control-regions">Neutral-tag control region</a> &middot; '
                 '<a href="#exclusive-backgrounds">Exclusive B<sup>+</sup> backgrounds</a> &middot; '
                 '<a href="#combined-fit">Combined fit</a> &middot; '
                 '<a href="#tagged-missing-mass">Tagged missing mass</a> &middot; '
                 '<a href="#fei-full-tag">Full exclusive FEI menu</a> &middot; '
                 '<a href="#expected-toy">Expected yields and toy fit</a> &middot; '
                 '<a href="#detector-sensitivity">Calorimeter comparison</a> &middot; '
                 '<a href="#detector-reco">Reconstructed response</a> &middot; '
                 '<a href="#differential">Differential migration</a> &middot; '
                 '<a href="#binning-stability">Binning and unbinned check</a> &middot; '
                 '<a href="#larger-sample-freeze">Larger sample and freeze</a> &middot; '
                 '<a href="#fit-freeze">Fit decision and measurability</a> &middot; '
                 '<a href="#global-lcda">Global LCDA fit</a> &middot; '
                 '<a href="#phenomenology">Connection to diphoton decays</a></p>')
    body += block('Inputs', f'<p>Signal: {d["e_input"]:,} electron and {d["mu_input"]:,} muon independent EvtGen '
                  'phase-space decays with IDEA Delphes. The generator-level fiducial definition is '
                  f'<i>E</i><sub>&gamma;</sub><sup>*</sup> &gt; 1 GeV in the B rest frame '
                  f'({d["e_fiducial"]:,} and {d["mu_fiducial"]:,} decays). The pilot background uses '
                  f'{d["central_input"]:,} independent Winter2023 IDEA Z&rarr;bb&#772; events.</p>'
                  '<p>The pilot weights the phase-space events to a finite-lepton-mass, single-real-photon model '
                  'following <a href="https://arxiv.org/abs/1804.04962">Beneke et al.</a> and '
                  '<a href="https://arxiv.org/abs/2012.02120">the finite-mass Dalitz kernels</a>. '
                  f'For illustration it uses &lambda;<sub>Bu</sub> = {pilot["theory"]["e"]["lambda_B_1gev"]:.2f} GeV, '
                  f'&asymp; {pilot["theory"]["e"]["partial_br_common_support"]*1e6:.2f}&times;10<sup>&minus;6</sup> '
                  'fiducial branching fraction per flavour, '
                  f'{pilot["zbb_exposure"]:.0e} Z&rarr;bb&#772; events, and an assumed '
                  f'{pilot["fu_assumption"]:.0%} charged-B fraction per b hadron. '
                  'The benchmark is not a measurement or a full theory uncertainty assessment.</p>')
    body += block('Method', '<ol><li>Build a lepton and photon in the same thrust hemisphere. Rank candidates '
                  'with a BDT trained on reconstructed observables and keep the highest score per event. '
                  'Truth is used only after selection for validation and background classification.</li>'
                  '<li>Use signed thrust as the B-direction estimate. Fit '
                  '<i>m</i><sub>corr</sub> = &radic;(<i>m</i><sub>&ell;&gamma;</sub><sup>2</sup> + '
                  '<i>p</i><sub>&perp;</sub><sup>2</sup>) + <i>p</i><sub>&perp;</sub>, with the transverse momentum '
                  'measured relative to thrust. Keep events without a physical mass-constrained neutrino solution.</li>'
                  '<li>Tag the candidate if a second photon in its hemisphere has laboratory energy at least '
                  '500 MeV and the diphoton invariant mass falls in the &pi;<sup>0</sup> or &eta; window. '
                  'Keep the tagged events as a mixed control region, separate from the veto-pass sample.</li></ol>')
    cells = []
    for ch, label in channels:
        broad, narrow = pilot['regions'][ch]
        cells.append(f'<tr><th scope="row">{label}</th><td>{broad["signal_mc"]}/{d[ch+"_fiducial"]}</td>'
                     f'<td>{broad["central_mc"]}</td><td>{broad["signal_fraction"]:.2%}</td>'
                     f'<td>{narrow["signal_fraction"]:.2%}</td></tr>')
    bg = pilot['tight_background']
    body += block('Results: independent pilot', f'<p>At the frozen tight score (&ge; {cut:.6f}) and after the neutral veto:</p>'
                  '<div style="overflow-x:auto"><table><thead><tr><th scope="col">Channel</th><th scope="col">Correct signal / fiducial MC</th>'
                  '<th scope="col">Central MC</th><th scope="col">Signal fraction, full mass range</th>'
                  '<th scope="col">Signal fraction, 4.8&ndash;5.6 GeV</th></tr></thead><tbody>'
                  + ''.join(cells) + '</tbody></table></div>'
                  f'<p>{bg["same_B_pi0"]} selected photons come from same-B &pi;<sup>0</sup> daughters and '
                  f'{bg["b_jet_fragmentation"]} from b-jet fragmentation. There are only '
                  f'{sum(pilot["regions"][ch][1]["central_mc"] for ch,_ in channels)} central events in the illustrative mass band. '
                  'These fractions depend on the benchmark rate; the pilot does not resolve the rare background tail precisely.</p>'
                  + img('plots/bplus_lnugamma/'+FIGURE, 'Visible and corrected-mass shapes after the 500 MeV veto, before the tight BDT cut. Curves are normalized to unit area; they do not show physical S/B.'))
    band = fit['tight_band']
    stat = fit['expected_sigma_mu']['fixed_mc']
    finite = fit['expected_sigma_mu']['finite_central_mc']
    body += block('Full inclusive corrected-mass fit',
                  f'<p>This snapshot uses {fit["processed"]:,} verified inclusive Z&rarr;bb&#772; events '
                  f'from {fit["job_coverage"][0]:,} of {fit["job_coverage"][1]:,} planned files, '
                  f'{100*fit["coverage_fraction_of_usable"]:.2f}% of the usable sample. '
                  f'{fit["excluded_unusable_count"]} failed source files lacking required EDM4hep metadata are excluded. '
                  'All usable inputs are included. '
                  'No observed data are fitted: the Asimov sample uses the expected count in each bin.</p>'
                  + img('plots/bplus_lnugamma/'+FIT_FIGURE, 'Expected veto-pass yields at the benchmark exposure, from 436.0 million verified Z->bb events. Left: corrected-mass bins at the tight score. Right: BDT-score bins in the 4.8-5.6 GeV mass band. Stacks show inclusive background components; dots show fiducial signal. The vertical axes are logarithmic.')
                  + f'<p>In the tight mass band, signal fractions are {band["e"]["signal_fraction"]:.2%} (electron) and '
                  f'{band["mu"]["signal_fraction"]:.2%} (muon). Neutral mesons from the same B dominate the background '
                  'in this band; this includes both direct neutral semileptonic decays and charm chains. '
                  'The fit uses the full mass range in several score bins and also includes the neutral-tagged control.</p>'
                  f'<p>If background shapes are taken as exact, the local signal-rate errors are {stat[0]:.1%} and {stat[1]:.1%}. '
                  f'Allowing the total background in each bin to vary with its actual MC count increases these errors to '
                  f'{finite[0]:.0%} and {finite[1]:.0%}. This comparison shows the cost of estimating a sub-percent signal '
                  'against finite background templates. These are local errors at the benchmark, not confidence intervals '
                  'or a final sensitivity. The finite-MC variant holds component fractions fixed within each bin; '
                  'calibrated shape and veto-transfer constraints would change the result.</p>', 'interim-fit')
    rows = []
    for ch, label in channels:
        for region, region_label in (('pass', 'Veto pass'), ('neutral_tag', 'Neutral tag')):
            v = control['channels'][ch][region]
            c = v['background_by_component']
            rows.append(f'<tr><th scope="row">{label}</th><td>{region_label}</td>'
                        f'<td>{v["signal"]:,.0f}</td>'
                        f'<td>{c["same_B_neutral"]/1e6:.2f}</td>'
                        f'<td>{c["fragmentation"]/1e6:.2f}</td>'
                        f'<td>{c["other_central"]/1e6:.2f}</td>'
                        f'<td>{v["background_total"]/1e6:.2f}</td>'
                        f'<td>{100*v["signal_fraction"]:.2f}%</td></tr>')
    transfer = control['transfer_neutral_tag_over_pass']
    body += block('Neutral-tag control region',
                  f'<p>The same tight band (&ge; {control["score_min"]:.6f}, 4.8&ndash;5.6 GeV) in the '
                  f'500 MeV neutral-tag sample is a pure-background control in the current signal MC: '
                  f'no selected signal candidate survives there. Its expected total background is '
                  f'{100*transfer["e"]["background"]:.1f}% (electron) and '
                  f'{100*transfer["mu"]["background"]:.1f}% (muon) of the veto-pass sample. '
                  f'Same-B neutral mesons are {100*control["channels"]["e"]["pass"]["background_by_component"]["same_B_neutral"]/control["channels"]["e"]["pass"]["background_total"]:.0f}% '
                  'of the electron pass background and dominate the control as well. The fit uses the control '
                  'to constrain the background normalization and transfer; it is not a signal-shape estimate. '
                  'No observed data are used.</p>'
                  '<div style="overflow-x:auto"><table><thead><tr><th scope="col">Channel</th><th scope="col">Region</th>'
                  '<th scope="col">Signal</th><th scope="col">Same-B neutral [M]</th><th scope="col">Fragmentation [M]</th>'
                  '<th scope="col">Other Zbb [M]</th><th scope="col">Total bkg [M]</th><th scope="col">S/(S+B)</th>'
                  '</tr></thead><tbody>' + ''.join(rows) + '</tbody></table></div>'
                  f'<p>Frozen table: <a href="data/{CONTROL_SNAPSHOT}">control-region summary</a>.</p>', 'control-regions')
    ex = exclusive['samples']
    exrows = []
    for key, label in (('bplus2pi0lnu', '&pi;<sup>0</sup>&ell;&nu;'),
                       ('bplus2etalnu', '&eta;&ell;&nu;'),
                       ('bplus2d0lnu', 'D<sup>0</sup>&ell;&nu;'),
                       ('bplus2dst0lnu', 'D<sup>*0</sup>&ell;&nu;')):
        m = ex[key]
        expected = '0' if m['zero_selected'] else f'{m["expected_yield"]/1e6:.2f}M'
        upper = (f'{m["upper95"]/1e6:.2f}M' if m['upper95'] >= 1e6
                 else f'{m["upper95"]/1e3:.0f}k')
        exrows.append(f'<tr><th scope="row">{label}</th><td>{m["bf"]:.2e}</td>'
                      f'<td>{m["tight_counts"]}/{m["generated"]:,}</td><td>{expected}</td>'
                      f'<td>&lt; {upper}</td></tr>')
    body += block('Exclusive B<sup>+</sup> semileptonic backgrounds',
                  '<p>The Z&rarr;bb&#772; fit above contains only inclusive Z backgrounds. '
                  'The four largest exclusive B<sup>+</sup> semileptonic sources now use high-statistics '
                  'forced samples: 50k each for &pi;<sup>0</sup>/&eta; and 100k each for D<sup>0</sup>/D<sup>*0</sup>. '
                  'The frozen 500 MeV veto and charged BDT are applied. Expected yields use '
                  'N(B<sup>+</sup>) = 7.2&times;10<sup>11</sup> and PDG lepton-summed branching fractions; the '
                  'forced samples generate e and &mu; 1:1, so this is an equal-flavour normalisation scenario.</p>'
                  '<div style="overflow-x:auto"><table><thead><tr><th scope="col">Mode</th>'
                  '<th scope="col">PDG BF</th><th scope="col">Tight pass / generated</th>'
                  '<th scope="col">Expected, tight band</th><th scope="col">95% upper</th></tr></thead><tbody>'
                  + ''.join(exrows) + '</tbody></table></div>'
                  + img('plots/bplus_lnugamma/'+EXCLUSIVE_FIGURE,
                        'High-statistics selected events in 4.8-5.6 GeV versus the charged BDT threshold for pi0, eta, D0 and D*0 semileptonic backgrounds. The vertical line is the frozen tight score.')
                  + f'<p><b>Result.</b> &pi;<sup>0</sup>&ell;&nu; and &eta;&ell;&nu; contribute about '
                  f'{ex["bplus2pi0lnu"]["expected_yield"]:,.0f} and {ex["bplus2etalnu"]["expected_yield"]:,.0f} expected events, respectively. '
                  'D<sup>0</sup>&ell;&nu; is not negligible: 5 tight events in 100k give '
                  '7.96&times;10<sup>5</sup> expected events, about 7.8% of the 1.0&times;10<sup>7</sup> '
                  'Z&rarr;bb&#772; background. D<sup>*0</sup>&ell;&nu; has one tight event; its one-sided '
                  f'95% upper bound is {ex["bplus2dst0lnu"]["upper95"]/1e6:.2f} million events. ' 'The earlier 1k &rho;<sup>0</sup>/&omega; '
                  'bounds are 3.4&times;10<sup>5</sup> and 2.6&times;10<sup>5</sup>. '
                  'D<sup>0</sup> and D<sup>*0</sup> are not summed: D<sup>*0</sup>&rarr;D<sup>0</sup>&pi;<sup>0</sup>/&gamma; '
                  'feed-down overlaps the exclusive D<sup>0</sup> sample.</p>'
                  '<p><b>Not yet included.</b> B<sup>+</sup>&rarr;&tau;<sup>+</sup>&nu;, nonresonant '
                  'B<sup>+</sup>&rarr;&pi;<sup>+</sup>&pi;<sup>-</sup>&ell;<sup>+</sup>&nu;, D<sup>**</sup> '
                  'and D<sup>(*)</sup>&pi;&ell;&nu; feed-down, and the inclusive charmless semileptonic '
                  'continuum need dedicated production. D<sup>*0</sup> has one tight event, too few for a shape, and is kept '
                  'as an upper bound; D<sup>0</sup> enters the combined fit with its measured 100k shape and '
                  'a 50% normalisation constraint.</p>'
                  '<p><b>Corrected on 24 December 2026.</b> The templates now rank candidates exactly as the central '
                  'Z&rarr;bb&#772; sample does: one candidate per event, chosen before the other cuts. Before, extra cuts '
                  'were applied and one event could enter twice. The &pi;<sup>0</sup> and &eta; yields doubled.</p>'
                  f'<p>Frozen inventory: <a href="data/{EXCLUSIVE_SNAPSHOT}">high-statistics summary</a>. '
                  'Production: <code>config/studies/bplus_lnugamma_exclusive_background_highstat.yaml</code>; '
                  'the 1k pilot remains <code>config/studies/bplus_lnugamma_exclusive_background_1k.yaml</code>.</p>',
                  'exclusive-backgrounds')
    no = combined['no_exclusive']
    wi = combined['with_exclusive']
    rows = []
    for key, label in (('no_exclusive', 'Zbb only'), ('with_exclusive', 'Zbb + &pi;<sup>0</sup>/&eta; + D<sup>0</sup>')):
        c = combined[key]
        rows.append(f'<tr><th scope="row">{label}</th>'
                    f'<td>{100*c["fixed_mc"]["sigma_mu"][0]:.2f}%</td>'
                    f'<td>{100*c["fixed_mc"]["sigma_mu"][1]:.2f}%</td>'
                    f'<td>{100*c["finite_zbb_mc"]["sigma_mu"][0]:.0f}%</td>'
                    f'<td>{100*c["finite_zbb_mc"]["sigma_mu"][1]:.0f}%</td></tr>')
    body += block('Simultaneous fit with exclusive backgrounds',
                  f'<p>This is a separate binned Asimov fit in the native '
                  f'{combined["bins_native"][0]}&times;{combined["bins_native"][1]} corrected-mass and BDT bins, '
                  f'using {combined["central_processed"]/1e6:.0f} million Z&rarr;bb&#772; events. It contains the two '
                  'signal rates, the three Zbb background scales per lepton flavour, and the high-statistics '
                  '&pi;<sup>0</sup>/&eta;/D<sup>0</sup> components. The &pi;<sup>0</sup> and &eta; normalisations '
                  f'carry {100*combined["exclusive_constraints"]["pi0_e"]:.0f}% and '
                  f'{100*combined["exclusive_constraints"]["eta_e"]:.0f}% Gaussian constraints; D<sup>0</sup> carries '
                  f'{100*combined["exclusive_constraints"]["D0_e"]:.0f}%. D<sup>*0</sup> has one tight event and '
                  'is kept as a separate upper bound, not inserted with an invented template.</p>'
                  '<div style="overflow-x:auto"><table><thead><tr><th scope="col">Components</th>'
                  '<th scope="col">&sigma;(&mu;<sub>e</sub>), fixed MC</th>'
                  '<th scope="col">&sigma;(&mu;<sub>&mu;</sub>), fixed MC</th>'
                  '<th scope="col">&sigma;(&mu;<sub>e</sub>), finite Zbb MC</th>'
                  '<th scope="col">&sigma;(&mu;<sub>&mu;</sub>), finite Zbb MC</th>'
                  '</tr></thead><tbody>' + ''.join(rows) + '</tbody></table></div>'
                  '<p><b>Result.</b> Adding the exclusive components changes the fixed-MC local signal-rate errors '
                  f'from {100*no["fixed_mc"]["sigma_mu"][0]:.2f}% to {100*wi["fixed_mc"]["sigma_mu"][0]:.2f}% '
                  f'(electron) and from {100*no["fixed_mc"]["sigma_mu"][1]:.2f}% to '
                  f'{100*wi["fixed_mc"]["sigma_mu"][1]:.2f}% (muon). The finite-Zbb-MC variant is essentially '
                  'unchanged because the central Zbb template statistics dominate it. This native-bin fit is not '
                  'the frozen 62-bin result: it is a named combined-background scenario, not a replacement. '
                  f'A non-unity injection closure recovers all 14 fitted parameters to within {100*combined["numerical_injection"]["max_abs_deviation"]:.2f}%.</p>'
                  f'<p>Asimov expectation, not observed data. Frozen summary: '
                  f'<a href="data/{COMBINED_SNAPSHOT}">combined-fit summary</a>. D<sup>*0</sup> upper bound: '
                  f'{combined["exclusive_yields"]["bplus2dst0lnu"]["upper95"]/1e6:.2f}M expected events.</p>',
                  'combined-fit')
    expected_rows = []
    for ch, label in channels:
        band = fit['tight_band'][ch]
        sig_full = toy['expected_signal_yield'][ch]
        bkg_full = toy['expected_background_yield'][ch]
        expected_rows.append(
            f'<tr><th scope="row">{label}</th><td>{sig_full:,.0f}</td>'
            f'<td>{bkg_full:.3e}</td><td>{sig_full/bkg_full:.2e}</td>'
            f'<td>{band["signal"]:,.0f}</td><td>{band["central"]:.3e}</td>'
            f'<td>{100*band["signal_fraction"]:.2f}%</td></tr>')
    fixed = combined['with_exclusive']['fixed_mc']['sigma_mu']
    finite = combined['with_exclusive']['finite_zbb_mc']['sigma_mu']
    rt = toy['representative_toy']
    pulls = toy['pull']
    toy_rows = []
    for ch, label in channels:
        toy_rows.append(
            f'<tr><th scope="row">{label}</th>'
            f'<td>{rt["signal_strength"][ch]:.3f} &plusmn; {rt["signal_strength_error"][ch]:.3f}</td>'
            f'<td>{rt["signal_yield"][ch]:,.0f}</td>'
            f'<td>{rt["expected_signal_yield"][ch]:,.0f}</td>'
            f'<td>{pulls[ch+"_mean"]:+.2f}</td><td>{pulls[ch+"_std"]:.2f}</td></tr>')
    body += block('Expected yields and toy fit',
                  '<p>This is the explicit expected-count and toy-fit check for the 14-parameter '
                  'simultaneous fit. All numbers are from the frozen full 4,360-file Z&rarr;bb&#772; '
                  'sample, the 100k forced signal and the high-statistics exclusive templates. '
                  'The toy is a Poisson draw from those expected yields; it is not observed data.</p>'
                  '<div style="overflow-x:auto"><table><thead><tr><th scope="col">Channel</th>'
                  '<th scope="col">Full signal</th><th scope="col">Full Zbb + exclusive bkg</th>'
                  '<th scope="col">Full S/B</th><th scope="col">Signal in tight band</th>'
                  '<th scope="col">Tight-band bkg</th><th scope="col">Tight-band S/(S+B)</th>'
                  '</tr></thead><tbody>' + ''.join(expected_rows) + '</tbody></table></div>'
                  '<p>The tight band is 4.8&ndash;5.6 GeV at the frozen score. The full integrated '
                  f'signal is {sum(toy["expected_signal_yield"].values()):,.0f} events; the full '
                  f'background is {sum(toy["expected_background_yield"].values()):.3e} events. '
                  'The signal is therefore a tiny fraction of the inclusive Zbb yield, and the fit '
                  'must rely on the shape and the high-BDT region.</p>'
                  + img('plots/bplus_lnugamma/'+TOY_FIGURE,
                        'Representative Poisson toy and the frozen 14-parameter fit. Top: corrected-mass projection at the tight BDT for electrons and muons; the orange signal is multiplied by 20 so it is visible, while the gray stack is Zbb plus exclusive background. Points are one Poisson toy. Bottom: pulls of the fitted signal strengths over 1,000 toys. This is a closure illustration, not an observed result or a discovery.')
                  + '<div style="overflow-x:auto"><table><thead><tr><th scope="col">Channel</th>'
                  '<th scope="col">Fitted strength</th><th scope="col">Fitted signal</th>'
                  '<th scope="col">Expected signal</th><th scope="col">Pull mean</th>'
                  '<th scope="col">Pull width</th></tr></thead><tbody>'
                  + ''.join(toy_rows) + '</tbody></table></div>'
                  f'<p><b>Expected precision.</b> The frozen Asimov covariance gives '
                  f'{100*fixed[0]:.2f}% (electron) and {100*fixed[1]:.2f}% (muon) on the signal '
                  'strength when the template shapes and normalisations are fixed. Allowing the '
                  'total Zbb background to fluctuate with its finite MC count gives '
                  f'{100*finite[0]:.0f}% and {100*finite[1]:.0f}%; this is the realistic current-MC '
                  'result and it is not a measurement. The toy fit gives '
                  f'the same errors, and its pull widths are {pulls["e_std"]:.2f} and {pulls["mu_std"]:.2f}. '
                  '(Before 24 December 2026 the widths were 0.40 and 0.35: the errors were too large by &radic;2, the constraint '
                  'terms did not fluctuate and the minimiser stopped early.)</p>'
                  '<p><b>Can it be measured?</b> With fixed/decorrelated background templates, the '
                  'benchmark precision is 2&ndash;3% per lepton flavour at Tera-Z. With the present '
                  'finite Zbb MC and no data-driven background constraint, the same fit gives '
                  'O(100%) errors. The channel is therefore not a standalone discovery: the tight-band '
                  'S/(S+B) is below 1%, and a real measurement requires a data-driven background '
                  'normalisation or a substantially larger/controlled Zbb template. No observed limit '
                  'is quoted.</p>'
                  f'<p>Toy summary: <a href="data/{TOY_SNAPSHOT}">toy-fit JSON</a>. '
                  'Reproduce with <code>toy_fit_charged.py</code>; Poisson toys, seed '
                  f'{toy["seed"]}, {toy["toys"]} toys, {toy["bins"]} populated native bins.</p>',
                  'expected-toy')
    he = tagged['hemisphere_tag']['signal_e']
    hm = tagged['hemisphere_tag']['signal_mu']
    hz = tagged['hemisphere_tag']['zbb']
    feb = tagged['fei_tag']['signal_e_best']
    fmb = tagged['fei_tag']['signal_mu_best']
    fet = tagged['fei_tag']['signal_e_truth']
    fmt = tagged['fei_tag']['signal_mu_truth']
    tight = tagged['fit_same_events']['bdt_0p9_float_background']
    loose = tagged['fit_same_events']['no_bdt_float_background']
    te, tm = tight['signal_e'], tight['signal_mu']
    le, lm = loose['signal_e'], loose['signal_mu']
    body += block('Tagged missing-mass cross-check (2026-12-13)',
                  '<p>The alternative to the corrected mass is to reconstruct the tag-side B and form '
                  '<i>p</i><sub>miss</sub> = <i>p</i><sub>Z</sub> &minus; <i>p</i><sub>tag</sub> '
                  '&minus; <i>p</i><sub>&ell;&gamma;</sub>. Two tag definitions were tested on the '
                  'same 10k forced signal per channel and 10k inclusive Z&rarr;bb&#772; events. '
                  'No truth is used to choose the tag in the analysis-like branch.</p>'
                  '<div class="warn"><b>Result: not yet a replacement for the corrected-mass fit.</b> '
                  'The FEI-like candidate is a <i>partial</i> B reconstruction even when truth-matched: '
                  f'the electron tag has truth-matched efficiency {100*fet["tag_fraction"]:.2f}% '
                  f'({fet["tagged_candidates"]}/{fet["base_candidates"]}), and its '
                  f'<i>m</i><sub>miss</sub> median is {fet["tag_miss_tagged"]["median"]:.1f} GeV, '
                  'not the neutrino peak. The 10k Z&rarr;bb&#772; sample has only '
                  f'{te["corrected_mass"]["n_background"]} events after the loose BDT &gt; 0.9 and '
                  'none at the frozen tight threshold, so a tagged fit at the frozen working point '
                  'is not statistically defined.</div>'
                  '<div style="overflow-x:auto"><table><thead><tr><th scope="col">Observable</th>'
                  '<th scope="col">Signal e</th><th scope="col">Signal &mu;</th><th scope="col">Z&rarr;bb&#772;</th>'
                  '</tr></thead><tbody>'
                  f'<tr><th scope="row">Selected candidates</th><td>{he["base_candidates"]}</td>'
                  f'<td>{hm["base_candidates"]}</td><td>{hz["base_candidates"]}</td></tr>'
                  f'<tr><th scope="row"><i>m</i><sub>corr</sub> median [GeV]</th>'
                  f'<td>{he["m_corr_base"]["median"]:.2f}</td><td>{hm["m_corr_base"]["median"]:.2f}</td>'
                  f'<td>{hz["m_corr_base"]["median"]:.2f}</td></tr>'
                  f'<tr><th scope="row"><i>m</i><sub>miss</sub> median [GeV]</th>'
                  f'<td>{he["tag_miss_tagged"]["median"]:.2f}</td>'
                  f'<td>{hm["tag_miss_tagged"]["median"]:.2f}</td>'
                  f'<td>{hz["tag_miss_tagged"]["median"]:.2f}</td></tr>'
                  f'<tr><th scope="row"><i>m</i><sub>miss</sub> 68% half-width [GeV]</th>'
                  f'<td>{he["tag_miss_tagged"]["central68_half_width"]:.1f}</td>'
                  f'<td>{hm["tag_miss_tagged"]["central68_half_width"]:.1f}</td>'
                  f'<td>{hz["tag_miss_tagged"]["central68_half_width"]:.1f}</td></tr>'
                  f'<tr><th scope="row">FEI best tag fraction</th><td>{100*feb["tag_fraction"]:.1f}%</td>'
                  f'<td>{100*fmb["tag_fraction"]:.1f}%</td><td>&mdash;</td></tr>'
                  '</tbody></table></div>'
                  + img('plots/bplus_lnugamma/'+TAGGED_FIGURE,
                        'Normalised corrected-mass (left) and opposite-hemisphere tagged missing-mass (right) for electrons (top) and muons (bottom), with the inclusive Z->bb background. The base selection is shown; the fit table applies the frozen BDT. The tag missing mass is broad and the Z->bb distribution is shifted, so the corrected mass remains the sharper signal observable.')
                  + '<p>The opposite-hemisphere tag is complete by construction but is not a B mass: it '
                  'contains the whole recoil and fragmentation system. Its signal peak is at '
                  f'{he["tag_miss_tagged"]["median"]:.1f} GeV with a {he["tag_miss_tagged"]["central68_half_width"]:.1f} GeV '
                  'core, versus a corrected-mass core of about 0.7 GeV.</p>'
                  '<div style="overflow-x:auto"><table><thead><tr><th scope="col">Same-event fit</th>'
                  '<th scope="col">&sigma;(&mu;<sub>e</sub>), corrected</th>'
                  '<th scope="col">&sigma;(&mu;<sub>e</sub>), tagged</th>'
                  '<th scope="col">&sigma;(&mu;<sub>&mu;</sub>), corrected</th>'
                  '<th scope="col">&sigma;(&mu;<sub>&mu;</sub>), tagged</th>'
                  '<th scope="col">S / Zbb events</th></tr></thead><tbody>'
                  f'<tr><th scope="row">BDT &gt; 0.9, background floated</th>'
                  f'<td>{100*te["corrected_mass"]["relative_error"]:.2f}%</td>'
                  f'<td>{100*te["tagged_missing_mass"]["relative_error"]:.2f}%</td>'
                  f'<td>{100*tm["corrected_mass"]["relative_error"]:.2f}%</td>'
                  f'<td>{100*tm["tagged_missing_mass"]["relative_error"]:.2f}%</td>'
                  f'<td>{te["corrected_mass"]["n_signal"]} / {te["corrected_mass"]["n_background"]}</td></tr>'
                  f'<tr><th scope="row">No BDT, background floated</th>'
                  f'<td>{100*le["corrected_mass"]["relative_error"]:.2f}%</td>'
                  f'<td>{100*le["tagged_missing_mass"]["relative_error"]:.2f}%</td>'
                  f'<td>{100*lm["corrected_mass"]["relative_error"]:.2f}%</td>'
                  f'<td>{100*lm["tagged_missing_mass"]["relative_error"]:.2f}%</td>'
                  f'<td>{le["corrected_mass"]["n_signal"]} / {le["corrected_mass"]["n_background"]}</td></tr>'
                  '</tbody></table></div>'
                  '<p>These are <b>shape comparisons on the same selected events</b>, with the Zbb '
                  'normalisation from the 10k sample and a floating background. They are not the '
                  'frozen precision. At BDT &gt; 0.9 both observables give about 3%; without the BDT '
                  'the tagged mass is worse (3.4&ndash;3.5% versus 3.1&ndash;3.2%). The frozen '
                  'full-statistics corrected-mass fit gives 3.26% (e) and 2.67% (&mu;) with fixed '
                  'MC shapes, and 148%/121% with finite Zbb MC. A true FEI tag and a much larger '
                  'Zbb sample are required before the missing-mass branch can be promoted; the '
                  'expanded exclusive menu tested below does not close it.</p>'
                  f'<p>Snapshot: <a href="data/{TAGGED_SNAPSHOT}">tagged-missing-mass JSON</a>. '
                  'Reproduce with <code>fei_tag_pilot.py</code>, <code>tagged_missing_mass.py</code> '
                  'and <code>tagged_missing_mass_fit.py</code> on the 10k tag-statistics sample.</p>',
                  'tagged-missing-mass')
    fs = fei_full['samples']
    order = (('zbb', 'Z&rarr;b&#772;b'), ('signal_e', 'Signal e'), ('signal_mu', 'Signal &mu;'))
    rows = []
    for key, label in order:
        x = fs[key]
        tag = x['tag_mass']
        mm = x['m_miss']
        mm_txt = ('&mdash;' if key == 'zbb' or not mm.get('n') else
                  f"{mm['median']:.1f} &plusmn; {mm['half68']:.1f}")
        tag_txt = ('&mdash;' if not tag.get('n') else
                   f"{tag['median']:.3f} &plusmn; {tag['half68']*1000:.0f} MeV")
        frac = x.get('complete_per_hadronic')
        frac_txt = '&mdash;' if frac is None else f"{100*frac:.2f}%"
        rows.append(
            f"<tr><td>{label}</td><td>{x['hadronic_bminus']:,}</td>"
            f"<td>{x['complete_events']}</td>"
            f"<td>{frac_txt}</td>"
            f"<td>{tag_txt}</td>"
            f"<td>{mm_txt}</td></tr>")
    body += block('Full exclusive FEI tag menu (2026-12-14)',
                  '<p>The 1k partial-tag pilot was extended to the dominant exclusive '
                  'B<sup>&minus;</sup> modes: D<sup>0</sup> &rarr; K&pi;, K&pi;&pi;<sup>0</sup>, '
                  'K&pi;&pi;&pi;, 4&pi;; D<sup>*0</sup>; a<sub>1</sub><sup>&minus;</sup>; '
                  'K<sup>*&minus;</sup>; and B<sup>&minus;</sup> &rarr; D<sup>0</sup>/D<sup>*0</sup> + '
                  '&pi;<sup>&minus;</sup>/&rho;<sup>&minus;</sup>/a<sub>1</sub><sup>&minus;</sup>/'
                  'K<sup>&minus;</sup>/K<sup>*&minus;</sup>. Candidate building is truth-blind; truth is '
                  'attached only for completeness, purity and closure labels. A tag is called '
                  '<i>complete</i> only when it contains every reconstructed particle associated to '
                  'the true B<sup>&minus;</sup>.</p>'
                  '<div style="overflow-x:auto"><table><thead><tr><th scope="col">sample (10k)</th>'
                  '<th scope="col">hadronic B<sup>&minus;</sup></th><th scope="col">complete tags</th>'
                  '<th scope="col">per hadronic B<sup>&minus;</sup></th>'
                  '<th scope="col">tag mass, median &plusmn; core</th>'
                  '<th scope="col">m<sub>miss</sub> median &plusmn; core [GeV]</th>'
                  '</tr></thead><tbody>' + ''.join(rows) + '</tbody></table></div>'
                  '<div class="warn"><b>Result: the full exclusive menu does not rescue the '
                  'missing-mass branch.</b> The Z&rarr;b&#772;b sample gives 0.69% complete tags '
                  'per hadronic B<sup>&minus;</sup> with a 42 MeV tag-mass core; the electron signal '
                  'sample gives 0.63%, and its few complete tags give m<sub>miss</sub> = 12&ndash;47 GeV, '
                  'not a neutrino peak. The tag mass closes, but the candidate still misses '
                  'neutral or soft tag-side particles, and the forced signal sample forces the '
                  'tag-side B<sup>&minus;</sup> to be radiative in most events. Use the Z&rarr;b&#772;b '
                  'sample for a physical tag-efficiency estimate; the signal numbers are a sample '
                  'artefact.</div>'
                  '<p>The complete-tag modes in Z&rarr;b&#772;b are '
                  + ', '.join(f"{k} {v}" for k, v in fs['zbb']['per_mode'].items()) +
                  '. The efficiency is at the low end of the 10<sup>&minus;3</sup>&ndash;10<sup>&minus;2</sup> '
                  'per B range expected for an exclusive tag at the Z pole, and the '
                  'missing-mass closure is not restored by adding these modes. A true FEI would '
                  'need hadron PID, vertexing, the missing D<sub>s</sub>/D<sup>**</sup> modes and '
                  'a much larger tag sample; the event-level missing mass remains the better '
                  'observable.</p>'
                  f'<p>Snapshot: <a href="data/{FEI_FULL_SNAPSHOT}">full-FEI summary JSON</a>. '
                  'Producer: <code>studies/bplus_lnugamma/fei_full_tag.py</code>; input manifest '
                  '<code>outputs/studies/bplus_lnugamma/fei_tag_pilot_tagstat_10k/manifest.json</code>. '
                  'The event-level CSV rows are kept in '
                  '<code>outputs/studies/bplus_lnugamma/fei_full_tag_10k_v2/</code>.</p>',
                  'fei-full-tag')
    mu = pilot['direction']['mu']
    body += block('Assumptions and limitations', '<p>The neutral veto cannot tag a lost or merged partner. '
                  'Calorimeter thresholds, two-shower resolution and photon pointing need separate detector validation. '
                  'Holding the measured muon and photon fixed while replacing thrust with the true B direction changes '
                  f'the veto-pass median corrected mass from {mu["thrust_mcorr_median"]:.2f} to {mu["true_axis_mcorr_median"]:.2f} GeV '
                  'before the tight score. This is a direction benchmark, not a full detector prediction. '
                  'The first fit excludes non-Zbb backgrounds; the high-statistics inventory gives '
                  '1.30&times;10<sup>5</sup> &pi;<sup>0</sup>&ell;&nu;, 2.82&times;10<sup>4</sup> &eta;&ell;&nu; '
                  'and 7.96&times;10<sup>5</sup> D<sup>0</sup>&ell;&nu; expected events, with '
                  'D<sup>*0</sup>&ell;&nu; bounded below 1.19&times;10<sup>6</sup>. The combined fit includes '
                  '&pi;<sup>0</sup>/&eta;/D<sup>0</sup> with measured shapes; D<sup>*0</sup> remains a limit. '
                  'The fit also excludes outside-fiducial feed-in, angular information and detector systematics.</p>')
    labels = (('idea_delphes', 'IDEA Delphes'), ('idea_crystal', 'IDEA crystal'),
              ('cld', 'CLD Si-W'), ('allegro', 'ALLEGRO'),
              ('grainita', 'GRAiNITA'), ('best', 'idealised best'))
    rows = []
    for key, label in labels:
        s = calo['signal'][key]
        p = calo['neutral']['pi0'][key]
        e = calo['neutral']['eta'][key]
        rows.append(f'<tr><th scope="row">{label}</th>'
                    f'<td>{1e3*s["egstar_residual_gev"]["half68"]:.1f}</td>'
                    f'<td>{100*s["egstar_fiducial_efficiency"]:.1f}</td>'
                    f'<td>{s["corrected_mass_gev"]["half68"]:.2f}</td>'
                    f'<td>{100*p["window_fraction_truth_inside"]:.1f}</td>'
                    f'<td>{100*e["window_fraction_truth_inside"]:.1f}</td></tr>')
    n = calo['signal']['idea_delphes']['events']
    n_pi0 = calo['neutral']['pi0']['idea_delphes']['pairs']
    n_eta = calo['neutral']['eta']['idea_delphes']['pairs']
    body += block('Calorimeter response scan (2026-12-13)',
                  f'<p>Paired truth-level scan: the same {n:,} independent signal events are smeared with each named '
                  'design response. The lepton, signed reconstructed thrust axis and true B rest frame are fixed. '
                  f'Each point uses {calo["toys"]} toys. The neutral windows use {n_pi0:,} resolved truth '
                  f'&pi;<sup>0</sup>&rarr;&gamma;&gamma; pairs and {n_eta:,} &eta;&rarr;&gamma;&gamma; pairs; the '
                  'denominator is the number of truth pairs already inside the mass window.</p>'
                  '<div style="overflow-x:auto"><table><thead><tr><th scope="col">Design</th>'
                  '<th scope="col">&sigma;(E<sub>&gamma;</sub><sup>*</sup>) [MeV]</th>'
                  '<th scope="col">Fiducial efficiency [%]</th>'
                  '<th scope="col">m<sub>corr</sub> half-68 [GeV]</th>'
                  '<th scope="col">&pi;<sup>0</sup> window [%]</th>'
                  '<th scope="col">&eta; window [%]</th></tr></thead><tbody>'
                  + ''.join(rows) + '</tbody></table></div>'
                  + img('plots/bplus_lnugamma/'+CALO_FIGURE, 'Paired truth-level ECAL scan: photon rest-frame energy resolution, fiducial efficiency, corrected-mass width and resolved-pair veto acceptance per named design.')
                  + '<p><b>Result.</b> The corrected-mass width is 3.43&ndash;3.44 GeV in every design: it is set by the '
                  'unmeasured neutrino and the thrust-direction estimate, not by ECAL energy resolution. The design '
                  'differences are in the photon rest-frame energy resolution (14&ndash;92 MeV) and in the resolved '
                  'neutral-pair acceptance (82.5&ndash;99.9% for &pi;<sup>0</sup>, 62&ndash;99.8% for &eta;). '
                  'CLD is lowest; IDEA crystal, GRAiNITA and the idealised best are highest; IDEA towers and ALLEGRO '
                  'are intermediate. This is a resolution/merging benchmark, not a full ranking.</p>'
                  '<p><b>Not yet in this scan.</b> The 500 MeV partner requirement, shower merging, photon reconstruction '
                  'efficiency, material/conversion effects and BDT retraining are not applied. The truth-level windows '
                  'therefore overstate what a real analysis can tag, especially for merged &pi;<sup>0</sup> showers. '
                  'The reconstructed response block below repeats the candidate-level part. A full per-design '
                  'neutral-partner reconstruction, then a rate fit with the resulting signal and control-region '
                  'templates, remains the next step.</p>', 'detector-sensitivity')
    reco_rows = []
    for key, label in labels:
        d = reco['designs'][key]
        reco_rows.append(f'<tr><th scope="row">{label}</th>'
                         f'<td>{d["generated_events"]}</td>'
                         f'<td>{100*d["baseline_efficiency"]:.2f}%</td>'
                         f'<td>{100*d["bdt_efficiency"]:.2f}%</td>'
                         f'<td>{100*d["tight_bdt_efficiency"]:.2f}%</td>'
                         f'<td>{d["selected_mcorr_gev"]["half68"]:.3f}</td>'
                         f'<td>{d["selected_egstar_gev"]["half68"]*1e3:.0f}</td></tr>')
    body += block('Reconstructed detector response',
                  '<p>The truth-level scan above is repeated on the nominal reconstructed signal candidates. '
                  'The same candidates are used in every design; photon energy and direction are smeared with the '
                  'named response, the photon-dependent BDT inputs are recomputed, and the frozen BDT and '
                  '500 MeV neutral veto are reapplied. The selection uses the highest-scoring candidate passing '
                  'the neutral veto and the BDT threshold, matching the frozen template selection; it does not '
                  'require the loose <code>pass_all</code> chain.</p>'
                  '<div style="overflow-x:auto"><table><thead><tr><th scope="col">Design</th>'
                  '<th scope="col">Fiducial signal</th><th scope="col">Loose baseline</th>'
                  '<th scope="col">BDT selected</th><th scope="col">Tight BDT + mass</th>'
                  '<th scope="col">m<sub>corr</sub> half-68 [GeV]</th>'
                  '<th scope="col">E<sub>&gamma;</sub><sup>*</sup> half-68 [MeV]</th>'
                  '</tr></thead><tbody>' + ''.join(reco_rows) + '</tbody></table></div>'
                  + img('plots/bplus_lnugamma/'+RECO_FIGURE, 'Reconstructed-signal response closure: loose and BDT-selected acceptance, selected corrected-mass width and selected photon rest-frame energy width per named design.')
                  + '<p><b>Result.</b> The BDT-selected signal acceptance is 25.1&ndash;25.2% in every design and the '
                  'tight (4.8&ndash;5.6 GeV) acceptance is 5.9&ndash;6.1%; the selected E<sub>&gamma;</sub><sup>*</sup> half-68 '
                  'is 311&ndash;319 MeV and the corrected-mass half-68 is 2.81&ndash;2.84 GeV. The differences are '
                  'within the toy spread and do not establish a design ranking. The zero-response identity gives '
                  '25.2% BDT and 6.10% tight acceptance, so the closure is not driving the conclusion. The design '
                  'discriminator remains the resolved-neutral veto acceptance measured in the truth-level scan, '
                  'not the charged-signal acceptance.</p>'
                  '<p><b>Limits.</b> Photon reconstruction efficiency, shower merging, neutral-partner '
                  'reconstruction and a full per-design Delphes sample are not included. The neutral-partner '
                  'distance entering the BDT is held at its nominal value. This section is a response closure on '
                  'nominal reconstructed candidates, not a detector ranking or a new signal sample.</p>'
                  f'<p>Frozen summary: <a href="data/{RECO_SNAPSHOT}">reconstructed response JSON</a>. '
                  'The truth-level paired scan remains in the preceding block.</p>', 'detector-reco')
    diff_labels = (('idea_delphes', 'IDEA Delphes'), ('idea_crystal', 'IDEA crystal'),
                   ('cld', 'CLD Si-W'), ('allegro', 'ALLEGRO'),
                   ('grainita', 'GRAiNITA'), ('best', 'idealised best'))
    diff_rows = []
    for key, label in diff_labels:
        de = diff_e['designs'][key]
        dm = diff_mu['designs'][key]
        diff_rows.append(
            f'<tr><th scope="row">{label}</th>'
            f'<td>{100*sum(de["migration"]["purity"])/len(de["migration"]["purity"]):.2f}%</td>'
            f'<td>{100*de["migration"]["off_diagonal_fraction"]:.2f}%</td>'
            f'<td>{100*sum(dm["migration"]["purity"])/len(dm["migration"]["purity"]):.2f}%</td>'
            f'<td>{100*dm["migration"]["off_diagonal_fraction"]:.2f}%</td>'
            f'<td>{100*sum(de["cos_migration"]["purity"])/len(de["cos_migration"]["purity"]):.2f}%</td></tr>')
    body += block('Differential detector folding (WP8 pilot)',
                  f'<p>The same theory-weighted fiducial sample is used in every design: '
                  f'{diff_e["events"]} electron and {diff_mu["events"]} muon events, '
                  f'{diff_e["toys"]} paired response toys. The finite-mass NLL+higher-twist weights are applied '
                  'event by event. The photon energy in the true B rest frame is binned in '
                  f'{len(diff_e["bins"]["e_star_gev"])-1} bins between 1 and 3 GeV; the photon&ndash;lepton '
                  'opening angle is binned in four bins between &minus;1 and 1. The table gives the '
                  'migration-matrix diagonal purity and the off-diagonal fraction.</p>'
                  '<div style="overflow-x:auto"><table><thead><tr><th scope="col">Design</th>'
                  '<th scope="col">e <i>E</i><sub>&gamma;</sub><sup>*</sup> purity</th>'
                  '<th scope="col">e off-diagonal</th>'
                  '<th scope="col">&mu; <i>E</i><sub>&gamma;</sub><sup>*</sup> purity</th>'
                  '<th scope="col">&mu; off-diagonal</th>'
                  '<th scope="col">e angle purity</th></tr></thead><tbody>'
                  + ''.join(diff_rows) + '</tbody></table></div>'
                  + img('plots/bplus_lnugamma/'+DIFF_E_FIGURE,
                        'Detector-folded E* migration benchmark for the electron channel: bin purity, off-diagonal fraction and signal-only Asimov bin error per design.')
                  + '<p><b>Result.</b> The E<sup>*</sup> diagonal purity is 96.9&ndash;99.6% for electrons and '
                  '96.6&ndash;99.7% for muons. IDEA towers and CLD show the largest migration; the idealised and '
                  'crystal responses are the most diagonal. The photon&ndash;lepton angle is unresolved at the 0.4-wide binning '
                  '(purity &asymp; 100%); this proxy cannot rank designs through the angular shape. '
                  'The signal-only bin error at the frozen reference yields is about 1.3% (electron) and '
                  '1.0% (muon) per bin. These numbers exclude background and do not fold the BDT acceptance '
                  'differentially, so they are a shape benchmark, not a measurement precision.</p>'
                  '<p><b>Interpretation.</b> The detector response changes the E<sup>*</sup> migration at the '
                  'few-percent level, but the differential feasibility is not limited by that migration. '
                  'It is limited by the unknown differential background and by the BDT acceptance that has '
                  'not yet been unfolded. The next step is a background-folded angular fit, not a finer '
                  'calorimeter ranking.</p>'
                  f'<p>Frozen inputs: <a href="data/{DIFF_E_SNAPSHOT}">electron differential JSON</a>, '
                  f'<a href="data/{DIFF_MU_SNAPSHOT}">muon differential JSON</a>. '
                  'The muon figure is <a href="plots/bplus_lnugamma/'+DIFF_MU_FIGURE+'">here</a>.</p>', 'differential')
    st = stability['binning_stability']
    st_ok = [x for x in st if x.get('status') == 'ok']
    st_rows = []
    for x in st_ok:
        st_rows.append(
            f'<tr><th scope="row">{x["scheme"].replace("_", " ")}</th>'
            f'<td>{x["mass_bins"]}&times;{x["score_bins"]}</td><td>{x["bins"]}</td>'
            f'<td>{100*x["fraction"]:.2f}%</td><td>{100*x["sigma"]:.2f}%</td>'
            f'<td>{100*x["bias"]:+.2f} pp</td><td>{x["pull"]:+.2f}</td></tr>')
    unb = stability['unbinned']
    st_rows.append(
        f'<tr><th scope="row">unbinned KDE</th><td>2D</td><td>&mdash;</td>'
        f'<td>{100*unb["fraction"]:.2f}%</td><td>{100*unb["sigma"]:.2f}%</td>'
        f'<td>{100*unb["bias"]:+.2f} pp</td><td>{unb["pull"]:+.2f}</td></tr>')
    comp = stability['comparison']
    fine = comp['binned_finest']
    bw = {x['method']: x['fraction'] for x in stability['bandwidth_scan']}
    body += block('Binning stability and unbinned cross-check',
                  f'<p>This is a reduced-sample estimator closure, not a physical background or data measurement. '
                  f'The reduced table contains {stability["counts"]["all"]} candidates after '
                  f'3 &lt; m<sub>corr</sub> &lt; 7 GeV and BDT &gt; {stability["selection"]["score_min"]:.2f}: '
                  f'{stability["counts"]["signal"]} fiducial signal and {stability["counts"]["background"]} central Z&rarr;bb&#772;. '
                  f'A deterministic stratified half-split gives {stability["counts"]["template_signal"]} signal and '
                  f'{stability["counts"]["template_background"]} background template events, and '
                  f'{stability["counts"]["pseudo_signal"]} signal plus {stability["counts"]["pseudo_background"]} '
                  f'background pseudo-data events. The reduced signal fraction is '
                  f'{100*stability["counts"]["f_true"]:.2f}%, far above the physical Zbb purity; the sample validates '
                  'the estimator, not the S/B.</p>'
                  '<div style="overflow-x:auto"><table><thead><tr><th scope="col">Scheme</th>'
                  '<th scope="col">mass &times; BDT bins</th><th scope="col">total bins</th>'
                  '<th scope="col">signal fraction</th><th scope="col">&sigma;(f)</th>'
                  '<th scope="col">bias vs truth</th><th scope="col">pull</th></tr></thead><tbody>'
                  + ''.join(st_rows) + '</tbody></table></div>'
                  + img('plots/bplus_lnugamma/'+STABILITY_FIGURE,
                        'Reduced-sample binning stability: fitted signal fraction and expected sigma versus number of 2D mass and BDT bins; the unbinned KDE result is shown as a dotted reference.')
                  + f'<p><b>What happened.</b> The frozen native 14&times;9 and the finer schemes are '
                  f'<b>unsupported</b> after the half-split: {comp["unsupported_schemes"]} schemes contain '
                  'pseudo-data in a cell with no template support. This is a statement about the reduced sample, '
                  'not about the full 339-bin fit, which uses the complete central sample. The five supported 2D '
                  f'schemes span {100*min(x["fraction"] for x in st_ok):.2f}&ndash;'
                  f'{100*max(x["fraction"] for x in st_ok):.2f}% '
                  f'(spread {100*comp["fraction_spread"]:.2f} pp). The coarsest 8-bin fit is biased low by '
                  f'{100*comp["binned_coarsest"]["bias"]:.2f} pp; the finest supported 50-bin fit gives '
                  f'{100*fine["fraction"]:.2f}% &plusmn; {100*fine["sigma"]:.2f}% '
                  f'(bias {100*fine["bias"]:+.2f} pp).</p>'
                  f'<p><b>Unbinned result.</b> The 2D KDE fit gives '
                  f'{100*unb["fraction"]:.2f}% &plusmn; {100*unb["sigma"]:.2f}% '
                  f'(bias {100*unb["bias"]:+.2f} pp), a '
                  f'{100*comp["unbinned_minus_finest_fraction"]:+.2f} pp difference from the finest binned fit. '
                  f'The KDE is less precise than the binned Fisher estimate because the reduced sample is small, '
                  'but it is closer to the pseudo-data truth. The Scott-bandwidth scan '
                  f'{100*bw["scott x 0.7"]:.1f}&ndash;{100*bw["scott x 1.2"]:.1f}% spans about 2.9 pp; '
                  f'2&times;Scott gives {100*bw["scott x 2.0"]:.1f}%, so the result is bandwidth-sensitive at the '
                  'same scale as the reduced-sample statistical error.</p>'
                  '<p><b>Interpretation.</b> The binned estimator is consistent with the unbinned result within '
                  'the reduced-sample precision, but coarse 2D bins show a real negative bias. The 14&times;9 '
                  'native binning cannot be validated on this half-split; a statistically independent, '
                  'larger event-level sample is required. The full frozen fit uses 339 populated bins from the '
                  'complete central sample and is not replaced by this closure. The six-bin mass-only '
                  f'projection gives {100*stability["mass_only_diagnostic"]["fraction"]:.2f}% '
                  f'(bias {100*stability["mass_only_diagnostic"]["bias"]:+.2f} pp), so the BDT dimension '
                  'is necessary.</p>'
                  f'<p>Frozen summary: <a href="data/{STABILITY_SNAPSHOT}">binning/unbinned JSON</a>. '
                  'Reproduce with <code>fit_binning_stability.py</code>; tests in '
                  '<code>test_fit_binning_stability.py</code>.</p>', 'binning-stability')
    lc = large['counts']
    lcomp = large['comparison']
    lrows = []
    for x in large['binning_stability']:
        if x.get('status') != 'ok':
            continue
        lrows.append(
            f'<tr><th scope="row">{x["scheme"]}</th><td>{x["mass_bins"]}&times;{x["score_bins"]}</td>'
            f'<td>{x["bins"]}</td><td>{100*x["fraction"]:.2f}%</td>'
            f'<td>{100*x["sigma"]:.2f}%</td><td>{100*x["bias"]:+.2f} pp</td>'
            f'<td>{x["pull"]:+.2f}</td></tr>')
    lfine = lcomp['binned_finest']
    lcoarse = lcomp['binned_coarsest']
    lub = large['unbinned']
    body += block('Larger independent event-level check and freeze decision',
                  f'<p>The earlier closure used 326 selected events. Here 16 additional, disjoint '
                  f'Winter2023 IDEA Z&rarr;bb&#772; files are processed at 5,000 events each '
                  f'({large["sample"]["central_events"]:,} new events), with 37,602 new top-ranked '
                  f'central candidates and the independent 603-event signal sample. The all-BDT '
                  f'3 &lt; m<sub>corr</sub> &lt; 7 GeV selection contains {lc["all"]:,} events: '
                  f'{lc["signal"]:,} signal and {lc["background"]:,} central background. '
                  f'The estimator half-split leaves {lc["pseudo_total"]:,} pseudo-data and '
                  f'{lc["template_signal"]+lc["template_background"]:,} template events, with reduced signal fraction '
                  f'{100*lc["f_true"]:.2f}%. The sample is deliberately signal-enhanced relative to '
                  'the physical Zbb purity; it tests bin support and fit stability, not S/B.</p>'
                  '<div style="overflow-x:auto"><table><thead><tr><th scope="col">Supported scheme</th>'
                  '<th scope="col">mass &times; BDT bins</th><th scope="col">total bins</th>'
                  '<th scope="col">fitted fraction</th><th scope="col">&sigma;(f)</th>'
                  '<th scope="col">bias</th><th scope="col">pull</th></tr></thead><tbody>'
                  + ''.join(lrows) + '</tbody></table></div>'
                  + img('plots/bplus_lnugamma/'+LARGE_STABILITY_FIGURE,
                        'Larger independent event-level binning stability. Fitted signal fraction versus the number of 2D mass and BDT bins; the unbinned KDE is the dotted reference. The fixed native 14x9 grid is not supported by this reduced sample; the full 4360-file sample has 339 populated native bins.')
                  + f'<p><b>Result.</b> {lcomp["supported_schemes"]} of '
                  f'{lcomp["supported_schemes"]+lcomp["unsupported_schemes"]} schemes are supported; '
                  f'the {lcomp["unsupported_schemes"]} unsupported schemes all contain pseudo-data in a '
                  'cell with zero template support, including the fixed native 14&times;9 grid. '
                  f'The finest supported 20&times;9 scheme gives {100*lfine["fraction"]:.2f}% '
                  f'&plusmn; {100*lfine["sigma"]:.2f}% (bias {100*lfine["bias"]:+.2f} pp); '
                  f'the coarsest 4&times;2 scheme gives {100*lcoarse["fraction"]:.2f}% '
                  f'&plusmn; {100*lcoarse["sigma"]:.2f}%. The spread over supported schemes is '
                  f'{100*lcomp["fraction_spread"]:.2f} pp. The unbinned 2D KDE gives '
                  f'{100*lub["fraction"]:.2f}% &plusmn; {100*lub["sigma"]:.2f}%, '
                  f'{100*lcomp["unbinned_minus_finest_fraction"]:+.2f} pp from the finest binned '
                  'fit. The unbinned result is consistent but less precise and remains '
                  'bandwidth-sensitive.</p>'
                  '<p><b>Freeze decision.</b> Freeze the <b>binned Poisson fit in the native '
                  '14&times;9 corrected-mass &times; BDT grid</b>, with two signal strengths, six '
                  'Zbb background scales and six constrained exclusive scales. The full-sample fit '
                  'has 339 populated bins; the reduced-sample zero-support warning is not a property '
                  'of that full fit. Do <b>not</b> replace it with an unbinned KDE: the KDE agrees '
                  'within about 0.5 pp here but is less precise, bandwidth-sensitive and has no '
                  'validated background-shape uncertainty. Do not rebin to 20&times;9 for production; '
                  '20&times;9 is a validation scheme.</p>'
                  f'<p>Frozen larger check: <a href="data/{LARGE_STABILITY_SNAPSHOT}">JSON</a>. '
                  'Reproduce with <code>fit_binning_stability.py --score-min 0</code> and '
                  '<code>build_larger_candidate_sample.py</code>.</p>',
                  'larger-sample-freeze')
    body += block('Fit decision and measurability',
                  '<p><b>Fit to freeze:</b> the binned simultaneous 14-parameter fit in the native '
                  '14&times;9 grid, not the unbinned KDE and not a re-optimised binning. The '
                  'evidence is the full 339-bin central template, the 20&times;9/4&times;2 stability '
                  'band, and the unbinned closure agreeing within 0.5 pp while being less precise.</p>'
                  '<p><b>Measurability:</b> with fixed template shapes and normalisations, the '
                  f'expected statistical precision is {100*fixed[0]:.2f}% (electron) and '
                  f'{100*fixed[1]:.2f}% (muon). With the present finite Zbb MC, it degrades to '
                  f'{100*finite[0]:.0f}% and {100*finite[1]:.0f}%. The channel is not a standalone '
                  'discovery: the tight-band S/(S+B) is below 1%, so a measurement requires a '
                  'data-driven background normalisation, a much larger controlled Zbb template, or '
                  'a stronger discriminating observable. These numbers are expected sensitivities '
                  'from an Asimov/toy closure, not an observed limit or a measurement.</p>'
                  '<p>No observed data are used anywhere in this fit. The next experimental step is '
                  'a data-driven control-region calibration of the dominant same-B neutral '
                  'background, with the fit fixed to this 14&times;9 likelihood.</p>',
                  'fit-freeze')
    gf_labels = {'A': 'external only', 'B': '+ FCC-ee diphoton', 'C': '+ FCC-ee charged',
                 'D': '+ both', 'E': 'differential (not evaluated)'}
    gf_design = {'A': 'nominal', 'B': 'best', 'C': 'nominal', 'D': 'best'}
    gf_rows = []
    for scenario in ('A', 'B', 'C', 'D'):
        d = globalfit['scenarios'][scenario][gf_design[scenario]]
        gf_rows.append(
            f'<tr><th scope="row">{scenario}</th><td>{gf_labels[scenario]}</td>'
            f'<td>{100*d["lambda_Bu_rel"]:.2f}%</td>'
            f'<td>{100*d["lambda_Bd_rel"]:.2f}%</td>'
            f'<td>{100*d["lambda_Bs_rel"]:.2f}%</td>'
            f'<td>{100*d["lambda_Bd_over_Bs_rel"]:.2f}%</td></tr>')
    gf_rows.append('<tr><th scope="row">E</th><td>differential (not evaluated)</td>'
                  '<td colspan="4">requires background-folded E* and angular templates; WP8 is signal-only</td></tr>')
    dbest = globalfit['scenarios']['D']['best']
    dfuture = globalfit['future_lattice']['best']
    body += block('Global LCDA fit (WP9 sensitivity)',
                  '<p>This is a Gaussian/Asimov sensitivity model, not a fit to FCC-ee data. '
                  'The leading-power mapping <i>B</i> &prop; f<sub>B</sub><sup>2</sup>/&lambda;<sub>B</sub><sup>2</sup> '
                  'connects the charged and neutral rates to &lambda;<sub>Bu</sub>, &lambda;<sub>Bd</sub> and '
                  '&lambda;<sub>Bs</sub>. The external inputs are f<sub>B</sub> = 190.0 &plusmn; 1.3 MeV, '
                  'f<sub>Bs</sub> = 230.3 &plusmn; 1.3 MeV (rounded lattice-scale reference values, not a new average), '
                  '|V<sub>ub</sub>| = (3.70 &plusmn; 0.19)&times;10<sup>&minus;3</sup>, a 10% isospin prior '
                  'on &lambda;<sub>Bu</sub>/&lambda;<sub>Bd</sub>, a 20% SU(3) prior on &lambda;<sub>Bs</sub>/&lambda;<sub>Bd</sub>, '
                  'and a 5% theory floor on ln <i>R</i> = ln[B(B<sub>s</sub>)/B(B<sup>0</sup>)]. '
                  'The current B<sup>0</sup> measurement is 3.7 &plusmn; 2.4 &times;10<sup>&minus;8</sup>; '
                  'the B<sub>s</sub> limit and a current charged measurement are not inserted as central constraints.</p>'
                  '<p>The FCC-ee neutral input is the all-flavour per-design projection. The charged input is the '
                  'fixed-MC <i>Z</i>&rarr;bb&#772; tight-band result: 2.68% (electron) and 2.20% (muon). '
                  'The corrected values of 24 December 2026 are 3.17% and 2.28%; they change the numbers below by at most 0.01 percentage points. '
                  'The scenarios are A external only; B external + diphoton; C external + charged; D all three. '
                  'E, adding the differential radiative-leptonic shape, is <b>not evaluated</b>: WP8 is signal-only '
                  'and has no background-folded differential likelihood. No differential constraint is claimed.</p>'
                  '<div style="overflow-x:auto"><table><thead><tr><th scope="col">Scenario</th>'
                  '<th scope="col">Content</th><th scope="col">&sigma;(&lambda;<sub>Bu</sub>)/&lambda;<sub>Bu</sub></th>'
                  '<th scope="col">&sigma;(&lambda;<sub>Bd</sub>)/&lambda;<sub>Bd</sub></th>'
                  '<th scope="col">&sigma;(&lambda;<sub>Bs</sub>)/&lambda;<sub>Bs</sub></th>'
                  '<th scope="col">&sigma;(&lambda;<sub>Bd</sub>/&lambda;<sub>Bs</sub>) / ratio</th>'
                  '</tr></thead><tbody>' + ''.join(gf_rows) + '</tbody></table></div>'
                  + img('plots/bplus_lnugamma/'+GLOBAL_FIGURE,
                        'Global LCDA sensitivity: scenario A external, B with diphoton, C with charged, D with both. The left panel shows 68% and 95% Gaussian contours; the right panel compares parameter precision at the best design.')
                  + f'<p><b>Result.</b> With external inputs only, &sigma;(&lambda;<sub>Bu</sub>)/&lambda;<sub>Bu</sub> '
                  f'is {100*globalfit["scenarios"]["A"]["nominal"]["lambda_Bu_rel"]:.1f}% and the ratio uncertainty is '
                  f'{100*globalfit["scenarios"]["A"]["nominal"]["lambda_Bd_over_Bs_rel"]:.1f}%, dominated by the isospin/SU(3) priors. '
                  f'Adding FCC-ee diphotons (B, best) gives {100*globalfit["scenarios"]["B"]["best"]["lambda_Bu_rel"]:.1f}%, '
                  f'{100*globalfit["scenarios"]["B"]["best"]["lambda_Bd_rel"]:.1f}%, '
                  f'{100*globalfit["scenarios"]["B"]["best"]["lambda_Bs_rel"]:.1f}% and '
                  f'{100*globalfit["scenarios"]["B"]["best"]["lambda_Bd_over_Bs_rel"]:.1f}% for the ratio. '
                  f'Adding charged (C) gives {100*globalfit["scenarios"]["C"]["nominal"]["lambda_Bu_rel"]:.1f}% on '
                  f'&lambda;<sub>Bu</sub>, but leaves the neutral ratio prior-limited. '
                  f'D gives {100*dbest["lambda_Bu_rel"]:.1f}%, {100*dbest["lambda_Bd_rel"]:.1f}%, '
                  f'{100*dbest["lambda_Bs_rel"]:.1f}% and {100*dbest["lambda_Bd_over_Bs_rel"]:.1f}% at the best design. '
                  f'The future-lattice scenario changes the last number to {100*dfuture["lambda_Bd_over_Bs_rel"]:.1f}%, '
                  'so the present ratio sensitivity is not driven by the lattice prior alone.</p>'
                  '<p><b>Limits.</b> The mapping is leading power; logarithmic moments and process-dependent power '
                  'corrections are not fitted. The isospin and SU(3) priors are named assumptions, not measurements; '
                  'scenario A/C ratio numbers are prior-limited. The charged precision is the nominal-Delphes '
                  'fixed-MC result, reused for every design. No detector, background-shape or theory covariance is '
                  'propagated. The quoted precision is an expected sensitivity, not a measurement.</p>'
                  f'<p>Frozen summary: <a href="data/{GLOBAL_SNAPSHOT}">global LCDA JSON</a>. '
                  'Reproduce with <code>global_lcda_fit.py</code>.</p>', 'global-lcda')
    body += block('What this adds to B<sub>d,s</sub>&rarr;&gamma;&gamma>',
                  '<p>At leading power the hard-photon charged amplitude probes the inverse moment '
                  '&lambda;<sub>Bu</sub>(&mu;) of the B-meson light-cone distribution amplitude. At fixed other inputs '
                  'the leading rate scales approximately as |V<sub>ub</sub>|<sup>2</sup>f<sub>B</sub><sup>2</sup>/'
                  '&lambda;<sub>Bu</sub><sup>2</sup>; this is a normalization degeneracy, not an exact extraction formula. '
                  'Perturbative kernels also probe logarithmic moments, and power corrections and QED distort the spectrum '
                  'and the relation between F<sub>V</sub> and F<sub>A</sub>.</p>'
                  '<p><a href="b2gg_study.html">B<sub>d,s</sub>&rarr;&gamma;&gamma;</a> probe the corresponding neutral-B '
                  'moments with different CKM factors, short-distance coefficients and process-specific power corrections '
                  '(<a href="https://arxiv.org/abs/2009.02723">diphoton factorization calculation</a>). '
                  'Relate &lambda;<sub>Bu</sub> and &lambda;<sub>Bd</sub> at a common scale and scheme through isospin '
                  'with a breaking uncertainty; keep &lambda;<sub>Bs</sub> independent. The neutral rate ratio can help '
                  'constrain &lambda;<sub>Bs</sub>/&lambda;<sub>Bd</sub>, but it also depends on production fractions, '
                  'CKM and hadronic inputs, and the neutral mixing and time-acceptance convention.</p>'
                  '<p><b>After experimental validation:</b> compare external CKM and lattice inputs alone, then with the '
                  'neutral rates, the charged rates, all rates, and finally any usable charged spectra. Use the experimental '
                  'covariances for each detector option and correlate genuinely shared theory parameters while retaining '
                  'process-dependent uncertainties. Vary the external lattice precision and quantify what each measurement '
                  'adds to the inverse moments, their ratios and uncertainties in related predictions. Test whether '
                  'forward-folded E<sub>&gamma;</sub><sup>*</sup> and helicity spectra constrain logarithmic moments and '
                  'F<sub>V</sub>&plusmn;F<sub>A</sub> beyond an overall rate. Include reconstruction failures and bin '
                  'migration; do not use true neutrino kinematics as a proxy for experimental resolution. '
                  'No combined constraint or differential precision is claimed yet.</p>', 'phenomenology')
    body += block('Reproduce', '<ul><li>Signal generation: <code>config/studies/bplus_lnugamma_phsp_pilot.yaml</code>. '
                  'Reconstruction and theory weights: <code>studies/bplus_lnugamma/central_loose.py</code> and <code>reweight_phsp.py</code>.</li>'
                  '<li><code>charged_mass_templates.py</code>, <code>charged_purity_pilot.py</code> and <code>charged_balance_report.py</code> '
                  f'produce the <a href="data/{SNAPSHOT}">frozen pilot evidence</a> summarized here.</li>'
                  '<li>Inclusive background and fit: <code>charged_inclusive_task.py</code>, '
                  '<code>merge_charged_inclusive.py</code>, <code>fit_charged_rates.py</code> and <code>plot_charged_fit_inputs.py</code> '
                  f'in the same directory. <a href="data/{FIT_SNAPSHOT}">Frozen full-fit summary</a>.</li>'
                  '<li>Exclusive B<sup>+</sup> backgrounds: <code>config/studies/bplus_lnugamma_exclusive_background_highstat.yaml</code>, '
                  '<code>central_loose.py</code>, <code>exclusive_background_templates.py</code> and '
                  '<code>exclusive_highstat_summary.py</code>. '
                  f'<a href="data/{EXCLUSIVE_SNAPSHOT}">High-statistics inventory</a>.</li>'
                  '<li>Combined fit: <code>fit_charged_with_exclusive.py</code> and the high-stat templates. '
                  f'<a href="data/{COMBINED_SNAPSHOT}">Combined-fit summary</a>.</li>'
                  '<li>Paired calorimeter scan: <code>calorimeter_resolution_scan.py</code> with the independent signal '
                  'kinematics and event tables, the &pi;<sup>0</sup>/&eta; control EDM4hep files and '
                  f'<code>config/calo_designs_v3.json</code>. <a href="data/{CALO_SNAPSHOT}">Frozen scan summary</a>.</li>'
                  '<li>Reconstructed response closure: <code>detector_reco_response.py</code>, the independent signal candidates '
                  'and the truth E<sub>γ</sub><sup>*</sup> table. '
                  f'<a href="data/{RECO_SNAPSHOT}">Frozen reconstructed response</a>.</li>'
                  '<li>Differential migration: <code>detector_differential.py</code> with the theory weights, '
                  'the frozen fit reference and the named design table. '
                  f'<a href="data/{DIFF_E_SNAPSHOT}">Electron JSON</a>, '
                  f'<a href="data/{DIFF_MU_SNAPSHOT}">muon JSON</a>.</li>'
                  '<li>Toy fit and larger-sample closure: <code>toy_fit_charged.py</code>, '
                  '<code>fit_binning_stability.py</code> and <code>build_larger_candidate_sample.py</code>. '
                  f'<a href="data/{TOY_SNAPSHOT}">Toy JSON</a>, '
                  f'<a href="data/{LARGE_STABILITY_SNAPSHOT}">larger-sample JSON</a>.</li></ul>', 'charged-reproduce')
    body += block('Status', '<p><span class="tag run">in progress</span> Pilot selection and independent validation complete. '
                  'The full-coverage rate-only fit uses 4,360 verified inclusive files; 22 inputs without EDM4hep metadata are '
                  'excluded and none are pending. The paired ECAL response scan and the combined native-bin fit are frozen. '
                  'A larger independent event-level binning closure and a 100-toy fit are now included; the frozen '
                  'choice is the binned native 14&times;9 likelihood. Reconstructed 500 MeV tag acceptance, detector '
                  'systematics and the differential/global fits remain to be added. The expanded full-exclusive '
                  'FEI menu gives 0.69% complete tags per hadronic B<sup>&minus;</sup> in Z&rarr;b&#772;b and does not '
                  'restore missing-mass closure; the tagged-mass branch remains the reference.</p>')
    return page(FILENAME, TITLE + ': FCC-ee feasibility', body)
