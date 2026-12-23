"""Calorimetry primer page of the radiative-b site (called from build_site.py).

Pedagogical explanation, for non-experts, of what an ECAL measures for a photon, which design choices
control each quantity, and how each quantity enters the observables. Numbers come from
presentations/calo_designs_20261205/primer_summary.json (studies/calo_designs/primer_figures.py) and the
per-design toy summaries; the physics statements are generic and the design values are the study's
indicative assumptions (config/calo_designs_v1.json).
"""


def primer_page(h, cal, toys):
    """h: helpers from build_site (page, block, img, load, DECK, LAB, MAIN)."""
    block, img, LAB, MAIN = h["block"], h["img"], h["LAB"], h["MAIN"]
    f = h["DECK"] / "primer_summary.json"
    pr = h["load"](f) if f.exists() else {}
    q = {lab: v for lab, v, n in pr.get("photon_energy_quantiles", [])}
    qtxt = "; ".join(f"{lab}: median {v[1]:.0f} GeV, 10&ndash;90% {v[0]:.0f}&ndash;{v[2]:.0f} GeV" for lab, v in q.items()) or "pending"
    brows = ""
    for lab, r in pr.get("mass_budget", {}).items():
        w = r["widths_mev"]
        brows += "".join(f"<tr><td>{lab}</td><td>{LAB[d]}</td><td>{w[d + '_E']:.0f}</td><td>{w[d + '_A']:.0f}</td><td>{w[d]:.0f}</td></tr>"
                         for d in MAIN if d + "_E" in w)
    btab = (f"<table><tr><th>mode</th><th>design</th><th>energy term only</th><th>direction term only</th><th>both</th></tr>{brows}</table>"
            "<p class='upd'>Signal mass width (IQR/1.35, MeV) on one 10k &Lambda;<sub>b</sub> chunk and 5k B<sub>s</sub> events per mode, with each design's energy term alone, "
            "its direction term alone, or both (<code>config/studies/calo_budget_*.yaml</code>). What remains when both are small is the tracking (or dimuon) floor of the mode.</p>") if brows else \
        "<p class='upd'><i>Budget table pending (runs in progress).</i></p>"
    tv = {d: toys[d]["mean_error"] for d in toys}
    sig_txt = (f"from {tv['best']:.4f} (best) to {tv['cld']:.4f} (CLD), {tv['idea_delphes']:.4f} for IDEA"
               if all(k in tv for k in ("best", "cld", "idea_delphes")) else "pending")
    body = (
        block("Why this page", """<p>The analyses on this site compare several candidate electromagnetic calorimeters (ECAL) for FCC-ee. This page explains, without assuming any
calorimetry background, <b>what an ECAL measures for a photon, which design choices control each quantity, and how each quantity feeds into the observables</b> of the
&Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;, B<sub>q</sub>&rarr;&mu;&mu;&gamma;, B<sub>q</sub>&rarr;&gamma;&gamma; and B<sub>q</sub>&rarr;K<sup>*0</sup>&gamma; studies.
The numbers per design are on <a href="calo_designs.html">calorimeter designs</a>; the exact current parameters are in
<a href="detector_setups.html#emulated">the central setup table</a>. The quantitative primer figures use the frozen historical v1 table and are schematic.</p>""")
        + block("1. What the calorimeter measures for a photon", """<p>A photon entering the ECAL starts an electromagnetic <b>shower</b>: a cascade of electrons, positrons and photons
that deposits all of the photon's energy within a few tens of centimetres in depth and a few centimetres sideways. The calorimeter is divided into cells, and from the energy
collected in them it reconstructs two quantities:</p>
<ul><li><b>the energy</b>: the sum over the cells of the shower (the cluster);</li>
<li><b>the position</b> of the shower on the calorimeter face, its energy-weighted centre. The photon <b>direction</b> is the line from the production point to that position, so a
position error &sigma;<sub>x</sub> becomes an angular error &sigma;<sub>&theta;</sub> &asymp; &sigma;<sub>x</sub>/R, with R &asymp; 2.25 m the ECAL radius used here.</li></ul>
<p>A third property is how close two photons can be and still give two clusters: the <b>two-photon separation</b>. It is set by the cell size and by the lateral size of a shower
(the Moli&egrave;re radius R<sub>M</sub>, the radius containing 90% of a shower's energy). It decides whether a &pi;<sup>0</sup>&rarr;&gamma;&gamma; looks like two photons or one.</p>""")
        + block("2. Energy resolution: three terms", f"""<p>The relative energy resolution is the quadratic sum of three terms:</p>
<pre>  sigma_E / E  =  a / sqrt(E)  (+)  c  (+)  b / E        (E in GeV, (+) = sum in quadrature)</pre>
<ul><li><b>a/&radic;E, stochastic term</b>: fluctuations in the number of shower particles that are actually measured. In a <i>homogeneous</i> calorimeter (crystals: the whole volume is
active) almost the full shower is sampled and a is a few percent. A <i>sampling</i> calorimeter alternates dense absorber plates (tungsten, lead) with thin active layers (silicon, liquid argon)
and measures only the energy left in the active layers: a is 10&ndash;20%.</li>
<li><b>c, constant term</b>: non-uniformities, calibration, leakage. It dominates at high energy; 0.5% for every design here.</li>
<li><b>b/E, noise term</b>: electronics noise. It dominates at very low energy; 2 MeV for every design here.</li></ul>
<p>The signal photons of these channels carry a few to a few tens of GeV ({qtxt}). In that range the stochastic term dominates for the sampling designs, while all terms are small for the
crystal-like ones (figure). Photons below <b>2 GeV</b> are not reconstructed in the IDEA Delphes card; this threshold is kept for every design.</p>"""
              + img("plots/calo/primer_energy_resolution.png", "Energy resolution assumed for each design, and where the signal photons of each channel sit (bar: 10&ndash;90%, tick: median).", 900))
        + block("3. Direction resolution", """<p>The direction error comes from how well the shower position is known: finer cells and narrower showers locate it better. In the IDEA Delphes card the ECAL
is divided into towers of 0.02 &times; 0.02 in pseudorapidity and azimuth (about 45 mm at 2.25 m), and a photon is placed at a random point inside its tower. The resulting error is
0.02/&radic;6 &asymp; <b>8 mrad</b> per coordinate, which the stored calorimeter-hit positions confirm independently. The other designs assume 2&ndash;3 mrad for the finely segmented
options (silicon pads, LAr strips, grains), 7.5 mrad for the IDEA crystal option, and 2 mrad for the best case.</p>
<p class="note"><b>Rule of thumb.</b> At the Z pole the b hadron is boosted, so its decay products are close in angle (opening angles of 0.1&ndash;0.5 rad). A direction error of a few mrad
is then a few percent of the opening angle, comparable to or larger than a percent-level energy error. This is why the <b>direction term often matters more than the stochastic term</b> here.</p>""")
        + block("4. From photon resolution to the mass peak", """<p>For two photons (B&rarr;&gamma;&gamma;) the invariant mass is m<sup>2</sup> = 2 E<sub>1</sub> E<sub>2</sub> (1 &minus; cos&theta;<sub>12</sub>), so for a small
opening angle &theta;<sub>12</sub></p>
<pre>  (sigma_m / m)^2  ~  1/4 [ (sigma_E1/E1)^2 + (sigma_E2/E2)^2 ]  +  (sigma_theta12 / theta12)^2</pre>
<p><b>Worked example (rough).</b> B<sub>s</sub>&rarr;&gamma;&gamma; with two ~15 GeV photons has &theta;<sub>12</sub> &asymp; 0.35 rad. With the IDEA terms the energy part is
&frac12;&radic;2 &times; 0.9% &asymp; 0.6% (&asymp;35 MeV on 5.37 GeV), while 8 mrad per photon gives &sigma;<sub>&theta;12</sub> &asymp; 11 mrad, i.e. 3% (&asymp;170 MeV): the peak width is
set by the direction. With 2 mrad it drops to &asymp;45 MeV, which is what the emulation finds for the best case (47 MeV).</p>
<p>For &Lambda;<sub>b</sub>&rarr;&Lambda;&gamma;, B&rarr;&mu;&mu;&gamma; and B&rarr;K<sup>*0</sup>&gamma; the charged system (&Lambda;, &mu;&mu;, K&pi;) is measured precisely by the tracker. The photon energy and
the photon&ndash;track opening angle enter in the same way, so the width is a mix of the photon energy term, the photon direction term and a tracking floor. The budget below separates them
by switching each term off in turn.</p>"""
              + img("plots/calo/primer_mass_budget.png", "Signal mass width per design with only the energy term, only the direction term, and both.", 980) + btab)
        + block("5. When does a &pi;<sup>0</sup> look like one photon?", """<p>A &pi;<sup>0</sup> decays to two photons with an opening angle of at least 2m<sub>&pi;<sup>0</sup></sub>/E: about 27 mrad at 10 GeV and
9 mrad at 30 GeV. On the ECAL face the two photons are R&times;&theta; apart. If that distance is below what the calorimeter can resolve (roughly a cell, or a Moli&egrave;re radius), the two
showers merge into <b>one cluster carrying the full &pi;<sup>0</sup> energy</b>, which looks like a single photon. Each cell size therefore defines an energy above which &pi;<sup>0</sup> merge:
45 mm (one Delphes tower) &rarr; &asymp;13 GeV; 20 mm &rarr; &asymp;30 GeV; 10 mm and 5 mm &rarr; above 60 GeV, i.e. practically never at the Z pole.</p>"""
              + img("plots/calo/primer_pi0_merging.png", "Left: truth &pi;<sup>0</sup> opening angle against &pi;<sup>0</sup> energy, with the angle each cell size subtends. Right: fraction of &pi;<sup>0</sup> whose photons are closer than the cell size.", 980)
              + """<p>The Delphes IDEA towers are <i>bins</i>, not a distance: two photons a few mm apart can still fall in two neighbouring towers, so Delphes merges fewer &pi;<sup>0</sup> than the 45 mm
distance curve suggests (8% at 15&ndash;20 GeV, 17% at 20&ndash;30 GeV, 31% at 30&ndash;50 GeV). The emulation reproduces the tower rule exactly for the IDEA case.</p>""")
        + block("6. Why merging matters for each analysis", """<ul>
<li><b>Feed-down into the signal</b> (&Lambda;<sub>b</sub>&rarr;&Lambda;&pi;<sup>0</sup>, &Lambda;&eta;): when the &pi;<sup>0</sup> is <i>resolved</i>, the candidate uses one of its photons and its mass falls below the
&Lambda;<sub>b</sub> mass. When it is <i>merged</i>, the candidate carries the full &pi;<sup>0</sup> energy and moves up, towards the signal peak.</li>
<li><b>Fakes of the rare modes</b> (B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> faking B&rarr;&gamma;&gamma;): with both &pi;<sup>0</sup> merged the event looks like two photons at the B mass. B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> is produced an
order of magnitude or more often than B<sub>s</sub>&rarr;&gamma;&gamma; (about 20&times; for an assumed B(B<sub>s</sub>&rarr;&gamma;&gamma;) = 3&times;10<sup>&minus;7</sup>), so even a percent-level fake rate matters. Fine cells resolve the &pi;<sup>0</sup> and remove these fakes.</li>
<li><b>Vetoes</b>: once the &pi;<sup>0</sup> (or &eta;) is resolved, its partner photon is visible and m(&gamma;&gamma;) can be compared with the &pi;<sup>0</sup>/&eta; mass. That mass is built from a small opening angle,
so its resolution, and the veto efficiency, is set by the direction term: a 2 mrad design vetoes about 2.5&times; more &Lambda;&pi;<sup>0</sup> than the IDEA towers, even with a large stochastic term.</li></ul>""")
        + block("7. The designs compared here", """<table><tr><th>design</th><th>technology (concept)</th><th>what it means for the photon</th></tr>
<tr><td>IDEA, Delphes towers</td><td>the parameterisation in the IDEA Delphes card (resolution of a homogeneous calorimeter)</td><td>good energy (3%/&radic;E); 0.02 towers &rarr; 8 mrad direction; merges energetic &pi;<sup>0</sup> partially</td></tr>
<tr><td>IDEA crystal</td><td>homogeneous crystals with ~1&times;1 cm<sup>2</sup> cells</td><td>same energy as above; resolves all Z-pole &pi;<sup>0</sup>; direction kept conservative (7.5 mrad)</td></tr>
<tr><td>CLD Si-W</td><td>sampling: tungsten absorber + 5 mm silicon pads</td><td>poor energy (17%/&radic;E); excellent direction (2 mrad) and &pi;<sup>0</sup> separation</td></tr>
<tr><td>ALLEGRO</td><td>sampling: noble liquid (LAr) with fine strips</td><td>medium energy (10%/&radic;E); fine direction (2 mrad)</td></tr>
<tr><td>GRAiNITA</td><td>crystal grains in a liquid, light read by wavelength-shifting fibres</td><td>assumed 11%/&radic;E and 3 mrad (indicative, to confirm with the GRAiNITA group)</td></tr>
<tr><td>best case</td><td>idealised target</td><td>1.5%/&radic;E, 2 mrad, 5 mm: an upper bound on what any design could give</td></tr></table>
<p class="upd">The quantitative values in this primer use the frozen historical v1 table (<code>config/calo_designs_v1.json</code>): design targets, not measured performance. The exact current v3 parameters
(upstream IDEA angular model for crystal, ALFA/GRAiNITA 1.7%/&radic;E + 1.5%, CLD 15% and ALLEGRO 7.5% stochastic, energy-dependent angles) are in the
<a href="detector_setups.html#emulated">central setup table</a>. The merge distance is also scanned from 2 to 45 mm to show how much the conclusions depend on it.</p>""")
        + block("8. What to expect per observable", f"""<table><tr><th>observable</th><th>calorimeter property that controls it</th><th>what the study finds</th></tr>
<tr><td>&Lambda;<sub>b</sub> and B mass-peak width</td><td>direction term mostly, energy term second</td><td>best case &asymp;2.5&times; narrower than IDEA; CLD widest (energy term)</td></tr>
<tr><td>&alpha;<sub>&gamma;</sub> precision (&Lambda;<sub>b</sub>)</td><td>weakly, only through the signal/background separation in mass</td><td>&sigma;(&alpha;<sub>&gamma;</sub>) {sig_txt}: the information is in the angular distribution</td></tr>
<tr><td>B<sub>s</sub>/B<sup>0</sup> twin separation (87 MeV apart)</td><td>mass width</td><td>only the best case separates the twins clearly</td></tr>
<tr><td>&pi;<sup>0</sup>/&eta; veto efficiency</td><td>direction term</td><td>2&ndash;3 mrad designs veto about 2&ndash;2.6&times; more</td></tr>
<tr><td>merged-&pi;<sup>0</sup> fakes, feed-down shape</td><td>cell size / Moli&egrave;re radius</td><td>fine cells remove &pi;<sup>0</sup>&pi;<sup>0</sup> fakes; coarse cells push &Lambda;&pi;<sup>0</sup> under the signal</td></tr>
<tr><td>signal yield at high q&sup2; (B&rarr;&mu;&mu;&gamma;)</td><td>photon energy threshold</td><td>kept at 2 GeV here; lowering it doubles the high-q&sup2; yield (<a href="bmumugamma.html">section 6</a>)</td></tr></table>""")
        + block("9. Limits of the emulation", """<p>The emulation rebuilds each candidate photon from the true photons with each design's resolution and merging rule. It does <b>not</b> model overlaps with unrelated
photons in the event (jets), the shower-shape information used for &gamma;/&pi;<sup>0</sup> identification, leakage, cracks or dead regions, or changes of the BDT inputs; the Z&rarr;q&#772;q backgrounds have not yet
been reprocessed per design. It is a controlled comparison of resolution and granularity effects, not a full detector simulation. Method and validation:
<a href="calo_designs.html">calorimeter designs</a>.</p>"""))
    return h["page"]("calo_primer.html", "Calorimetry for these studies: a primer", body)
