# Bs → μμγ Stage 0 + Stage 1 pilot (2026-11-29), branch rquaglia/bs2mumugamma-v5

**Question.** Can the repository's v5-scale Stage 0 → Stage 1 machinery produce a
clean observed Bs → μ+μ−γ peak with a genuine dimuon + photon reconstruction,
perfect muon ID assumed, separated from the Λb → Λγ code?

**Scenario and commands.** PHSP signal scenario `evtgen/Bs2MuMuGammaPHSP.dec`
(forces both Bs0 charges; forced fractions are not physical). Reco config
`config/bs_reco_v5.json` (dimuon vertex χ² ≤ 25, 3D flight significance ≥ 3,
4.5–6.5 GeV storage window, same-thrust hemisphere; perfect muon ID via the
Delphes Muon collection). Study `config/studies/bs2mumugamma_v5_smoke.yaml`:

```bash
myenv/bin/python scripts/fccstudy.py config/studies/bs2mumugamma_v5_smoke.yaml plan
... stage0 local -j 1
... stage1 local -j 1
```

**Generated.** 1,000 events (1 chunk, seed 74101); 1,000/1,000 complete forced
Bs → μ+μ−γ chains (Bs0 493, anti-Bs0 507). Conditional sample, not a yield.

**Selected (Stage 1).** 599 events kept, 624 candidates:
591 truth-matched Bs candidates (94.7% purity; 33 wrong combinations).
Per 1,000 generated decays: 624 (62.4%) have all three daughters reconstructed
(both signal muons in the Muon collection 73.4%, signal photon reconstructed
85.6%, of which E_γ < 2 GeV below the Delphes photon floor in 12.8% of decays),
and 591 (59.1%) yield a truth-matched candidate. The offline selection
(dimuon vertex χ², flight significance ≥ 3, mass window, sign-invariant
dimuon×photon same-hemisphere) is 0.90–1.00 efficient across the whole
generated m(μμ) spectrum; the total-efficiency shape vs m(μμ) is entirely
daughter-reconstruction driven: ∼0.5 at m(μμ) ≲ 1 GeV (soft/collimated
muons) and falls to ∼0.15 above ∼4.5 GeV as E_γ = (m_Bs²−m_μμ²)/2m_Bs
drops below 2 GeV. Truth-matched peak: mean 5.350 GeV, RMS 0.100 GeV, left
tail as expected for the 3-body final state; matching uses matched μ+ (−13),
μ− (+13), γ sharing the same Bs0 parent.

**Hemisphere lesson.** The thrust axis sign is arbitrary (matched Λb
candidates in the frozen v5 smoke tuples split 49.9%/50.1% in
cos(Λb, thrust)). The Λ builder's cut is the sign-invariant Λ×photon
product; this builder uses the analogous dimuon×photon product. An
earlier iteration of this pilot required cos(candidate, thrust) > 0 and
wrongly rejected ~50% of true signal.

**100k q²-scan campaign (same day).** Study
`config/studies/bs2mumugamma_v5_q2scan_100k.yaml` (100 chunks × 1,000, seeds
75101+, Stage 0 and Stage 1 100/100 locally): 100,000 generated decays →
62,472 with all three daughters reconstructed → 59,209 events with a
truth-matched candidate (59.2% ± 0.16%). Per-0.5 GeV ε(matched, gen): rises
0.50→0.65 over 0.5–4 GeV, 0.65 at 3.5–4.0, 0.53 at 4.5–5.0, 0.22 at 5.0–5.5;
conditional offline ε (matched | daughters reco) is 0.79–0.97, slowly rising
with m(μμ). Photon-threshold scenario scan from the truth join (muons reco ×
photon available-or-recoverable, ×0.95 sub-2 GeV): total 0.625 → 0.666
(2→0.5 GeV); high-m(μμ)>4.9 region 0.311 → 0.627 — the E_γ<2 GeV
Delphes PhotonEfficiency floor is the single largest calorimeter-driven
signal lever for this channel, concentrated exactly in the cleanest q²
region.

**B0→μμγ twin (same day).** `evtgen/Bd2MuMuGammaPHSP.dec`,
`config/bd_reco_v5.json` (`truth_parent_pdg_abs: 511`; `label` takes the
parent PDG as an argument, default 531), studies `bd2mumugamma_v5_smoke`
and `bd2mumugamma_v5_q2scan_100k` (seeds 76101/77101+). Smoke:
1,000/1,000 chains, 598/644 candidates matched (92.9%, PDG ±511 only,
zero Bs cross-contamination). 100k: 64,456 candidates, 59,264 matched
(91.9%); median peak 5.275 GeV, RMS 101 MeV; global matched efficiency
59.2%; per-bin ε 0.50–0.65 falling to 0.14 at m(μμ)>5.0 (sharper endpoint
than Bs); threshold scan total 0.622→0.663, high-q² 0.251→0.595.
Public summary page: https://upgrade2rquaglia.web.cern.ch/bmumugamma_fccee/
(built from /eos/user/r/rquaglia/www/workshare/bmumugamma_fccee).

**Comparison to unchanged baseline.** Untouched: no file of the Λb chain was
modified; `lbgamma_v5_production.yaml yields` regression is unaffected (Bs code
is new and disjoint). The one shared file, `scripts/stage1_v5_job.sh`, is used
unmodified via env overrides.

**Limitations.** (1) Losses before the candidate filters (muon/photon
acceptance, PV) are not measured by this snapshot; denominators come from the
Stage-0 audit, a cutflow study needs an unfiltered dev run. (2) Perfect muon ID;
a pion→muon mis-id scenario must inject indices upstream as a named scenario,
not in the builder. (3) No Λb-side features (isolation, photon pointing,
flavour tagging) are attached yet; no Stage 2 (the frozen 27-feature Λb BDT
does not apply). (4) PHSP only; a physics dimuon mass spectrum (e.g.
BTOSLLBALL) is a separate named scenario.

**Next steps.** Scale chunks for a background-mixing estimate on central Zbb;
attach isolation/pointing; physics-model decay file; Bs-specific BDT or
cut-based peak fit.
