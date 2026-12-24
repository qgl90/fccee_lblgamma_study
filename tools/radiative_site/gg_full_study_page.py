"""Single-page, step-by-step summary of the complete B0/Bs -> gamma gamma study.

All numbers are read from frozen or named-scenario JSON; nothing is recomputed
and no fit is rerun here.  The page distinguishes the frozen 2026-12-10 result
from the E3/E5, BG-1, explicit-tag and BF-ratio extensions.
"""

import html
import json
from pathlib import Path

LAB = {
    "nominal": "Nominal Delphes IDEA",
    "idea_delphes": "IDEA towers (emulated)",
    "idea_crystal": "IDEA crystal, 10 mm",
    "cld": "CLD Si-W, 5 mm",
    "allegro": "ALLEGRO LAr, 5 mm",
    "grainita": "GRAiNITA, 10 mm",
    "best": "Idealised best, 5 mm",
    "cld_ang0p8": "CLD, 0.8 mrad",
    "cld_ang4": "CLD, 4 mrad",
    "allegro_ang0p8": "ALLEGRO, 0.8 mrad",
    "allegro_ang4": "ALLEGRO, 4 mrad",
}
MAIN = ["nominal", "idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]
CLASS_LAB = {
    "direct_bb": "direct b b&#772;",
    "pi0pi0": "B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup>",
    "pi0eta": "B&rarr;&pi;<sup>0</sup>&eta;",
    "etaeta": "B&rarr;&eta;&eta;",
    "neutral_other": "other neutral feed-down",
    "radiative_b_neutral": "radiative B, neutral",
    "radiative_b_other": "radiative B, other",
    "charm_neutral": "charm neutral",
    "charm_combinatorial": "charm combinatorial",
    "light_combinatorial": "light-flavour combinatorial",
    "b_combinatorial": "b combinatorial",
    "misid_or_unmatched": "mis-ID / unmatched",
    "other": "other",
}


def _load(repo, rel):
    return json.loads((Path(repo) / rel).read_text())


def _sci(x, d=2):
    m, e = f"{x:.{d}e}".split("e")
    return f"{m}&times;10<sup>{int(e)}</sup>"


def _pct(x, d=1):
    return f"{100 * x:.{d}f}%"


def _num(x, d=2):
    return f"{x:.{d}f}"


def _int(x):
    return f"{x:,.0f}"


def _rows(rows):
    return "".join("<tr>" + "".join(f"<td>{c}</td>" for c in r) + "</tr>" for r in rows)


def _table(head, rows, cls=""):
    c = f' class="{cls}"' if cls else ""
    return f"<table{c}><tr>" + "".join(f"<th>{x}</th>" for x in head) + "</tr>" + _rows(rows) + "</table>"


def _reach_table(reach):
    rows = []
    for d in MAIN:
        r = reach["designs"][d]
        cut = str(r.get("reference_cut", r.get("best_cut_ratio_precision", r["best_cut_B0"])))
        z = r["cuts"][cut]
        n, v = z["none"], z["pi0_0p2_eta_1p0"]
        info = z["info"]
        rows.append([
            LAB[d], f"{float(cut):g}", _num(info["bd2gammagamma"]["eff"], 4),
            _num(info["bd2gammagamma"]["sigma_mev"], 1),
            _num(n["Z_B0"], 3), _num(v["Z_B0"], 3), _num(v["Z_Bs"], 2),
            _pct(v["rel_prec"]["B0"]), _pct(v["rel_prec"]["Bs"], 2), _sci(v["ul_bf_B0"]),
        ])
    return _table(
        ["design", "BDT", "&epsilon;(B<sup>0</sup>)", "&sigma;(B<sup>0</sup>) [MeV]",
         "Z(B<sup>0</sup>) no veto", "Z(B<sup>0</sup>) veto", "Z(B<sub>s</sub>) veto",
         "&sigma;(B<sup>0</sup>)/B<sup>0</sup>", "&sigma;(B<sub>s</sub>)/B<sub>s</sub>",
         "95% CL UL, veto"], rows)


def _response_table(reach, e3):
    rows = []
    for d in MAIN:
        r = reach["designs"][d]
        cut = str(r.get("reference_cut", r.get("best_cut_ratio_precision", r["best_cut_B0"])))
        info = r["cuts"][cut]["info"]
        key = "idea_delphes" if d == "nominal" else d
        t = e3["designs"][key]["truth_closure"]["design"]
        rows.append([
            LAB[d], f"{float(cut):g}", _num(info["bd2gammagamma"]["eff"], 4),
            _num(info["bd2gammagamma"]["sigma_mev"], 1),
            _num(t["observed_over_predicted"]["half68"], 3),
            _num(100 * t["predicted"]["energy_variance_fraction"], 1),
        ])
    return _table(["design", "BDT", "&epsilon;(B<sup>0</sup>)", "&sigma;(B<sup>0</sup>) [MeV]",
                   "E3 obs/pred", "energy variance [%]"], rows)


def _e3_table(e3):
    rows = []
    for d in ["idea_delphes", "idea_crystal", "cld", "allegro", "grainita", "best"]:
        t = e3["designs"][d]["truth_closure"]["design"]
        p = t["predicted"]
        rows.append([
            LAB[d], _num(p["half68_mev"], 1), _num(t["observed_distribution"]["half68"], 1),
            _num(t["observed_over_predicted"]["half68"], 3),
            _num(100 * p["energy_variance_fraction"], 1),
            _num(100 * p["angle_variance_fraction"], 1),
        ])
    return _table(["design", "predicted &sigma;<sub>68</sub> [MeV]", "observed &sigma;<sub>68</sub> [MeV]",
                   "obs/pred", "energy variance [%]", "angle variance [%]"], rows)


def _pi0_stress_table(stress):
    rows = []
    for d in MAIN:
        if d not in stress["designs"]:
            continue
        r = stress["designs"][d]
        b, nv = r["baseline"], r["no_veto"]
        nr = r["neutral_response"]
        f = nr.get("forced_pi0_pair") or {}
        ms = b["max_pi0pi0_scale_keeping_5sigma"]
        ms_txt = "none" if ms is None else (f"{ms:,.0f}" if ms >= 100 else _num(ms, 1))
        rows.append([
            LAB[d], f"{r['reference_cut']:g}", _num(b["Z_B0"], 2), _num(b["Z_B0_pi0pi0_zero"], 2),
            ms_txt,
            _num(nv["Z_B0_pi0pi0_zero"], 2),
            _pct(f.get("merged_fraction_all") or 0.0, 1),
            _pct(f.get("vetoable_fraction_all") or 0.0, 1),
            _pct(nr.get("illustrative_survival_after_pair_veto") or 0.0, 1),
        ])
    return _table(["design", "BDT", "Z(B<sup>0</sup>) current", "Z(B<sup>0</sup>), &pi;<sup>0</sup>&pi;<sup>0</sup>=0",
                   "max &pi;<sup>0</sup>&pi;<sup>0</sup> scale for 5&sigma;",
                   "no-veto Z(B<sup>0</sup>), &pi;<sup>0</sup>&pi;<sup>0</sup>=0",
                   "forced pair merged", "forced pair vetoable", "illustrative pair survival"], rows)


def _pi0_zero_metrics_table(stress):
    rows = []
    for d in MAIN:
        if d not in stress["designs"]:
            continue
        b = stress["designs"][d]["baseline"]
        z = b["pi0pi0_zero"]
        rows.append([
            LAB[d], f"{stress['designs'][d]['reference_cut']:g}",
            _num(b["Z_B0"], 2), _num(z["Z_B0"], 2),
            _num(b["Z_Bs"], 2), _num(z["Z_Bs"], 2),
            _pct(z["rel_prec"]["B0"], 1), _pct(z["rel_prec"]["Bs"], 2),
            _sci(z["ul_bf_B0"]),
        ])
    return _table(["design", "BDT", "Z(B<sup>0</sup>) nominal &pi;<sup>0</sup>&pi;<sup>0</sup>",
                   "Z(B<sup>0</sup>), &pi;<sup>0</sup>&pi;<sup>0</sup>=0",
                   "Z(B<sub>s</sub>) nominal &pi;<sup>0</sup>&pi;<sup>0</sup>",
                   "Z(B<sub>s</sub>), &pi;<sup>0</sup>&pi;<sup>0</sup>=0",
                   "&sigma;(B<sup>0</sup>)/B<sup>0</sup> zero", "&sigma;(B<sub>s</sub>)/B<sub>s</sub> zero",
                   "UL B<sup>0</sup> zero"], rows)


def _expected_yield_table(stress):
    rows = []
    for d in MAIN:
        if d not in stress["designs"]:
            continue
        b = stress["designs"][d]["baseline"]
        y6 = b["scaled_yields"]["6e12"]
        y10 = b["scaled_yields"]["10e12"]
        fl = b["yields_by_flavour_post_veto"]
        mc = b["mc_stats"]
        rows.append([
            LAB[d], _int(y6["B0"]), _int(y6["Bs"]),
            _int(fl.get("zbb", 0.0)), _int(y6["zbb"]),
            _int(fl.get("zbb", 0.0) * (10.0 / 6.0)), _int(y10["zbb"]),
            f"{mc['raw_fit_survivors_total']:,} ({mc['raw_fit_survivors_by_flavour'].get('zbb', 0):,} Zbb)",
            f"{_pct(mc['relative_mc_stat_total'], 1)} ({_pct(mc['relative_mc_stat_zbb'], 1)} Zbb)",
        ])
    return _table(["design", "B<sup>0</sup> (6&times;10<sup>12</sup>)", "B<sub>s</sub> (6&times;10<sup>12</sup>)",
                   "Z&rarr;bb part (6&times;10<sup>12</sup>)", "Z background total (6&times;10<sup>12</sup>)",
                   "Z&rarr;bb part (10&times;10<sup>12</sup>)", "Z background total (10&times;10<sup>12</sup>)",
                   "raw fit survivors", "MC stat total (Zbb)"], rows)


def _yield_10e12_table(stress):
    rows = []
    for d in MAIN:
        if d not in stress["designs"]:
            continue
        b = stress["designs"][d]["baseline"]
        y10 = b["scaled_yields"]["10e12"]
        fl = b["yields_by_flavour_post_veto"]
        rows.append([
            LAB[d], _int(y10["B0"]), _int(y10["Bs"]),
            _int(fl.get("zbb", 0.0) * (10.0 / 6.0)), _int(y10["zbb"]),
        ])
    return _table(["design", "B<sup>0</sup> (10&times;10<sup>12</sup>)",
                   "B<sub>s</sub> (10&times;10<sup>12</sup>)",
                   "Z&rarr;bb (10&times;10<sup>12</sup>)",
                   "Z background total (10&times;10<sup>12</sup>)"], rows)


def _nominal_scale_table(stress):
    b = stress["designs"]["nominal"]["baseline"]
    rows = []
    for label, nz_label, factor in [
        ("1e12", "10<sup>12</sup>", 1.0 / 6.0),
        ("6e12", "6&times;10<sup>12</sup> (frozen Tera-Z)", 1.0),
        ("10e12", "10&times;10<sup>12</sup> = 10<sup>13</sup>", 10.0 / 6.0),
    ]:
        y = b["scaled_yields"][label]
        rows.append([nz_label, _num(factor, 4), _int(y["B0"]), _int(y["Bs"]),
                     _int(b["yields_by_flavour_post_veto"].get("zbb", 0.0) * factor),
                     _int(y["zbb"]), _int(y["pi0pi0"])])
    return _table(["N<sub>Z</sub>", "scale vs 6&times;10<sup>12</sup>", "B<sup>0</sup>", "B<sub>s</sub>",
                   "Z&rarr;bb part", "Z background total", "&pi;<sup>0</sup>&pi;<sup>0</sup> fixed"],
                  rows)


def _e4_table(e4):
    rows = []
    for d in MAIN:
        c = e4["designs"][d]["frozen_working_point_comparison"]
        f, t = c["frozen"], c["test_only"]
        rows.append([
            LAB[d], f"{c['cut']:g}", _num(f["Z_B0"], 3), _num(t["Z_B0"], 3),
            _num(f["Z_Bs"], 2), _num(t["Z_Bs"], 2), _num(t["sigma_mev"], 1),
            _sci(t["ul_bf_B0"]), _pct(t["rel_prec"]["B0"]), _pct(t["rel_prec"]["Bs"], 2),
        ])
    return _table(["design", "BDT", "Z(B<sup>0</sup>) frozen", "Z(B<sup>0</sup>) test-only",
                   "Z(B<sub>s</sub>) frozen", "Z(B<sub>s</sub>) test-only", "test &sigma; [MeV]",
                   "test UL", "test &sigma;(B<sup>0</sup>)/B<sup>0</sup>",
                   "test &sigma;(B<sub>s</sub>)/B<sub>s</sub>"], rows)


def _e5_table(e5):
    rows = []
    for key, label in [("nominal:0.9999", "nominal, veto"), ("cld:0.99995", "CLD, veto"),
                       ("idea_crystal:0.99995", "IDEA crystal, veto"), ("best:0.9999", "best, veto")]:
        s = e5["points"][key]["scenarios"]["pi0_0p2_eta_1p0"]
        f, c = s["frozen_baseline"], s["e5_constrained"]
        rows.append([
            label, _num(f["Z_B0"], 3), _num(c["Z_B0"], 3), _num(f["Z_Bs"], 2), _num(c["Z_Bs"], 2),
            _pct(f["rel_precision"]["B0"]), _pct(c["rel_precision"]["B0"]),
            _pct(f["rel_precision"]["Bs"], 2), _pct(c["rel_precision"]["Bs"], 2),
            _sci(c["expected_ul_B0"]["profile"]["bf"]),
        ])
    return _table(["point", "Z(B<sup>0</sup>) frozen", "E5", "Z(B<sub>s</sub>) frozen", "E5",
                   "&sigma;(B<sup>0</sup>)/B<sup>0</sup> frozen", "E5",
                   "&sigma;(B<sub>s</sub>)/B<sub>s</sub> frozen", "E5", "E5 UL"], rows)


def _bg1_table(bg1):
    a4, a9 = bg1["aggregate_fit"]["0.4"], bg1["aggregate_fit"]["0.9999"]
    t4 = sum(v["expected_yield"] for v in a4.values())
    order = ["light_combinatorial", "misid_or_unmatched", "other", "charm_combinatorial",
             "charm_neutral", "radiative_b_neutral", "radiative_b_other", "b_combinatorial",
             "pi0pi0", "pi0eta", "etaeta", "direct_bb", "neutral_other"]
    rows = []
    for cls in order:
        v4, v9 = a4[cls], a9[cls]
        rows.append([CLASS_LAB.get(cls, cls), f"{v4['raw_candidates']:,}",
                     _sci(v4["expected_yield"], 3), _pct(v4["expected_yield"] / t4),
                     f"{v9['raw_candidates']:,}", _pct(v9["expected_yield"] / sum(v["expected_yield"] for v in a9.values()))])
    return _table(["truth class", "raw &gt;0.4", "expected yield &gt;0.4", "fraction &gt;0.4",
                   "raw &gt;0.9999", "fraction &gt;0.9999"], rows)


def _tag_efficiency_table(tag):
    rows = []
    for cut in ["0.4", "0.9999", "0.99995"]:
        b = tag["by_design_cut"]["nominal"][cut]
        vals = []
        for fl in ["zbb", "zcc", "zss", "zud"]:
            x = b["background"][fl]
            e = x["eff_other"]["0.5"]
            vals.append(_num(e, 4) if e else f"0/{x['rows_before']}")
        rows.append([f"&gt; {cut}"] + vals + [
            _num(b["signal"]["bd2gammagamma"]["eff"]["0.5"], 3),
            _num(b["signal"]["bs2gammagamma"]["eff"]["0.5"], 3),
            _num(b["pi0pi0"]["eff_other"]["0.5"], 3),
        ])
    return _table(["BDT cut", "Zbb", "Zcc", "Zss", "Zud", "B<sup>0</sup>", "B<sub>s</sub>",
                   "B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup>"], rows)


def _tag_yield_table(tag):
    rows = []
    for cut in ["0.4", "0.9999", "0.99995"]:
        b = tag["by_design_cut"]["nominal"][cut]
        frozen = 0.0
        tagged = 0.0
        bound = False
        for fl in ["zbb", "zcc", "zss", "zud"]:
            x = b["background"][fl]
            frozen += x["expected_before"]
            n = x["rows_before"]
            e = x["eff_other"]["0.5"]
            # Zero survivors are replaced by the one-sided 3/n upper bound.
            tagged += x["expected_before"] * (e if e else (3.0 / n if n else 0.0))
            bound = bound or not bool(e)
        prefix = "&lt;" if bound else ""
        rows.append([f"&gt; {cut}", _sci(frozen, 3), prefix + _sci(tagged, 3), f"&asymp;{frozen / tagged:.0f}&times;"])
    return _table(["BDT cut", "frozen Z&rarr;qq&#772;", "tagged Z&rarr;qq&#772; (3/n for zero)",
                   "reduction"], rows)


def _tag_reach_table(reach):
    rows = []
    for key, p in reach["points"].items():
        f, t = p["frozen"], p["tagged"]
        rows.append([
            LAB.get(p["design"], p["design"]), f"{p['cut']:g}",
            _num(f["Z_B0"], 2), _num(t["Z_B0"], 2), _num(f["Z_Bs"], 2), _num(t["Z_Bs"], 2),
            _pct(f["r_lambda_total"]), _pct(t["r_lambda_total"]),
            _pct(t["r_lambda_stat"]),
        ])
    return _table(["design", "BDT", "Z(B<sup>0</sup>) frozen", "Z(B<sup>0</sup>) tagged",
                   "Z(B<sub>s</sub>) frozen", "Z(B<sub>s</sub>) tagged",
                   "frozen &sigma;(r<sub>&lambda;</sub>) total", "tagged total",
                   "tagged stat."], rows)


def _toy(toy, img):
    """Explain and tabulate the profile-likelihood toy pseudo-experiments."""
    a = toy["asimov"]
    sm = toy["sm_toy"]
    bkg = toy["background_only_toy"]
    st = toy["sm_toys"]
    bt = toy["background_only_toys"]
    af, sf, bf = a["fit"], sm["fit"], bkg["fit"]
    ul = a["limit_B0_b0_absent"]
    rows = [
        ["Asimov (exact expectation)", f"{af['yields']['B0']:,.0f}", f"{af['yields']['Bs']:,.0f}",
         _num(af["Z_B0"], 3), _num(af["Z_Bs"], 2), _sci(ul["limit_bf"])],
        ["one SM Poisson toy", f"{sf['yields']['B0']:,.0f} &plusmn; {sf['yield_uncertainty']['B0']:,.0f}",
         f"{sf['yields']['Bs']:,.0f} &plusmn; {sf['yield_uncertainty']['Bs']:,.0f}",
         _num(sf["Z_B0"], 3), _num(sf["Z_Bs"], 2), "not a limit (signal present)"],
        ["one B-only Poisson toy", f"{bf['yields']['B0']:,.0f} &plusmn; {bf['yield_uncertainty']['B0']:,.0f}",
         f"{bf['yields']['Bs']:,.0f} &plusmn; {bf['yield_uncertainty']['Bs']:,.0f}",
         _num(bf["Z_B0"], 3), _num(bf["Z_Bs"], 2), _sci(bf["limit_B0"]["limit_bf"])],
    ]
    summary = _table(
        ["quantity", "Asimov", "500 SM toys, median [68% band]", "500 B-only toys, median [68% band]"],
        [["Z(B<sup>0</sup>)", _num(af["Z_B0"], 3),
          f"{_num(st['Z_B0_median'], 3)} [{_num(st['Z_B0_p16'], 3)}, {_num(st['Z_B0_p84'], 3)}]", "&mdash;"],
         ["95% CL UL on &#8492;(B<sup>0</sup>&rarr;&gamma;&gamma;)", _sci(ul["limit_bf"]), "&mdash;",
          f"{_sci(bt['limit_bf_median'])} [{_sci(bt['limit_bf_p16'])}, {_sci(bt['limit_bf_p84'])}]"]],
        "text")
    return (
        "<p class='note'><b>What an Asimov result is, and what a toy adds.</b> "
        "The frozen reach is an <i>Asimov</i> calculation: the pseudo-data are the exact expected "
        "bin counts, with no Poisson fluctuation. The profile likelihood on that dataset returns the "
        "median expected significance and limit in the asymptotic limit. It is a property of the model, "
        "not of one experiment. A toy pseudo-experiment draws integer bin counts from the same expectation "
        "and asks what a single experiment with that statistics would look like.</p>"
        "<p>The fit model is the frozen 70-bin likelihood, with 20 MeV bins over 4.6&ndash;6.0 GeV:</p>"
        "<p style='text-align:center'>&mu;<sub>i</sub> = N(B<sup>0</sup>) T<sub>i</sub><sup>B<sup>0</sup></sup> "
        "+ N(B<sub>s</sub>) T<sub>i</sub><sup>B<sub>s</sub></sup> + N(Z) T<sub>i</sub><sup>Z</sup> "
        "+ N(&pi;<sup>0</sup>&pi;<sup>0</sup>) T<sub>i</sub><sup>&pi;<sup>0</sup>&pi;<sup>0</sup></sup>.</p>"
        "<p>N(B<sup>0</sup>), N(B<sub>s</sub>) and the total Z normalisation float; the fixed "
        "B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> component is held at its expected yield. "
        "The templates are the frozen <code>best</code>, BDT &gt;0.9999, <code>pi0_0p2_eta_1p0</code> "
        "templates. The B<sup>0</sup> signal yield is converted to a branching fraction with the same "
        "production denominator as the frozen reach. This is a template-level reproduction of the frozen "
        "fit, not a new detector simulation and not an E5 nuisance fit.</p>"
        "<p><b>The statistical test.</b> For a B<sup>0</sup> signal strength &mu; we use the profile "
        "likelihood ratio</p>"
        "<p style='text-align:center'>q<sub>&mu;</sub> = &minus;2 ln [ L(&mu;, &#770;&#770;&theta;) / "
        "L(&#770;&mu;, &#770;&theta;) ],</p>"
        "<p>with N(B<sub>s</sub>) and N(Z) profiled. The 95% CL upper limit is the crossing "
        "q<sub>&mu;</sub> = 1.96<sup>2</sup> = 3.841. This is a frequentist profile-likelihood limit "
        "in the asymptotic convention used by the frozen reach. It is <b>not</b> a full toy-calibrated "
        "CL<sub>s</sub> result and it is not a measurement.</p>"
        + _table(["pseudo-experiment", "fitted B<sup>0</sup> yield", "fitted B<sub>s</sub> yield",
                  "Z(B<sup>0</sup>)", "Z(B<sub>s</sub>)", "95% CL UL on B<sup>0</sup>"], rows, "text")
        + summary
        + "<p>The selected SM toy gives B<sup>0</sup> = "
        f"{sf['yields']['B0']:,.0f} &plusmn; {sf['yield_uncertainty']['B0']:,.0f} and "
        f"B<sub>s</sub> = {sf['yields']['Bs']:,.0f} &plusmn; {sf['yield_uncertainty']['Bs']:,.0f}; "
        f"&chi;<sup>2</sup>/d.o.f. = {sf['chi2_over_dof']:.3f} and pull RMS = {sf['pull_rms']:.3f}. "
        "The selected B-only toy has no injected B<sup>0</sup>; its fitted B<sup>0</sup> is "
        f"{bf['yields']['B0']:,.0f} &plusmn; {bf['yield_uncertainty']['B0']:,.0f}, consistent with zero, and "
        f"its pseudo-observed limit is {_sci(bf['limit_B0']['limit_bf'])} "
        f"({bf['limit_B0']['limit_events']:,.0f} B<sup>0</sup> events).</p>"
        + "<p><b>Why the selected SM toy is not 5.892.</b> The Asimov value is the median expectation; "
        f"the 500 SM toys have median Z(B<sup>0</sup>) = {st['Z_B0_median']:.3f} with a 68% band "
        f"[{st['Z_B0_p16']:.3f}, {st['Z_B0_p84']:.3f}]. The selected toy, {sf['Z_B0']:.3f}, is a normal "
        "upward/downward Poisson fluctuation and must not be presented as the expected sensitivity. "
        f"Likewise, the 500 B-only limits have median {_sci(bt['limit_bf_median'])} with a 68% band "
        f"[{_sci(bt['limit_bf_p16'])}, {_sci(bt['limit_bf_p84'])}]; the Asimov limit is {_sci(ul['limit_bf'])}.</p>"
        + img("plots/gg/gg_toy_sm_fit_20261212.png",
              "One SM Poisson pseudo-experiment: full fit (top), Z+pi0pi0-subtracted spectrum (middle) and pulls (bottom). "
              "The B0 and Bs yields are fitted, not injected; the data are a toy, not collision data.", 1020)
        + img("plots/gg/gg_toy_limit_fit_20261212.png",
              "One background-only Poisson pseudo-experiment. The Bs peak is the SM Bs component; the B0 component is "
              "consistent with zero. The quoted 5.44e-9 is a pseudo-observed 95% CL upper limit, not a measurement.", 1020)
        + img("plots/gg/gg_toy_ensemble_20261212.png",
              "Toy ensembles: SM significance (left), fitted B0 yield for SM and B-only toys (middle), and the B0 "
              "upper-limit distribution (right), with the Asimov benchmark, toy median, 68% band and the selected "
              "pseudo-observed limit. The dashed 5-sigma line is a benchmark, not an observation.", 1080)
        + "<p class='warn'><b>Interpretation boundary.</b> These are pseudo-experiments generated from the "
        "frozen model. They validate the fit/limit machinery and show the expected spread; they do not "
        "calibrate the E5 nuisance model, do not include detector or background-shape systematics, and "
        "do not turn the frozen sensitivity into an observation. The B-only limit is the quantity to quote "
        "if no B<sup>0</sup> signal is observed; the SM toy is the quantity to inspect if the SM signal is present.</p>"
        "<p>Evidence: <code>docs/data/gg_toy_fit_20261212.json</code>; "
        "<code>studies/calo_designs/gg_toy_fit.py</code>; "
        "seed 20261212; 500 toys per ensemble. The three figures are frozen outputs of this run.</p>"
    )

def _feeddown_table(e2):
    modes = [("bd2gammagamma", "B<sup>0</sup>&rarr;&gamma;&gamma;"),
             ("bs2gammagamma", "B<sub>s</sub>&rarr;&gamma;&gamma;"),
             ("bd2pi0pi0", "B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup>"),
             ("bs2pi0pi0", "B<sub>s</sub>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup>"),
             ("bd2pi0eta", "B<sup>0</sup>&rarr;&pi;<sup>0</sup>&eta;"),
             ("bs2pi0eta", "B<sub>s</sub>&rarr;&pi;<sup>0</sup>&eta;"),
             ("bd2etaeta", "B<sup>0</sup>&rarr;&eta;&eta;"),
             ("bs2etaeta", "B<sub>s</sub>&rarr;&eta;&eta;")]
    rows = []
    for key, label in modes:
        m = e2["measurements"][key]
        fit = m["mass_acceptance"]["nominal"]["regions"]["fit"]
        rows.append([label, f"{m['candidate_rows']:,}", f"{fit['accepted_events']:,}",
                     _pct(fit["efficiency"]), f"{m['candidate_tree_entries']:,}"])
    return _table(["forced mode", "candidate rows / 1000", "fit-region events", "mass-only efficiency",
                   "candidate-tree events"], rows)


def page_html(h, repo):
    page, block, img = h["page"], h["block"], h["img"]
    reach = _load(repo, "docs/data/gg_sm_reach_20261212.json")
    oldreach = _load(repo, "docs/data/gg_sm_reach_20261210.json")
    e3 = _load(repo, "docs/data/gg_detector_response_20261212.json")
    e4 = _load(repo, "docs/data/gg_test_split_validation_20261211.json")
    e5 = _load(repo, "docs/data/gg_simultaneous_fit_20261212.json")
    bg1 = _load(repo, "docs/data/gg_background_decomposition_20261212.json")
    tag = _load(repo, "docs/data/gg_flavour_tag_background_20261212.json")
    tagr = _load(repo, "docs/data/gg_btag_reach_20261212.json")
    fratio = _load(repo, "docs/data/gg_flavour_ratio_20261212.json")
    freach = _load(repo, "docs/data/gg_flavour_reach_20261212.json")
    bt = _load(repo, "docs/data/gg_flavour_bdt_20261212.json")
    e2 = _load(repo, "docs/data/gg_feeddown_pilot_20261211.json")
    norm = _load(repo, "docs/data/gg_normalization_scenarios_20261211.json")
    toy = _load(repo, "docs/data/gg_toy_fit_20261212.json")
    disc = _load(repo, "docs/data/gg_discriminant_review_20261217.json")
    scan = _load(repo, "docs/data/gg_calo_scan_20261217.json")
    pi0rej = _load(repo, "docs/data/gg_pi0pi0_rejection_20261218.json")

    old_best = oldreach["designs"]["best"]
    old_cut = str(old_best["best_cut_B0"])
    old_v = old_best["cuts"][old_cut]["pi0_0p2_eta_1p0"]
    best = reach["designs"]["best"]
    best_cut = str(best.get("reference_cut", best.get("best_cut_ratio_precision", best["best_cut_B0"])))
    best_v = best["cuts"][best_cut]["pi0_0p2_eta_1p0"]
    nom = reach["designs"]["nominal"]
    nom_cut = str(nom.get("reference_cut", nom.get("best_cut_ratio_precision", nom["best_cut_B0"])))
    nom_v = nom["cuts"][nom_cut]["pi0_0p2_eta_1p0"]
    best_e5 = e5["points"]["best:0.9999"]["scenarios"]["pi0_0p2_eta_1p0"]["e5_constrained"]
    best_tag = tagr["points"]["best:0.9999"]["tagged"]
    best_fr = fratio["points"].get("best", {})
    bg1_total = sum(v["expected_yield"] for v in bg1["aggregate_fit"]["0.4"].values())

    headline = _table([
        "quantity", "frozen 2026-12-10<br>(Zbb-only, historical)", "frozen 2026-12-12<br>(all-flavour precision)",
        "E5 at old WP<br>(named stress test)", "explicit tag at old WP<br>(named stress test)",
    ], [
        ["Z(B<sup>0</sup>) at <code>best</code>, veto", _num(old_v["Z_B0"], 3), _num(best_v["Z_B0"], 3), _num(best_e5["Z_B0"], 3), _num(best_tag["Z_B0"], 2)],
        ["Z(B<sub>s</sub>) at <code>best</code>, veto", _num(old_v["Z_Bs"], 2), _num(best_v["Z_Bs"], 2), _num(best_e5["Z_Bs"], 2), _num(best_tag["Z_Bs"], 2)],
        ["&sigma;(B<sup>0</sup>)/B<sup>0</sup>", _pct(old_v["rel_prec"]["B0"]), _pct(best_v["rel_prec"]["B0"]), _pct(best_e5["rel_precision"]["B0"]), _pct(best_tag["rel_precision"]["B0"])],
        ["&sigma;(B<sub>s</sub>)/B<sub>s</sub>", _pct(old_v["rel_prec"]["Bs"], 2), _pct(best_v["rel_prec"]["Bs"], 2), _pct(best_e5["rel_precision"]["Bs"], 2), _pct(best_tag["rel_precision"]["Bs"], 2)],
        ["&sigma;(r<sub>&lambda;</sub>), including f<sub>d</sub>/f<sub>s</sub>", _pct(tagr["points"]["best:0.9999"]["frozen"]["r_lambda_total"]), _pct(best_fr.get("sigma_r_lambda_over_r_lambda_total", float("nan"))), "&mdash;", _pct(best_tag["r_lambda_total"])],
    ], "text")

    sample_table = _table([
        "sample", "frozen input", "role and denominator",
    ], [
        ["B<sup>0</sup>&rarr;&gamma;&gamma;", "100 files; 100,000 generated decays",
         "Signal shape and efficiency; numerator = distinct (file, event entry) pairs after BDT and fit range; denominator = 100,000 generated decays. The same production trains the BDT, so it is not an independent test."],
        ["B<sub>s</sub>&rarr;&gamma;&gamma;", "100 files; 100,000 generated decays",
         "Same production/training caveat. Twin of the B<sup>0</sup> peak, 87 MeV higher."],
        ["B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup>", "100 files; 100,000 generated decays; both &pi;<sup>0</sup>&rarr;&gamma;&gamma; forced",
         "Peaking feed-down shape and fixed yield; not scaled by the veto. Forced counts are not an inclusive Z&rarr;bb yield."],
        ["Z&rarr;b b&#772;", "43,959,184 slice + 394,779,453 soft events; 405,769,249 effective",
         "Training background (slice only) and measured background. Slice = files 0&ndash;439, weight &times;4; soft = remaining files with stored BDT &gt;0.05, weight &times;1."],
        ["Z&rarr;cc&#772;/ss&#772;/uu&#772;+dd&#772;", "49,963,005 / 49,863,503 / 49,824,226 processed events",
         "Application samples only, never training inputs. 500 files per flavour; stored BDT &gt;0.05; separate physical weight per flavour."],
    ], "text")

    candidate_table = _table([
        "collected row", "count", "note",
    ], [
        ["all analysis candidates", "1,330,816", "before the final mass and BDT requirements"],
        ["B<sup>0</sup>&rarr;&gamma;&gamma;", "90,849", "truth-matched or not; truth is attached after candidate building"],
        ["B<sub>s</sub>&rarr;&gamma;&gamma;", "90,276", "same pair rule and hemisphere definition"],
        ["B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup>", "33,476", "forced feed-down sample"],
        ["Z&rarr;b b&#772;", "211,231", "inclusive central sample"],
        ["Z&rarr;cc&#772; / ss&#772; / uu&#772;+dd&#772;", "226,349 / 303,342 / 508,221", "all four flavours enter the measured background"],
    ], "text")

    norm_table = _table([
        "scenario", "N(B<sup>0</sup>)", "N(B<sub>s</sub>)", "status",
    ], [
        ["frozen 2026-12-10", _sci(norm["production_scenarios"]["frozen_20261210"]["N_B0"], 2),
         _sci(norm["production_scenarios"]["frozen_20261210"]["N_Bs"], 2), "repository conventions; retained for exact closure"],
        ["sourced 2026 (E1)", _sci(norm["production_scenarios"]["sourced_2026"]["N_B0"], 3),
         _sci(norm["production_scenarios"]["sourced_2026"]["N_Bs"], 3), "PDG/HFLAV values; new named scenario, not a frozen-yield update"],
    ], "text")

    veto_rows = []
    for d in MAIN:
        z = reach["designs"][d]
        cut = str(z.get("reference_cut", z.get("best_cut_ratio_precision", z["best_cut_B0"])))
        n = z["cuts"][cut]["none"]["yields"]
        v = z["cuts"][cut]["pi0_0p2_eta_1p0"]["yields"]
        veto_rows.append([LAB[d], _num(v["B0"] / n["B0"], 4), _num(v["Bs"] / n["Bs"], 4),
                          _num(v["zbb"] / n["zbb"], 4)])
    veto_table = _table(["design", "B<sup>0</sup> kept", "B<sub>s</sub> kept", "Zbb kept"], veto_rows)
    disc_label = {
        "all": "all 25 inputs",
        "without_energy_kinematics": "remove energy/kinematics",
        "without_z_closure": "remove Z closure",
        "without_isolation": "remove isolation",
        "without_flavour_tagging": "remove flavour tagging",
        "without_event_shape_thrust": "remove thrust angles",
    }
    disc_abl = _table(
        ["feature set", "test AUC", "Zbb kept at 70% signal", "rejection"],
        [[disc_label.get(g["label"], g["label"]), f"{g['auc']:.5f}",
          f"{100 * g['background_efficiency_at_70pct_signal']:.4f}%",
          f"{g['rejection_at_70pct_signal']:.0f}"] for g in disc["group_ablation"]],
        "text")
    single_label = {
        "only_energy_kinematics": "energy/kinematics only",
        "only_z_closure": "Z closure only",
        "only_isolation": "isolation only",
        "only_flavour_tagging": "flavour tagging only",
        "only_event_shape_thrust": "thrust angles only",
        "only_energy_asymmetry": "energy asymmetry only",
    }
    disc_single = _table(
        ["single group", "test AUC", "Zbb kept at 70% signal"],
        [[single_label.get(g["label"], g["label"]),
          f"{g['auc']:.4f}", f"{100 * g['background_efficiency_at_70pct_signal']:.3f}%"]
         for g in disc["single_group"]],
        "text")
    _sc = {x["feature"]: x for x in disc["simple_cuts_at_70pct_signal"]}
    scan_rows = []
    for name, d in scan["designs"].items():
        scale = d["stochastic"] / 0.03
        scan_rows.append([name, f"{d['merge_size']:.3f}", f"{scale:g}",
                          f"{scan['samples']['Bs2gg'][name]['sigma_q16_q84_mev']:.1f}",
                          f"{scan['samples']['Bd2gg'][name]['sigma_q16_q84_mev']:.1f}"])
    scan_table = _table(
        ["design", "tower <code>merge_size</code>", "energy scale", "Bs width [MeV]", "B0 width [MeV]"],
        scan_rows, "text")
    disc_cuts = _table(
        ["single feature", "pass direction", "threshold", "Zbb kept at 70% signal"],
        [[f"<code>{k}</code>", _sc[k]["direction"], f"{_sc[k]['threshold']:.4g}",
          f"{100 * _sc[k]['background_efficiency']:.1f}%"]
         for k in ["gg_mva_delta_e", "gg_photon1_energy", "gg_mva_delta_p",
                   "gg_energy_asymmetry", "gg_photon1_thrust_cos", "gg_photon2_thrust_cos"]
         if k in _sc],
        "text")

    body = (
        block("Complete study and sensitivity summary",
              "<p class='note'><b>One page, frozen plus extensions.</b> This is the step-by-step guide to the complete "
              "B<sup>0</sup>/B<sub>s</sub>&rarr;&gamma;&gamma; study: what was generated, how candidates were built, "
              "how the background was measured, what the Asimov fit returns, and how the sensitivity changes under the "
              "E3/E5, BG-1 and explicit-tag scenarios.</p>"
              "<p><b>Question.</b> At Tera-Z, can FCC-ee separate B<sub>s</sub>&rarr;&gamma;&gamma; from "
              "B<sup>0</sup>&rarr;&gamma;&gamma; (87 MeV apart), reject the measured Z&rarr;qq&#772; and "
              "B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> backgrounds, and reach a meaningful expected "
              "significance and branching-fraction precision?</p>"
              "<p><b>Short answer.</b> The frozen 2026-12-12 reference uses the all-flavour BDT, the measured "
              "Z&rarr;bb/cc/ss/ud background and the named <code>pi0_0p2_eta_1p0</code> veto. With the veto every "
              "design reaches at least <b>5&sigma;</b> for B<sup>0</sup>; nominal gives <b>6.20</b> and CLD <b>5.56</b>. "
              "Without the veto nominal IDEA, IDEA towers and CLD are below 5&sigma; (3.96, 3.99 and 3.32), "
              "so we report limit projections for them. The four other main designs stay above 5&sigma; at the "
              "same cuts. The frozen &sigma;(r<sub>&lambda;</sub>)/r<sub>&lambda;</sub> reaches "
              "<b>4.8%</b> at <code>best</code> and 5.0% at IDEA crystal, including the external f<sub>d</sub>/f<sub>s</sub> "
              "term. These are expected Asimov sensitivities, not observations.</p>"
              + headline
              + "<p class='upd'><b>How the columns differ.</b> 2026-12-10 = historical Zbb-only model and the old "
                "significance cut. 2026-12-12 = frozen all-flavour precision reference. E5 and the explicit tag are "
                "named stress tests evaluated at the old 0.9999 working point; they do not replace the frozen reference "
                "and their nuisances/tag calibrations are not folded into it.</p>"
              + "<p class='warn'><b>Frozen projection, not an independent validation.</b> The reach uses Zcc/Zss/Zud "
                "events that also enter BDT training. Tight-cut veto efficiencies and template uncertainties are not included.</p>"
              + "<p><b>Detailed companions:</b> <a href='bgammagamma.html#feasibility'>frozen method and per-design answer</a>, "
                "<a href='gg_systematics.html'>E3/E5 and background plan</a>, "
                "<a href='gg_systematics.html#flavour-ratio'>BF-ratio and inverse-moment reach</a>, "
                "<a href='mva.html#training-application'>BDT training/application scope</a>, and "
                "<a href='calo_designs.html'>calorimeter designs</a>.</p>"
                "<p class='note'><b>Slides.</b> Current: <a href='slides/b0_gammagamma_flavour_20261218.pdf'>"
                "all-flavour BDT, geometry, fit toys and BF-ratio precision, 31 frames</a>. "
                "Previous all-flavour snapshot: <a href='slides/b0_gammagamma_flavour_20261212.pdf'>2026-12-12, 13 frames</a>. "
                "Full method and setup: <a href='slides/b0_gammagamma_feasibility_20261211.pdf'>"
                "22-frame review deck</a> (2026-12-11, historical Zbb-only baseline). This page is the updated synthesis; "
                "the decks are presentation material.</p>"
                "<p><b>Contents.</b> <a href='#step1'>1 target</a> &middot; <a href='#step2'>2 samples and candidates</a> "
                "&middot; <a href='#step3'>3 response</a> &middot; <a href='#step4'>4 BDT</a> &middot; "
                "<a href='#step5'>5 background and likelihood</a> &middot; <a href='#step6'>6 veto and fit</a> &middot; "
                "<a href='#step6b'>6b toy validation</a> &middot; "
                "<a href='#step7'>7 frozen result</a> &middot; <a href='#step8'>8 stress tests</a> &middot; "
                "<a href='#step8b'>8b &pi;<sup>0</sup>&pi;<sup>0</sup> stress</a> &middot; "
                "<a href='#step8c'>8c expected yields and MC</a> &middot; "
                "<a href='#step9'>9 b tag and BF ratio</a> &middot; <a href='#step10'>10 claim boundary</a>.</p>",
              anchor="answer")
        + block("Step 1 &mdash; fix the physics target and the normalisation",
                "<p>The fit targets the two CP-averaged branching fractions. The frozen SM inputs are "
                "&#8492;(B<sup>0</sup>&rarr;&gamma;&gamma;) = 1.352&times;10<sup>&minus;8</sup> and "
                "&#8492;(B<sub>s</sub>&rarr;&gamma;&gamma;) = 2.964&times;10<sup>&minus;7</sup> "
                "(Shen&ndash;Wang&ndash;Wei, JHEP 12 (2020) 169). The theory uncertainties are large: "
                "+92/&minus;55% for B<sup>0</sup> and +61/&minus;54% for B<sub>s</sub>. A statistical "
                "measurement at the few-percent level is therefore not yet a theory-limited measurement.</p>"
                "<p>The frozen Tera-Z conventions are N<sub>Z</sub> = 6&times;10<sup>12</sup>, "
                "&#8492;(Z&rarr;bb/cc/ss/ud) = 0.15/0.1203/0.156/0.272, f<sub>d</sub> = 0.4 and f<sub>s</sub> = 0.1. "
                "With two b hadrons per Z&rarr;bb,</p>"
                "<p style='text-align:center'>N(B<sup>0</sup>) = 2 N<sub>Z</sub> &#8492;(Z&rarr;bb) f<sub>d</sub> = 7.2&times;10<sup>11</sup>, "
                "&nbsp; N(B<sub>s</sub>) = 2 N<sub>Z</sub> &#8492;(Z&rarr;bb) f<sub>s</sub> = 1.8&times;10<sup>11</sup>.</p>"
                "<p>Before any selection this gives <b>9,734 B<sup>0</sup></b> and <b>53,352 B<sub>s</sub></b> decays. "
                "The exact denominator for every efficiency is the generated decay count, not the number of candidate rows.</p>"
                + norm_table
                + "<p>The frozen numbers use a tagged-coherent time-integrated convention. E1 records the alternative "
                  "production-time and untagged B<sub>s</sub> rates: the untagged value is 1.0158 times the frozen tagged "
                  "reference, while production-time is 0.9958. These are named scenarios, not a replacement baseline. "
                  "The same E1 input records the PDG/HFLAV production values and finds no newer fragmentation average.</p>"
                + "<p class='note'><b>Result of step 1.</b> The normalisation is fixed before looking at any selection: "
                  "9,734 B<sup>0</sup> and 53,352 B<sub>s</sub> decays at Tera-Z, with the B<sup>0</sup>/B<sub>s</sub> "
                  "ratio set by f<sub>d</sub>/f<sub>s</sub>. The frozen conventions close exactly; the sourced E1 values "
                  "are a separate scenario.</p>",
                anchor="step1")
        + block("Step 2 &mdash; generate the samples and build observable candidates",
                "<p>Forced PHSP samples are generated for B<sup>0</sup>&rarr;&gamma;&gamma;, B<sub>s</sub>&rarr;&gamma;&gamma; "
                "and B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup>, with both &pi;<sup>0</sup>&rarr;&gamma;&gamma; "
                "decays forced for the feed-down sample. The inclusive Z&rarr;qq&#772; samples are the measured background. "
                "All samples pass the same Delphes detector response before any offline selection.</p>"
                + sample_table
                + "<p>The candidate is built from <b>observable Delphes photons only</b>: two photons in the same "
                  "original-thrust hemisphere, with 4.0 &lt; m(&gamma;&gamma;) &lt; 6.5 GeV at storage and "
                  "4.6 &lt; m(&gamma;&gamma;) &lt; 6.0 GeV in the fit. There is no decay vertex, no &pi;<sup>0</sup>/&eta; "
                  "mass, no opening-angle cut and no merged-cluster flag in the candidate definition. Truth identity "
                  "and ancestry (|parent PDG| = 511/531) are attached <i>after</i> candidate building, for efficiency "
                  "and composition only; truth is never an input selection.</p>"
                + candidate_table
                + "<p class='note'><b>Result of step 2.</b> The frozen collection contains 1,330,816 candidate rows. "
                  "The same observable candidate is used for every calorimeter scenario; the per-design response is "
                  "applied afterwards. Rows, candidate-bearing events, truth-matched candidates and physical yields "
                  "remain separate quantities throughout.</p>",
                anchor="step2")
        + block("Step 3 &mdash; apply the calorimeter response",
                "<p>The reference detector is the nominal Delphes IDEA card. Every other design is a named scenario: "
                "a truth-level ECAL emulation on the common Delphes production, not a regenerated detector sample. "
                "The emulation rebuilds each candidate neutral from all its MC links plus the photons of its "
                "&pi;<sup>0</sup>/&eta; parent, merges siblings in the same tower or within the design's ECAL-face "
                "distance, applies one energy smearing and keeps the resolved partner for the veto.</p>"
                + "<p>Signal lineshapes use a double-sided Crystal Ball (DSCB): a Gaussian core plus power-law tails. "
                  "The fit parameters are the peak &mu;, width &sigma;, tail transitions and tail powers. The outer "
                  "Asimov likelihood uses 70 bins of 20 MeV over 4.6&ndash;6.0 GeV; the DSCB template is constructed "
                  "with internal 5 MeV fit bins and a 1 MeV integration grid. These three grids are not the same thing.</p>"
                + _response_table(reach, e3)
                + "<p><b>E3 closure.</b> The analytic energy/angle propagation is compared with the same-chunk emulated "
                  "mass width. The model predicts the observed core width over 0.91&ndash;1.02; CLD is energy-dominated, "
                  "IDEA crystal and <code>best</code> are energy-dominated, and the reference IDEA tower is angle-dominated. "
                  "A common 0.5% photon-energy scale shifts the peak by 26.4 MeV, about one <code>best</code> core width. "
                  "The DSCB tails are statistics-limited and are not used for a tail calibration.</p>"
                + _e3_table(e3)
                + img("plots/gg/gg_feas_mass_and_fakes.png",
                      "v3 100k mass widths, Bs/B0 separation and the B0->pi0pi0 fake diagnostic per design. The width is the fitted response; the fake rate is a diagnostic per generated decay, before the BDT.", 1100)
                + img("plots/gg/gg_detector_response_20261212.png",
                      "E3: same-chunk truth closure, mass-residual linearity and the predicted energy/opening-angle variance budget.", 1080)
                + "<p class='note'><b>Result of step 3.</b> The B<sup>0</sup> DSCB width falls from 139 MeV (nominal IDEA) "
                  "to 36 MeV (IDEA crystal) and 25 MeV (idealised <code>best</code>); CLD remains at 149 MeV. "
                  "Fine granularity alone is not enough: the stochastic term and the mass response, not the tower size, "
                  "set the ranking. The emulation reproduces the same-chunk core width, but it is not a validated "
                  "regenerated detector sample.</p>",
                anchor="step3")
        + block("Step 4 &mdash; train and apply the frozen BDT",
                "<p>The reference model is the <b>2026-12-12 all-flavour XGBoost</b>: 800 trees, depth 4, "
                "learning rate 0.05 and 0.8 row/column sampling. It has the same <b>25 inputs</b> as the frozen "
                "Zbb-only model: photon energies, pseudorapidities and thrust angles; isolation energies and "
                "multiplicities; candidate &eta;; Z energy/momentum balance; same/opposite-hemisphere multiplicities; "
                "and ten Weaver scores, five for the associated jet and five for the highest-scoring other jet "
                "(normally the opposite hemisphere). There is no candidate mass and no mass-reconstructing pair.</p>"
                + _table(["training class", "train candidates", "role"], [
                    ["B<sup>0</sup>&rarr;&gamma;&gamma;", f"{bt['training']['counts']['train']['bd2gammagamma']:,}", "signal"],
                    ["B<sub>s</sub>&rarr;&gamma;&gamma;", f"{bt['training']['counts']['train']['bs2gammagamma']:,}", "signal"],
                    ["Z&rarr;bb&#772;", f"{bt['training']['counts']['train']['zbb']:,}", "background, equal total weight"],
                    ["Z&rarr;cc&#772;", f"{bt['training']['counts']['train']['zcc']:,}", "background, equal total weight"],
                    ["Z&rarr;ss&#772;", f"{bt['training']['counts']['train']['zss']:,}", "background, equal total weight"],
                    ["Z&rarr;uu&#772;+dd&#772;", f"{bt['training']['counts']['train']['zud']:,}", "background, equal total weight"],
                ], "text")
                + "<p>The final selection is chosen <b>per detector design</b>: among cuts giving at least "
                  "5&sigma; for B<sup>0</sup>, minimize the expected &sigma;(ln(B<sub>s</sub>/B<sup>0</sup>)); "
                  "if no cut is in that regime, use the maximum B<sup>0</sup> significance and quote a limit. "
                  "This is why the reference BDT cuts differ from the old significance-only cuts at the 10<sup>&minus;4</sup> level.</p>"
                + _table(["flavour", "test AUC", "kept at 99% signal", "kept at 95% signal"], [
                    [f, f"{bt['auc_signal_vs_flavour'][f]:.5f}",
                     _pct(bt['matched_signal_efficiency']['0.99']['background'][f]['eff'], 3),
                     _pct(bt['matched_signal_efficiency']['0.95']['background'][f]['eff'], 3)]
                    for f in ("zbb", "zcc", "zss", "zud")
                ], "text")
                + img("plots/mva/gg_flavour_bdt_20261212.png",
                      "All-flavour model: test ROC per Z flavour, background kept at matched signal efficiency, and XGBoost gain. Zbb dominates the residual because a true bb event can carry the same tag and closure topology.", 1080)
                + "<p class='note'><b>Result of step 4.</b> The light-flavour background is reduced by about two "
                  "orders of magnitude relative to the frozen Zbb-only model at matched signal efficiency. At the "
                  "nominal reference cut the Z background is dominated by Z&rarr;bb; the remaining Zcc/Zss/Zud "
                  "leakage has few surviving MC candidates. The Zbb-only model is retained as history.</p>"
                + "<p><a href='mva.html#all-flavour'>All-flavour BDT inputs and performance</a></p>",
                anchor="step4")
        + block("Step 4b &mdash; background-rejection variables: thrust, energy asymmetry and the missing groups",
                "<p><b>Bounded event-hash-split review, not a new frozen model.</b> Read 4 files per signal sample "
                "and 40 Zbb files from the existing nominal-IDEA Stage-1 candidates: "
                f"{disc['counts']['total']:,} candidates, {disc['counts']['test_signal']:,} test signal and "
                f"{disc['counts']['test_zbb']:,} test Zbb. Truth is attached only after candidate building; "
                "the diphoton mass is not an input. The 25-input baseline has test AUC "
                f"{disc['baseline_all_25']['auc']:.5f} and keeps "
                f"{100*disc['baseline_all_25']['background_efficiency_at_70pct_signal']:.4f}% of Zbb at 70% signal.</p>"
                + disc_abl
                + "<p><b>Group ablation reading:</b> flavour tagging is the largest single loss when removed; "
                  "energy/kinematics and isolation are next. Z closure and the two thrust-angle inputs are "
                  "redundant with the rest of the 25-input set in this bounded test (kept-background rounding "
                  "unchanged). Removing a group is not the same as saying the group is unphysical.</p>"
                + disc_single
                + img("plots/gg/gg_discriminant_groups_20261217.png",
                      "Bounded nominal-IDEA Stage-1 review: Zbb kept at 70% signal when one input group is removed, "
                      "and the best single-feature cuts at 70% signal. Lower kept background is better.", 1060)
                + "<p><b>Thrust axis.</b> The candidate already requires both photons in the same original-thrust "
                  "hemisphere, and <code>gg_photon1_thrust_cos</code>/<code>gg_photon2_thrust_cos</code> are two "
                  "of the 25 inputs. At the Z pole the thrust axis is an event-shape estimate of the b/b&#772; "
                  "directions, not a measured B direction for B&rarr;&gamma;&gamma;: the two photons alone "
                  "cannot determine the B direction. Its useful content is topology/energy balance; the single-group "
                  "BDT is strong (AUC 0.960), but the full model does not lose measurable rejection when the two "
                  "angles are removed.</p>"
                + "<p><b>Energy asymmetry.</b> <code>gg_energy_asymmetry = |E<sub>1</sub>&minus;E<sub>2</sub>|/"
                  "(E<sub>1</sub>+E<sub>2</sub>)</code> is stored but is <b>not</b> one of the 25 BDT inputs. "
                  "Because it is a deterministic function of the two photon energies that are already inputs, "
                  "adding it leaves the bounded test AUC and the 70% kept-background value unchanged "
                  f"(AUC {disc['with_energy_asymmetry']['auc']:.5f}). Alone it is weak: AUC "
                  f"{next(g['auc'] for g in disc['single_group'] if g['label']=='only_energy_asymmetry'):.3f}; "
                  "a simple 70%-signal cut keeps about 48% of Zbb. It is not an independent discriminant.</p>"
                + disc_cuts
                + "<p><b>Variables the current BDT does not contain.</b> There is no resolved-&pi;<sup>0</sup> "
                  "mass-pull pairing feature, no merged-shower width/local-maximum/two-shower-fit variable "
                  "and no vertex/displacement input in the 25-feature BDT. Those are handled by the calorimeter "
                  "merging emulator and the separate named &pi;<sup>0</sup>/&eta; veto, not by this BDT; adding "
                  "them would require a new training and would overlap the veto definition. Granularity changes "
                  "the veto and merged-shower response first, not the prompt-photon energy/angle inputs unless "
                  "the reconstructed response itself changes.</p>"
                "<p class='note'>Scope: bounded nominal-IDEA Stage-1 subset, 4 signal files per sample and "
                  "40 Zbb files; no full-stat retraining and no detector-response scan in this table. "
                  "See <a href='detector_setups.html'>the emulator and pointing method</a> and "
                  "<a href='mva.html#all-flavour'>the all-flavour BDT inputs</a>.</p>",
                anchor="discriminants")
        + block("Step 4c &mdash; bounded granularity versus energy-resolution scan",
                "<p><b>What was varied.</b> The truth-based container emulator was run on the same 1k "
                "B<sub>s</sub> and 1k B<sup>0</sup> signal events for seven combinations: tower "
                "<code>merge_size</code> 0.005/0.020/0.040 at fixed energy scale, energy scale 0.5/1/2 at "
                "fixed 0.020, plus two combined corners. The photon angular response is fixed at 0.5 mrad "
                "in every row so that granularity (merging) and energy resolution are separated. Pointing is off.</p>"
                + scan_table
                + img("plots/gg/gg_calo_scan_20261217.png",
                      "Bounded 1k signal scan: matched 4-6.5 GeV mass width versus tower merge size and energy-resolution scale, with photon angular resolution fixed at 0.5 mrad.", 1000)
                + "<p><b>Reading.</b> For prompt signal photons the energy-resolution scale moves the width by a "
                  "large factor (roughly 23&ndash;80 MeV on B<sub>s</sub> at fixed angular response); changing "
                  "the tower merge size changes the signal width by only a few MeV. The granularity-sensitive "
                  "part of the physics is the merged/resolved &pi;<sup>0</sup>/&eta; response, measured separately "
                  "in the neutral-veto study, not this prompt-photon width. This is a bounded response check, "
                  "not a new background rejection or sensitivity fit.</p>",
                anchor="calo-scan")
        + block("Step 5 &mdash; measure the Z background and write the likelihood",
                "<p>The frozen likelihood has four components: a per-design DSCB for B<sup>0</sup>, a per-design DSCB "
                "for B<sub>s</sub>, one weighted exponential per measured Z flavour, and a KDE for the fixed "
                "B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> component. The B<sup>0</sup>, B<sub>s</sub> and "
                "total Z normalisations float. The &pi;<sup>0</sup>&pi;<sup>0</sup> yield is fixed, not floated and not "
                "scaled by the veto.</p>"
                + _table(["component", "shape", "normalisation"], [
                    ["B<sup>0</sup>&rarr;&gamma;&gamma;", "per-design DSCB", "free; Asimov central value at the SM prediction"],
                    ["B<sub>s</sub>&rarr;&gamma;&gamma;", "per-design DSCB", "free; Asimov central value at the SM prediction"],
                    ["Z&rarr;bb, cc, ss, ud", "one weighted exponential per flavour, at the actual BDT cut", "relative flavour composition fixed by measured weighted candidates; total Z free"],
                    ["B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup>", "KDE of selected forced candidates", "fixed; not veto-scaled"],
                ], "text")
                + "<p>The physical weights convert surviving rows into expected events: "
                  "Zbb has 405,769,249 effective events and 2,218.009 per candidate (slice candidates get "
                  "4w<sub>bb</sub> = 8,872.038); Zcc/Zss/Zud weights are 14,446.689 / 18,771.244 / 32,755.150. "
                  "Expected flavour yield = raw surviving rows in the fit range &times; weight; the total Z "
                  "normalisation then floats.</p>"
                + f"<p>At the nominal reference cut ({nom_cut}), before applying the veto, the inclusive Z composition is:</p>"
                + _table(["Z flavour", "raw fit-range candidates", "weighted yield before veto"], [
                    [fl, f"{nom['cuts'][nom_cut]['info']['zbb']['raw_by_flavour'].get(fl, 0):,}",
                     _sci(nom['cuts'][nom_cut]['info']['zbb']['expected_by_flavour'].get(fl, 0), 3)]
                    for fl in ("zbb", "zcc", "zss", "zud")
                ], "text")
                + "<p>About 93% of the weighted inclusive Z yield is Zbb. At cut 0.9998 the samples have zero "
                  "Zss and Zud survivors; their central templates are omitted at that cut. Zero MC counts do not "
                  "establish zero physical leakage, and the fit does not propagate this MC uncertainty.</p>"
                + "<p><b>Historical BG-1 truth decomposition.</b> The 1,116,215 inclusive candidate-cache rows "
                  "were joined with zero missing rows and zero score/mass mismatch. The weighted class sum closes "
                  f"to {_sci(bg1_total, 5)} before the veto for the old Zbb-trained BDT, not for this retraining.</p>"
                + _bg1_table(bg1)
                + img("plots/gg/gg_background_decomposition_20261212.png",
                      "BG-1: truth classes of the inclusive Z background at the BDT cuts. The classes close to the frozen Z yield; they are not new normalised samples.", 1080)
                + "<p><b>E2 feed-down pilot (not a fit input).</b> The six neutral forced modes were measured with one "
                  "consistent 1,000-event denominator, without a BDT, veto or control region. The mass-only acceptance "
                  "is useful for inventory, not for a likelihood yield. The zero truth-matched counts for &pi;<sup>0</sup>/&eta; "
                  "modes are a label definition (the parent is not 511/531), not zero efficiency.</p>"
                + _feeddown_table(e2)
                + "<p class='note'><b>Result of step 5.</b> The inclusive Z background is measured, not assumed flat. "
                  "Its expected composition is dominated by light-flavour combinatorial (87.0% at BDT &gt;0.4, 73.3% at "
                  "&gt;0.9999), with mis-ID/unmatched rising to 24.4% at the tight cut. The exact BG-1 closure validates "
                  "the bookkeeping but does not replace a fitted template for the missing feed-down modes.</p>",
                anchor="step5")
        + block("Step 6 &mdash; apply the named &pi;<sup>0</sup>/&eta; veto and run the Asimov fit",
                "<p>The named scenario <code>pi0_0p2_eta_1p0</code> rejects a candidate when a resolved &pi;<sup>0</sup> "
                "partner exceeds 0.2 GeV or an &eta; partner exceeds 1.0 GeV. Signal and Zbb efficiencies are measured; "
                "Zcc/Zss/Zud are assumed equal to Zbb by factorisation. The factors are measured at BDT &gt;0.4 and "
                "factorised to the tighter selected cut. Only B<sup>0</sup>, B<sub>s</sub> and total Z are scaled; "
                "B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> remains exactly unchanged. PI endorsement is pending.</p>"
                + veto_table
                + "<p>The veto costs little signal for a good calorimeter and a lot for a poor one: <code>best</code> "
                  "keeps 98.1% of B<sup>0</sup> and 27.1% of Zbb, while nominal IDEA keeps 88.1% of B<sup>0</sup> and "
                  "24.4% of Zbb. This is why the same veto improves the reach much more for <code>best</code> and "
                  "IDEA crystal than for nominal/CLD.</p>"
                + "<p>At each design and cut the expected bin content is the sum of the B<sup>0</sup>, B<sub>s</sub>, "
                  "Z-flavour and fixed &pi;<sup>0</sup>&pi;<sup>0</sup> templates. Asimov data are generated at the "
                  "exact expected bin counts, without statistical fluctuations. Z(B) = &radic;(2&Delta;NLL) tests "
                  "the hypothesis of no signal for that species, with the other signal and total Z yield profiled "
                  "and &pi;<sup>0</sup>&pi;<sup>0</sup> held fixed. The Fisher matrix gives the yield precision. "
                  "The expected upper limit uses a separate Asimov dataset with B<sup>0</sup> absent.</p>"
                + img("plots/gg/gg_feas_veto_factors.png",
                      "Measured veto scale factors and the net significance gain per design. Signal and Zbb are measured; light-flavour factors are assumed equal to Zbb.", 1050)
                + "<p class='note'><b>Result of step 6.</b> The veto is a background-topology measurement, not a signal "
                  "selection: it removes fake &pi;<sup>0</sup>/&eta; partners while keeping most prompt photons. The "
                  "light-flavour factorisation and the lack of a tag&ndash;veto correlation measurement remain assumptions.</p>",
                anchor="step6")
        + block("Step 6b &mdash; toy pseudo-experiments on the historical Zbb-only selection", _toy(toy, img), anchor="step6b")
        + block("Step 7 &mdash; the frozen all-flavour per-design answer",
                "<p>The table below is the frozen 2026-12-12 reference. The BDT is the all-flavour model; the "
                  "reference cut per design minimizes the expected &sigma;(ln(B<sub>s</sub>/B<sup>0</sup>)) among cuts "
                  "with Z(B<sup>0</sup>) &ge; 5, with the named veto. If no cut reaches that regime, the reference is the "
                  "maximum-significance cut and the B<sup>0</sup> result is a limit.</p>"
                + _reach_table(reach)
                + img("plots/gg/gg_sm_reach_20261212.png",
                      "Frozen all-flavour reference: expected B0 significance, Bs precision and B0 upper limit per design, with and without the named veto. The 5-sigma line is a benchmark, not an observation.", 1100)
                + "<p>The expected yields at the reference points make the physics explicit. For <code>best</code> with "
                  f"the veto: B<sup>0</sup> {_num(best_v['yields']['B0'], 1)}, B<sub>s</sub> {_num(best_v['yields']['Bs'], 1)}, "
                  f"Z&rarr;qq&#772; {_sci(best_v['yields']['zbb'], 3)} and B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> "
                  f"{_num(best_v['yields']['pi0pi0'], 1)}. At the nominal reference cut the vetoed yields are "
                  f"B<sup>0</sup> {_num(nom_v['yields']['B0'], 1)}, B<sub>s</sub> {_num(nom_v['yields']['Bs'], 1)}, "
                  f"Z&rarr;qq&#772; {_sci(nom_v['yields']['zbb'], 3)}, with Z(B<sup>0</sup>) = {_num(nom_v['Z_B0'], 2)}. "
                  "The B<sup>0</sup> component is only a few thousand events; background rejection, not raw statistics, "
                  "is the limiting experimental issue.</p>"
                + "<p class='note'><b>Result of step 7.</b> With the named veto every design crosses 5&sigma; for "
                  "B<sup>0</sup>. Without it, nominal IDEA, IDEA towers and CLD fall below the discovery benchmark. "
                  "Their projected no-veto upper limits are 6.66, 6.62 and 7.93 &times;10<sup>&minus;9</sup>, respectively "
                  "(B<sup>0</sup>-absent Asimov, asymptotic). At <code>best</code> the corresponding limit with the veto is "
                  f"{_sci(best_v['ul_bf_B0'])} and the B<sub>s</sub> precision is {_pct(best_v['rel_prec']['Bs'], 2)}. "
                  "This is not an observation and not a feasibility proof.</p>",
                anchor="step7")
        + block("Step 8 &mdash; stress-test the result",
                "<p>The first two stress tests ask whether the frozen answer survives known weaknesses; "
                  "Step 9 adds the third. All are reported as named scenarios, not folded into the frozen baseline.</p>"
                "<h3>E4: remove signal training contamination</h3>"
                "<p>Only B<sup>0</sup>/B<sub>s</sub> signal efficiency and the DSCB template use the hash test split "
                  "(25,023 / 25,002 generated test events; 42,248 stored signal rows; 214,601 frozen cache rows with "
                  "zero truth discrepancies). The Z background, &pi;<sup>0</sup>&pi;<sup>0</sup> yield/template, "
                  "production and veto are held frozen. Test-only <code>best</code> gives 5.940; IDEA crystal 4.784. "
                  "No design changes its qualitative conclusion, and no selection change is justified.</p>"
                + _e4_table(e4)
                + "<h3>E5: add correlated nuisances</h3>"
                "<p>E5 first reproduces all 11 frozen design points (71 metrics each, maximum relative deviation "
                  "3.5&times;10<sup>&minus;7</sup>), then adds six groups: production (B(Z&rarr;bb), f<sub>d</sub>, "
                  "f<sub>s</sub> with HFLAV &rho; = &minus;0.633), Z-flavour fractions, finite-MC Z yields, finite-MC "
                  "exponential slopes, the measured B(B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup>) and its "
                  "efficiency, and a common signal mass/resolution response. The response priors (0.1% mass scale, 10% "
                  "resolution) are hypothesis-only. No control region or new peaking component is included.</p>"
                + _e5_table(e5)
                + "<p>At <code>best</code>, all groups lower Z(B<sup>0</sup>) from 5.892 to 5.496 and Z(B<sub>s</sub>) "
                  "from 31.600 to 16.845; the B<sub>s</sub> precision is dominated by the 8% HFLAV f<sub>s</sub> prior. "
                  "At IDEA crystal, Z(B<sup>0</sup>) falls from 4.733 to 3.499. The response term alone changes "
                  "<code>best</code> to 5.699/16.901; adding all groups gives 5.496/16.845. Forty toys per point are "
                  "exploratory and do not calibrate discovery or limits.</p>"
                + img("plots/gg/gg_simultaneous_fit_20261212.png",
                      "E5: frozen baseline versus nuisance-enabled scenarios. The constrained best value 5.496 is not the frozen 5-sigma result.", 1080)
                + "<p class='note'><b>Result of step 8.</b> The test-only check does not remove the 5&sigma; conclusion; "
                  "the nuisance-enabled check does lower it, to 5.50 for <code>best</code>. Neither is a replacement "
                  "frozen result. The E5 number must not be quoted as 5&sigma; until a control region, the missing "
                  "peaking components and a validated response prior exist.</p>",
                anchor="step8")
        + block("Step 8b &mdash; reproducible B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> rejection stress",
                "<p>The stress test below is generated from the same frozen all-flavour candidate cache, "
                "production normalisation, reference working points and profile-likelihood model as the reach. "
                "The script reproduces the frozen Z(B<sup>0</sup>) baseline with zero bin-by-bin deviation "
                "("
                f"max |&Delta;Z| = {pi0rej['validation']['max_abs_diff']:.1e}"
                "). It is a stress test, not a measurement of an exclusive veto.</p>"
                + _pi0_stress_table(pi0rej)
                + img("plots/gg/gg_pi0pi0_rejection_20261218.png",
                      "B0->pi0pi0 rejection stress: veto-selected Z(B0) with nominal and zero fixed pi0pi0, and no-veto Z(B0) with pi0pi0 removed. The 5-sigma line is an Asimov benchmark.", 1050)
                + "<p><b>Merge/split input.</b> The forced B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> "
                "truth pairs are dominated by resolved &pi;<sup>0</sup> photons "
                f"({_pct(pi0rej['designs']['nominal']['neutral_response'].get('forced_pi0_pair', {}).get('resolved_fraction_all') or 0.0, 1)} resolved; "
                f"{_pct(pi0rej['designs']['nominal']['neutral_response'].get('forced_pi0_pair', {}).get('merged_fraction_all') or 0.0, 1)} merged for "
                "the reference response), and about "
                f"{_pct(pi0rej['designs']['nominal']['neutral_response'].get('forced_pi0_pair', {}).get('vetoable_fraction_all') or 0.0, 1)} "
                "are vetoable under the named partner condition. The merged component is not removable by the pair veto; "
                "the frozen fit therefore keeps the &pi;<sup>0</sup>&pi;<sup>0</sup> yield unchanged as a conservative "
                "fixed peaking background. An illustrative pair-survival scaling is recorded in the JSON but is not "
                "used in the frozen reach.</p>"
                "<p class='note'><b>Result.</b> At PDG normalisation, removing the entire &pi;<sup>0</sup>&pi;<sup>0</sup> "
                "component raises Z(B<sup>0</sup>) by only +0.25 to +0.60. Nominal IDEA, IDEA towers and CLD tolerate "
                "4.1&ndash;5.4&times; larger fixed yields; the high-resolution designs tolerate far more. Without the "
                "named veto, nominal IDEA, IDEA towers and CLD remain below 5&sigma; even with &pi;<sup>0</sup>&pi;<sup>0</sup> "
                "removed: the threshold is set by the Z&rarr;qq neutral-fake veto, not by the fixed "
                "&pi;<sup>0</sup>&pi;<sup>0</sup> component.</p>"
                + "<p><b>Full Asimov metrics when &pi;<sup>0</sup>&pi;<sup>0</sup> is removed.</b> "
                "These rows are the same profile-likelihood calculation with the fixed &pi;<sup>0</sup>&pi;<sup>0</sup> "
                "yield set to zero; signal and Z-background yields are unchanged. They are expected Asimov values, not "
                "measurements.</p>"
                + _pi0_zero_metrics_table(pi0rej)
                + "<p class='upd'>Source: <a href='data/gg_pi0pi0_rejection_20261218.json'>"
                "gg_pi0pi0_rejection_20261218.json</a>, generated by "
                "<code>studies/calo_designs/gg_pi0pi0_rejection.py</code>; inputs "
                "<a href='data/gg_sm_reach_20261212.json'>gg_sm_reach_20261212.json</a> and "
                "<a href='data/gg_neutral_veto_power_20261216.json'>gg_neutral_veto_power_20261216.json</a>.</p>",
                anchor="step8b")
        + block("Step 8c &mdash; expected yields at 10<sup>12</sup>/10<sup>13</sup> Z and MC statistics",
                "<p>The frozen normalization uses <b>N<sub>Z</sub> = 6&times;10<sup>12</sup></b>. "
                "The column labelled <b>10&times;10<sup>12</sup> = 10<sup>13</sup></b> is the literal "
                "<code>10e12</code> scaling and multiplies frozen yields by 10/6 = 1.6667; per "
                "<b>10<sup>12</sup></b> Z divide frozen yields by 6. Yields scale linearly. The expected "
                "signal and Z background below are the same with or without the fixed &pi;<sup>0</sup>&pi;<sup>0</sup> "
                "component; the table lists the background split and raw MC survivors in the fit window.</p>"
                + _expected_yield_table(pi0rej)
                + "<p><b>Literal 10e12 = 10<sup>13</sup> Z expected yields (all designs, &pi;<sup>0</sup>&pi;<sup>0</sup> removed).</b> "
                "The per-10<sup>12</sup> Z values are these divided by 10; the frozen 6&times;10<sup>12</sup> signal values "
                "are the B<sup>0</sup>/B<sub>s</sub> columns of the previous table.</p>"
                + _yield_10e12_table(pi0rej)
                + "<p class='note'><b>How many events were processed.</b> "
                f"Z&rarr;bb: <b>{pi0rej['event_accounting']['zbb_rows_read']:,}</b> input rows "
                f"(<b>{pi0rej['event_accounting']['zbb_effective_events']:,}</b> effective after the 25% "
                "slice test-split &times;4 weight; "
                f"{pi0rej['event_accounting']['zbb_slice_rows']:,} slice + "
                f"{pi0rej['event_accounting']['zbb_soft_rows']:,} soft). "
                f"Z&rarr;cc/ss/ud: {pi0rej['event_accounting']['zqq_effective_events']['zcc']:,} / "
                f"{pi0rej['event_accounting']['zqq_effective_events']['zss']:,} / "
                f"{pi0rej['event_accounting']['zqq_effective_events']['zud']:,} candidates. "
                f"Signal generated: {pi0rej['event_accounting']['signal_generated']['bd2gammagamma']:,} "
                f"B<sup>0</sup>&rarr;&gamma;&gamma;, {pi0rej['event_accounting']['signal_generated']['bs2gammagamma']:,} "
                f"B<sub>s</sub>&rarr;&gamma;&gamma;, {pi0rej['event_accounting']['signal_generated']['bd2pi0pi0']:,} "
                "B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup>; all in "
                f"{pi0rej['event_accounting']['files_total']:,} files. The processed effective Z&rarr;bb "
                f"sample is {100 * pi0rej['designs']['nominal']['baseline']['mc_stats']['events_for_10x_lower_mc_error']['already_processed_fraction_of_frozen_teraz_zbb']:.3f}% "
                "of the frozen Tera-Z Z&rarr;bb production "
                f"({pi0rej['normalization']['N_Z_B_Zbb']:.2e} events).</p>"
                + _nominal_scale_table(pi0rej)
                + "<p><b>MC statistical reach and the cost of more Z&rarr;bb.</b> "
                f"At the reference cut the nominal fit window contains "
                f"{pi0rej['designs']['nominal']['baseline']['mc_stats']['raw_fit_survivors_total']} raw Z candidates "
                f"({pi0rej['designs']['nominal']['baseline']['mc_stats']['raw_fit_survivors_by_flavour']['zbb']} Z&rarr;bb), "
                f"giving MC statistical uncertainty {_pct(pi0rej['designs']['nominal']['baseline']['mc_stats']['relative_mc_stat_total'], 1)} "
                f"on the total Z background and {_pct(pi0rej['designs']['nominal']['baseline']['mc_stats']['relative_mc_stat_zbb'], 1)} "
                "on the Z&rarr;bb part. The other designs have 587 (crystal/ALLEGRO/GRAiNITA/best) or 410 (CLD) "
                "raw survivors, 4.4&ndash;5.2% total MC uncertainty. "
                "Reducing that MC uncertainty by 10&times; (one order) needs 100&times; events: "
                f"{_sci(pi0rej['designs']['nominal']['baseline']['mc_stats']['events_for_10x_lower_mc_error']['needed_zbb_effective_events'])} "
                "effective Z&rarr;bb events "
                f"({_sci(pi0rej['designs']['nominal']['baseline']['mc_stats']['events_for_10x_lower_mc_error']['needed_zbb_rows_read'])} rows read), "
                f"{100 * pi0rej['designs']['nominal']['baseline']['mc_stats']['events_for_10x_lower_mc_error']['fraction_of_frozen_teraz_zbb_events']:.1f}% "
                "of the frozen Tera-Z Z&rarr;bb sample. Reducing it by 100&times; needs 10<sup>4</sup>&times; events, "
                f"{pi0rej['designs']['nominal']['baseline']['mc_stats']['events_for_100x_lower_mc_error']['fraction_of_frozen_teraz_zbb_events']:.1f}&times; "
                "the entire frozen Tera-Z Z&rarr;bb sample: impossible with inclusive Tera-Z alone; it needs "
                "filtered/importance-sampled production of the high-BDT tail.</p>"
                + "<p class='warn'><b>More MC does not lower the physical Z&rarr;bb background.</b> More MC lowers the "
                "statistical uncertainty on its estimate and resolves the fit-tail shape; selection/BDT lowers the "
                "background yield. In the nominal scan the expected Z background with fixed &pi;<sup>0</sup>&pi;<sup>0</sup> "
                f"falls from {reach['designs']['nominal']['cuts']['0.9995']['pi0_0p2_eta_1p0']['yields']['zbb']:,.0f} at BDT 0.9995 "
                f"to {reach['designs']['nominal']['cuts']['0.9999']['pi0_0p2_eta_1p0']['yields']['zbb']:,.0f} at 0.9999 "
                f"(Z(B<sup>0</sup>) = {reach['designs']['nominal']['cuts']['0.9999']['pi0_0p2_eta_1p0']['Z_B0']:.2f}) and "
                f"{reach['designs']['nominal']['cuts']['0.99998']['pi0_0p2_eta_1p0']['yields']['zbb']:,.0f} at 0.99998 "
                f"(Z(B<sup>0</sup>) = {reach['designs']['nominal']['cuts']['0.99998']['pi0_0p2_eta_1p0']['Z_B0']:.2f}, "
                f"{reach['designs']['nominal']['cuts']['0.99998']['info']['zbb']['raw']} raw survivors). "
                "Thus another order of magnitude in physical background rejection already pushes the nominal design "
                "below 5&sigma; with the current discriminant; it requires a better discriminant and more selected-region "
                "MC, not only a larger inclusive sample.</p>"
                "<p class='upd'>Sources: <a href='data/gg_pi0pi0_rejection_20261218.json'>"
                "gg_pi0pi0_rejection_20261218.json</a> and "
                "<a href='data/gg_sm_reach_20261212.json'>gg_sm_reach_20261212.json</a>.</p>",
                anchor="step8c")
        + block("Step 9 &mdash; explicit b tag and the BF-ratio sensitivity",
                "<p>The frozen 25-input BDT already contains the ten <code>gg_ft_*</code> scores, but has no rectangular "
                  "b-tag requirement. The new measurement attaches <code>gg_ft_B_other</code> to every frozen candidate "
                  "by the exact (event, rounded mass) key (6,188 Stage-1 files, 1,116,215 rows). The threshold "
                  "<code>&gt;0.5</code> is applied after the BDT, so it is not an independent tag. Efficiencies are "
                  "conditional on the frozen BDT and the 4.6&ndash;6.0 GeV window.</p>"
                + _tag_efficiency_table(tag)
                + "<p>Zero entries are MC statements, not physical zeros. The projection replaces them with the one-sided "
                  "3/n upper bound: Zss &lt;3.45% and Zud &lt;0.39% at 0.9999; Zcc &lt;9.1%, Zss &lt;7.7% and "
                  "Zud &lt;0.86% at 0.99995. The tag keeps 93&ndash;94% of the reconstructed B<sup>0</sup>/B<sub>s</sub> "
                  "signal and about 95% of the fixed B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> component.</p>"
                + _tag_yield_table(tag)
                + "<p>At the selected <code>best</code> point the tag changes the vetoed yields from "
                  f"Z&rarr;qq&#772; {_sci(best_v['yields']['zbb'], 3)} to {_sci(tagr['points']['best:0.9999']['yields_after_veto']['tagged']['Z_total'], 3)}, "
                  f"and B<sup>0</sup> from {best_v['yields']['B0']:,.0f} to {tagr['points']['best:0.9999']['yields_after_veto']['tagged']['B0']:,.0f}; "
                  "the B<sub>s</sub> yield changes from "
                  f"{best_v['yields']['Bs']:,.0f} to {tagr['points']['best:0.9999']['yields_after_veto']['tagged']['Bs']:,.0f}. "
                  "The tag does not alter the templates or the shape fit.</p>"
                + "<p>To convert the two signal strengths into a theory-facing number, define "
                  "R<sub>&gamma;&gamma;</sub> = &#8492;(B<sub>s</sub>&rarr;&gamma;&gamma;) / "
                  "&#8492;(B<sup>0</sup>&rarr;&gamma;&gamma;) and "
                  "r<sub>&lambda;</sub> = &lambda;<sub>B<sub>d</sub></sub>/&lambda;<sub>B<sub>s</sub></sub>. "
                  "At leading order in the tagged-coherent time-integrated convention, "
                  "R<sub>&gamma;&gamma;</sub> &asymp; 33.80 r<sub>&lambda;</sub><sup>2</sup>, hence "
                  "&sigma;(r<sub>&lambda;</sub>) = &frac12; &sigma;(ln R). The E5 Fisher covariance gives "
                  "&sigma;(ln R) from the two signal-strength errors and their correlation; the external HFLAV "
                  "f<sub>d</sub>/f<sub>s</sub> ratio adds 9.18% on R (4.59% on r<sub>&lambda;</sub>) in quadrature.</p>"
                + _tag_reach_table(tagr)
                + img("plots/gg/gg_btag_reach_20261212.png",
                      "Left: expected sigma(r_lambda); right: expected B0 significance, frozen versus the measured b-tag scenario. The tag scales frozen yields; no new selection or fit is performed.", 1080)
                + "<p class='note'><b>Result of step 9.</b> The explicit tag is a large named gain: at <code>best</code>, "
                  "Z(B<sup>0</sup>) rises from 5.89 to 35.05 and &sigma;(r<sub>&lambda;</sub>) falls from 9.8% to 4.9% "
                  "including the external f<sub>d</sub>/f<sub>s</sub> term. It is not a frozen result: the tag is not "
                  "independent of the BDT, no data/MC scale factor exists, the tag&ndash;veto correlation is not measured, "
                  "and the leading-power relation has 10&ndash;20% subleading corrections (a 5&ndash;10% scale on "
                  "r<sub>&lambda;</sub>). The tag projection has no E5 nuisances.</p>",
                anchor="step9")
        + block("Step 9b &mdash; frozen all-flavour ratio: precision measurement or limit",
                "<p>The frozen 2026-12-12 reference trains on all four Z&rarr;bb/cc/ss/ud classes with equal total "
                "weight per flavour and keeps five candidate-jet and five other-jet <code>gg_ft_*</code> inputs. The reference "
                "cut per design minimizes the expected &sigma;(ln(B<sub>s</sub>/B<sup>0</sup>)) among cuts with "
                "Z(B<sup>0</sup>) &ge; 5; otherwise it is the maximum-significance cut. This is the precision reference, "
                "not the old significance-only working point.</p>"
                + _table(["design", "BDT", "Z(B<sup>0</sup>) no veto", "Z(B<sup>0</sup>) veto",
                          "Z(B<sub>s</sub>) veto", "&sigma;(B<sup>0</sup>)/B<sup>0</sup>",
                          "&sigma;(B<sub>s</sub>)/B<sub>s</sub>", "&sigma;(R)/R", "&sigma;(r<sub>&lambda;</sub>)/r<sub>&lambda;</sub>", "regime"],
                         [[LAB.get(d, d), f"{p['cut']:g}", _num(freach['designs'][d]['cuts'][str(p['cut'])]['none']['Z_B0'], 2),
                           _num(p['Z_B0'], 2), _num(p['Z_Bs'], 1), _pct(p['B0_rel_precision']),
                           _pct(p['Bs_rel_precision'], 2), _pct(p['sigma_R_over_R_total']),
                           _pct(p['sigma_r_lambda_over_r_lambda_total']), p['measurement_regime']]
                          for d, p in fratio["points"].items()])
                + "<p><b>The physics statement.</b> Without the veto nominal IDEA, IDEA towers and CLD fall below "
                  "the discovery benchmark at these cuts; for these cases we report B<sup>0</sup> limit projections "
                  "rather than a precision on the ratio. The named veto takes all three above 5&sigma; in this model.</p>"
                + "<p>At the frozen reference points, the all-flavour model gives &sigma;(r<sub>&lambda;</sub>)/r<sub>&lambda;</sub> "
                  "of 10.3% (nominal), 5.0% (IDEA crystal), 6.4% (ALLEGRO), 5.5% (GRAiNITA), 11.3% (CLD) and "
                  "4.8% (<code>best</code>), including the external f<sub>d</sub>/f<sub>s</sub> term. The corresponding "
                  "&sigma;(R)/R range is 9.6&ndash;22.5%. The inclusive Z background is dominated by Z&rarr;bb. "
                  "The number of surviving light-flavour MC candidates is too small for a precise leakage estimate.</p>"
                + img("plots/gg/gg_flavour_ratio_20261212.png",
                      "All-flavour BDT: expected BF-ratio and lambda-ratio precision with the optimized cut, statistical and with the external fragmentation term.", 1080)
                + "<p class='warn'>The detector scenarios share the same BDT inputs and differ through the emulated "
                  "mass response and the named veto. The ROC is held out by event hash; the reach itself reuses training "
                  "events for Zcc/Zss/Zud and does not restrict the signal to a held-out split. The Zcc/Zss/Zud samples "
                  "also passed the old storage cut. No tag calibration, tag&ndash;veto correlation, background-shape "
                  "or theory nuisance is included. The leading-power relation can shift r<sub>&lambda;</sub> by 5&ndash;10%.</p>"
                + "<p>Evidence: <code>docs/data/gg_flavour_bdt_20261212.json</code>, "
                  "<code>docs/data/gg_sm_reach_20261212.json</code>, "
                  "<code>docs/data/gg_flavour_ratio_20261212.json</code>; "
                  "model <code>/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/studies/gg_flavour_bdt_20261212/model/model.json</code>.</p>",
                anchor="step9b")
        + block("Step 10 &mdash; what is established, what is not, and the next measurement",
                _table(["established by this study", "not established"], [
                    ["Expected Asimov reach under the documented full-background model", "An observed signal or a measured branching fraction"],
                    ["Frozen 2026-12-12 all-flavour model: every design crosses 5&sigma; for B<sup>0</sup> with the veto; nominal 6.20, CLD 5.56", "That any real detector is guaranteed to reach 5&sigma;"],
                    ["Without veto, nominal IDEA, IDEA towers and CLD fall below the 5&sigma; benchmark", "That the veto works equally on Z&rarr;cc/ss/ud"],
                    ["The modelled inclusive Z background is Zbb-dominated", "A precise light-flavour leakage or complete feed-down estimate"],
                    ["E3 analytic propagation closes the same-chunk core width over 0.91&ndash;1.02", "A validated regenerated response, natural width or tail model"],
                    ["E4 test-only signal leaves the qualitative conclusion unchanged", "Independent background validation or removal of the shared &pi;<sup>0</sup>&pi;<sup>0</sup> contamination"],
                    ["E5 recovers the frozen closure and quantifies nuisance degradation", "A calibrated nuisance-enabled 5&sigma; or coverage result"],
                    ["Profile-likelihood toy fits reproduce the frozen Asimov fit and show the expected spread", "A toy-calibrated CL<sub>s</sub>/coverage model, including E5 nuisances"],
                    ["The measured tag gives a named 4.9% &sigma;(r<sub>&lambda;</sub>) projection", "A frozen tag result or a data/MC tag scale factor"],
                    ["All-flavour BDT + veto: all designs cross 5&sigma; for B<sup>0</sup>; the ratio reaches 4.8--11.3%", "An independent tag calibration, E5 nuisances on the new cut, or a theory-grade extraction"],
                ], "text")
                + "<p><b>Limitations that must travel with every number.</b></p><ol>"
                "<li><b>Tight-cut MC statistics:</b> nominal IDEA has 807/6/1/1 Zbb/Zcc/Zss/Zud rows at its reference "
                "cut. At cut 0.9998 neither Zss nor Zud has a survivor; the fit does not propagate zero-count limits "
                "or exponential shape uncertainty.</li>"
                "<li><b>Factorisation:</b> signal and Zbb veto factors are measured at BDT &gt;0.4; the tighter-cut and "
                "light-flavour factorisation is assumed. The &pi;<sup>0</sup>&pi;<sup>0</sup> yield is not veto-scaled.</li>"
                "<li><b>Shape transfer:</b> nominal Delphes BDT inputs and fake-Z mass shape are used for every design; "
                "the emulated alternatives are truth-level responses on the same production, not regenerated samples.</li>"
                "<li><b>Tagging scope:</b> the frozen 2026-12-12 BDT trains on all four Z flavours; the explicit tag stress test "
                "uses the same candidates whose BDT already contains the ten <code>gg_ft_*</code> scores. It is not an independent tag and has no "
                "data/MC scale factor.</li>"
                "<li><b>Sample reuse:</b> the reach includes Zcc/Zss/Zud training events and does not hold out the "
                "signal. The E4 signal-only stress test belongs to the historical BDT, not the new selection.</li>"
                "<li><b>Model scope:</b> no full systematics, fit-model uncertainty, data-driven background normalisation, "
                "photon-misID scenario or exhaustive non-Z background cocktail. Only B<sup>0</sup>&rarr;&pi;<sup>0</sup>&pi;<sup>0</sup> "
                "has a generated, selected and normalised feed-down template.</li>"
                "<li><b>Emulation:</b> truth-level own-parent ECAL model, not full detector simulation; exploratory design "
                "cards and angular assumptions remain.</li></ol>"
                + "<p><b>What would change the answer.</b> In physics order: a direct light-flavour veto measurement or an "
                  "explicit PI endorsement of factorisation; larger tight-cut Z&rarr;qq&#772; samples and a shape-uncertainty "
                  "treatment; the five missing 100k neutral feed-down samples and a BDT-selected feed-down audit; an independent "
                  "signal production; a regenerated detector alternative for at least one design; control regions and a "
                  "data-driven background normalisation; photon-misID and non-Z backgrounds. A larger Zbb cluster-prototype "
                  "run is not justified before the cluster builder, resource envelope and acceptance criteria are defined.</p>"
                + "<p><b>PI decisions requested:</b> (1) endorse or reject <code>pi0_0p2_eta_1p0</code>, including its "
                  "light-flavour factorisation; (2) accept the 0.9999/0.99995 working-point family with the MC-statistics "
                  "caveat, or require larger tight-cut production; (3) approve the truth-labelled inclusive Z&rarr;qq&#772; "
                  "decomposition as the primary method for radiative/partially reconstructed fakes; (4) require a measured "
                  "light-flavour veto and mis-ID scenario; (5) authorize one regenerated detector alternative before a "
                  "detector-systematics claim.</p>"
                + "<p class='warn'><b>Claim boundary.</b> All significance, limit and precision numbers on this page are "
                  "expected Asimov sensitivities unless explicitly labelled as a Poisson toy. The 5&sigma; line is a benchmark, "
                  "not an observation. The toy fits validate the fit/limit machinery and show the pseudo-experiment spread; "
                  "they are not data and not a full CL<sub>s</sub> calibration. The E5 5.496 and the "
                  "tag 35.05 are named stress tests at the old working point, not replacements for the frozen 2026-12-12 result.</p>",
                anchor="step10")
        + block("Reproduce and provenance",
                "<p>The page is generated from the frozen/named JSON below; it does not rerun generation, reconstruction, "
                  "BDT training, veto measurement, the reach fit or E5.</p>"
                + _table(["product", "role"], [
                    ["<code>docs/data/gg_sm_reach_20261212.json</code>", "frozen all-flavour reference, all designs and BDT points"],
                    ["<code>docs/data/gg_sm_reach_20261210.json</code>", "historical Zbb-only frozen reach"],
                    ["<code>docs/data/gg_detector_response_20261212.json</code>", "E3 response closure and resolution budget"],
                    ["<code>docs/data/gg_test_split_validation_20261211.json</code>", "E4 test-only signal validation"],
                    ["<code>docs/data/gg_simultaneous_fit_20261212.json</code>", "E5 nuisance fit and toys"],
                    ["<code>docs/data/gg_background_decomposition_20261212.json</code>", "BG-1 truth decomposition"],
                    ["<code>docs/data/gg_flavour_tag_background_20261212.json</code>", "full Stage-1 explicit-tag efficiencies"],
                    ["<code>docs/data/gg_btag_reach_20261212.json</code>", "tag-efficiency-scaled ratio projection"],
                    ["<code>docs/data/gg_toy_fit_20261212.json</code>", "profile-likelihood toy fits, significance and limits"],
                    ["<code>docs/data/gg_feeddown_pilot_20261211.json</code>", "E2 mass-only feed-down checkpoint"],
                    ["<code>docs/data/gg_normalization_scenarios_20261211.json</code>", "E1 normalisation scenarios"],
                    ["<code>docs/GG_B0_BS_GAMMAGAMMA_STUDY.md</code>", "detailed study note and extension programme"],
                ], "text")
                + "<p>See the <code>Reproduction and provenance</code> section of the study README for the current "
                  "all-flavour commands. The historical stress tests below use the original Zbb-scored cache.</p>"
                + "<pre>"
                  "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 myenv/bin/python studies/calo_designs/gg_detector_response.py \\\n"
                  "  --reco-config config/b2gammagamma_reco_v5_mva_calo_v3.json \\\n"
                  "  --out docs/data/gg_detector_response_20261212.json \\\n"
                  "  --fig studies/calo_designs/figures/gg_detector_response_20261212.png\n\n"
                  "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 myenv/bin/python studies/calo_designs/gg_simultaneous_fit.py \\\n"
                  "  --cands /tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet \\\n"
                  "  --frozen-json docs/data/gg_sm_reach_20261210.json --toys 40 --seed 20261211 \\\n"
                  "  --out docs/data/gg_simultaneous_fit_20261212.json\n\n"
                  "myenv/bin/python studies/calo_designs/gg_flavour_tag_background.py --workers 12\n"
                  "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 myenv/bin/python studies/calo_designs/gg_btag_reach.py \\\n"
                  "  --points nominal idea_delphes idea_crystal cld best allegro grainita \\\n"
                  "  --out docs/data/gg_btag_reach_20261212.json \\\n"
                  "  --fig studies/calo_designs/figures/gg_btag_reach_20261212.png\n\n"
                  "OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 myenv/bin/python studies/calo_designs/gg_toy_fit.py \\\n"
                  "  --cands /tmp/rquaglia@cern.ch/gg_sm_reach/cands_with_zqq.parquet \\\n"
                  "  --out docs/data/gg_toy_fit_20261212.json \\\n"
                  "  --figdir studies/calo_designs/figures --toys 500 --seed 20261212\n\n"
                  "python3 tools/radiative_site/build_site.py</pre>"
                + "<p class='upd'>Slides: current <a href='slides/b0_gammagamma_flavour_20261218.pdf'>all-flavour reference + "
                  "geometry, toy and &pi;<sup>0</sup>&pi;<sup>0</sup> detail (2026-12-18, 31 frames)</a>; previous <a href='slides/b0_gammagamma_flavour_20261212.pdf'>"
                  "2026-12-12 all-flavour snapshot</a>; historical <a href='slides/b0_gammagamma_feasibility_20261211.pdf'>"
                  "full-method review (2026-12-11, 22 frames)</a>. This page is the updated synthesis. "
                  "The detailed Method/Results blocks remain on "
                  "<a href='bgammagamma.html#feasibility'>B<sub>q</sub>&rarr;&gamma;&gamma;</a> and "
                  "<a href='gg_systematics.html'>the systematics page</a>.</p>",
                anchor="provenance")
    )
    return page("b2gg_study.html", "B<sup>0</sup>/B<sub>s</sub>&rarr;&gamma;&gamma;: complete study and sensitivity", body)
