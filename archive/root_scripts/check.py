import ROOT as r
r.EnableImplicitMT(32)
r.gROOT.SetBatch(True)
lblgamma_physics = ["/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/nominal_preselection_100k_signal_physics_reco.root"]
lblgamma_zbb = ["/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/zbb_full_condor/native_batch/p8_ee_Zbb_ecm91/chunk_*.root"]
r.gInterpreter.Declare(r"""
ROOT::RVecF flatten_rvec_vecf(const ROOT::RVec<std::vector<float>>& v) {
  ROOT::RVecF out;
  for (const auto& inner : v)
    out.insert(out.end(), inner.begin(), inner.end());
  return out;
}
""")
if __name__ == "__main__":
    print("ROOT version:", r.gROOT.GetVersion())
    
    offline_selection = """
    1000*abs(lambda_mass - 1.115683) < 15
    """
    
    df_signal = r.RDataFrame("events", lblgamma_physics)
    df_signal = df_signal.Filter(offline_selection)
    df_zbb = r.RDataFrame("events", lblgamma_zbb)
    df_zbb = df_zbb.Filter(offline_selection)
        
    # print( df_signal.GetColumnType("gamma_combo_other_gamma_mass"))
    # print( df_zbb.GetColumnType("gamma_combo_other_gamma_mass"))
    # exit() 
    
    hists_signal = {
        "lambda_mass"  :            df_signal.Histo1D(("lambda_mass", "lambda_mass; m(#Lambda^{0}) [GeV/c]", 200, 1.100, 1.130), "lambda_mass"),      
        "lb_mass"  :                df_signal.Histo1D(("lb_mass", "lb_mass; m(Lgamma) [GeV/c]", 100, 4, 7), "lb_mass"),
        "lambda_d0_sig" :           df_signal.Histo1D(("lambda_d0_sig", "lambda_d0_sig; d_{0} #Lambda^{0} signficance", 100, 0, 100), "lambda_d0_sig"),
        "lambda_flight_rxy_sigma" : df_signal.Histo1D(("lambda_flight_rxy_sigma", "lambda_flight_rxy_sigma; #Lambda^{0} flight significance", 100, 0, 20), "lambda_flight_rxy_sigma"),
        "lb_photon_energy" :        df_signal.Histo1D(("lb_photon_energy", "lb_photon_energy; E(#gamma) [GeV]", 100, 0, 100), "lb_photon_energy"),
        "gamma_combo_other_gamma_mass": df_signal.Define( "gamma_combo_other_gamma_mass_flat", "flatten_rvec_vecf(gamma_combo_other_gamma_mass)" )\
                                                 .Histo1D(("gamma_combo_other_gamma_mass", "gamma_combo_other_gamma_mass; m(#gamma#gamma) [GeV/c]", 1000, 0, 5), "gamma_combo_other_gamma_mass_flat"),
        "gamma_combo_other_gamma_mass_zoom": df_signal.Define( "gamma_combo_other_gamma_mass_flat", "flatten_rvec_vecf(gamma_combo_other_gamma_mass)" )\
                                                 .Histo1D(("gamma_combo_other_gamma_mass", "gamma_combo_other_gamma_mass; m(#gamma#gamma) [GeV/c]", 500, 0, 1), "gamma_combo_other_gamma_mass_flat"),                                                 
    }
    hists_zbb = {
        "lambda_mass"  : df_zbb.Histo1D(("lambda_mass", "lambda_mass; m(#Lambda^{0}) [GeV/c]", 200, 1.100, 1.130), "lambda_mass"),
        "lb_mass"  : df_zbb.Histo1D(("lb_mass", "lb_mass; m(Lgamma) [GeV/c]", 100, 4, 7), "lb_mass"),
        "lambda_d0_sig" : df_zbb.Histo1D(("lambda_d0_sig", "lambda_d0_sig; d_{0} #Lambda^{0} signficance", 100, 0, 100), "lambda_d0_sig"),        
        "lambda_flight_rxy_sigma" : df_zbb.Histo1D(("lambda_flight_rxy_sigma", "lambda_flight_rxy_sigma; #Lambda^{0} flight significance", 100, 0, 20), "lambda_flight_rxy_sigma"),
        "lb_photon_energy" : df_zbb.Histo1D(("lb_photon_energy", "lb_photon_energy; E(#gamma) [GeV]", 100, 0, 100), "lb_photon_energy"),
        "gamma_combo_other_gamma_mass": df_zbb.Define( "gamma_combo_other_gamma_mass_flat", "flatten_rvec_vecf(gamma_combo_other_gamma_mass)" )\
                                               .Histo1D(("gamma_combo_other_gamma_mass", "gamma_combo_other_gamma_mass; m(#gamma#gamma) [GeV/c]", 1000, 0, 5), "gamma_combo_other_gamma_mass_flat"),
        "gamma_combo_other_gamma_mass_zoom": df_zbb.Define( "gamma_combo_other_gamma_mass_flat", "flatten_rvec_vecf(gamma_combo_other_gamma_mass)" )\
                                               .Histo1D(("gamma_combo_other_gamma_mass", "gamma_combo_other_gamma_mass; m(#gamma#gamma) [GeV/c]",  500, 0, 1), "gamma_combo_other_gamma_mass_flat"),                                               
    }
    r.gStyle.SetOptTitle(0)
    # signal_gen = 100.000
    # zbb_gen = 100.000
    # signal_scale_bfs 
    for name  in hists_signal.keys():
        c = r.TCanvas(name, name, 800, 600)
        hist_signale = hists_signal[name].GetValue()
        hist_zbbe = hists_zbb[name].GetValue()
        hist_signale.SetLineColor(r.kRed)
        hist_zbbe.SetLineColor(r.kBlue)
        hist_signale.SetLineWidth(2)
        hist_zbbe.SetLineWidth(2)
        hist_signale.Scale(1.0 / hist_signale.Integral())
        hist_zbbe.Scale(1.0 / hist_zbbe.Integral())
        hist_signale.SetTitle(f"Signal; {hist_signale.GetXaxis().GetTitle()}; Normalized entries")
        hist_zbbe.SetTitle(f"Zbb; {hist_zbbe.GetXaxis().GetTitle()}; Normalized entries")
        hist_signale.SetFillColorAlpha(r.kRed, 0.3)
        hist_zbbe.SetFillColorAlpha(r.kBlue, 0.3)
                
        hist_signale.GetYaxis().SetRangeUser(0, max(hist_signale.GetMaximum(), hist_zbbe.GetMaximum()) * 1.2)
        hist_zbbe.GetYaxis().SetRangeUser(0, max(hist_signale.GetMaximum(), hist_zbbe.GetMaximum()) * 1.2)
        hist_signale.Draw("HIST")
        hist_zbbe.Draw("HIST same")

        r.gPad.BuildLegend(0.7, 0.7, 0.9, 0.9)
        c.SaveAs(f"plots_checks/{name}_signal.png")