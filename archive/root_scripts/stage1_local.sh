RUN_TAG=stage1_v3_new_decay_20261003
OUT_DIR="$PWD/outputs/analysis/studies/$RUN_TAG"
mkdir -p "$OUT_DIR"
RECO_CONFIG="$PWD/config/lb_reco_preselection_15mev_45_65_3d.json"
INPUT_DIR=/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs

# LB_RECO_CONFIG="$RECO_CONFIG" fccanalysis run analysis/studies/lb2lambda_gamma_reco.py \
#   --files-list "$INPUT_DIR/Lb2LambdaGammaPhysics_nev100000_IDEA_edm4hep.root" \
#   --output "$OUT_DIR/signal_physics_stage1_v3.root" --ncpus 4

# LB_RECO_CONFIG="$RECO_CONFIG" fccanalysis run analysis/studies/lb2lambda_gamma_reco.py \
#   --files-list "$INPUT_DIR/Lb2LambdaGamma_nev100000_IDEA_edm4hep.root" \
#   --output "$OUT_DIR/signal_phsp_stage1_v3.root" --ncpus 4

# LB_RECO_CONFIG="$RECO_CONFIG" fccanalysis run analysis/studies/lb2lambda_gamma_reco.py \
#   --files-list "$INPUT_DIR/Lb2LambdaEta_nev100000_IDEA_edm4hep.root" \
#   --output "$OUT_DIR/lbgamma_eta_as_one_photon_stage1_v3.root" --ncpus 4