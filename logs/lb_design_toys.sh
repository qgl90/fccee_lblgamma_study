#!/usr/bin/env bash
# Per-design alpha_gamma toys (configuration A, alpha_gamma = 0.82, 64 toys) with the unchanged macro.
# Toys run in node-local /tmp (ROOT output), then summaries and merged trees are copied to EOS and the
# summaries into the repository (rootfit_mh/studies/fccee_v5_shapes/out_designs_20261205/<design>/toy_summary.json).
set -u
cd /afs/cern.ch/work/r/rquaglia/fcc_ee/fccee_lblgamma_study/rootfit_mh/studies
for d in nominal idea_delphes idea_crystal cld allegro grainita best; do
  in=fccee_v5_shapes/out_designs_20261205/$d; out=/tmp/rquaglia/fccee_lblgamma_study/lb_design_toys/$d
  ./run_fccee_toys.sh $in $out 32 2 16 > /dev/null 2>&1 || { echo "toys failed $d"; continue; }
  env -u PYTHONPATH -u PYTHONHOME ../../myenv/bin/python analyze_toys.py $out --label "design $d" > /dev/null 2>&1
  mkdir -p /eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/toys/lb_designs_alpha0p82_20261205/$d && /bin/cp -f $out/toy_summary.json $out/toys_merged.root /eos/lhcb/lbdt3/user/rquaglia/fcc_ee/calo_designs/toys/lb_designs_alpha0p82_20261205/$d/ && /bin/cp -f $out/toy_summary.json $in/toy_summary.json
  python3 -c "import json;a=json.load(open('$out/toy_summary.json'))['alphaG'];print('done', '$d', 'sigma', round(a['mean_error'],5), 'mean', round(a['mean_fit'],4), 'pull', round(a['pull_width'],2))"
done
echo end $(date)
