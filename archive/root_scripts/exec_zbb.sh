# generate stuff for condor
env -u PYTHONPATH -u PYTHONHOME myenv/bin/python \
  studies/reconstruction/split_input_file_list.py \
  --input-list config/zbb_condor_pilot_1file.txt \
  --output-dir outputs/analysis/studies/zbb_condor_pilot/batches \
  --n-shards 1 \
  --job-spec-dir outputs/analysis/studies/zbb_condor_pilot_condor/jobs \
  --queue-list outputs/analysis/studies/zbb_condor_pilot_condor/jobs.txt \
  --output-root /eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/zbb_full_condor/pilot_1000 \
  --ncpus 1 --event-limit 1000 \
  --reco-config config/lb_reco_preselection_15mev_45_65.json

# smoke test to submit the card with condor.


# all files 
env -u PYTHONPATH -u PYTHONHOME myenv/bin/python \
  studies/reconstruction/split_input_file_list.py \
  --input-list config/zbb_winter2023_full_file_list.txt \
  --output-dir condor/zbb_winter2023_full/batches \
  --n-shards 1200 \
  --job-spec-dir condor/zbb_winter2023_full/job_cards \
  --queue-list condor/zbb_winter2023_full/jobs.txt \
  --output-root /eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/zbb_full_condor \
  --ncpus 1 --event-limit all \
  --reco-config config/lb_reco_preselection_15mev_45_65.json
cat condor/zbb_winter2023_full/job_cards/job_000.txt
cat condor/zbb_winter2023_full/batches/file_list_chunk0.txt