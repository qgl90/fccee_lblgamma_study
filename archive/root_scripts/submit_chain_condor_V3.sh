##################################
# submit_chain_condor_V3.sh samples
# Author : rquaglia (rquaglia@cern.ch)
##################################

#cd /afs/cern.ch/work/r/rquaglia/fcc_ee/fccee_lblgamma_study
#source external/FCCAnalyses/setup.sh
unset LB_RECO_CONFIG

SAMPLE=Zbb
SAMPLE_LOWER="${SAMPLE,,}"
INPUT_GLOB="/eos/experiment/fcc/ee/generation/DelphesEvents/winter2023/IDEA/p8_ee_${SAMPLE}_ecm91/events_*.root"
OUTPUT_EOS="/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/${SAMPLE_LOWER}_full_condor/native_batch_3d_activity_v3"

# fccanalysis run analysis/studies/analysis_preselection_zbb.py \
#   --input-glob "$INPUT_GLOB" --chunks 1200 \
#   --comp-group group_u_LHCBT3.e_lhcb_lbd --queue workday --ncpus 4 \
#   --output-eos "$OUTPUT_EOS" --eos-type eoslhcb --check-only
# actually submit the jobs to condor with the following command:  
fccanalysis run analysis/studies/analysis_preselection_zbb.py \
  --input-glob "$INPUT_GLOB" --chunks 1200 \
  --comp-group group_u_LHCBT3.e_lhcb_lbd --queue workday --ncpus 4 \
  --output-eos "$OUTPUT_EOS" --eos-type eoslhcb


SAMPLE=Zcc
SAMPLE_LOWER="${SAMPLE,,}"
INPUT_GLOB="/eos/experiment/fcc/ee/generation/DelphesEvents/winter2023/IDEA/p8_ee_${SAMPLE}_ecm91/events_*.root"
OUTPUT_EOS="/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/${SAMPLE_LOWER}_full_condor/native_batch_3d_activity_v3"

# fccanalysis run analysis/studies/analysis_preselection_zbb.py \
#   --input-glob "$INPUT_GLOB" --chunks 1200 \
#   --comp-group group_u_LHCBT3.e_lhcb_lbd --queue workday --ncpus 4 \
#   --output-eos "$OUTPUT_EOS" --eos-type eoslhcb --check-only
fccanalysis run analysis/studies/analysis_preselection_zbb.py \
  --input-glob "$INPUT_GLOB" --chunks 1200 \
  --comp-group group_u_LHCBT3.e_lhcb_lbd --queue workday --ncpus 4 \
  --output-eos "$OUTPUT_EOS" --eos-type eoslhcb


SAMPLE=Zss
SAMPLE_LOWER="${SAMPLE,,}"
INPUT_GLOB="/eos/experiment/fcc/ee/generation/DelphesEvents/winter2023/IDEA/p8_ee_${SAMPLE}_ecm91/events_*.root"
OUTPUT_EOS="/eos/lhcb/lbdt3/user/rquaglia/fcc_ee/lblgamma/outputs/${SAMPLE_LOWER}_full_condor/native_batch_3d_activity_v3"

# fccanalysis run analysis/studies/analysis_preselection_zbb.py \
#   --input-glob "$INPUT_GLOB" --chunks 1200 \
#   --comp-group group_u_LHCBT3.e_lhcb_lbd --queue workday --ncpus 4 \
#   --output-eos "$OUTPUT_EOS" --eos-type eoslhcb --check-only
fccanalysis run analysis/studies/analysis_preselection_zbb.py \
  --input-glob "$INPUT_GLOB" --chunks 1200 \
  --comp-group group_u_LHCBT3.e_lhcb_lbd --queue workday --ncpus 4 \
  --output-eos "$OUTPUT_EOS" --eos-type eoslhcb  