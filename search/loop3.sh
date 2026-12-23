# 3-phase loop: build (python, then exits) -> solve_cl.py (only the matrix) -> post (rebuild, read solution, multipliers, dense check)
TAG=$1; shift
COMMON="DIRECT=1 JBRIDGE=1 TSTEP=${TS:-0.08} NFAR=${NF:-300} K=${KB:-14} L=${LL:-32} LB=${LBB:-0} SOSLO=${SLO:-0} SOS=${SS:-32} SOSALL=0 SOSTYPES=${ST:-U,Lo} SOSSEL=${SEL:-} NERRMAX=60000"
for it in ${ITS:-1 2 3}; do
  env $COMMON PHASE=build EXTRA=$TAG.pkl.extra.npy python3 search_v4.py $TAG.pkl "$@" > ${TAG}_${it}b.log 2>&1
  VERB=1 python3 ${SOLVER:-solve_cl.py} $TAG.pkl > ${TAG}_${it}s.log 2>&1
  env $COMMON PHASE=post EXTRA=$TAG.pkl.extra.npy python3 search_v4.py $TAG.pkl "$@" > ${TAG}_${it}p.log 2>&1
  grep -h "status\|local violations" ${TAG}_${it}p.log | cut -c1-180
  cp $TAG.pkl ${TAG}_it$it.pkl
done
