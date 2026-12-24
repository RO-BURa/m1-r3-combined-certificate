R22="1/8 147/1000 1/5 67/250 321/1000 19/50 413/1000 47/100 27/50 3/5 333/500 731/1000 4/5 417/500 9/10 49/50 521/500 117/100 6/5 13/10 7/5 3/2"
COMMON="DIRECT=1 JBRIDGE=1 TSTEP=0.08 NFAR=300 K=14 L=112 LB=28 SOSLO=64 SOS=64 SOSALL=0 SOSTYPES=U,Lo,Sj SOSSEL=sel22kr7.json NERRMAX=60000"
for it in 1 2; do
  env $COMMON PHASE=build EXTRA=r22.pkl.extra.npy python3 search_v4.py r22.pkl $R22 > r22_${it}b.log 2>&1
  CTOL=1e-6 STOL=1e-7 VERB=1 python3 solve_cl2.py r22.pkl > r22_${it}s.log 2>&1
  grep -q "solver status" r22_${it}s.log || exit 1
  env $COMMON PHASE=post EXTRA=r22.pkl.extra.npy python3 search_v4.py r22.pkl $R22 > r22_${it}p.log 2>&1
  cp r22.pkl r22_it$it.pkl
done
