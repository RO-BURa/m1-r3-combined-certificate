# usage: loopKL.sh TAG K L radii...
TAG=$1; K=$2; L=$3; shift 3
for it in ${ITS:-1 2 3 4 5 6}; do
  env K=$K L=$L EXTRA=$TAG.pkl.extra.npy NERRMAX=60000 timeout 14000 python3 search_v4.py $TAG.pkl "$@" > ${TAG}_$it.log 2>&1
  grep -h "status\|local violations" ${TAG}_$it.log | cut -c1-160
  grep -q " 0 local violations\|no local violations" ${TAG}_$it.log && break
done
