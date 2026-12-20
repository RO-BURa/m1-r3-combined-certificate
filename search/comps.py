import json, sys
from fractions import Fraction as Q
sys.path.insert(0,".")
import wprof
doc=json.load(open(sys.argv[1])); out=[]
for row in doc["rows"]:
    b,phi,f,p=wprof.profile({"rows":[row],"harmonics":[]})
    out.append({"tag":row["tag"],"B":str(b),"fixed":{str(d):str(c) for d,c in f.items()},"prod":[]})
for h in doc["harmonics"]:
    b,phi,f,p=wprof.profile({"rows":[],"harmonics":[h]})
    out.append({"tag":"shell","B":str(b),"fixed":{str(d):str(c) for d,c in f.items()},"prod":[[l,str(a),str(c_),str(c)] for (l,a,c_),c in p.items()]})
json.dump(out,open(sys.argv[2],"w")); print([o["tag"] for o in out])
