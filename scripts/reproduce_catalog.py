"""Regenerate all bundled ranked pools and compare, without writes."""
import json,sys
from assay import generate,RES
from public_refs import PANEL,resolve
def serialized():
    d={}
    for name in sorted(PANEL):
        ref=resolve({"target":name,"assembly":"GRCh38"})
        d[name]={}
        for mode,b in [("short",[80,120]),("standard",[130,220])]:
            rows,_=generate(ref,b,100)
            d[name][mode]={"bounds":b,"rows":rows}
    return (json.dumps(d,ensure_ascii=True,indent=1)+"\n").encode()
if __name__=="__main__":
    same=serialized()==(RES/"catalog.json").read_bytes()
    print("Catalog reproduction: "+("identical" if same else "DIFFERENT"))
    sys.exit(0 if same else 1)
