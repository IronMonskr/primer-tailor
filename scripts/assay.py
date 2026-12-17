"""Offline research tool for integrity-checked public human nuclear references."""
from __future__ import annotations
import json, sys, argparse, re, zlib
from pathlib import Path
from functools import lru_cache

from public_refs import Invalid, resolve, PAD, digest, ASSEMBLIES
ROOT = Path(__file__).resolve().parents[1]
RES = ROOT / "resources"
VERSION = "2.0"
MODES = {"pcr": (130, 220), "short": (80, 120), "sequencing": (130,220)}
LIMITS = ["No genome-wide specificity search, mismatch search, or alternate-contig analysis.",
          "Binding-site population variants, allele dropout, and sample-specific variants not checked.",
          "No clinical, analytical or wet-lab validation; no genotype or allele enrichment inference."]
def rc(s): return s.translate(str.maketrans("ACGT","TGCA"))[::-1]
def hits(s,q,base):
    return [i+base for i in range(len(s)-len(q)+1) if s.startswith(q,i)]
def binder(ref,f,r):
    left,right=hits(ref.seq,f,ref.base),hits(ref.seq,rc(r),ref.base)
    if len(left)!=1 or len(right)!=1: return None
    a,c=left[0],right[0]; b,d=a+len(f)-1,c+len(r)-1
    if not (a<=b<ref.start-PAD<=ref.end+PAD<c<=d): return None
    if "N" in ref.seq[a-ref.base:d-ref.base+1]: return None
    return (a,b,c,d)
def pct_gc(q): return round(100*(q.count("C")+q.count("G"))/len(q),2)
def qc_stats(q):
    return {"sequence_5to3":q,"length":len(q),"gc_percent":pct_gc(q),
            "longest_homopolymer":max(len(m.group()) for m in re.finditer(r"(.)\1*",q))}
def validate(q):
    if not isinstance(q,dict): raise Invalid("request must be an object")
    fields={"task","target","assembly","mode","reference_allele","alt_allele","chr","position",
            "start","end","product_bp","return_count","forward","reverse","read_bp","layout","engine"}
    extra=set(q)-fields
    if extra: raise Invalid("Unknown fields; accepted fields are in references/input.md. Do not supply sample data.")
    if q.get("task") not in ("design","review"): raise Invalid("task must be design or review")
    m=q.get("mode","pcr")
    if not isinstance(m,str) or m not in MODES: raise Invalid("mode must be pcr, short or sequencing")
    b=q.get("product_bp",list(MODES[m]))
    if not (isinstance(b,list) and len(b)==2 and all(type(i) is int for i in b)
            and 60<=b[0]<=b[1]<=450): raise Invalid("product_bp needs two increasing or equal integers within 60..450")
    c=q.get("return_count",3)
    if type(c) is not int or not 1<=c<=10: raise Invalid("return_count must be 1..10")
    if ("read_bp" in q)!=("layout" in q): raise Invalid("Supply read_bp and layout together, or omit both.")
    if "read_bp" in q and (m!="sequencing" or type(q["read_bp"]) is not int or not 1<=q["read_bp"]<=600
                            or q["layout"] not in ("SE-F","SE-R","PE")): raise Invalid("Read model: sequencing mode, read_bp 1..600 and layout SE-F, SE-R or PE.")
    if q["task"]=="review":
        if "engine" in q or "return_count" in q: raise Invalid("Do not request an engine or return count in review.")
        for k in ("forward","reverse"):
            if not isinstance(q.get(k),str) or not re.fullmatch(r"[ACGTacgt]{15,35}",q[k]):
                raise Invalid("Review requires both unmodified A/C/G/T annealing sequences, 15..35 nt, 5 to 3.")
    elif "forward" in q or "reverse" in q:
        raise Invalid("Existing primers belong in a review request.")
    elif q.get("engine","auto") not in ("auto","catalog","primer3"): raise Invalid("Unknown design engine: choose auto, catalog or primer3.")
    return m,b,c
def read_plan(span,n,layout,target_start,target_end):
    a,b,c,d=span
    # Read length includes primer. Ignore primer bases and clip at opposite primer.
    l=max(0,min(c-1,a+n-1)-b)
    r=max(0,c-max(b+1,d-n+1))
    f=(b+1,b+l) if l and layout in ("PE","SE-F") else None
    rev=(c-r,c-1) if r and layout in ("PE","SE-R") else None
    return {"layout":layout,"read_bp_including_primer":n,"retained_F_span":f,"retained_R_span":rev,
            "target_in_retained_F":bool(f and f[0]<=target_start<=target_end<=f[1]),"target_in_retained_R":bool(rev and rev[0]<=target_start<=target_end<=rev[1]),
            "model":"Ideal geometry only; no adapters, clipping, quality loss or instrument validation."}
def p3_import():
    try:
        import primer3 as p
    except ImportError: raise Invalid("Live engine unavailable. Use a local primer3-py==2.2.0 environment. The bundled site catalog can run without it.")
    if p.__version__!="2.2.0": raise Invalid("Live engine requires primer3-py==2.2.0.")
    return p
@lru_cache(maxsize=512)
def structure(kind,one,two=""):
    p=p3_import()
    opts=dict(mv_conc=50.0,dv_conc=1.5,dntp_conc=0.6,dna_conc=50.0)
    if kind=="hairpin": res=p.calc_hairpin(one,**opts)
    elif kind=="homo": res=p.calc_homodimer(one,**opts)
    else: res=p.calc_heterodimer(one,two,**opts)
    return round(res.tm,2) if res.structure_found else None
def thermo(f,r):
    return {"hairpin_F_tm_C":structure("hairpin",f),"hairpin_R_tm_C":structure("hairpin",r),
            "homodimer_F_tm_C":structure("homo",f),"homodimer_R_tm_C":structure("homo",r),
            "heterodimer_FR_tm_C":structure("hetero",f,r)}
def generate(ref,b,n):
    p=p3_import()
    cfg={"PRIMER_PRODUCT_SIZE_RANGE":[b],"PRIMER_NUM_RETURN":n,
         "PRIMER_MIN_SIZE":18,"PRIMER_OPT_SIZE":20,"PRIMER_MAX_SIZE":25,
         "PRIMER_MIN_TM":57.0,"PRIMER_OPT_TM":60.0,"PRIMER_MAX_TM":63.0,
         "PRIMER_MIN_GC":35.0,"PRIMER_MAX_GC":65.0,"PRIMER_PAIR_MAX_DIFF_TM":2.0,
         "PRIMER_SALT_MONOVALENT":50.0,"PRIMER_SALT_DIVALENT":1.5,
         "PRIMER_DNTP_CONC":0.6,"PRIMER_DNA_CONC":50.0,
         "PRIMER_EXPLAIN_FLAG":1}
    res=p.bindings.design_primers({"SEQUENCE_ID":ref.target or "public_region","SEQUENCE_TEMPLATE":ref.seq,
            "SEQUENCE_TARGET":[ref.start-ref.base-PAD,ref.end-ref.start+1+2*PAD]},cfg)
    rows=[]
    for i in range(res["PRIMER_PAIR_NUM_RETURNED"]):
        l=f"PRIMER_LEFT_{i}"; r=f"PRIMER_RIGHT_{i}"
        f,rv=res[l+"_SEQUENCE"],res[r+"_SEQUENCE"]
        if binder(ref,f,rv) is None: continue
        rows.append({"f":f,"r":rv,"tm_F_C":round(res[l+"_TM"],3),"tm_R_C":round(res[r+"_TM"],3),
                     "penalty":round(res[f"PRIMER_PAIR_{i}_PENALTY"],6),"predicted_structures":thermo(f,rv)})
    return rows,{k:v for k,v in res.items() if k.endswith("_EXPLAIN")}
def load_cache():
    raw=(RES/"catalog.json").read_bytes()
    from pins import CATALOG_SHA
    if digest(raw)!=CATALOG_SHA: raise Invalid("Bundled catalog checksum mismatch.")
    d=json.loads(raw)
    return d
def run(q,reference_dir=None):
    m,b,n=validate(q); ref=resolve(q,reference_dir)
    if ref.start-ref.base<PAD+18 or ref.last-ref.end<PAD+18:
        raise Invalid("Insufficient left/right template outside protected target; use an interior region.")
    out={"version":VERSION,"target":ref.target or "user-selected region","assembly":ASSEMBLIES[ref.build],
         "chr":ref.chr,"target_1based_inclusive":[ref.start,ref.end],"window_1based_inclusive":[ref.base,ref.last],
         "variant_on_genomic_plus":ref.variant,"public_reference_source":ref.source,"source_check":ref.source_check,
         "public_reference_window_sha256":digest(ref.seq.encode("ascii")),
         "task":q["task"],"mode":m,"requested_product_bp":b,"status":"candidate_only",
         "limitations":LIMITS[:],"pairs":[]}
    if m=="short": out["limitations"].append("Short products are a size preference, not evidence of FFPE performance.")
    if m=="sequencing" and "layout" not in q: out["limitations"].append("Sequencing site reach not assessed: read layout/length absent.")
    eng=q.get("engine","auto")
    if eng=="auto":
        eng="catalog" if ref.target and ref.pool else "primer3"
    if q["task"]=="review":
        rows=[{"f":q["forward"].upper(),"r":q["reverse"].upper()}]
        out["engine"]="local_exact_review"
        out["limitations"].append("Review reports geometry and basic sequence metrics only; Tm, hairpins and dimers not computed.")
    elif eng=="primer3":
        if b[1]>=ref.end-ref.start+1+2*(PAD+18): rows,diag=generate(ref,b,100)
        else: rows,diag=[],{"geometry":"Requested upper bound too short for the protected interval and two primers."}
        out.update(engine="primer3-py 2.2.0 live",diagnostics=diag)
    else:
        if not ref.pool:
            raise Invalid("Catalog contains only bundled public windows; a locally supplied chromosome requires live Primer3.")
        cache=load_cache()[ref.pool]
        keys=(["short","standard"] if m=="sequencing" else ["short" if m=="short" else "standard"])
        rows=sorted((row for key in keys for row in cache[key]["rows"]),key=lambda row:row["penalty"])
        out.update(engine="bundled catalog from primer3-py==2.2.0",catalog_pool=len(rows),
                   catalog_product_bp=[cache[key]["bounds"] for key in keys])
        out["limitations"].append("Catalog filters a finite precomputed list, not an exhaustive design search.")
    seen=set()
    for row in rows:
        f,r=row["f"],row["r"]
        span=binder(ref,f,r)
        if span is None: continue
        a,b1,c,d=span; size=d-a+1
        if not b[0]<=size<=b[1]: continue
        if (f,r) in seen: continue
        seen.add((f,r))
        pair=dict(forward=qc_stats(f),reverse=qc_stats(r),product_bp=size,
            forward_plus_span=[a,b1],reverse_plus_span=[c,d],excluded_flank_each_side_bp=PAD,
            target_positions_from_first_product_base=[ref.start-a+1,ref.end-a+1],
            local_binding_check="Single exact F and reverse-complement R match in the supplied orientation within the inspected window only.")
        pair.update({k:v for k,v in row.items() if k not in {"f","r"}})
        if "layout" in q:
            pair["reads"]=read_plan(span,q["read_bp"],q["layout"],ref.start,ref.end)
            if q["task"]=="design" and not any(pair["reads"][k] for k in ("target_in_retained_F","target_in_retained_R")): continue
        out["pairs"].append(pair)
        if len(out["pairs"])==n: break
    if not out["pairs"]:
        out["status"]="no_candidate" if q["task"]=="design" else "not_supported_by_window_or_bounds"
        out["note"]="No qualifying pair in this scope. Review orientation, target flanks, size and any read-length constraints; absence is not evidence no assay exists."
    elif q["task"]=="review":
        out["status"]="local_geometry_only"
    return out
def strict_keys(pairs):
    out={}
    for k,v in pairs:
        if k in out: raise Invalid("Duplicate JSON key; provide one value per field.")
        out[k]=v
    return out
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("request",help="UTF-8 JSON request file")
    ap.add_argument("--reference-dir",help="Read-only directory containing build-specific official UCSC primary chromosomes")
    args=ap.parse_args()
    try:
        q=json.loads(Path(args.request).read_text(encoding="utf-8-sig"),object_pairs_hook=strict_keys)
        print(json.dumps(run(q,args.reference_dir),ensure_ascii=True,indent=2)); return 0
    except (ValueError,TypeError,OSError,KeyError,EOFError,zlib.error) as e:
        print(json.dumps({"status":"input_or_resource_error","detail":str(e)},ensure_ascii=True),file=sys.stderr)
        return 2
if __name__=="__main__": sys.exit(main())
