"""Resolve only pinned human public reference windows or pinned official primary-chromosome files."""
from __future__ import annotations
from dataclasses import dataclass
import gzip, hashlib, json, os, stat, re
from pathlib import Path

RES=Path(__file__).resolve().parents[1]/"resources"
PAD=10
BUILDS={"GRCh38":"hg38","hg38":"hg38","GRCh37":"hg19","hg19":"hg19"}
ASSEMBLIES={"hg38":"GRCh38","hg19":"GRCh37"}
CHROMS={f"chr{i}" for i in range(1,23)}|{"chrX","chrY"}
PIN="231604ee9582e0b93756f6e24175bc2241f07e7de0c5a92b42ef5145e8d23f23"
# tuple: public chromosome, GRCh38 coordinate, GRCh37 coordinate, plus alleles, frozen sequence checksum
PANEL={
 "BRAF-V600E":("chr7",140753336,140453136,"A","T","922ce5eb92b98d4dc4d790235b3d9a510211375cb56a25fe6c91e8c33437f6d4"),
 "KRAS-G12D":("chr12",25245350,25398284,"C","T","72e0577c50224ef514438cf90111e70de62998f287276a2460eba479d105c79c"),
 "TP53-R175H":("chr17",7675088,7578406,"C","T","fdff9c57fe1c57d55314192cd272a02a224a15e1bf0a13c20f6707d46d801cd0"),
}
class Invalid(ValueError): pass
def digest(b): return hashlib.sha256(b).hexdigest()
def ucsc(build,chr,from_,to):
    return f"https://api.genome.ucsc.edu/getData/sequence?genome={build};chrom={chr};start={from_-1};end={to}"
def chrom_file(build,chr):
    return f"https://hgdownload.soe.ucsc.edu/goldenPath/{build}/chromosomes/{chr}.fa.gz"
def manifest():
    a=(RES/"ucsc-primary.json").read_bytes()
    if digest(a)!=PIN: raise Invalid("Chromosome manifest checksum mismatch.")
    return json.loads(a)
@dataclass(frozen=True)
class Ref:
    build:str
    chr:str
    base:int
    seq:str
    start:int
    end:int
    target:str|None
    source:str
    source_check:str
    variant:str|None
    pool:str|None
    @property
    def last(self): return self.base+len(self.seq)-1
def canonical(target):
    s=re.sub(r"[\s_-]+","-",target.strip()).upper()
    return s if s in PANEL else None
def record(build,known):
    chr,pos38,pos37,ref,alt,sha=PANEL[known]
    at=pos38 if build=="hg38" else pos37
    a,b=at-250,at+250
    name=f"{known.split('-')[0]}-{build}.json"
    d=json.loads((RES/name).read_text(encoding="utf-8"))
    s=d["dna"].upper()
    if ((d["genome"],d["chrom"],d["start"],d["end"])!=(build,chr,a-1,b) or len(s)!=501
        or digest(s.encode("ascii"))!=sha or s[250]!=ref):
        raise Invalid("Official public window metadata or checksum mismatch.")
    return chr,at,ref,alt,a,b,s
def local_chromosome(path,build,chr,info,a,b):
    # No arbitrary FASTA, no remote locations, no checksum override from request.
    f=Path(path)/build/(chr+".fa.gz")
    if not f.is_file(): raise Invalid("Pinned official chromosome file absent; see references/input.md for required layout.")
    md5=hashlib.md5(usedforsecurity=False)
    with f.open("rb") as raw:
        before=os.fstat(raw.fileno())
        if not stat.S_ISREG(before.st_mode) or before.st_size>100_000_000:
            raise Invalid("Expected a regular UCSC primary chromosome .fa.gz file.")
        for chunk in iter(lambda:raw.read(1<<20),b""): md5.update(chunk)
        if md5.hexdigest()!=info["md5"]: raise Invalid("Official chromosome checksum mismatch. Wrong build, repacked or non-official file.")
        raw.seek(0)
        picks=[]
        with gzip.GzipFile(fileobj=raw) as gz:
            if gz.readline().split()[0:1] != [(">"+chr).encode("ascii")]:
                raise Invalid("Chromosome FASTA header mismatch.")
            i=1
            for line in gz:
                row=line.rstrip(b"\r\n")
                j=i+len(row)-1
                if j>=a and i<=b: picks.append(row[max(a-i,0):min(b,j)-i+1])
                if j>=b: break
                i=j+1
        after=os.fstat(raw.fileno())
        if (before.st_size,before.st_mtime_ns,before.st_ctime_ns)!=(after.st_size,after.st_mtime_ns,after.st_ctime_ns):
            raise Invalid("Chromosome file changed during validation; retry with the immutable official file.")
    s=b"".join(picks).upper()
    if len(s)!=b-a+1 or re.search(b"[^ACGTN]",s):
        raise Invalid("Expected an A/C/G/T/N reference window of the requested length.")
    return s.decode("ascii")
def resolve(q,reference_dir=None):
    b=q.get("assembly")
    if not isinstance(b,str) or b not in BUILDS: raise Invalid("Explicit GRCh38/hg38 or GRCh37/hg19 required; no liftover or assembly default.")
    build=BUILDS[b]
    label=q.get("target")
    if "target" in q and (not isinstance(label,str) or not (1<=len(label)<=100)):
        raise Invalid("Provide a named public locus or explicit chr/start/end.")
    known=canonical(label) if label else None
    panel=[]
    if known:
        c,at,ref,alt,lo,hi,s=record(build,known)
        for field,val in {"chr":c,"start":at,"end":at,"position":at,"reference_allele":ref,"alt_allele":alt}.items():
            if field in q and (type(q[field]) is not type(val) or q[field]!=val):
                raise Invalid(f"Named target conflicts with {field}; {ASSEMBLIES[build]} {c}:{at} {ref}>{alt} is on the genomic plus strand.")
        a,z=at,at
        panel=[(known,c,at,ref,alt,lo,hi,s)]
    else:
        if not all(k in q for k in ("chr","start","end")):
            raise Invalid("Named site not in this panel. Supply chr/start/end for the exact public human target region; do not use a bare gene or sequence.")
        c,a,z=(q[k] for k in ("chr","start","end"))
        if not isinstance(c,str) or c not in CHROMS:
            raise Invalid("Only UCSC chr1–chr22, chrX and chrY primary nuclear chromosomes are supported.")
        if "position" in q and (type(q["position"]) is not int or a!=z or q["position"]!=a):
            raise Invalid("position conflicts with start/end.")
        for name,rr in PANEL.items():
            if rr[0]==c:
                _,at,ref,alt,lo,hi,s=record(build,name)
                if type(a) is int and type(z) is int and lo<=a-PAD-18 and hi>=z+PAD+18:
                    panel.append((name,c,at,ref,alt,lo,hi,s))
    info=manifest()[build][c]
    if type(a) is not int or type(z) is not int or not 1<=a<=z<=info["length"] or z-a+1>400:
        raise Invalid("Expected a 1-based inclusive region of 1–400 bp inside the selected chromosome.")
    if "reference_allele" in q or "alt_allele" in q:
        if a!=z or any(k in q and q[k] not in ("A","C","G","T") for k in ("reference_allele","alt_allele")):
            raise Invalid("Allele fields are single genomic plus-strand A/C/G/T bases and require a single-base target.")
    if reference_dir is not None:
        lo,hi=max(1,a-450),min(info["length"],z+450)
        s=local_chromosome(reference_dir,build,c,info,lo,hi)
        source,check=chrom_file(build,c),"UCSC compressed-file MD5 "+info["md5"]
        pool=None
    elif len(panel)==1:
        pool,c,at,ref,alt,lo,hi,s=panel[0]
        source,check=ucsc(build,c,lo,hi),"bundled DNA SHA-256 "+digest(s.encode())
    else:
        raise Invalid("Region is not within a bundled human window. Provide the pinned official chromosome file with --reference-dir; no raw templates or external sequence uploads.")
    target_ref=s[a-lo:z-lo+1]
    if len(target_ref)!=z-a+1 or "N" in target_ref:
        raise Invalid("Unknown base(s) in target region; refine the region using the chosen public build.")
    if "reference_allele" in q and q["reference_allele"]!=target_ref:
        raise Invalid("Genomic plus-strand reference allele does not match the public reference.")
    al=q.get("alt_allele")
    if known: al=panel[0][4]
    if al is not None and al==target_ref: raise Invalid("Alternate allele equals the reference.")
    nucl_variant=f"{c}:{a} {target_ref}>{al}" if al is not None else None
    return Ref(build,c,lo,s,a,z,known,source,check,nucl_variant,pool)
