#!/usr/bin/env python3
"""A cut-short rRNA copy becomes a pseudogene, and two rRNA alignments are joined only when they are one gene.

Run directly: python3 tests/test_cut_rrna.py
"""
import sys,random,os,tempfile,pathlib; sys.path.insert(0,sys.argv[1] if len(sys.argv)>1 else str(pathlib.Path(__file__).resolve().parent.parent))
from plastanno.annotate import special_cases as S; from plastanno.core.feature import Feature; from plastanno.output import writers as W
R=random.Random(5); N=150000; g="".join(R.choice("ACGT") for _ in range(N)); bad=[0,0]
def ck(n,got,want):
    bad[0]+=1
    if got!=want: bad[1]+=1; print("FAIL",n,got,want)
F=lambda s,e,st=1,n="rrn16",ex=None:Feature(gene_name=n,gene_type="rRNA",start=s,end=e,strand=st,engine="B",s_ref=.9,exons=ex or [])
def run(fs,seq=g): S.mark_pseudogenes(fs,seq); return [f.is_pseudogene for f in fs]
two=lambda:[F(100000,101500),F(130000,131500,-1)]
ck("whole copies stay",run(two()),[False,False])
for st in(1,-1): ck("a cut copy, strand %d"%st,run(two()+[F(23652,24633,st)]),[False,False,True])
ck("0.79 is cut",run(two()+[F(5000,6185)]),[False,False,True]); ck("0.80 stays",run(two()+[F(5000,6200)]),[False]*3)
ck("the only copy stays",run([F(5000,5400)]),[False]); ck("other genes are not the yardstick",run([F(100000,102800,1,"rrn23"),F(99000,99121,1,"rrn5")]),[False]*2)
nseq=lambda a,b:g[:a]+"N"*(b-a)+g[b:]
ck("cut by N before it",run(two()+[F(23652,24633)],nseq(23620,23650)),[False]*3); ck("cut by N after it",run(two()+[F(23652,24633)],nseq(24640,24670)),[False]*3)
ck("nine N are not a gap",run(two()+[F(23652,24633)],nseq(24640,24649)),[False,False,True]); ck("N far away",run(two()+[F(23652,24633)],nseq(24800,24900)),[False,False,True])
ck("at position 1",run(two()+[F(0,900)]),[False]*3); ck("at the end",run(two()+[F(N-900,N)]),[False]*3)
ck("across position 1",run(two()+[F(N-400,400,1,ex=[(0,400),(N-400,N)])]),[False]*3)
chl=[Feature(gene_name=x,gene_type="CDS",start=60000+i*3000,end=61500+i*3000,strand=1,engine="A") for i,x in enumerate(("chlB","chlL","chlN"))]
ck("the same outside flowering plants",run(two()+[F(23652,24633)]+chl)[:3],[False,False,True])
ck("the right rrn5 beside one drawn too long",run([F(9000,9273,1,"rrn5"),F(19000,19120,-1,"rrn5")]),[False]*2)
ck("the right rrn4.5 beside one drawn too long",run([F(9000,9249,1,"rrn4.5"),F(19000,19103,-1,"rrn4.5")]),[False]*2)
ck("a cut rrn23 beside a longer than usual one",run([F(9000,12204,1,"rrn23"),F(19000,19665,-1,"rrn23")]),[False,True])
ck("both copies found in part",run([F(9000,9500),F(19000,19500,-1)]),[False]*2); ck("0.79 of the usual length, whole beside its copy",run([F(9000,10180),F(19000,20180,-1)]),[False]*2)
ck("both copies found in part, rrn23 whole",run([F(40000,42810,1,"rrn23"),F(9000,9500),F(19000,19500,-1)]),[False]*3)
ck("a name without a usual length",run([F(9000,10180,1,"rrnX"),F(19000,19300,-1,"rrnX")]),[False]*2)
from plastanno.identify.engine_a import _one_gene as J
h=lambda a,b,n:{"qs":a,"qe":b,"slen":n}
ck("near and short enough",J(h(1000,1700,1491),h(1750,2491,1491)),True); ck("too far",J(h(1000,1700,1491),h(1901,2491,1491)),False); ck("200 is near",J(h(1000,1700,1491),h(1900,2491,1491)),True)
ck("rrn5 and a chance match",J(h(1000,1121,121),h(1220,1273,121)),False); ck("1.5 times the reference",(J(h(0,60,100),h(70,150,100)),J(h(0,60,100),h(70,151,100))),(True,False)); ck("the second inside the first",J(h(0,2810,1800),h(100,300,1800)),False)
t=F(23652,24633); run(two()+[t]); ck("the reason",(t.pseudogene_reason,t.flag),("incomplete copy, 981 of 1500 bp","MEDIUM"))
d=pathlib.Path(tempfile.mkdtemp()); fs=two()+[F(23652,24633)]; run(fs)
W.write_fasta_files(fs,g,"x",d); frn=open(os.path.join(d,"x.frn")).read(); ck("two sequences in .frn",frn.count(">"),2)
rep=os.path.join(d,"r"); W.write_report(fs,"x",N,{"LSC":(0,N)},[],1.0,rep)
txt=open(rep).read(); ck("report: rRNA 2, pseudogene 1",("rRNA      : 2" in txt,"Pseudogene: 1" in txt),(True,True))
print("%d checks, %d failed"%tuple(bad)); sys.exit(bad[1]>0)
