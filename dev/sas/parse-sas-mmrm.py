## The results page of dev/sas/mmrm-varcomp.sas (as text: pdftotext -layout) to CSV: run, table (covparms, asycov:
## lower triangle, r2, cookd, scaledresid), row, estimate, se, lower, upper (full precision, SAS's own order).
## Usage: python3 parse-sas-mmrm.py sas-results-2027-01-01-mmrm.txt out.csv
import re,csv,sys
L=open(sys.argv[1]).read().split('\n')
runs=['un','csh','arh1','ar1','toeph','ante1','sppow','cs','toep','group']
cp={};ac={};cook={};res={};r2=None;run=None;mode=None;acrow={}
num=r'-?\d*\.?\d+(?:E[-+]?\d+)?'
for l in L:
    m=re.match(r'\s*(\w+): TYPE=',l)
    if m: run=m.group(1);mode=None;continue
    h=' '.join(l.split())
    if 'un, ML: Cook' in h: run='cook';mode=None;continue
    if h.startswith('un, REML'): run='later'; mode=None; continue
    if h.startswith('Obs CovParm Subject') and 'StdErr' in h: mode='cp';continue
    if h.startswith('Obs Row CovParm'): mode='ac';continue
    if h.startswith('Obs Effect usubjid'): mode='cook';continue
    if h.startswith('Obs usubjid avisit'): mode='res';continue
    if h.startswith('n thetav'): mode='r2';continue
    t=h.split()
    if not t or 'http' in h or 'Results:' in h: continue
    if mode=='cp' and run in runs and re.match(r'\d+$',t[0]):
        nums=re.findall(num+r'(?=\s|$)',l)
        v=[x for x in t if re.fullmatch(num,x)][1:]
        g=''
        if run=='group': g=('PBO' if 'PBO' in t else 'TRT')
        cp.setdefault(run,[]).append((t[1]+(' '+g if g else ''),[float(x) for x in v]))
    elif mode=='ac' and run in runs and re.match(r'\d+$',t[0]):
        ac.setdefault(run,[]).append([float(x) for x in t[3:] if re.fullmatch(num,x)])
    elif mode=='cook' and re.match(r'\d+$',t[0]) and len(t)>6:
        cook[t[2]]=(int(t[3]),int(t[4]),float(t[6]))
    elif mode=='res' and re.match(r'\d+$',t[0]) and len(t)==7:
        res[t[1]+' '+t[2]]=[float(x) for x in t[3:]]
    elif mode=='r2' and len(t)==4: r2=float(t[3]); mode=None
assert len(cook)==197 and len(res)==537 and r2 and all(k in cp and k in ac for k in runs)
w=csv.writer(open(sys.argv[2],'w'),lineterminator='\n')
w.writerow(['run','table','row','estimate','se','lower','upper'])
for k in runs:
    for n,v in cp[k]: w.writerow([k,'covparms',n,repr(v[0]),repr(v[1]),repr(v[-2]),repr(v[-1])])
for k,a in ac.items():
    for i,r in enumerate(a):
        for j,x in enumerate(r[:i+1]): w.writerow([k,'asycov','%d,%d'%(i+1,j+1),repr(x),'','',''])
w.writerow(['un','r2','Fixed',repr(r2),'','',''])
for k,v in cook.items(): w.writerow(['un','cookd',k,repr(v[2]),'','',''])
for k,v in res.items(): w.writerow(['un','scaledresid',k,repr(v[3]),'','',''])
