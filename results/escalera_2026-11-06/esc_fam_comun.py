# Table 2 of the paper: one common set of runs per column (every rung present, some rung above the threshold);
# quotient of normalized means, geometric mean with 95% bootstrap interval over families, R4/R3 directly.
import runpy,io,contextlib,math,random,collections
import os; src=os.path.join(os.path.dirname(os.path.abspath(__file__)),'esc_fam_c.py')
with contextlib.redirect_stdout(io.StringIO()): g=runpy.run_path(src)
R,elig,familia=g['R'],g['elig'],g['familia']
P=['R0','R0f','R1','R2','R3','R7']
random.seed(1)
for prog,cls in (('opt',('<=30',)),('sol',('<=30',)),('sol',('>30',))):
    sel={(v[1],v[2]):familia(prog,v[2]) for k,v in elig.items() if k[0]==prog and k[1] in cls}
    for th in (1,5):
        runs=[(sel[(lin,n)],v) for (pg,lin,n,s),v in R.items() if pg==prog and (lin,n) in sel and all(p in v for p in P)
              and max(v[p][0] for p in P)>th and any(v[p][1] for p in P)]
        fams=len(set(f for f,_ in runs))
        out=[]
        for p,q in [('R0f','R0'),('R1','R0'),('R2','R0'),('R3','R0'),('R7','R0'),('R3','R2')]:
            A=B=0
            fam=collections.defaultdict(list)
            for f,v in runs:
                a,b=v[p][0],v[q][0]; m=max(a,b); A+=a/m; B+=b/m; fam[f].append(math.log(max(a,.01)/max(b,.01)))
            F=list(fam); gm=lambda fs: math.exp(sum(sum(fam[x])/len(fam[x]) for x in fs)/len(fs))
            bs=sorted(gm([random.choice(F) for _ in F]) for _ in range(2000))
            out.append('%s/%s %.2f (gm %.2f [%.2f,%.2f])'%(p,q,A/B,gm(F),bs[50],bs[1949]))
        print(prog,cls,'>%ds'%th,'runs',len(runs),'fam',fams); print('   '+'\n   '.join(out))
