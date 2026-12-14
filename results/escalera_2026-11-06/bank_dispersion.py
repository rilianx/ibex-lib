# Dispersion rows of Table 1: per-instance ratios R3/R0, R4/R0, R4/R3 on the banks; geometric mean with 95% bootstrap interval, quartiles.
import runpy,io,contextlib,math,random
import os; E=os.path.dirname(os.path.abspath(__file__))+'/'
random.seed(1)
def q(v,p): v=sorted(v); return v[min(len(v)-1,int(p*len(v)))]
def rep(nm,r):
    l=[math.log(x) for x in r]; gm=math.exp(sum(l)/len(l))
    bs=sorted(math.exp(sum(random.choice(l) for _ in l)/len(l)) for _ in range(4000))
    print('  %-8s n=%3d gm %.2f [%.2f,%.2f]  q1 %.2f med %.2f q3 %.2f  min %.2f max %.2f'%(nm,len(r),gm,bs[100],bs[3899],q(r,.25),q(r,.5),q(r,.75),min(r),max(r)))
for script,cls in (('bescf_tab_c.py',[('opt','todas'),('sol','<=30')]),('bcmp_tab_c.py',[('sol','>30')])):
    with contextlib.redirect_stdout(io.StringIO()): g=runpy.run_path(E+script)
    D,get,filas=g['D'],g['get'],g['filas']
    for prog,cl in cls:
        sel=[k for k in D if k[0]==prog and k in filas and (cl=='todas' or (filas[k]<=30)==(cl=='<=30'))]
        print('==',script,prog,cl)
        for nm,a,b in (('R3/R0','b2c','b0c'),('R4/R0','SC','b0c'),('R4/R3','SC','b2c')):
            r=[get(D[i],a)/get(D[i],b) for i in sel if get(D[i],a) and get(D[i],b)]
            rep(nm,r)
