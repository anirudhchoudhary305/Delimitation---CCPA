"""CCAA research prototype. Python 3.10+, standard library only.
Run python ccaa.py in this directory. Inputs are projections in thousands and historical census counts.
Outputs are simulations, not official allocations. See README.md for modelling decisions.
"""
import csv, math, heapq, random, itertools, json
from fractions import Fraction as F
from pathlib import Path
from functools import lru_cache
ROOT=Path(__file__).resolve().parent

def load(path):
    r=list(csv.DictReader(open(ROOT/path,encoding='utf-8')))
    r.sort(key=lambda d:d['unit'])
    for x in r:
        for k in x:
            if k=='seats' or k.startswith('p') and k[1:].isdigit(): x[k]=int(x[k])
    return r

def write(name,rows):
    if not rows:return
    with open(ROOT/name,'w',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)

def ceil(x):return -(-x.numerator//x.denominator)
def share(x):
    s=sum(x);return [F(a,s) if isinstance(a,int) else a/s for a in x]

def pop(rows,yr):
    ks=sorted(int(k[1:]) for k in rows[0] if k.startswith('p') and k[1:].isdigit())
    if yr<ks[0] or yr>ks[-1]:raise ValueError('Year outside published input range')
    if yr in ks:return [F(r['p'+str(yr)]) for r in rows]
    a,b=next((a,b) for a,b in zip(ks,ks[1:]) if a<yr<b)
    return [F(r['p'+str(a)])+F(yr-a,b-a)*(r['p'+str(b)]-r['p'+str(a)]) for r in rows]

def base50(rows):return [(3*r['seats']+1)//2 for r in rows]

def grid(rows,start,end):return [share(pop(rows,t)) for t in range(start,end+1)]

def integrated(shares,x):
    H=sum(x);m=[sum(abs(p-F(s,H)) for p,s in zip(row,x))*50 for row in shares]
    if len(m)==1:return m[0]
    return sum((a+b)/2 for a,b in zip(m,m[1:]))

def max_short(shares,x):
    H=sum(x);return max(max(F(0),1-F(x[i],H)/p) for row in shares for i,p in enumerate(row))

def loss_cap(E,x):
    return max([F(0)]+[1-F(b*sum(E),a*sum(x)) for a,b in zip(E,x)])

class Problem:
    def __init__(self,rows,H,design,refyear,protect='fixed',baseline=None,caps=(815,35),underfloor=False,departure_reference=None,fixed_grants=None):
        self.rows=rows;self.H=H;self.n=len(rows);self.names=[r['unit'] for r in rows];self.E=[r['seats'] for r in rows] if baseline is None else list(baseline);self.kind=[r['type'] for r in rows];self.caps=dict(zip(['S','U'],caps));self.design=design
        self.reference=pop(rows,refyear);self.pmax=[max(row[i] for row in design) for i in range(self.n)]
        # Fixed 2026 package grants for small states/UTs at every tested House size; no automatic constitutional requirement.
        gov=base50(rows);self.gov=list(departure_reference) if departure_reference is not None else (list(baseline) if baseline is not None else (self.E.copy() if H==sum(self.E) else gov));self.fixed=[k=='U' or (k=='S' and p<=6000) for k,p in zip(self.kind,self.reference)]
        self.fixed=[b and protect=='fixed' for b in self.fixed]
        self.base=[max(e,g) if f else e for e,g,f in zip(self.E,gov,self.fixed)]
        if protect=='existing_small_ut':
            self.fixed=[k=='U' or (k=='S' and p<=6000) for k,p in zip(self.kind,self.reference)];self.base=self.E.copy()
        if fixed_grants is not None:
            self.fixed=[g is not None for g in fixed_grants];self.base=[e if g is None else max(e,g) for e,g in zip(self.E,fixed_grants)]
        if underfloor:
            pref=share(self.reference)
            self.base=[max(b,g) if p>F(g,sum(gov)) else b for b,g,p in zip(self.base,gov,pref)]
        self.upper=[b if f else min(self.caps[k],H) for b,f,k in zip(self.base,self.fixed,self.kind)]
        # Exact arithmetic: scale all annual shares and 1/H to integers. Trapezoid weights 1,2,..,2,1.
        self.D=math.lcm(H,*[p.denominator for row in design for p in row]);self.step=self.D//H
        self.W=[1] if len(design)==1 else [1]+[2]*(len(design)-2)+[1]
        self.Q=[[int(row[i]*self.D) for row in design] for i in range(self.n)]
        self.A=[];self.B=[];self.C=[]
        for i in range(self.n):
            q=self.Q[i];self.A.append([sum(w*abs(v-k*self.step) for w,v in zip(self.W,q)) for k in range(self.upper[i]+1)])
            self.B.append([sum(w*(v-k*self.step)**2 for w,v in zip(self.W,q)) for k in range(self.upper[i]+1)])
            self.C.append([abs(k-self.gov[i]) for k in range(self.upper[i]+1)])
        assert all(all(a[k+2]-a[k+1]>=a[k+1]-a[k] for k in range(len(a)-2)) for a in self.A)
        self.cache={}
    def floors(self,d,absolute=True):
        H0=sum(self.E);return [max(b if absolute else (b if f else 1),ceil(F(self.H*e,H0)*(1-d))) for b,e,f in zip(self.base,self.E,self.fixed)]
    def feasible(self,lo):
        if any(x>u for x,u in zip(lo,self.upper)) or sum(lo)>self.H:return False
        return all(sum(x for x,k in zip(lo,self.kind) if k==g)<=c for g,c in self.caps.items()) and sum(min(c,sum(u for u,k in zip(self.upper,self.kind) if k==g)) for g,c in self.caps.items())>=self.H
    def greedy(self,lo,secondary=False):
        if not self.feasible(lo):return None
        x=list(lo);g={k:sum(v for v,t in zip(x,self.kind) if t==k) for k in self.caps};heap=[]
        def push(i):
            s=x[i]
            if s<self.upper[i]:heapq.heappush(heap,(self.A[i][s+1]-self.A[i][s],self.C[i][s+1]-self.C[i][s] if secondary else 0,self.B[i][s+1]-self.B[i][s] if secondary else 0,-i,i))
        for i in range(self.n):push(i)
        for _ in range(self.H-sum(x)):
            while heap:
                *_,i=heapq.heappop(heap)
                if g[self.kind[i]]<self.caps[self.kind[i]]:break
            else:raise AssertionError('feasible but no increment')
            x[i]+=1;g[self.kind[i]]+=1;push(i)
        return x
    def val(self,x):return sum(a[k] for a,k in zip(self.A,x))
    def val2(self,x):return sum(a[k] for a,k in zip(self.B,x))
    def disruption(self,x):return sum(a[k] for a,k in zip(self.C,x))
    def score(self,x):return F(self.val(x)*50,self.D if len(self.W)==1 else 2*self.D)
    def solve(self,d,absolute=True):
        lo=self.floors(d,absolute)
        return self.solve_floors(lo)
    def solve_floors(self,lo):
        key=tuple(lo)
        if key in self.cache:return self.cache[key]
        x=self.greedy(lo)
        if x is None:return None
        opt=self.val(x)
        # Secondary minimax: binary search exact candidate relative shortfalls; preserve primary optimum.
        high=max(max(F(0),1-F(k,self.H)/p) for k,p in zip(x,self.pmax))
        candidates={F(0),high}
        for i,(l,u,p) in enumerate(zip(lo,self.upper,self.pmax)):
            for s in range(l,min(u,self.H-sum(lo)+l)+1):
                r=max(F(0),1-F(s,self.H)/p)
                if r<=high:candidates.add(r)
        c=sorted(candidates)
        def restricted(r):return [max(l,ceil(self.H*p*(1-r))) for l,p in zip(lo,self.pmax)]
        a,b=0,len(c)-1
        while a<b:
            m=(a+b)//2;z=self.greedy(restricted(c[m]))
            if z is not None and self.val(z)==opt:b=m
            else:a=m+1
        lo2=restricted(c[a]);y=self.greedy(lo2,True)
        assert self.val(y)==opt and max_short(self.design,y)==c[a]
        assert sum(y)==self.H and all(l<=s<=u for l,s,u in zip(lo,y,self.upper))
        self.cache[key]=(y,lo,lo2,c[a]);return self.cache[key]
    def inverse(self,baseline,improvement,absolute=True):
        # Exact smallest cap among all attainable relative losses, not a 1% grid search.
        target=self.val(baseline)*(1-improvement);H0=sum(self.E)
        c=sorted({F(0),F(1)}|{max(F(0),1-F(s*H0,e*self.H)) for e,u in zip(self.E,self.upper) for s in range(1,min(u,ceil(F(self.H*e,H0)))+1)})
        a,b=0,len(c)-1
        z=self.greedy(self.floors(c[b],absolute))
        if z is None or self.val(z)>target:return None
        while a<b:
            m=(a+b)//2;x=self.greedy(self.floors(c[m],absolute))
            if x is not None and self.val(x)<=target:b=m
            else:a=m+1
        y=self.solve(c[a],absolute);assert self.val(y[0])<=target
        if a:
            z=self.greedy(self.floors(c[a-1],absolute));assert z is None or self.val(z)>target
        assert loss_cap(self.E,y[0])==c[a]
        return c[a],y,(c[a-1] if a else None)
    def dp(self,lo):
        # Independent exact DP (not greedy): group caps enforced by solving each group separately.
        # Lexicographic objectives: primary, minimum departure, squared gap. Lex tie handled by full tuple of group allocation.
        R=self.H-sum(lo);groups={}
        for g,cap in self.caps.items():
            idx=[i for i,k in enumerate(self.kind) if k==g];limit=min(R,cap-sum(lo[i] for i in idx));dp={0:(0,0,0,())}
            for i in idx:
                nxt={}
                for used,(v,c,w,seq) in dp.items():
                    for extra in range(min(self.upper[i]-lo[i],limit-used)+1):
                        s=lo[i]+extra;key=used+extra;z=(v+self.A[i][s],c+self.C[i][s],w+self.B[i][s],seq+(s,))
                        if key not in nxt or z<nxt[key]:nxt[key]=z
                dp=nxt
            groups[g]=(idx,dp)
        best=None
        for a,va in groups['S'][1].items():
            b=R-a
            if b not in groups['U'][1]:continue
            vb=groups['U'][1][b];x=[0]*self.n
            for g,v in [('S',va),('U',vb)]:
                for i,s in zip(groups[g][0],v[3]):x[i]=s
            z=(va[0]+vb[0],va[1]+vb[1],va[2]+vb[2],tuple(x))
            if best is None or z<best:best=z
        return best

def quota_method(prob,p,lo,method='hamilton',blend=None):
    # Same floors/fixed allocations and caps. Quota target allocated to free units after subtracting fixed seats.
    H=prob.H;free=[i for i in range(prob.n) if prob.upper[i]>lo[i] or not prob.fixed[i]]
    fixed=[i for i in range(prob.n) if i not in free];remaining=H-sum(lo[i] for i in fixed)
    P=sum(p[i] for i in free);E=sum(prob.E[i] for i in free)
    if not free:return list(lo) if sum(lo)==H else None
    q={i:remaining*(p[i]/P if blend is None else blend*p[i]/P+(1-blend)*F(prob.E[i],E)) for i in free}
    if not prob.feasible(lo):return None
    x=list(lo);g={k:sum(v for v,t in zip(x,prob.kind) if t==k) for k in prob.caps}
    for _ in range(H-sum(x)):
        i=max((i for i in free if x[i]<prob.upper[i] and g[prob.kind[i]]<prob.caps[prob.kind[i]]),key=lambda i:(q[i]-x[i] if method=='hamilton' else q[i]/(F(x[i])+F(1,2)),i));x[i]+=1;g[prob.kind[i]]+=1
    return x

def describe(label,prob,x,evaluation,base,cap='',note=''):
    H=sum(x);v=integrated(evaluation,x);b=integrated(evaluation,base)
    return dict(model=label,house=H,state_seats=sum(s for s,k in zip(x,prob.kind) if k=='S'),ut_seats=sum(s for s,k in zip(x,prob.kind) if k=='U'),cap_pct=cap,cumulative_pp_years=float(v),reduction_vs_uniform_pct=float(100*(1-v/b)),max_actual_relative_loss_pct=float(loss_cap(prob.E,x)*100),max_relative_underrep_pct=float(max_short(evaluation,x)*100),states_or_uts_below_current=sum(s<e for s,e in zip(x,prob.E)),units_below_uniform=sum(s<e for s,e in zip(x,base)),total_seats_shifted_vs_uniform=sum(abs(s-e) for s,e in zip(x,base))/2 if H==sum(base) else '',note=note)

def main():
    rows=load('forward_inputs.csv');assert len(rows)==36 and len({r['unit'] for r in rows})==36
    assert sum(r['seats'] for r in rows)==543
    E=[r['seats'] for r in rows];G=base50(rows);assert sum(G)==824 and sum(s for s,r in zip(G,rows) if r['type']=='U')==32
    evalg=grid(rows,2029,2036);ref=share(pop(rows,2027));p=Problem(rows,824,evalg,2027)
    scenarios=[];alloc={};checks=[];sens=[];front=[]
    def add(label,x,prob=p,ev=evalg,base=G,cap='',note='',save=True):
        row=describe(label,prob,x,ev,base,cap,note);scenarios.append(row)
        if save:alloc[label]=x
        return row
    add('Uniform 50%',G,note='PRS upward rounding; enacted status not assumed')
    add('Current 543',E,note='Different House size; share index only')
    for d in range(0,41):
        r=p.solve(F(d,100))
        if not r:front.append(dict(cap_pct=d,feasible=False,cumulative_pp_years='',reduction_pct='',actual_max_loss_pct=''));continue
        x,lo,lo2,risk=r
        front.append(dict(cap_pct=d,feasible=True,cumulative_pp_years=float(p.score(x)),reduction_pct=float(100*(1-p.score(x)/integrated(evalg,G))),actual_max_loss_pct=float(loss_cap(E,x)*100)))
        if d in [5,10,15,16,20,25,30,40]:
            add('CCAA cap '+str(d)+'%',x,cap=d,note='Small states and UTs fixed at uniform grants')
            assert p.score(x)==integrated(evalg,x)
    # Reproduce previously discussed underrepresented-state floor as sensitivity; not needed in primary rule.
    q=Problem(rows,824,evalg,2027,underfloor=True)
    for d in [10,15,20]:
        x=q.solve(F(d,100))[0];add('Pilot extra floor '+str(d)+'%',x,prob=q,cap=d,note='Extra floor at uniform grant for units underrepresented in 2027')
    # Exact inverse policy: minimum permissible relative loss for each improvement target.
    inv=[]
    for target in [10,25,33,40,50,60,65,70,75,80]:
        r=p.inverse(G,F(target,100))
        if r is None:inv.append(dict(target_reduction_pct=target,feasible=False,minimum_cap_pct='',actual_reduction_pct='',cumulative_pp_years='',preceding_candidate_cap_pct=''));continue
        d,(x,lo,lo2,risk),prev=r
        inv.append(dict(target_reduction_pct=target,feasible=True,minimum_cap_pct=float(d*100),actual_reduction_pct=float(100*(1-p.score(x)/integrated(evalg,G))),cumulative_pp_years=float(p.score(x)),preceding_candidate_cap_pct='' if prev is None else float(prev*100)))
        if target in [33,50,60]:add('Inverse target '+str(target)+'%',x,cap=float(d*100),note='Exact discrete minimum cap; illustrative target')
        if target==50:
            mainx=x;maincap=d;mainlo=lo;mainlo2=lo2;mainrisk=risk
    # Population proportional reference with fixed protected grants, one seat min for free states (not no-loss).
    lo=[b if f else 1 for b,f in zip(p.base,p.fixed)]
    for method in ['hamilton','webster']:
        add('Population '+method,quota_method(p,ref,lo,method),note='No transition cap or absolute seat protection for free states')
    # All competing allocation methods with exactly the same federal constraints.
    for d in [F(1,10),maincap,F(1,5)]:
        l=p.floors(d);tag=f'{float(d*100):.6f}%'
        for method in ['hamilton','webster']:
            add('Constrained '+method+' '+tag,quota_method(p,ref,l,method),cap=float(d*100),note='Reference census proxy only')
        for blend in [F(1,2),F(3,4)]:
            add('Constrained blend '+str(blend)+' '+tag,quota_method(p,ref,l,'hamilton',blend),cap=float(d*100),note='Blend of population and current shares among free states')
        stat=Problem(rows,824,[ref],2027);x=stat.solve(d)[0]
        add('Snapshot optimum '+tag,x,cap=float(d*100),note='Exact lexicographic solution using 2027 proxy only; evaluated 2029–2036')
    # Independent exact DP and deterministic tie certification.
    for name,d in [('10%',F(1,10)),('inverse50',maincap),('20%',F(1,5))]:
        x,lo,lo2,risk=p.solve(d);dp=p.dp(lo2);assert dp==(p.val(x),p.disruption(x),p.val2(x),tuple(x));prim=p.dp(lo);assert prim[0]==p.val(x)
        checks.append(dict(test='Exact dynamic programming '+name,result='PASS',detail='Primary optimum; secondary constrained optimum, minimum departure, squared-gap objective and lexicographic allocation match'))
    # Independent DP certificate at the exact predecessor cap for the inverse 50% target.
    inv50=next(r for r in inv if r['target_reduction_pct']==50)
    rr=p.inverse(G,F(1,2));prev=rr[2];prior=p.dp(p.floors(prev));assert prior[0]>p.val(G)/2 if prior else True
    checks.append(dict(test='Exact inverse threshold',result='PASS',detail=f'Optimal cap {maincap}; predecessor {prev}; predecessor best CM {float(F(prior[0]*25,p.D)):.9f} > target {float(p.score(G)/2):.9f}'))
    # Verification that objective never worsens as cap relaxes; exact equality with evaluated metric.
    vals=[r['cumulative_pp_years'] for r in front if r['feasible']];assert all(a>=b-1e-12 for a,b in zip(vals,vals[1:]));checks.append(dict(test='Nested feasible sets',result='PASS',detail='Frontier non-increasing over tested caps; infeasible caps flagged'))
    for label,x in alloc.items():assert sum(x) in [543,824] and min(x)>=1
    assert all(s>=e for s,e in zip(mainx,E)) and loss_cap(E,mainx)<=maincap
    checks.append(dict(test='Seat conservation and protections',result='PASS',detail='36 units, 824 seats, current seats protected, separate state/UT ceilings, relative floor and fixed groups satisfied'))
    # House sizes, alternate protective convention, smaller baseline, and delayed implementation.
    for H in [775,800,824,850]:
        for policy in ['fixed','existing_small_ut','none']:
            a=Problem(rows,H,evalg,2027,protect=policy)
            for d in [F(1,10),F(3,20),maincap,F(1,5)]:
                r=a.solve(d)
                if r:
                    x=r[0];sens.append(dict(test='House size / small-unit rule',setting=f'{H}; {policy}; {float(d*100):.6f}% cap',feasible=True,cumulative_pp_years=float(integrated(evalg,x)),reduction_vs_824_uniform_pct=float(100*(1-integrated(evalg,x)/integrated(evalg,G))),max_loss_pct=float(loss_cap(E,x)*100),notes='Different H comparisons isolate shares, not identical seat counts'))
                else:sens.append(dict(test='House size / small-unit rule',setting=f'{H}; {policy}; {float(d*100):.6f}% cap',feasible=False,cumulative_pp_years='',reduction_vs_824_uniform_pct='',max_loss_pct='',notes='Infeasible bounds/caps'))
    # Delayed adoption: freeze already in force for two years, then evaluate revised allocation over remaining horizon.
    delayed=Problem(rows,824,evalg[2:],2027);dx=delayed.solve(maincap)[0]
    delayed_value=integrated(evalg[:3],G)+integrated(evalg[2:],dx)
    sens.append(dict(test='Delayed start',setting='Uniform 2029–2031; alternative 2031–2036',feasible=True,cumulative_pp_years=float(delayed_value),reduction_vs_824_uniform_pct=float(100*(1-delayed_value/integrated(evalg,G))),max_loss_pct=float(loss_cap(E,dx)*100),notes='Assumes pre-expansion floor remains authorised; does not guarantee 824 grants after adoption'))
    # Post-expansion reality: if all 824 grants are already vested, no redistribution at same H without losses.
    for H in [824,850]:
        a=Problem(rows,H,evalg,2027,baseline=G,protect='none')
        r=a.solve(F(1,1));x=r[0];sens.append(dict(test='Post-expansion baseline',setting=str(H)+'; no loss from 824 grants',feasible=True,cumulative_pp_years=float(integrated(evalg,x)),reduction_vs_824_uniform_pct=float(100*(1-integrated(evalg,x)/integrated(evalg,G))),max_loss_pct=float(loss_cap(G,x)*100),notes='Relative losses measured from 824-seat baseline; ignores first-expansion legal mandate only as counterfactual'))
    # Stress paths: freeze the allocation, never optimize with evaluation shock. +/-5% of one state's projected population, and random paths.
    rng=random.Random(20261205);stress=[]
    paths=[('published projection path',evalg)]
    for i,r in enumerate(rows):
        for sgn in [-1,1]:
            paths.append((r['unit']+(' +5%' if sgn>0 else ' -5%'),[share([v*(1+F(sgn,20)) if j==i else v for j,v in enumerate(row)]) for row in evalg]))
    for k in range(100):
        fac=[F(rng.randint(95,105),100) for r in rows];paths.append((f'joint stress {k+1}',[share([v*f for v,f in zip(row,fac)]) for row in evalg]))
    for label,path in paths:
        b=integrated(path,G);v=integrated(path,mainx);stress.append(dict(path=label,uniform_pp_years=float(b),ccaa_pp_years=float(v),reduction_pct=float(100*(1-v/b))))
    # Hold-out: calibrate on first half of published path, then evaluate remaining years; not real future validation.
    train=Problem(rows,824,evalg[:5],2027);tx=train.solve(maincap)[0]
    for label,x in [('Full-horizon solution',mainx),('2029–2033 calibration',tx),('2027 proxy only',Problem(rows,824,[ref],2027).solve(maincap)[0]),('Uniform 50%',G)]:
        v=integrated(evalg[4:],x);b=integrated(evalg[4:],G);sens.append(dict(test='Hold-out projected years',setting=label,feasible=True,cumulative_pp_years=float(v),reduction_vs_824_uniform_pct=float(100*(1-v/b)),max_loss_pct=float(loss_cap(E,x)*100),notes='2033–2036 interval; projection hold-out, not an observed out-of-sample forecast'))
    # Transition: two cycles at same H; old absolute floor must expire after first cycle to allow redistribution.
    trans=[];x=mainx
    for label,old,ds,absolute,ev,year in [('First transition',E,maincap,True,evalg,2027),('Second cycle no-loss retained',x,F(1,10),True,evalg[4:],2031),('Second cycle no-loss expires',x,F(1,10),False,evalg[4:],2031)]:
        a=Problem(rows,824,ev,year,baseline=old);y=a.solve(ds,absolute)[0]
        trans.append(dict(cycle=label,cap_pct=float(ds*100),absolute_floor=absolute,cumulative_pp_years=float(integrated(ev,y)),annual_mean_M=float(integrated(ev,y)/(len(ev)-1)),number_units_losing_seats=sum(s<o for s,o in zip(y,old)),max_relative_loss_pct=float(loss_cap(old,y)*100),notes='Second cycle is an illustrative 2033–2036 subperiod, not a proposed election date'))
    # Real historical census back-test: no 2011 data used in design. 543 seats fixed => cannot protect every existing absolute seat.
    hist=load('historical_inputs.csv');he=[r['seats'] for r in hist];assert sum(he)==543 and len(hist)==35
    # Build a separate problem with no fixed small/UT bonus (historic gov baseline not applicable).
    hg=grid(hist,2004,2011);h0=share(pop(hist,2001));hp=Problem(hist,543,[h0],2001,protect='none',caps=(530,20));hr=[]
    for d in [F(1,10),F(1,5),F(1,1)]:
        a=hp.solve(d,absolute=False);x=a[0];v=integrated(hg,x);b=integrated(hg,he)
        hr.append(dict(cap_pct=float(d*100),old_frozen_pp_years=float(b),alternative_pp_years=float(v),reduction_pct=float(100*(1-v/b)),units_losing_seats=sum(s<e for s,e in zip(x,he)),note='Designed only using 2001 actual census, tested on interpolated 2004–2011 path; no-loss floor disabled at fixed House'))
    # Monotonicity exploration: randomized relative population changes, frozen classification and all original floors.
    # Full national population monotonicity theorem not claimed. Detect pairwise violations where faster-growing unit loses and slower-growing gains.
    mono=[];refp=[r for r in evalg];old=mainx
    # Use 40 reproducible small perturbations; exact model recomputed. Note design and tests keep protected categories from 2027 unchanged.
    for k in range(40):
        fac=[F(rng.randint(97,103),100) for _ in rows];path=[share([v*f for v,f in zip(row,fac)]) for row in evalg];a=Problem(rows,824,path,2027);y=a.solve(maincap)[0]
        pairs=[(rows[i]['unit'],rows[j]['unit']) for i in range(len(rows)) for j in range(len(rows)) if fac[i]>fac[j] and y[i]<old[i] and y[j]>old[j]]
        mono.append(dict(trial=k+1,pairwise_violations=len(pairs),example=' / '.join(pairs[0]) if pairs else '',note='Exploratory population-monotonicity check; no guarantee'))
    # House monotonicity exploration, with same d but H-dependent floors. No theorem of house monotonicity.
    hm=[];old=None
    for H in range(819,831):
        a=Problem(rows,H,evalg,2027);r=a.solve(maincap)
        if r:
            x=r[0];lost=[rows[i]['unit'] for i in range(len(rows)) if old is not None and x[i]<old[i]]
            hm.append(dict(house=H,units_losing_vs_previous_house=len(lost),examples='; '.join(lost)))
            old=x
        else:old=None
    checks.append(dict(test='House monotonicity perturbation',result='COUNTEREXAMPLES' if any(r['units_losing_vs_previous_house'] for r in hm) else 'NO COUNTEREXAMPLE IN SAMPLE',detail=f"{sum(bool(r['units_losing_vs_previous_house']) for r in hm)} of {len(hm)-1} adjacent House-size increases reduce at least one unit's seats; no monotonicity guarantee"))
    write('house_monotonicity.csv',hm)
    # Absolute no-loss 543->824, group caps, quotas: report violations of raw quota not a claimed property.
    quota=[F(824)*v for v in ref];lower=sum(s<math.floor(q) for s,q in zip(mainx,quota));upper=sum(s>ceil(q) for s,q in zip(mainx,quota))
    checks.append(dict(test='Raw quota rule',result='NOT GUARANTEED',detail=f'{lower} units below lower quota; {upper} above upper quota in illustrative inverse-50 solution (constraints may force this)'))
    checks.append(dict(test='Population monotonicity perturbation',result='COUNTEREXAMPLES' if any(a['pairwise_violations'] for a in mono) else 'NO COUNTEREXAMPLE IN SAMPLE',detail=f"{sum(bool(a['pairwise_violations']) for a in mono)} of {len(mono)} trials contain at least one pairwise violation; not a general theorem"))
    # All state outputs with explicitly separate population/seat status.
    detail=[]
    for i,r in enumerate(rows):
        row={**r,'p2027_proxy_thousands':float(pop(rows,2027)[i]),'uniform_824':G[i],'main_inverse50':mainx[i],'main_minimum':mainlo[i],'main_secondary_minimum':mainlo2[i],'fixed_grant':p.fixed[i],'main_change_vs_current':mainx[i]-E[i],'main_change_vs_uniform':mainx[i]-G[i],'current_share_pct':100*E[i]/543,'uniform_share_pct':100*G[i]/824,'main_share_pct':100*mainx[i]/824,'main_share_change_relative_pct':100*(mainx[i]*543/(E[i]*824)-1),'p2036_per_mp_uniform':r['p2036']*1000/G[i],'p2036_per_mp_main':r['p2036']*1000/mainx[i]}
        for label in ['CCAA cap 10%','CCAA cap 15%','CCAA cap 20%','Population hamilton','Snapshot optimum '+f'{float(maincap*100):.6f}%']:row[label]=alloc[label][i]
        detail.append(row)
    annual=[]
    for yr,sh in zip(range(2029,2037),evalg):
        annual.append(dict(year=yr,uniform_M_pct=float(integrated([sh],G)),ccaa_M_pct=float(integrated([sh],mainx)),snapshot_M_pct=float(integrated([sh],alloc['Snapshot optimum '+f'{float(maincap*100):.6f}%'])),population_Hamilton_M_pct=float(integrated([sh],alloc['Population hamilton']))))
    for name,rr in [('scenarios.csv',scenarios),('frontier.csv',front),('inverse_targets.csv',inv),('state_allocations.csv',detail),('annual_indices.csv',annual),('sensitivity.csv',sens),('stress_tests.csv',stress),('historical_backtest.csv',hr),('transitions.csv',trans),('monotonicity_tests.csv',mono),('validation.csv',checks)]:write(name,rr)
    write('all_allocations.csv',[{'unit':r['unit'],**{label:x[i] for label,x in alloc.items()}} for i,r in enumerate(rows)])
    summary=dict(main_cap_pct=float(maincap*100),main_cap_fraction=str(maincap),main_cumulative=float(integrated(evalg,mainx)),uniform_cumulative=float(integrated(evalg,G)),main_reduction=float(100*(1-integrated(evalg,mainx)/integrated(evalg,G))),main_worst_relative_underrep=float(mainrisk*100),stress_min=min(r['reduction_pct'] for r in stress),stress_max=max(r['reduction_pct'] for r in stress),stress_cases=len(stress),monotonicity_violating_trials=sum(bool(a['pairwise_violations']) for a in mono),monotonicity_trials=len(mono),population_totals_thousands={str(y):str(sum(pop(rows,y))) for y in [2026,2031,2036]},main_state_seats=sum(s for s,r in zip(mainx,rows) if r['type']=='S'),main_ut_seats=sum(s for s,r in zip(mainx,rows) if r['type']=='U'))
    (ROOT/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))

if __name__=='__main__':main()
