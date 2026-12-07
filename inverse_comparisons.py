"""Additional exact comparisons for the CCAA article. Python standard library only.
Run alongside ccaa.py and forward_inputs.csv. Does not modify original data.
Retains the comparator experiment used in the revised manuscript.
"""
from ccaa import *
rows=load('forward_inputs.csv'); E=[r['seats'] for r in rows]; G=base50(rows); ev=grid(rows,2029,2036); ref=share(pop(rows,2027)); p=Problem(rows,824,ev,2027)
base=p.val(G); out=[]
for target in [10,25,33,40,50,60,65,70]:
    d, (x,lo,lo2,risk), prev=p.inverse(G,F(target,100))
    for name,y in [('CCAA',x),('Constrained Hamilton',quota_method(p,ref,lo,'hamilton')),('Constrained Webster',quota_method(p,ref,lo,'webster')),('Snapshot optimum',Problem(rows,824,[ref],2027).solve(d)[0])]:
        v=p.val(y); hit=v<=base*(1-F(target,100));out.append(dict(target_pct=target,method=name,ccaa_exact_cap_pct=float(d*100),meets_target=hit,certified_minimum_cap_if_hit=hit,primary_optimum=v==p.val(x),cumulative_pp_years=float(p.score(y)),seats_moved=sum(abs(a-b) for a,b in zip(y,G))//2,worst_relative_underrepresentation_pct=float(max_short(ev,y)*100)))
write('inverse_comparator_check.csv',out)

print("Inverse comparator checks written to inverse_comparator_check.csv")
