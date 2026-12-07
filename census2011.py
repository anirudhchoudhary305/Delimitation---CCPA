"""Same-territory real-census design test. NHP 2023 printed p15 (PDF p37), 2011 Persons column.
Rounded census-base counts on NHP territorial conventions; not exact person-level PCA.
"""
from ccaa import *
actual={r['unit']:r['p2011'] for r in load('census2011_inputs.csv')}
rows=load('forward_inputs.csv');G=base50(rows);E=[r['seats'] for r in rows]
assert set(actual)==set(r['unit'] for r in rows)
rr=[{**r,'p2011':actual[r['unit']]} for r in rows]
write('census2011_inputs.csv',[{k:r[k] for k in ['unit','type','seats','p2011']} for r in rr])
p2011=share(pop(rr,2011));p2027=share(pop(rr,2027));future=grid(rr,2029,2036)
a=Problem(rr,824,[p2011],2011);b=Problem(rr,824,[p2027],2027);d=F(831,5356)
results=[];allocations={}
for name,x in [('Uniform 50%',G),('2011 census-base / common cap',a.solve(d)[0]),('2011 census-base / own inverse target',a.inverse(G,F(1,2))[1][0]),('2027 proxy / common cap',b.solve(d)[0]),('2027 proxy / own inverse target',b.inverse(G,F(1,2))[1][0])]:
    results.append(dict(model=name,max_loss_pct=float(loss_cap(E,x)*100),M2011_pct=float(integrated([p2011],x)),M2027_proxy_pct=float(integrated([p2027],x)),future_cumulative_pp_years=float(integrated(future,x)),future_reduction_pct=float(100*(1-integrated(future,x)/integrated(future,G))),seats_shifted_vs_uniform=sum(abs(s-g) for s,g in zip(x,G))/2,below_current=sum(s<e for s,e in zip(x,E))));allocations[name]=x
write('census_basis_tests.csv',results)
write('census_basis_allocations.csv',[{'unit':r['unit'],**{name:x[i] for name,x in allocations.items()}} for i,r in enumerate(rows)])
for x in results: print(x)
