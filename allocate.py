"""Operational census-only CCAA. No forecast used in the binding design.
Example: python allocate.py census2011_demo.csv --house 824 --target 50 --output operational_2011.csv
Input schema: unit,type,seats,population,reference_seats,fixed_grant.
Population in persons (or any common positive integral unit), all at one census reference date.
Reference seats: a specified feasible comparator of the same House size.
Fixed grant: blank for variable; integer for fixed protected units; must not fall below baseline.
This prototype does not create legal authority for an allocation.
"""
import argparse,csv,json
from fractions import Fraction as F
from ccaa import Problem,share,loss_cap,integrated,max_short,ceil

def main():
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument('input');ap.add_argument('--house',type=int,required=True);ap.add_argument('--state-cap',type=int,default=815);ap.add_argument('--ut-cap',type=int,default=35);ap.add_argument('--year',type=int,default=2011);g=ap.add_mutually_exclusive_group(required=True);g.add_argument('--target',type=str,help='Percentage improvement relative to reference');g.add_argument('--cap',type=str,help='Maximum relative decline percentage; decimal or fraction, e.g. 10 or 100* fraction expressed as 20775/1339');ap.add_argument('--output',default='allocation.csv');args=ap.parse_args()
    raw=sorted(list(csv.DictReader(open(args.input,encoding='utf-8'))),key=lambda r:r['unit']);assert raw and len({r['unit'] for r in raw})==len(raw),'Duplicate or empty input';assert all(r['type'] in ('S','U') for r in raw),'Invalid type'
    E=[int(r['seats']) for r in raw];G=[int(r['reference_seats']) for r in raw];P=[int(r['population']) for r in raw];fixed=[int(r['fixed_grant']) if r.get('fixed_grant','').strip() else None for r in raw]
    assert min(E+G+P)>0 and args.house>0 and sum(G)==args.house,'All data positive; comparator must match House size'
    assert sum(s for r,s in zip(raw,G) if r['type']=='S')<=args.state_cap and sum(s for r,s in zip(raw,G) if r['type']=='U')<=args.ut_cap,'Comparator exceeds group caps'
    assert all(f is None or f>=e for f,e in zip(fixed,E)),'Fixed grants may not fall below current seats'
    r=[dict(unit=z['unit'],type=z['type'],seats=e,**{f'p{args.year}':p}) for z,e,p in zip(raw,E,P)]
    design=[share(P)];a=Problem(r,args.house,design,args.year,protect='none',caps=(args.state_cap,args.ut_cap),departure_reference=G,fixed_grants=fixed)
    if args.target is not None:
        target=F(args.target)/100;assert 0<=target<=1;z=a.inverse(G,target)
        if z is None:raise SystemExit('INFEASIBLE: target cannot be achieved with supplied constraints; no allocation issued.')
        d,solution,prev=z
    else:
        d=F(args.cap)/100;assert 0<=d<=1;solution=a.solve(d);prev=None
        if solution is None:raise SystemExit('INFEASIBLE: supplied protection limit, grants and House caps conflict; no allocation issued.')
    x,lo,lo2,risk=solution;assert a.dp(lo2)==(a.val(x),a.disruption(x),a.val2(x),tuple(x))
    with open(args.output,'w',newline='',encoding='utf-8') as f:
        cols=['unit','type','population','current_seats','reference_seats','guaranteed_minimum','allocated_seats','change_vs_current','change_vs_reference','relative_share_change_pct','population_per_mp']
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader()
        for z,e,g,p,l,s in zip(raw,E,G,P,lo,x):w.writerow(dict(unit=z['unit'],type=z['type'],population=p,current_seats=e,reference_seats=g,guaranteed_minimum=l,allocated_seats=s,change_vs_current=s-e,change_vs_reference=s-g,relative_share_change_pct=float(100*(F(s*sum(E),e*sum(x))-1)),population_per_mp=p/s))
    ref=integrated(design,G);v=integrated(design,x)
    print(json.dumps(dict(house=sum(x),state_seats=sum(s for s,r in zip(x,raw) if r['type']=='S'),ut_seats=sum(s for s,r in zip(x,raw) if r['type']=='U'),cap_percent=float(d*100),exact_cap_fraction_of_share=str(d),reference_M_pct=float(ref),solution_M_pct=float(v),improvement_pct=float(100*(1-v/ref)) if ref else None,max_relative_underrep_pct=float(risk*100),seats_moved_vs_reference=a.disruption(x)/2,verified_exact_DP=True,previous_candidate_cap_pct=float(prev*100) if prev is not None else None),indent=2))
if __name__=='__main__':main()
