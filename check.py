"""Independent small-patch audit. Run with python check.py."""
from functools import cache
from fractions import Fraction
from run import ratio, enclosure

def neighbors(v,p):
    x,y=v
    return ((x+1,y),(x-1,y),(x,y+1-2*((x+y+p)%2)))

def counter(vertices,p):
    # Delete one vertex, summing the unmatched case and each possible partner.
    @cache
    def count(S):
        if not S:
            return 1
        v=min(S)
        T=S-{v}
        return count(T)+sum(count(T-{w}) for w in neighbors(v,p) if w in T)
    a=count(frozenset(vertices))
    b=count(frozenset(vertices-{(0,0)}))
    count.cache_clear()
    return a,Fraction(b,a)

def patch(W,H,p,q):
    core={(x,y) for x in range(W) for y in range(-H,H+1) if x or y>=0}
    tips={(x,y) for v in core for x,y in neighbors(v,p)
          if (x>0 or (x==0 and y>=0)) and (x+y+p)%2!=q} - core
    return core | tips

if __name__=='__main__':
    for m,n,expected in [(1,2,2),(2,3,18),(2,5,148),(4,4,2679)]:
        assert counter({(x,y) for x in range(n) for y in range(m)},0)[0]==expected
    tests=0
    for w in [2,4,6,8]:
        for h in [1,2,3,4]:
            for p in [0,1]:
                for q in [0,1]:
                    direct=counter(patch(w,h,p,q),p)[1]
                    assert ratio(w,h,p,q)==direct,(w,h,p,q,direct)
                    tests+=1
    print('Four benchmark counts and',tests,'exact ratios passed.')
    # Regression check against an independently reported numerical value.
    # This comparison does not enter the proof or set either endpoint.
    ref=Fraction('0.5817003663795695659623630759134246122742584843313226795462524310316519268206187853839241445819578104190')
    from pathlib import Path
    import json
    claim=json.loads(Path(__file__).with_name('claim.json').read_text())
    lo,hi=map(Fraction,claim['interval'])
    assert lo<ref<hi
    last=(Fraction(0),Fraction(1))
    for w,h in [(8,6),(16,10),(24,16),(28,20)]:
        a,b=enclosure(w,h)
        assert last[0]<a<lo<hi<b<last[1]
        last=(a,b)
    print('Four additional nested intervals and reference comparison passed.')
