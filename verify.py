"""Independent exhaustive test for the constrained pairing rules."""
from itertools import permutations
from math import sqrt
from random import Random

def greedy(a,paths,mode,z=None):
    taken=[]
    for x in sorted(a):
        options=[(i,d) for i,(b,d) in enumerate(paths) if b<x and i not in taken]
        if not options:
            raise ValueError('infeasible')
        def key(pair):
            d=pair[1]
            if z is None:
                return d if mode=='min' else -d
            if mode=='max':
                return (x+d<=z,d)
            return (x+d>z,-d)
        taken.append(max(options,key=key)[0])
    return [x+paths[j][1] for x,j in zip(sorted(a),taken)]

def var(squared):
    n=len(squared)
    return sum(squared)/n-(sum(map(sqrt,squared))/n)**2

def sample(seed=6320):
    source=Random(seed)
    count=0
    for n in range(2,8):
        for rep in range(20):
            a=sorted(source.randint(1,30) for _ in range(n))
            paths=[]
            for x in a:
                b=source.randrange(x)
                paths.append((b,source.randint(-b,40)))
            source.shuffle(paths)
            possible=[]
            for p in permutations(paths):
                if all(b<x for x,(b,d) in zip(a,p)):
                    possible.append([x+d for x,(_,d) in zip(a,p)])
            count+=len(possible)
            fixed=[4,9] if rep%2 else []
            for mode,extreme in [('min',min),('max',max)]:
                greedy_sq=greedy(a,paths,mode)
                assert abs(var(greedy_sq+fixed)-extreme(var(row+fixed) for row in possible))<1e-10
                assert sum(x*x for x in greedy_sq)==extreme(sum(x*x for x in row) for row in possible)
                for z in (4,9,16,25,36,49,64):
                    target=extreme(sum(x<=z for x in row) for row in possible)
                    observed=sum(x<=z for x in greedy(a,paths,mode,z))
                    assert observed==target
    try:
        greedy([1,2],[(1,1),(2,2)],'min')
    except ValueError:
        pass
    else:
        raise AssertionError('equality at extinction boundary must fail')
    print('PASS',count,'feasible permutations in 120 populations, 7 thresholds per population')
if __name__=='__main__':sample()
