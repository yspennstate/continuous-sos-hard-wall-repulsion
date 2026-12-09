"""Exact pole residues of 3D-box height moments versus the punctured partition."""
from fractions import Fraction as F
from itertools import permutations,product
from math import prod
from check_box import integral


def cube(dims):
    vertices=list(product(*(range(n) for n in dims)))
    edges=[]
    for x in vertices:
        for j in range(len(dims)):
            for sign in (-1,1):
                y=list(x);y[j]+=sign;y=tuple(y)
                if y not in vertices: edges.append((x,None))
                elif x<y: edges.append((x,y))
    return vertices,edges


def pole_residue(vertices,edges,x,d):
    ans=F(0)
    for order in permutations([None,*vertices]):
        zero=order.index(None)
        xi=order.index(x)
        factors=[]
        for k in range(1,len(order)):
            left=set(order[:k])
            cut=sum((a in left)!=(b in left) for a,b in edges)
            sign=int(zero<k<=xi)-int(xi<k<=zero)
            factors.append(cut-2*d*sign)
        if 0 in factors:
            assert factors.count(0)==1
            ans+=1/prod(F(t) for t in factors if t)
    return ans


if __name__=="__main__":
    for dims in [(1,1,1),(1,1,2),(1,2,2),(1,2,3)]:
        vertices,edges=cube(dims)
        z=integral(vertices,edges)
        for x in sorted({vertices[0],vertices[len(vertices)//2]}):
            hole=[v for v in vertices if v!=x]
            remaining=[e for e in edges if x not in e]
            charges={v:1 for v in hole if sum(abs(a-b) for a,b in zip(x,v))==1}
            gamma=integral(hole,remaining,charge=charges)/z
            assert pole_residue(vertices,edges,x,len(dims))/z==gamma
            print(f"dimensions={dims} x={x} gamma={gamma}")
