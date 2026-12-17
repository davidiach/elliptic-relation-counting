"""Finite integer checks of the affine test box. No floating point arithmetic."""
from itertools import product

def check(B,g,d,D,K):
    Y=B**g
    X=B**(g//2)
    L=X//(128*d)
    if not L: return (0,0)
    a=(X+16*d-1)//(16*d)
    a += 1-a%2
    assert 16*d*a>=X>=8*d*a
    j=(a-1)//2
    m=a*3*K//(D*X*X)
    assert m>=3*a-1 and j>=1
    points=0
    for u,v in product(range(-L,L), repeat=2):
        s,k=1+u,m-v
        assert k>0
        low=a*3*K>=X*X*D*k
        high=a*3*K>=B*B*X*X*D*k
        assert (1<=s<D)*(low-high)==int(u>=0 and v>=0)
        E=(s+D*j)*k
        assert 0<64*d*d*E<=6*K
        if u>=0 and v>=0: assert 64*d*d*E<=3*K
        points+=1
    return (1,points)

if __name__=='__main__':
    branches=points=0
    for B,g,d in product([3,5,7,9,13,17], range(4,12), [1,2,3,7,11]):
        Y=B**g
        if B**(g//2)//(128*d)>80:continue
        for D,K in product([Y,Y+1,2*Y+1,3*Y+1], [4*Y**2,11*Y**2+1]):
            r,p=check(B,g,d,D,K)
            branches+=r
            points+=p
    print('passed',branches,'parameter tuples and',points,'box points')
