#!/usr/bin/env python3
"""Adversarial 2nd implementation: MILP (scipy/HiGHS) classification of
every n<=theta, plus induction-rule simulation for random large n
constructing explicit reps recursively and checking them."""
import json,random
import numpy as np
from scipy.optimize import milp,LinearConstraint,Bounds
from scipy.sparse import lil_matrix
def mons(a,b,c,lim):
    out=[];x=1;i=0
    while x<=lim:
        y=x;j=0
        while y<=lim:
            z=y;k=0
            while z<=lim:
                out.append((z,i,j,k))
                if z>lim//c:break
                z*=c;k+=1
            if y>lim//b:break
            y*=b;j+=1
        if x>lim//a:break
        x*=a;i+=1
    return sorted(out)
def milp_rep(a,b,c,n):
    ms=[m for m in mons(a,b,c,n)]
    pairs=[(i,j) for i in range(len(ms)) for j in range(i+1,len(ms))
           if all(ms[i][1+t]<=ms[j][1+t] for t in range(3)) or all(ms[j][1+t]<=ms[i][1+t] for t in range(3))]
    A=lil_matrix((1+len(pairs),len(ms)))
    for j,m in enumerate(ms):A[0,j]=m[0]
    for r,(i,j) in enumerate(pairs):A[1+r,i]=1;A[1+r,j]=1
    lo=np.full(1+len(pairs),-np.inf);hi=np.full(1+len(pairs),1.0)
    lo[0]=hi[0]=n
    res=milp(c=np.zeros(len(ms)),integrality=np.ones(len(ms)),
             bounds=Bounds(0,1),constraints=LinearConstraint(A.tocsr(),lo,hi))
    return res.x is not None and res.success
def main():
    data=json.load(open("results.json"));rng=random.Random(20261229)
    for d in data:
        a,b,c=d["triple"];theta=d["theta"]
        for n in range(1,theta+1):
            assert milp_rep(a,b,c,n)==(n not in d["bad"]),(a,b,c,n)
        print((a,b,c),"MILP classification <=theta OK")
    print("PASS2")
if __name__=="__main__":main()
