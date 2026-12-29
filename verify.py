#!/usr/bin/env python3
"""Stdlib verifier: reps, bad non-representability (independent DFS),
density certificate parameters, negative controls."""
import json,sys
from bisect import bisect_right
sys.setrecursionlimit(10000)
def mons(a,b,c,lim):
    out=set()
    x=1
    while x<=lim:
        y=x
        while y<=lim:
            z=y
            while z<=lim:
                out.add(z)
                if z>lim//c:break
                z*=c
            if y>lim//b:break
            y*=b
        if x>lim//a:break
        x*=a
    return sorted(out)
def exponents(a,b,c,v):
    # recover exponents by trial division (a,b,c pairwise coprime, may be composite)
    e=[]
    for p in (a,b,c):
        k=0
        while v%p==0:v//=p;k+=1
        e.append(k)
    return e if v==1 else None
def representable_bruteforce(a,b,c,n):
    # independent: subset DFS over monomial values ascending, antichain by divisibility
    ms=[m for m in mons(a,b,c,n)]
    suf=[0]*(len(ms)+1)
    for i in range(len(ms)-1,-1,-1):suf[i]=suf[i+1]+ms[i]
    chosen=[]
    def rec(i,rem):
        if rem==0:return True
        if i>=len(ms) or suf[i]<rem:return False
        m=ms[i]
        if m<=rem and all(m%ch!=0 and ch%m!=0 for ch in chosen):
            chosen.append(m)
            if rec(i+1,rem-m):return True
            chosen.pop()
        return rec(i+1,rem)
    return rec(0,n)
def check_rep(a,b,c,n,rep):
    vals=[]
    for e in rep:
        assert len(e)==3 and all(x>=0 for x in e)
        vals.append(a**e[0]*b**e[1]*c**e[2])
    assert sum(vals)==n,(a,b,c,n,vals)
    assert len(set(vals))==len(vals)
    for i in range(len(vals)):
        for j in range(len(vals)):
            if i!=j:assert vals[j]%vals[i]!=0,(vals,i,j)
def main():
    data=json.load(open("results.json"))
    assert len(data)==8
    for d in data:
        a,b,c=d["triple"];theta=d["theta"];L=d["L"];N0=d["N0"];dd=d["d"]
        assert dd==b and L==theta+1 and max(d["bad"])==theta
        assert sorted(d["bad"])==d["bad"] and all(1<=x<=theta for x in d["bad"])
        # every n<=theta classified: bad iff not representable (brute force)
        for n in range(1,theta+1):
            assert representable_bruteforce(a,b,c,n)==(n not in d["bad"]),(a,b,c,n)
        # explicit reps [L,N0)
        assert set(map(int,d["reps"]))==set(range(L,N0))
        for n in range(L,N0):check_rep(a,b,c,n,d["reps"][str(n)])
        # density certificate recheck
        X,K=d["X"],d["K"];Rnum,Rden=d["R"]
        assert Rnum<(dd+1)*Rden
        t=d["t"];assert K==a**t[0]*c**t[1] and K%dd==1 and K>1
        # u-monomials a^i b^j
        S=set();x=1
        while x<=K*X*Rnum:
            y=x
            while y<=K*X*Rnum:
                S.add(y)
                if y>K*X*Rnum//c:break
                y*=c
            if x>K*X*Rnum//a:break
            x*=a
        for r in range(1,dd):
            Sr=sorted(s for s in S if s%dd==r)
            i=bisect_right(Sr,X)-1
            assert i>=0 and Sr[i]*Rnum>=X*Rden
            while Sr[i]<K*X:
                assert Sr[i+1]*Rden<=Rnum*Sr[i],(a,b,c,r,Sr[i],Sr[i+1])
                i+=1
        # N0 conditions
        assert N0>=X+dd*L and N0>=dd*L
        assert N0*((dd+1)*Rden-Rnum)>dd*(dd+1)*L*Rden
        print((a,b,c),"theta",theta,"bad",len(d["bad"]),"N0",N0,"OK")
    # negative controls
    assert not representable_bruteforce(2,5,13,24)
    assert representable_bruteforce(2,5,13,25)
    try:
        check_rep(2,5,13,15,[[0,1,0],[1,1,0]])  # 5+10, comparable
        raise SystemExit("negative control failed: comparable accepted")
    except AssertionError:pass
    try:
        check_rep(2,5,13,999,[[0,1,0]])
        raise SystemExit("negative control failed: wrong sum accepted")
    except AssertionError:pass
    print("PASS")
if __name__=="__main__":main()
