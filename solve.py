#!/usr/bin/env python3
"""Exact theta(a,b,c) for eight new triples, Erdos #123.
DFS representability scan + explicit reps on [L,N0) + monomial-density
certificate (see README) closing the induction for n>=N0.
Checkpoint: results.json rewritten after each triple."""
import json, os, sys
from bisect import bisect_right
TRIPLES=[(2,5,13),(2,5,17),(2,5,19),(2,5,23),(2,5,29),(2,7,13),(2,7,17),(3,5,13)]
def monomials(a,b,c,lim):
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
def rep_dfs(a,b,c,n,mons_desc):
    vals=[m[0] for m in mons_desc if m[0]<=n]
    ms=[m for m in mons_desc if m[0]<=n]
    suf=[0]*(len(vals)+1)
    for i in range(len(vals)-1,-1,-1):suf[i]=suf[i+1]+vals[i]
    chosen=[]
    def comp(p,q):return all(p[t]<=q[t] for t in range(3)) or all(q[t]<=p[t] for t in range(3))
    sys.setrecursionlimit(10000)
    def rec(idx,rem):
        if rem==0:return [list(m[1:]) for m in chosen]
        if idx>=len(ms) or suf[idx]<rem:return None
        m=ms[idx]
        if m[0]<=rem and all(not comp(m[1:],ch[1:]) for ch in chosen):
            chosen.append(m);r=rec(idx+1,rem-m[0])
            if r is not None:return r
            chosen.pop()
        return rec(idx+1,rem)
    return rec(0,n)
def bc_monomials(b,c,lim):
    out=[];y=1;j=0
    while y<=lim:
        z=y;k=0
        while z<=lim:
            out.append(z)
            if z>lim//c:break
            z*=c;k+=1
        if y>lim//b:break
        y*=b;j+=1
    return sorted(set(out))
def density_ok(a,b,c,X,K,Rnum,Rden):
    # R=Rnum/Rden; check every y in [X,KX] has s in S_r, y/R<=s<=y, all r!=0 mod a
    S=bc_monomials(b,c,K*X*Rnum)  # enough for next element above KX
    info={}
    for r in range(1,a):
        Sr=[s for s in S if s%a==r]
        i=bisect_right(Sr,X)-1
        if i<0 or Sr[i]*Rnum < X*Rden:return False,info
        maxratio=(0,1)
        while Sr[i]<K*X:
            if Sr[i+1]*Rden> Rnum*Sr[i]:return False,info
            if Sr[i+1]*maxratio[1]>maxratio[0]*Sr[i]:maxratio=(Sr[i+1],Sr[i])
            i+=1
        info[str(r)]={"max_gap_ratio":[maxratio[0],maxratio[1]]}
    return True,info
def solve_one(a,b,c):
    # scan bad up to 3000 first (theta known < 600 for chosen triples; assert reps beyond)
    mons=sorted(monomials(a,b,c,20000),reverse=True)
    bad=[];reps={}
    n=1
    # find theta: scan until 2000 consecutive reps after last bad, cap 4000
    consec=0
    while n<=4000:
        r=rep_dfs(a,b,c,n,mons)
        if r is None:bad.append(n);consec=0
        else:reps[n]=r;consec+=1
        if bad and n>max(bad)+1500 and consec>=1500:break
        n+=1
    theta=max(bad);L=theta+1
    # split by d=b: u=a^i c^k; R=4 (b=5) or 6 (b=7), R<d+1
    d=b;Rnum,Rden=((9,2) if a==3 else (4,1)) if b==5 else (6,1)
    cand=[];x=1;i=0
    while x<=10**6:
        y=x;k=0
        while y<=10**6:
            if y>1 and y%d==1:cand.append((y,i,k))
            if y>10**6//c:break
            y*=c;k+=1
        if x>10**6//a:break
        x*=a;i+=1
    K,ki,kk=min(cand);t=[ki,kk];X=2000
    ok,info=density_ok(d,a,c,X,K,Rnum,Rden)
    while not ok:
        X*=2;ok,info=density_ok(d,a,c,X,K,Rnum,Rden)
        assert X<=10**7
    num=d*(d+1)*L*Rden;den=(d+1)*Rden-Rnum
    N0=max(X+d*L,d*L,num//den+1)
    # reps [L,N0) by recursive induction rule, DFS fallback, memoised
    umons=[]
    x=1;i=0
    while x<=N0:
        y=x;k=0
        while y<=N0:
            umons.append((y,i,k))
            if y>N0//c:break
            y*=c;k+=1
        if x>N0//a:break
        x*=a;i+=1
    umons.sort()
    from bisect import bisect_right
    uvals=[u[0] for u in umons]
    cache={n:reps[n] for n in reps if L<=n<N0}
    def construct(n):
        if n in cache:return cache[n]
        r=None
        if n%d==0 and n//d>=L:
            r=[[e[0],e[1]+1,e[2]] for e in construct(n//d)]
        else:
            hi=n-d*L;lo=n//(d+1)
            idx=bisect_right(uvals,hi)-1
            while idx>=0 and uvals[idx]>lo:
                u,i,k=umons[idx]
                if u%d==n%d:
                    m=(n-u)//d
                    if m>=L:
                        r=[[i,0,k]]+[[e[0],e[1]+1,e[2]] for e in construct(m)]
                        break
                idx-=1
            if r is None:
                r=rep_dfs(a,b,c,n,mons)
        assert r is not None,(a,b,c,n)
        cache[n]=r;return r
    for n in range(L,N0):construct(n)
    reps=cache
    return {"triple":[a,b,c],"theta":theta,"bad":bad,"L":L,"N0":N0,"X":X,"K":K,"t":t,
            "R":[Rnum,Rden],"density":info,"d":d,
            "reps":{str(n):reps[n] for n in range(L,N0)}}
def main():
    out=[]
    if os.path.exists("results.json"):
        out=json.load(open("results.json"))
    done={tuple(d["triple"]) for d in out}
    for trip in TRIPLES:
        if trip in done:print("skip",trip,flush=True);continue
        d=solve_one(*trip);out.append(d)
        json.dump(out,open("results.json.tmp","w"))
        os.replace("results.json.tmp","results.json")
        print(trip,"theta",d["theta"],"bad",len(d["bad"]),"L",d["L"],"N0",d["N0"],"X",d["X"],"K",d["K"],flush=True)
if __name__=="__main__":main()
