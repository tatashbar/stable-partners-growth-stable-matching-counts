"""Test the charge allocation of the supplement on canonical prefixes and on
seeded larger histories. Each history starts at the identity. These tests are
supplementary and are not used in a proof."""
from itertools import combinations, permutations
from collections import Counter
from random import Random

prefixes=0
full=Counter()
actions=Counter()
load=Counter()
class Trial:
    def __init__(self,n):
        self.n=n
        self.partner=list(range(n,2*n))+list(range(n))
        self.trace=[[] for _ in self.partner]
        self.past=[{i} for i in self.partner]
        self.charges=Counter()
        self.labels=[1<<(i%n) for i in self.partner]

    def append(self,cycle):
        global prefixes
        n=self.n
        p=self.partner
        old=[p[i] for i in cycle]
        fresh=old[1:]+old[:1]
        if any(j in self.past[i] for i,j in zip(cycle,fresh)):return
        prefixes+=1
        people=list(cycle)+old
        mask=0
        for i in people:
            mask |= self.trace[i][-1][0] if self.trace[i] else self.labels[i]
        s=mask.bit_count()
        r=s-1
        introduced=[i for i in cycle if not self.trace[i]]
        if s==2: assert len(cycle)==len(introduced)==2
        if s==3 and len(introduced)==1:
            assert len(cycle)==2
            i=next(i for i in cycle if self.trace[i])
            assert len(self.trace[i])==len(self.trace[p[i]])==1
            assert self.trace[i][0][0].bit_count()==2
        for i,j in zip(cycle,fresh):
            for a,b in [(i,j),(j,i)]:
                t=self.trace[a]
                t.append((mask,p[a],b))
                self.past[a].add(b)
                assert len(t)<=r
                if s==3 and len(t)==2 and t[0][0].bit_count()!=2:
                    assert t[0][0].bit_count()==3
                    assert sum(self.trace[q] and self.trace[q][0][0]==t[0][0] or False
                               for q in range(n))==3
        for i,j in zip(cycle,fresh):p[i]=j; p[j]=i
        paid=[]
        for i in people:
            tr=self.trace[i]
            if r<4 or len(tr)<r:continue
            full[s]+=1
            S=tr[-2][0]
            u=tr[-1][1]
            j=tr[-1][2]
            t=self.trace[j]
            if S==mask:
                v,k,category=i,r-1,'same'
            else:
                assert S==mask^self.labels[j]
                assert t[0][0].bit_count()>=3
                earlier=next(k for k,event in enumerate(t) if event[0]==mask)
                if earlier<=r-3:
                    v,k,category=j,earlier+1,'new'
                else:
                    assert len(self.trace[u])==2
                    assert self.trace[u][0][0]==S
                    v,k,category=u,2,'old'
                    E=t[r-3][0]
                    omitted=mask^E
                    assert omitted==self.labels[u]
            assert self.trace[v][k-1][0]==mask
            initial=self.trace[v][0][0].bit_count()==2
            assert k<r and (k!=2 or not initial)
            key=v,k
            self.charges[key]+=1
            paid.append(key)
            assert self.charges[key]<=1+(k==2 and not initial)
            actions[s,category]+=1
            load[k,self.charges[key]]+=1
        return paid,people
    def undo(self,data):
        paid,people=data
        for key in paid:self.charges[key]-=1
        for i in people:
            _,old,new=self.trace[i].pop()
            self.partner[i]=old
            self.past[i].remove(new)

def allfive():
    cycles=[(q[0],)+r for k in range(2,6) for q in combinations(range(5),k)
            for r in permutations(q[1:])]
    options=[[(w,max(u,max(w)+1)) for w in cycles
            if [i for i in w if i>=u]==list(range(u,max(w)+1))] for u in range(6)]
    state=Trial(5)
    def visit(used):
        for w,new in options[used]:
            data=state.append(w)
            if data:
                visit(new)
                state.undo(data)
    visit(0)
    assert prefixes+1==187833
    print("All canonical five-label prefixes",prefixes+1,full,actions,load,flush=True)
def larger():
    random=Random(268133)
    for n in range(6,13):
        for trial in range(1600):
            state=Trial(n)
            for top in range(2,n+1):
                if random.random()<.25: continue
                for _ in range(3*top):
                    length=2 if random.random()<.87 else random.randint(2,top)
                    if not state.append(random.sample(range(top),length)) and random.random()<.25:break
            for _ in range(n*n*2):
                length=2 if random.random()<.9 else random.randint(2,n)
                state.append(random.sample(range(n),length))
    print("All trials plus prefixes",prefixes+1,full,actions,load,flush=True)
if __name__=='__main__':
    allfive()
    larger()
