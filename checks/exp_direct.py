"""Independent seeded check. Actually enumerate N=4 words on 16 paired landscapes.
Only NumPy and integer arguments are used. All reported sums are integers.
"""
import numpy as np


def solve(case):
    seed,blocks=case
    assert 0 <= seed<2**32 and 1<=blocks<=128
    rng=np.random.Generator(np.random.PCG64(seed))
    words=np.arange(16)
    idx=np.stack([((words>>i)&1)+2*((words>>((i+1)%4))&1) for i in range(4)])
    assert len(set(map(tuple,idx.T)))==16
    total=np.zeros(7,dtype=np.int64)
    second=np.zeros(7,dtype=np.int64)
    for _ in range(blocks):
        # Two independent copies of every table, 512 independent paired samples.
        tables=rng.standard_exponential((512,4,2,4))
        values=np.zeros((512,16,16),dtype=np.float64)
        for i in range(4):
            selectors=((words>>i)&1)[:,None]
            values+=tables[:,i,selectors,idx[i][None,:]]
        wins=np.ones(values.shape,dtype=bool)
        for b in range(4):
            wins &= values < values[:,:,words^(1<<b)]
        M=wins.sum(axis=2,dtype=np.int64)
        assert M.min()>=1 and M.max()<=8
        # A second count uses the complementary table at every unshared
        # position. Average over the 16 possible first selectors.
        def joint(mask):
            return np.sum(M*M[:,words^(15^mask)],axis=1)
        p0=joint(0)
        p1=sum(joint(1<<i) for i in range(4))
        p2=sum(joint((1<<i)|(1<<((i+1)%4))) for i in range(4))
        # Scale all statistics by 16*4 for integral accumulation.
        stats=np.stack([4*M.sum(axis=1),4*p0,p1,p2,p1-4*p0,p2-2*p1+4*p0,p2-p1],axis=1)
        total+=stats.sum(axis=0)
        second+=(stats*stats).sum(axis=0)
    return dict(seed=seed,samples=512*blocks,total=total.tolist(),second=second.tolist())
