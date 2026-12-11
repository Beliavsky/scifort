# SPDX-License-Identifier: MIT
"""Independent dense ID/SVD calls must have independent local RNG/work storage."""
import ctypes as C
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from scifort import _generated
from scifort.linalg import LinearAlgebra
from scifort._interpolative import INTERPOLATIVE_GROUPS
lib=C.CDLL(str(Path(sys.argv[2]).resolve()))
groups={g:getattr(_generated,g.capitalize())(lib) for g in INTERPOLATIVE_GROUPS}
api=LinearAlgebra(None,None,None,None,None,None,None,decompositions=groups)
rng=np.random.default_rng(107)
for z in (False,True):
    b=rng.normal(size=(40,3));p=rng.normal(size=(3,25))
    if z:b=b+.2j*rng.normal(size=b.shape);p=p+.2j*rng.normal(size=p.shape)
    a=b@p
    def work(k):
        for randomized in (False,True):
            options=dict(seed=k+1) if randomized else {}
            for target in (3,1e-9):
                result=api.interp_decomp(a,target,rand=randomized,**options)
                rank=target if isinstance(target,int) else result[0]
                idx,proj=result if isinstance(target,int) else result[1:]
                assert rank==3
                skeleton=api.reconstruct_skel_matrix(a,rank,idx)
                np.testing.assert_allclose(api.reconstruct_matrix_from_id(skeleton,idx,proj),a,atol=3e-8,rtol=3e-8)
                u,s,v=api.interpolative_svd(a,target,rand=randomized,**options)
                np.testing.assert_allclose((u*s)@v.conj().T,a,atol=3e-8,rtol=3e-8)
    with ThreadPoolExecutor(max_workers=8) as pool:list(pool.map(work,range(16)))
print('Concurrent dense interpolative calls: PASS')
