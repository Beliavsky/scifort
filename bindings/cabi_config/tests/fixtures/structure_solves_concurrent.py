# SPDX-License-Identifier: MIT
"""Independent calls may overlap; native pure inspection has no saved state."""
import ctypes as C
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
import numpy as np
sys.path.insert(0,str(Path(sys.argv[1]).resolve()))
from scifort import _generated

library=C.CDLL(str(Path(sys.argv[2]).resolve()))
for kind,dtype in (('i32',np.int32),('i64',np.int64),('r',np.float64),('c',np.complex128)):
    batched=getattr(_generated,'Matrix_inspect_'+kind+'_batch')(library)
    scalar=getattr(_generated,'Matrix_inspect_'+kind)(library)
    a=np.broadcast_to(np.eye(16,dtype=dtype),(512,16,16)).copy(order='F')
    def work(k):
        for repeat in range(4):
            for method in ('issymmetric','ishermitian'):
                result=getattr(batched,method)(a)
                assert result.status==0 and result.outputs['result_value'].all()
                one=getattr(scalar,method)(a[0])
                assert one.status==0 and one.outputs['result_value'] is True
            result=batched.bandwidth(a)
            assert result.status==0
            assert not result.outputs['lower'].any() and not result.outputs['upper'].any()
    with ThreadPoolExecutor(max_workers=8) as pool:list(pool.map(work,range(16)))
print('Concurrent typed structural checks: PASS')
