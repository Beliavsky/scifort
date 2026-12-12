# SPDX-License-Identifier: MIT
"""SciFort test references, shared mathematics with tools/signal_reference.

These independent SOS/complex Gustafsson references use SciPy filtering and
least-squares solves. The native numerical implementation is not used.
"""
import numpy as np
from scipy import signal,linalg

# Original SciFort reference: tools/signal_reference/compare_signal_filtfilt_gust_scipy.py
def reference_complex_gust(b, a, x, irlen):
    """Independent complex-valued Gustafsson linear-system reference.

    SciPy 1.17 builds its observability matrix as real even for complex filter
    coefficients. This reference uses the mathematically correct complex states.
    """
    n=len(x)
    order=max(len(b),len(a))-1
    if order == 0:
        return (b[0]/a[0])**2*x
    m=n if irlen < 0 or n <= 2*irlen else irlen
    obs=np.empty((m,order), dtype=complex)
    for k in range(order):
        initial=np.zeros(order, dtype=complex)
        initial[k]=1.0
        obs[:,k]=signal.lfilter(b,a,np.zeros(m, dtype=complex),zi=initial)[0]
    s=signal.lfilter(b,a,obs[::-1],axis=0)
    sr=s[::-1]
    obsr=obs[::-1]
    fb=signal.lfilter(b,a,signal.lfilter(b,a,x)[::-1])[::-1]
    bf=signal.lfilter(b,a,signal.lfilter(b,a,x[::-1])[::-1])
    if m == n:
        mat=np.column_stack((sr-obs,obsr-s))
        adj=np.column_stack((sr,obsr))
        delta=bf-fb
    else:
        mat=np.zeros((2*m,2*order),dtype=complex)
        adj=np.zeros_like(mat)
        mat[:m,:order]=sr-obs
        mat[m:,order:]=obsr-s
        adj[:m,:order]=sr
        adj[m:,order:]=obsr
        delta=np.r_[bf[:m]-fb[:m],bf[-m:]-fb[-m:]]
    ic=linalg.lstsq(mat,delta)[0]
    shift=adj@ic
    result=fb.copy()
    if m==n:
        result+=shift
    else:
        result[:m]+=shift[:m]
        result[-m:]+=shift[m:]
    return result

# Original SciFort reference: tools/signal_reference/compare_signal_sos_gust_scipy.py
def gust_sos_reference(sos, x, irlen):
    sos = np.asarray(sos, dtype=complex)
    x = np.asarray(x, dtype=complex)
    n, order = len(x), 2 * len(sos)
    m = n if irlen < 0 or n <= 2*irlen else irlen
    obs = np.empty((m, order), dtype=complex)
    for k in range(order):
        init = np.zeros((len(sos), 2), dtype=complex)
        init[k % len(sos), k // len(sos)] = 1
        obs[:, k] = signal.sosfilt(sos, np.zeros(m, dtype=complex), zi=init)[0]
    s = signal.sosfilt(sos, obs[::-1], axis=0)
    fb = signal.sosfilt(sos, signal.sosfilt(sos, x)[::-1])[::-1]
    bf = signal.sosfilt(sos, signal.sosfilt(sos, x[::-1])[::-1])
    obsrev, srev = obs[::-1], s[::-1]
    if m == n:
        mat = np.column_stack((srev-obs, obsrev-s))
        corr = np.column_stack((srev, obsrev))
        delta = bf-fb
    else:
        mat = np.zeros((2*m, 2*order), dtype=complex)
        corr = np.zeros_like(mat)
        mat[:m, :order] = srev - obs
        mat[m:, order:] = obsrev - s
        corr[:m, :order] = srev
        corr[m:, order:] = obsrev
        delta = np.r_[bf[:m]-fb[:m], bf[-m:]-fb[-m:]]
    ic, _, _, _ = linalg.lstsq(mat, delta, lapack_driver='gelsd')
    val = corr @ ic
    y = fb.copy()
    if m == n:
        y += val
    else:
        y[:m] += val[:m]
        y[-m:] += val[m:]
    return y
