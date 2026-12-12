# SPDX-License-Identifier: MIT
"""Reference calls through installed SciPy; no numerical implementation copied."""
import sys
from pathlib import Path
import numpy as np
from scipy import signal,special
sys.path.insert(0,str(Path(__file__).resolve().parents[3]/'tools/signal_reference'))
from compare_signal_frequency_transforms_scipy import nearest_root_comparison

def cropped(out,name):
 value=np.asarray(out['out_'+name])
 if not value.ndim:return value.item()
 sizes=[out['out_'+name+'_used'+str(i)] for i in range(1,value.ndim+1)]
 return value[tuple(slice(0,int(n)) for n in sizes)]

def reference(row,entry,kw,result):
 target=entry['target'];group=row['provider'];out=result.outputs
 def close(a,b,rtol=2e-10,atol=5e-12):np.testing.assert_allclose(a,b,rtol=rtol,atol=atol,err_msg=entry['name'])
 def zpk(expected):
  z,p,k=expected;nearest_root_comparison(cropped(out,'zeros'),z);nearest_root_comparison(cropped(out,'poles'),p)
  close(cropped(out,'gain'),k)
 def sos_response(sos,w,analog):
  if analog:
   h=np.ones(w.size,dtype=complex)
   for sec in sos:h*=signal.freqs(sec[:3],sec[3:],worN=w)[1]
   return h
  return signal.sosfreqz(sos,worN=w)[1]
 def ba(expected,analog=False):
  b,a=expected;w=np.linspace(.02,2.9,67)
  eval_fn=signal.freqs if analog else signal.freqz
  expected_h=eval_fn(b,a,worN=w)[1]
  if 'out_b' in out and np.size(cropped(out,'b')):
   nb,na=cropped(out,'b'),cropped(out,'a')
   close(eval_fn(nb,na,worN=w)[1],expected_h,rtol=2e-8,atol=3e-10)
   if np.shape(nb)==np.shape(b):close(nb,b)
   if np.shape(na)==np.shape(a):close(na,a)
  if 'out_sos' in out and np.size(cropped(out,'sos')):
   close(sos_response(cropped(out,'sos'),w,analog),expected_h,rtol=3e-8,atol=3e-10)
 if target=='firwin':
  close(out['values'],signal.firwin(kw['numtaps'],kw['cutoff'],pass_zero=kw.get('pass_zero',True)))
 elif target in ('kaiser_beta','kaiser_atten'):
  args=[kw['attenuation']] if target=='kaiser_beta' else [kw['numtaps'],kw['width']]
  close(out['values'],getattr(signal,target)(*args))
 elif target=='kaiserord':
  n,beta=signal.kaiserord(kw['ripple'],kw['width']);assert cropped(out,'numtaps')==n;close(cropped(out,'beta'),beta)
 elif target in ('freqz','freqz_zpk','sosfreqz','group_delay'):
  w=cropped(out,'frequencies');close(w,np.arange(32)*np.pi/32,rtol=0,atol=1e-14)
  if 'z' in kw:b,a=signal.zpk2tf(kw['z'],kw['p'],kw['k'])
  elif 'sos' in kw:b,a=signal.sos2tf(kw['sos'])
  else:b,a=kw['b'],kw.get('a',[1.])
  if target=='group_delay':close(cropped(out,'delay'),signal.group_delay((b,a),w=w)[1])
  else:close(cropped(out,'response'),signal.freqz(b,a,worN=w)[1])
 elif target=='sos2tf':ba(signal.sos2tf(kw['sos']))
 elif target in ('butter','cheby1','cheby2','ellip','bessel','iirfilter'):
  args=[kw['order']]
  if target in ('cheby1','ellip'):args.append(kw['rp'])
  if target in ('cheby2','ellip'):args.append(kw['rs'])
  args.append(kw['cutoff'])
  options=dict(btype='lowpass')
  if target=='iirfilter':options['ftype']=kw.get('ftype','butter')
  ba(getattr(signal,target)(*args,**options))
 elif target=='analog_iir':
  expected=signal.iirfilter(kw['order'],kw['cutoff'],ftype=kw['family'],analog=True,btype=kw['btype'])
  ba(expected,analog=True)
  zpk(signal.iirfilter(kw['order'],kw['cutoff'],ftype=kw['family'],analog=True,btype=kw['btype'],output='zpk'))
 elif target in ('buttap','cheb1ap','cheb2ap','besselap'):
  args=[kw['n']]
  if target=='cheb1ap':args.append(kw['rp'])
  if target=='cheb2ap':args.append(kw['rs'])
  zpk(getattr(signal,target)(*args))
 elif target.startswith('lp2'):
  args=[kw['z'],kw['p'],kw['k']] if target.endswith('_zpk') else [kw['b'],kw['a']]
  expected=getattr(signal,target)(*args)
  if target.endswith('_zpk'):zpk(expected)
  else:ba(expected,analog=True)
 elif target in ('tf2zpk','sos2zpk'):
  zpk(signal.tf2zpk(kw['b'],kw['a']) if target=='tf2zpk' else signal.sos2zpk(kw['sos']))
 elif target=='zpk2tf':ba(signal.zpk2tf(kw['z'],kw['p'],kw['k']))
 elif target in ('tf2sos','zpk2sos'):
  expected=signal.tf2sos(np.real_if_close(kw['b']),np.real_if_close(kw['a'])) if target=='tf2sos' else signal.zpk2sos(kw['z'],kw['p'],float(np.real(kw['k'])))
  w=np.linspace(.02,2.9,67);close(signal.sosfreqz(cropped(out,'sos'),worN=w)[1],signal.sosfreqz(expected,worN=w)[1])
 elif target in ('buttord','cheb1ord','cheb2ord','ellipord'):
  n,wn=getattr(signal,target)(kw['wp'],kw['ws'],kw['gpass'],kw['gstop'])
  assert cropped(out,'order')==n,(entry['name'],cropped(out,'order'),n)
  close(cropped(out,'cutoffs'),np.atleast_1d(wn));close(cropped(out,'cutoff'),np.atleast_1d(wn)[0])
 elif target=='iirdesign':ba(signal.iirdesign(kw['wp'],kw['ws'],kw['gpass'],kw['gstop'],ftype=kw.get('ftype','butter')))
 elif target in ('iirnotch','iirpeak','iircomb'):ba(getattr(signal,target)(kw['w0'],kw['qfactor']))
 elif target=='gammatone':ba(signal.gammatone(kw['freq'],kw['ftype'],fs=kw['fs']))
 elif target=='iirfilter_zpk' and group=='signal_zpk_design':
  zpk(signal.iirfilter(kw['order'],kw['cutoff'],btype=kw['btype'],
      ftype=kw.get('ftype','butter'),output='zpk'))
 elif target in ('iirfilter_zpk','iirfilter_sos'):
  expected=signal.iirfilter(kw['order'],kw['cutoff'],btype=kw['btype'],ftype=kw.get('ftype','butter'),analog=True,output='zpk')
  if target.endswith('zpk'):zpk(expected)
  else:
   w=np.linspace(.02,2.9,67);close(sos_response(cropped(out,'sos'),w,True),signal.freqs_zpk(*expected,worN=w)[1])
 elif target=='zpk2sos_analog':
  w=np.linspace(.02,2.9,67);close(sos_response(cropped(out,'sos'),w,True),signal.freqs_zpk(kw['z'],kw['p'],kw['k'],worN=w)[1])
 elif target=='sosfreqs':
  close(cropped(out,'frequencies'),kw['w']);close(cropped(out,'response'),sos_response(kw['sos'],kw['w'],True))
 elif target=='elliptic_k':close(out['values'],special.ellipk(kw['m']))
 elif target=='elliptic_k_complement':close(out['values'],special.ellipkm1(kw['m']))
 elif target=='elliptic_analog_zpk':zpk(signal.ellip(kw['order'],kw['rp'],kw['rs'],kw['cutoff'],btype=kw['btype'],analog=True,output='zpk'))
 else:raise AssertionError('Missing reference for '+target)
