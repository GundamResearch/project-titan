"""Edit the English narration. All sound except the supplied synthetic voice is
generated here from modal oscillators, seeded noise and finite impulse responses.
No network, sample library, human speaker or voice-cloning input is required.
"""
from paths import *
import numpy as np, soundfile as sf, scipy.signal as sg
import os,subprocess as sp,re
from textwrap import wrap
W=ROOT/'work/film';W.mkdir(parents=True,exist_ok=True)
D=ROOT/'outreach';S=48000;F=25
ff=os.getenv('FFMPEG','ffmpeg')
# Seconds relative to the source WAV. Checked against the ASR word alignment.
# The word positions are manual semantic breaks in the approved transcript.
breaks=[
 [(0,0),(5.14,13)],
 [(.28,0),(2.28,3)],
 [(.37,0),(2.11,4)],
 [(.44,0),(3.76,5),(6.13,12)],
 [(.39,0),(2.39,5)],
 [(.28,0),(1.76,4),(4.10,11)],
 [(.25,0),(4.70,11)],
 [(.30,0),(4.12,7)],
 [(.19,0),(4.58,10)],
 [(.52,0),(3.32,7)],
 [(.21,0),(2.45,5)],
 [(.31,0),(5.0,13)],
 [(.45,0),(3.16,8),(5.01,13)],
 [(.36,0),(4.94,9),(6.42,13)],
 [(.23,0),(3.68,8),(5.59,12)],
 [(.19,0),(3.83,8)],
 [(.11,0),(3.1,6),(5.78,16)]
]
def clock(t):
 ms=round(1000*t)
 return f'{ms//3600000:02d}:{ms//60000%60:02d}:{ms//1000%60:02d},{ms%1000:03d}'
def lines(s):
 if len(s)<=47:return s
 a=s.split()
 penalties=[]
 for i in range(1,len(a)):
  l,r=' '.join(a[:i]),' '.join(a[i:])
  if max(len(l),len(r))>51:continue
  p=abs(len(l)-len(r))-(13 if l[-1] in '.,?' else 0)
  if a[i-1].lower()in ['the','a','an','of','to','its','is','that','our','in','from','than','with','and','much','their','each','tall','a','as','by','one','more']:p+=25
  penalties.append((p,l+'\n'+r))
 if not penalties:raise ValueError(s)
 return min(penalties)[1]
def timeline():
 script=read_json(D/'script.json');wav=[];subs=[];segs=[];n=0;trans=[]
 for i,(row,br) in enumerate(zip(script,breaks,strict=True)):
  x,s=sf.read(D/'voice'/('c'+row['id']+'.wav'))
  assert s==24000 and x.ndim==1
  t=len(x)/s;lead=.56 if i==0 else 0.
  gap=[.28,.38,.34,.50,.39,.34,.59,.44,.31,.46,.33,.66,.32,.48,.59,.44,.98][i]
  start=n/F;ns=round(F*(t+lead+gap));end=start+ns/F
  x=sg.sosfilt(sg.butter(3,64,fs=s,btype='highpass',output='sos'),x)
  x[:120]*=np.linspace(0,1,120);x[-190:]*=np.linspace(1,0,190)
  x=sg.resample_poly(x,2,1)
  r=.102/np.sqrt(np.mean(x**2))
  # Consistent narration level with gently controlled transients
  x=.83*np.tanh(x*r/.83)
  wav.append((round((start+lead)*S),x))
  words=row['caption'].split()
  segs.append(dict(id=i+1,shot=row['shot'],frame=n,count=ns,start=start,end=end,lead=lead,voice=t,tail=ns/F-lead-t))
  n+=ns
  for j,(s0,k0)in enumerate(br):
   s1,k1=br[j+1]if j+1<len(br)else(t+min(.34,gap-.04),len(words))
   raw=' '.join(words[k0:k1])
   subs.append(dict(start=round(start+lead+s0,3),end=round(start+lead+s1-.04,3),text=lines(raw)))
  trans.append('**'+clock(start).split(',')[0][3:]+'**  '+row['caption'])
 segs.append(dict(id=18,shot='credits',start=n/F,end=(n+158)/F,frame=n,count=158))
 n+=158
 z=np.zeros(round(n*S/F))
 for s,x in wav:z[s:s+len(x)]=x
 (D/'TITAN.srt').write_text('\n\n'.join(f'{j}\n{clock(v["start"])} --> {clock(v["end"])}\n{v["text"]}'for j,v in enumerate(subs,1))+'\n',encoding='utf8')
 (D/'Transcript.md').write_text('# The Mountain on Its Back\n\nPROJECT TITAN  ·  English narration  ·  '+clock(n/F).split(',')[0][3:]+'\n\n'+'\n\n'.join(trans)+'\n\nOriginal model-based illustration. Voice designed synthetically with Qwen3-TTS. Source volumes adapted from Dempsey (2025), Figshare v2, DOI 10.6084/m9.figshare.27283401.v2, CC BY 4.0. See the accompanying paper for assumptions and results.\n',encoding='utf8')
 save_json(D/'edit.json',dict(fps=F,frames=n,shots=segs,captions=subs))
 return z,segs
def score(size,sh):
 # An original sequence for bowed modes, felt mallet, noise and a resonant low drum
 rng=np.random.default_rng(141217)
 z=np.zeros((size,2),dtype='float32')
 def mix(when,a,pan=0):
  i=int(when*S);j=min(i+len(a),size)
  if j<=i:return
  z[i:j,:]+=a[:j-i,None]*np.sqrt([1-pan,1+pan])
 def note(s,m,d,g,pan=0,kind='bow'):
  t=np.arange(int(d*S))/S
  f=440*2**((m-69)/12)
  w=2*np.pi*f*t
  if kind=='bow':
   x=(np.sin(w+.26*np.sin(t*2.4))+.28*np.sin(w*2.001+1.1)+.19*np.sin(w*2.996+1.6)+.1*np.sin(w*4.007))
   x*=np.sin(np.pi*t/d)**1.45*(.84+.16*np.sin(2.7*t))
  elif kind=='felt':
   x=sum(k*np.sin(a*w+.25)*np.exp(-b*t/d)for a,k,b in [(1.,1.,3.6),(2.007,.47,5.7),(3.03,.16,8.2),(4.13,.13,14.),(5.47,.032,22.)])
   x*=(1.-np.exp(-t*48))*np.minimum(1.,(d-t)*3)
  elif kind=='tap':
   x=np.sin(w+4.1*(1-np.exp(-t*32)))+.31*np.sin(1.9*w)
   x*=np.minimum(1,t*205)*np.exp(-7.5*t/d)
  mix(s,x*g,pan)
 triads=[(38,45,52),(34,41,50),(41,48,57),(36,43,50),(38,45,53),(38,45,52),(34,41,48),(31,43,50),(34,41,50),(38,45,52),(33,40,51),(34,41,50),(36,43,52),(38,45,53),(34,41,48),(31,43,50),(38,45,52),(38,45,52)]
 for i,seg in enumerate(sh):
  s=seg['start'];du=seg['end']-s;root,fifth,third=triads[i]
  gain=.88 if i<17 else 1.08
  for j,m in enumerate(triads[i]):
   note(max(.0,s-1.7+j*.11),m,du+3.7,.76*gain/(1+.51*j),[0,-.48,.51][j])
  note(s+.08,root,3.71,.56,0,'felt')
  if i in (0,1,4,7,9,11,12,14,16,17):
   for k,m in enumerate([third+12,fifth+12,root+24,third+12][:3+(i%2)]):
    note(s+.07+k*.858,m,4.9,.35/(1+.2*k),(-1)**(i+k)*.24,'felt')
  if i in (5,6,7,8,10,13,14):
   for k in range(int(du/.68)):
    if k%6 in (0,2,3,5):
     note(s+.02+k*.68,[fifth,root,third,root+12][k%4],2.1,.18+(.1 if k%3==0 else 0),(-1)**k*.4,'felt')
  if i in (0,1,12,16):
   for k in range(int((du-.10)/.66)):
    note(s+.10+k*.66,34+.5*(k%2),.64,.59,.23*(-1)**k,'tap')
 for ch in [0,1]:
  x=sg.sosfilt(sg.butter(2,[165,460],btype='bandpass',fs=S,output='sos'),rng.normal(size=size).astype('float32'))
  z[:,ch]+=.08*x/x.std()
  dt=np.arange(int(S*2.95))/S
  impulse=sg.sosfilt(sg.butter(2,3800,fs=S,output='sos'),rng.normal(size=len(dt)))*np.exp(-2.2*dt)
  impulse[dt<.041]=0;impulse/=np.linalg.norm(impulse)
  rev=sg.oaconvolve(z[:,ch],impulse.astype('float32'))
  z[:,ch]+=.20*rev[:size]
 z*=.012/np.sqrt(np.mean(z**2))
 z[:9600]*=np.linspace(0,1,9600)[:,None]
 z[-S*4:]*=np.linspace(1,0,S*4)[:,None]**1.12
 return z
def main():
 import sys
 v,sh=timeline()
 if '--edit' in sys.argv:return
 a=score(len(v),sh)
 sf.write(W/'voice.wav',v,S,subtype='PCM_24')
 sf.write(W/'score.wav',a,S,subtype='PCM_24')
 sf.write(W/'mix.wav',a+v[:,None],S,subtype='PCM_24')
 target='loudnorm=I=-16:TP=-1.8:LRA=8'
 cmd=[ff,'-hide_banner','-y','-i',str(W/'mix.wav'),'-af']
 def call(opt,output):
  r=sp.run(cmd+[opt+':print_format=json']+output,check=True,capture_output=True)
  txt=r.stderr.decode(errors='replace')
  return json.loads(txt[txt.rindex('{'):txt.rindex('}')+1])
 q=call(target,['-f','null','-'])
 opt=target+':linear=true'+''.join(f':{a}={q[b]}'for a,b in [('measured_I','input_i'),('measured_TP','input_tp'),('measured_LRA','input_lra'),('measured_thresh','input_thresh'),('offset','target_offset')])
 w=call(opt,['-ar',str(S),'-c:a','pcm_s24le',str(W/'master.wav')])
 save_json(HIST/'audio_mix.json',dict(first=q,second=w,rate=S,run_s=len(v)/S))
 print(w)
if __name__=='__main__':main()
