"""An original English voice designed locally in Qwen3 TTS. No human reference.
Run 'design' once or use the bundled synthetic anchor. Then render specified cues.
"""
import time,os,sys,json,hashlib
from pathlib import Path
os.environ.update(HF_HUB_OFFLINE='1',TRANSFORMERS_OFFLINE='1',HF_HUB_DISABLE_TELEMETRY='1',TOKENIZERS_PARALLELISM='false')
import numpy as np
import torch,soundfile as sf
from qwen_tts import Qwen3TTSModel
R=Path(__file__).resolve().parents[1];V=R/'outreach/voice';V.mkdir(exist_ok=True,parents=True)
base=Path(os.getenv('TITAN_WEIGHTS','I:/model'))
anchor=V/'anchor.wav'
ref="Picture a row of tall bones, rising from the back of a predator. What happens when its spine begins to bend?"
voice="An original adult male science documentary narrator speaking natural English with a clear neutral American accent. Warm resonant middle-low register, measured pace, engaging subtle curiosity, precise consonants. Relaxed conversational delivery. Studio quality with no background sounds."
def model(which):
 return Qwen3TTSModel.from_pretrained(str(base/('Qwen3-TTS-12Hz-1.7B-'+which)),device_map='cuda:0',dtype=torch.bfloat16,attn_implementation='sdpa',local_files_only=True)
def save(wav,sr,file,seed,t,utterance):
 assert np.isfinite(wav).all()
 wav=.88*wav/max(abs(wav).max(),1.e-6)
 sf.write(str(file),wav,sr,subtype='PCM_16')
 txt=dict(file=file.name,sample_rate=sr,seconds=len(wav)/sr,device=torch.cuda.get_device_name(0),seconds_compute=time.perf_counter()-t,seed=seed,spoken=utterance,sha256=hashlib.sha256(file.read_bytes()).hexdigest())
 print(txt,flush=True)
 (file.with_suffix('.json')).write_text(json.dumps(txt,indent=2),encoding='utf-8')
def main(args):
 torch.set_num_threads(6)
 print(torch.__version__,torch.cuda.get_device_name(0),flush=True)
 if 'design'in args:
  seed=590113 if len(args)<2 else int(args[1])
  torch.manual_seed(seed);m=model('VoiceDesign')
  t=time.perf_counter();w,s=m.generate_voice_design(text=ref,language='English',instruct=voice,max_new_tokens=410,temperature=.77)
  save(w[0],s,anchor,seed,t,ref)
  return
 d=json.loads((R/'outreach/script.json').read_bytes());m=model('Base')
 prompt=m.create_voice_clone_prompt(ref_audio=str(anchor),ref_text=ref)
 for cue in d:
  file=V/('c'+cue['id']+'.wav');phrase=cue.get('say',cue['caption'])
  seed=cue.get('seed',14100+int(cue['id']))
  if args and cue['id']not in args:continue
  if not args and file.exists()and file.with_suffix('.json').exists():
   chk=json.loads(file.with_suffix('.json').read_bytes())
   if chk['spoken']==phrase and chk['seed']==seed:continue
  torch.manual_seed(seed)
  t=time.perf_counter()
  w,s=m.generate_voice_clone(text=phrase,language='English',voice_clone_prompt=prompt,max_new_tokens=440,temperature=.72,subtalker_temperature=.79,top_k=45,non_streaming_mode=False)
  save(w[0],s,file,seed,t,phrase)
if __name__=='__main__':main(sys.argv[1:])