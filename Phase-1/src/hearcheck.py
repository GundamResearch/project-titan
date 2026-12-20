"""Offline exploratory ASR for checking the spoken track. Scores are not ground truth."""
from pathlib import Path
import os,json,sys,re,difflib
os.environ.update(HF_HUB_OFFLINE='1',TRANSFORMERS_OFFLINE='1')
from faster_whisper import WhisperModel
import soundfile as sf
R=Path(__file__).resolve().parents[1];O=R/'outreach';V=O/'voice'
def main():
 weights=next((Path(os.getenv('TITAN_WEIGHTS','I:/model'))/'Faster-Whisper-base/models--Systran--faster-whisper-base/snapshots').iterdir())
 w=WhisperModel(str(weights),device='cpu',compute_type='int8',cpu_threads=10,local_files_only=True)
 results=[]
 for r in json.loads((O/'script.json').read_bytes()):
  q=V/('c'+r['id']+'.wav')
  seg,_=w.transcribe(str(q),language='en',word_timestamps=True,beam_size=5,vad_filter=False,condition_on_previous_text=False)
  words=[dict(word=z.word,start=z.start,end=z.end,prob=z.probability)for s in seg for z in s.words]
  caption=r['caption'];text=''.join(z['word']for z in words).strip()
  def norm(a):return re.findall('[a-z0-9]+',a.lower())
  ratio=difflib.SequenceMatcher(None,norm(caption),norm(text)).ratio()
  results.append(dict(id=r['id'],secs=sf.info(q).duration,word_agreement=ratio,reference=caption,recognized=text,words=words))
  print(r['id'],round(ratio,3),text,flush=True)
 (R/'history/voice_recognition.json').write_text(json.dumps(results,indent=2,ensure_ascii=False),encoding='utf-8')
if __name__=='__main__':main()