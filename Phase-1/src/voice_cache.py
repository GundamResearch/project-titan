"""Optional reuse of existing local Windows CPython 3.11 packages, in read-only mode."""
import json,os,re
from pathlib import Path
root=Path(__file__).resolve().parents[1]
cache=Path(os.environ['UV_CACHE_DIR'])/'archive-v0'
lib=root/'work/voice/Lib/site-packages'
wanted='soxr cloudpickle colorama fsspec faster_whisper typing_extensions accelerate safetensors transformers librosa click tokenizers idna numpy av torch packaging sympy sox msgpack huggingface_hub charset_normalizer pyloudnorm torchaudio lazy_loader pooch threadpoolctl flatbuffers pycparser filelock onnxruntime joblib jinja2 markupsafe qwen_tts networkx requests llvmlite soundfile pyyaml certifi platformdirs protobuf scikit_learn audioread decorator psutil numba regex zipp importlib_metadata cffi tqdm urllib3 hf_xet ctranslate2 einops scipy narwhals pillow h11 httpx httpcore anyio'.split()
prefer={'huggingface_hub':'0.36.2','tokenizers':'0.22.2','filelock':'3.32.3'}
locs={}
for f in sorted(cache.glob('*/*.dist-info')):
 name,version=f.name.removesuffix('.dist-info').split('-',1)
 if name not in wanted or prefer.get(name,version)!=version:continue
 wheels=(f/'WHEEL').read_text(encoding='utf-8')
 if 'cp31' in wheels and 'cp311' not in wheels and 'abi3' not in wheels:continue
 locs[name]=f.parent
pkg=[p.as_posix()for p in locs.values() if not any(lib.glob(next(p.glob('*.dist-info')).name.split('-')[0]+'-*.dist-info'))]
print('Missing packages',set(wanted)-set(locs),'read-only directories',len(pkg))
(lib/'titan-extensions.pth').write_text('import sys;sys.path.extend('+json.dumps(pkg,ensure_ascii=True)+')\n',encoding='ascii')