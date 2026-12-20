"""Exercise resource limits without reserving large amounts of memory."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from src.memory_stats import workers

def check():
    high = {'available_MiB': 76000, 'commit_free_MiB': 83000}
    limited = {'available_MiB': 11427, 'commit_free_MiB': 18527}
    assert workers('faces',limited)==2
    for stage in ('faces','bilateral_tet','movement_choice'):
        assert workers(stage,high,12)==12
        assert workers(stage,high,3)==3
        assert workers(stage,high,0)==1
        for key in ('commit_free_MiB','available_MiB'):
            assert workers(stage,{**high,key:2000})==1
            series=[workers(stage,{**high,key:i})for i in range(0,84000,1024)]
            assert series==sorted(series) and max(series)<=12
        assert workers(stage,{'available_MiB': 16000}) >= 1
    print('PASS: worker cap, low commit, low physical memory, monotonicity and fallback')
if __name__=='__main__': check()
