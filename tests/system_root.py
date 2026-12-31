from pathlib import Path
import subprocess
import sys
import tempfile
import json
import math
runtime=Path(sys.argv[1]).resolve()
plugin=Path(__file__).resolve().parents[1]/"hajimu_science.hjp"
with tempfile.TemporaryDirectory() as tmp:
    p=Path(tmp)/"root.jp"
    p.write_text(f'''取り込む "{plugin}" として S
関数 circle(p):
    戻す [p[0]*p[0]+p[1]*p[1]-25,p[1]-4]
終わり
関数 different_units(p):
    戻す [(p[0]/1000000)*(p[0]/1000000)+(p[1]*1000000)*(p[1]*1000000)-25,p[1]*1000000-4]
終わり
関数 singular(p):
    戻す [p[0]+p[1]-1,2*p[0]+2*p[1]-3]
終わり
関数 no_solution(p):
    戻す [p[0]*p[0]+1]
終わり
var pos = S["連立求根"](circle,[1,2],[1,1],[25,5],0.00000000001,100,1000)
print(pos)
var scaled = S["root_system"](different_units,[1000000,0.000002],[1000000,0.000001],[25,5],0.00000000001,100,1000)
print(scaled)
var neg = S["root_system"](circle,[-1,2],[1,1],[25,5],0.00000000001,100,1000)
print(neg)
print(S["root_system"](singular,[0,0],[1,1],[1,1],0.000001,10,1000))
print(S["root_system"](no_solution,[1],[1],[1],0.000001,10,1000))
print(S["root_system"](circle,[1,2],[1,1],[25,5],0.00000000001,1,1000))
print(S["root_system"](circle,[1,2],[1,1],[25,5],0.00000000001,100,3))
print(S["root_system"](circle,[1,2],[0,1],[25,5],0.00000000001,100,1000))
''',encoding="utf8")
    r=subprocess.run([runtime,p],cwd=tmp,capture_output=True,text=True,check=True,timeout=30)
    lines=r.stdout.splitlines()
    assert not r.stderr and lines[3:]==["null"]*5,(r.stderr,lines)
    for result,expected in zip(map(json.loads,lines[:3]),([3,4],[3000000,0.000004],[-3,4])):
        assert all(math.isclose(a,b,rel_tol=1e-8,abs_tol=1e-12) for a,b in zip(result[0],expected)),result
        assert result[1]<=1e-11 and result[3]<=100 and result[4]<=1000,result
print("PASS scaled nonlinear root system, two real branches, 12 orders of unit separation, singular/no-root/limit/budget")
