import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[1]
runtime = Path(sys.argv[1]).resolve()
plugin = (root / "hajimu_science.hjp").resolve().as_posix()


def run(path):
    p = subprocess.run([runtime.as_posix(), (root / path).resolve().as_posix()], cwd=root, capture_output=True,
                       encoding="utf-8", timeout=30)
    assert p.returncode == 0 and not p.stderr, (p.stdout, p.stderr)
    return p.stdout.splitlines()


def compare(actual, expected):
    if isinstance(expected, list):
        assert len(actual) == len(expected)
        for x, y in zip(actual, expected):
            compare(x, y)
    else:
        assert math.isclose(actual, expected, rel_tol=1e-5, abs_tol=1e-7), (actual, expected)


def verify(lines, expected):
    assert len(lines) == len(expected), lines
    for line, ref in zip(lines, expected):
        if ref == "真":
            assert line == ref, lines
        else:
            compare(json.loads(line), ref)


verify(run("examples/quickstart.jp"), [math.sqrt(2), 3, [0, -2], 0.6875])
verify(run("examples/fit_ode.jp"), [[2, 1], 0, [0, 1, 0], [1, math.cos(1), -math.sin(1)]])
verify(run("examples/adaptive.jp"), [[0, 100], [5, 20+80*math.exp(-5)], "真"])
source = f"""
取り込む "{plugin}" として P
関数 f(x):
    戻す x*x-2
終わり
関数 bad(x):
    戻す "invalid"
終わり
表示(P["微分"](f,3))
表示(P["second_derivative"](f,1,0.01))
表示(P["積分"](f,3,0))
表示(P["integrate"](f,1,1))
表示(P["root"](f,-2,-1))
表示(P["minimize"](f,1,2))
表示(P["最大化"](f,-3,2))
表示(P["線形補間"]([1,3],[2,6],2))
表示(P["cubic_spline"]([1,3],[2,6],3))
表示(P["trapezoid"]([0,1,3],[0,2,6]))
表示(P["勾配"]([0,1,3],[0,1,9]))
"""
expected = [6, 2, -3, 0, -math.sqrt(2), [1, -1], [-3, 7], 4, 6, 9, [1, 2, 4]]
source += """
関数 peak(p):
    戻す 5-(p[0]-1)*(p[0]-1)-(p[1]+2)*(p[1]+2)
終わり
関数 growth(t,y):
    戻す ベクトル([y[0]])
終わり
関数 wrong(t,y):
    戻す [1,2]
終わり
関数 slope(t,y):
    戻す [t]
終わり
変数 q = P["maximize_nd"](peak,行列([[0],[0]]),1,0.00000001,300)
表示(q[0])
表示(q[1])
表示(P["rk4"](growth,1,0,型変換(ベクトル([1]),"f32"),40)[40])
表示(P["rk4"](slope,0,2,[0],1)[1])
表示(P["gradient"](型変換(ベクトル([0,1,2]),"i32"),行列([[0,1,4]])))
表示(P["cubic_spline"](ベクトル([0,1,2]),ベクトル([0,1,0]),0.5))
"""
expected.extend([[1, -2], 5, [0, math.exp(-1)], [2, 2], [1, 2, 3], 0.6875])
source += """
変数 reversePath = P["rk_adaptive"](growth,1,0,行列([[1]]),0.0000000001,0,500)
変数 last = reversePath[長さ(reversePath)-1]
表示(last[0]==0)
表示(絶対値(last[1]-0.3678794411714423)<0.000000001)
変数 loose = P["rk_adaptive"](growth,0,2,[1],0.01,0.01,100)
変数 tight = P["rk_adaptive"](growth,0,2,[1],0.00000000001,0.00000000001,500)
表示(長さ(tight)>長さ(loose))
表示(絶対値(tight[長さ(tight)-1][1]-7.38905609893065)<0.000000001)
関数 osc(t,y):
    戻す [y[1],0-y[0]]
終わり
変数 traj = P["適応常微分方程式"](osc,0,1,[1,0],0.00000001,0.00000001,200)
表示(traj[長さ(traj)-1])
"""
expected.extend(["真", "真", "真", "真", [1, math.cos(1), -math.sin(1)]])
errors = [
    'P["rk_adaptive"](growth,0,1,[1],0,0.01,100)',
    'P["rk_adaptive"](growth,0,1,[1],0.01,-1,100)',
    'P["rk_adaptive"](growth,0,1,[1],0.01,0.01,1)',
    'P["rk_adaptive"](wrong,0,1,[1],0.01,0.01,100)',
    'P["適応常微分方程式"](growth,1,1,[1],0.01,0.01,100)',
    'P["rk4"](slope,10000000000000000,10000000000000002,[0],1)',
    'P["rk_adaptive"](growth,10000000000000000,10000000000000002,[1],0.01,0.01,100)',
    'P["多変数最大化"](peak,[0,0],1,0.00000001,1)',
    'P["minimize_nd"](peak,[1,2],0,0.01,30)',
    'P["minimize_nd"](bad,[1,2],1,0.01,30)',
    'P["rk4"](wrong,0,1,[1],5)', 'P["rk4"](slope,0,1,[1],0)',
    'P["rk4"](growth,1,1,[0],1)', 'P["rk4"](growth,0,1,[],1)',
    'P["gradient"](行列([[1,2],[3,4]]),[1,2])',
    'P["求根"](f,2,3)', 'P["微分"](bad,0)', 'P["integrate"](0,0,1)',
    'P["linear_interp"]([1,1],[2,3],1)', 'P["勾配"]([0,1],[2])',
    'P["スプライン補間"]([1,2],[2,3],0)', 'P["二階微分"](f,1,0)',
    'P["maximize"](f,2,1)', 'P["台形積分"]([],[])',
]
recovery = 'P["derivative"](f,1)'
for expr in errors:
    source += f'{expr}\n表示(P["エラー"]()!="")\n表示(P["error_info"]()[1]=="operation")\n'
    expected.extend(["真", "真"])
source += recovery + '\n表示(P["last_error"]()=="")\n'
expected.append("真")

with tempfile.TemporaryDirectory(dir=root) as tmp:
    path = Path(tmp) / "test.jp"
    path.write_text(source, encoding="utf-8")
    verify(run(path), expected)
print(f"PASS quickstart + {len(expected)} checks via {runtime}")
