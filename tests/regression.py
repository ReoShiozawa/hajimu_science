import json
import math
import shutil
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


def verify_example(name, expected):
    with tempfile.TemporaryDirectory(dir=root) as tmp:
        script = Path(tmp) / name
        shutil.copyfile(root / "examples" / name, script)
        shutil.copyfile(plugin, Path(tmp) / Path(plugin).name)
        p = subprocess.run([runtime.as_posix(), script.as_posix()], cwd=tmp,
                           capture_output=True, encoding="utf-8", timeout=30)
        assert p.returncode == 0 and not p.stderr, (p.stdout, p.stderr)
        verify(p.stdout.splitlines(), expected)


verify_example("advanced.jp", [[0, 2, 10, 12], 2, 16, 4, "真"])
verify_example("workflow.jp", [[3, 4], [[3, 4], [2, 2]], 0.1, 0.095, 0.095])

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
関数 gridPoly(x):
    戻す (x+2)*x*x*(x-3)
終わり
変数 roots = P["格子求根"](f,ベクトル([-2,-1,0,1,2]))
表示(長さ(roots)==2)
表示(絶対値(roots[0]*roots[0]-2)<0.00000000001)
表示(roots)
表示(P["roots_on_grid"](gridPoly,行列([[-2],[-1],[0],[1],[3]])))
表示(P["roots_on_grid"](f,[-1,0,1]))
表示(P["形状保持補間"]([0,1,2,3],[0,1,1,0],[0.5,1.5,2.5]))
表示(P["pchip"]([1,3],[4,-2],[3,1,2,2]))
変数 interp = P["pchip"](ベクトル([0,1,3,4]),行列([[0,2,4,4]]),ベクトル([3.5,2,0.5,1]))
表示(interp)
表示(絶対値(interp[2]-(1+37/312))<0.000000000001)
表示(P["pchip"]([0,1,2],[0,1,-10],[0.5,1,1.5]))
変数 nearEdge = P["pchip"]([0,1,2],[1000000000000000000,1,1],[0.9999999999])
表示(絶対値(nearEdge[0]-1.015)<0.000001)
"""
expected.extend(["真", "真", [-math.sqrt(2), math.sqrt(2)], [-2, 0, 3], [],
                 [0.6875, 1, 0.6875], [-2, 4, 1, 1], [4, 3+9/26, 1+37/312, 2],
                 "真", [0.875, 1, -2.375], "真"])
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
source += """
関数 corner(x):
    戻す 絶対値(x-0.25)
終わり
変数 smooth = P["適応積分"](f,3,0,0.000000001,0,20)
表示(smooth[0])
表示(smooth[1]>=0 and smooth[1]<0.000000001 and smooth[2]==1 and smooth[3]==31)
変数 cusp = P["integrate_adaptive"](corner,0,1,0,0.0000000001,20)
表示(絶対値(cusp[0]-0.3125)<0.00000000001 and cusp[2]>1)
表示(cusp[1]<=0.0000000001*cusp[0] and cusp[3]==31*(2*cusp[2]-1))
変数 splitResult = P["integrate_piecewise"](corner,行列([[0,0.25,1]]),0.0000000001,0,2)
表示(splitResult[0])
表示(splitResult[2]==2 and splitResult[3]==62)
表示(P["適応積分"](bad,1,1,0.1,0,1))
表示(P["cumulative_trapezoid"]([0,1,3,4],[-2,0,4,-4]))
表示(P["累積台形積分"]([0,1,2,3,4],[10000000000000000,0,1,0,-10000000000000000])[4])
表示(P["integral_quantile"]([1,5],[0,4],0.25))
表示(P["積分分位点"]([1,5],[4,0],0.75))
表示(P["integral_quantile"]([0,1,3,4],[2,0,0,2],0.5))
表示(P["integral_quantile"]([0,1,2],[2,0,0],1))
表示(P["integral_quantile"]([2,4],[0,1],0))
"""
expected.extend([-3, "真", "真", "真", 0.3125, "真", [0, 0, 0, 0],
                 [0, -1, 3, 3], 1, 3, 3, 1, 1, 2])
source += """
関数 profileCurve(x):
    戻す 1/(1+x*x)
終わり
変数 profileArea = P["integrate_adaptive"](profileCurve,0,50,0.000000000001,0,100)
表示(絶対値(profileArea[0]-1.550798992821746)<0.000000000001)
表示(profileArea[1]<=0.000000000001 and profileArea[2]>1)
変数 heightUnit = 10000000000
変数 largeHeight = heightUnit*heightUnit*heightUnit*heightUnit*heightUnit
変数 tall = largeHeight*largeHeight*largeHeight*largeHeight
表示(P["integral_quantile"]([0,2],[tall,3*tall],0.375))
表示(P["integral_quantile"]([0,2],[1/tall,3/tall],0.375))
"""
expected.extend(["真", "真", 1, 1])
source += """
関数 surfaceValue(p):
    戻す p[0]*p[0]*p[0]*p[0]+3*p[0]*p[1]+2*p[1]*p[1]
終わり
関数 channels(p):
    戻す ベクトル([p[0]*p[0]+p[1],p[0]*p[1],p[1]*p[1]*p[1]])
終わり
関数 changing(p):
    もし p[0]>0 なら
        戻す [1,2]
    終わり
    戻す [1]
終わり
関数 identityField(p):
    戻す p[0]
終わり
変数 probePoint = ベクトル([2,-1])
表示(P["gradient_nd"](surfaceValue,probePoint))
表示(P["jacobian"](channels,行列([[2],[-1]])))
表示(P["directional_derivative"](surfaceValue,probePoint,[2,-3]))
変数 curvature = P["hessian"](surfaceValue,probePoint)
表示(curvature)
表示(curvature[0][1]==curvature[1][0])
表示(P["laplacian"](surfaceValue,probePoint))
表示(P["ラプラシアン"](peak,[3,4]))
表示(P["多変数勾配"](identityField,[1000000000000]))
表示(P["方向微分"](identityField,[0],[1/tall])*tall)
表示(P["ヘッセ行列"](identityField,[0]))
表示(probePoint[0]==2 and probePoint[1]==-1)
"""
expected.extend([[29, 2], [[4, 1], [-1, 2], [0, 3]], 52, [[48, 3], [3, 4]], "真",
                 52, -4, [1], 1, [[0]], "真"])
errors = [
    'P["gradient_nd"](bad,[1])', 'P["多変数勾配"](identityField,[])',
    'P["ヤコビ行列"](surfaceValue,[1,2])', 'P["jacobian"](changing,[0])',
    'P["方向微分"](surfaceValue,[1,2],[1])',
    'P["directional_derivative"](surfaceValue,[1,2],[0,0])',
    'P["hessian"](channels,[1,2])', 'P["ヘッセ行列"](identityField,zeros(49))',
    'P["laplacian"](bad,[1])', 'P["ラプラシアン"](0,[1])',
    'P["適応積分"](corner,0,1,0.0000000001,0,1)',
    'P["integrate_adaptive"](bad,0,1,0.01,0,2)',
    'P["integrate_adaptive"](f,0,1,0,0,2)',
    'P["integrate_adaptive"](f,0,1,0,1,2)',
    'P["integrate_adaptive"](f,10000000000000000,10000000000000002,1,0,5)',
    'P["区分適応積分"](f,[0,1,1],0.01,0,4)',
    'P["integrate_piecewise"](f,[0,1,2],0.01,0,1)',
    'P["cumulative_trapezoid"]([0,2,1],[1,2,3])',
    'P["累積台形積分"]([0,1],[1])',
    'P["積分分位点"]([0,1],[0,0],0.5)',
    'P["integral_quantile"]([0,1],[-1,3],0.5)',
    'P["integral_quantile"]([0,1],[1,2],1.1)',
    'P["格子求根"](f,[0,1,1])', 'P["roots_on_grid"](f,[1,0])',
    'P["roots_on_grid"](f,[1])', 'P["roots_on_grid"](bad,[-1,1])',
    'P["roots_on_grid"](42,[1,2])', 'P["pchip"]([1,2],[1,4],[1.5,2.1])',
    'P["形状保持補間"]([1,1],[1,4],[1])', 'P["pchip"]([0,2],[1,2],[])',
    'P["pchip"]([0,1],[1,2],["a"])', 'P["pchip"]([0,2],[1],[1])',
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
    source += f'表示(is_null({expr}) and P["エラー"]()!="")\n表示(P["error_info"]()[1]=="operation")\n'
    expected.extend(["真", "真"])
source += recovery + '\n表示(P["last_error"]()=="")\n'
expected.append("真")

with tempfile.TemporaryDirectory(dir=root) as tmp:
    path = Path(tmp) / "test.jp"
    path.write_text(source, encoding="utf-8")
    verify(run(path), expected)
print(f"PASS science: {len(expected)} checks + examples including isolated advanced/workflow via {runtime}")
