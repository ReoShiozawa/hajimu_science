"""Independent analytic cases: scaled coordinates, transfer to three scales, cancellation and limits."""
import math
from pathlib import Path
import subprocess,sys,tempfile
runtime=Path(sys.argv[1]).resolve();plugin=Path(__file__).resolve().parents[1]/"hajimu_science.hjp"
with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp)
    src=[f'取り込む "{plugin.as_posix()}" として S','''function cubic(v):
    return v*v*v
end
function sq2(v):
    return v*v-2
end
function parabola(v):
    return (v-1.25)*(v-1.25)
end
function constant_demo(v):
    return 7
end''']
    def begin(mode,lo,hi,xs,ys,tx=1e-11,ty=1e-10,n=180,ms=60000):
        return f'var j=S["solver_begin"]("{mode}",{lo},{hi},{xs},{ys},{tx},{ty},{n},{ms})'
    def drive(expression):
        return ['var s=S["solver_info"](j)','while s[0]=="evaluating":','    var x=s[2]',
                '    s=S["solver_submit"](j,s[1],'+expression+')','end']
    def finish():return ['print(S["solver_close"](j))']
    for scale in [1,1e-90,1e80]:
        lo=scale;hi=2*scale;target=math.sqrt(2)
        src+=[begin("root",lo,hi,scale,1),*drive(f'(x/{scale})*(x/{scale})-2'),
              'print(s[0]=="converged")','var r=S["solver_result"](j)',
              f'print(abs(r[0]/{scale}-{target:.16g})<2e-11)',f'print(abs(r[1])<1e-10 and (r[3]-r[2])/{scale}<=1e-11)',
              'print(r[2]<=r[0] and r[0]<=r[3])',*finish()]
        src+=[begin("min",0,3*scale,scale,1),*drive(f'(x/{scale}-1.25)*(x/{scale}-1.25)'),
              'print(s[0]=="converged")','var r=S["solver_result"](j)',
              f'print(abs(r[0]/{scale}-1.25)<1e-9 and r[1]<1e-18)','print(r[2]<=r[0] and r[0]<=r[3])',*finish()]
    for mode,expr,expected in [('root','x*x+1','not_bracketed'),('root','x+1','converged'),
                                ('min','7','converged'),('min','x','converged')]:
        src+=[begin(mode,-1,1,1,1),*drive(expr),f'print(s[0]=="{expected}")',
              'var val=S["solver_result"](j)']
        if expected=="converged":src+=['print(val[2]<=val[0] and val[0]<=val[3])']
        else:src+=['print(val==null)']
        src+=finish()
    src+=[begin("root",-1,1,1,1,1e-12,1e-12,1),*drive('x+0.5'),'print(s[0]=="limit" and s[3]==1)',
          'print(S["solver_result"](j)==null)',*finish(),
          begin("root",-1,1,1,1,n=60,ms=0),'print(S["solver_info"](j)[0]=="deadline")','print(S["solver_result"](j)==null)',*finish(),
          begin("min",-3,3,1,1),'var p=S["solver_info"](j)','print(S["solver_submit"](j,p[1]+1,0)==null)',
          'print(S["solver_info"](j)[3]==0)','var r=S["solver_submit"](j,p[1],null)','print(r[0]=="invalid_value")',
          'print(S["solver_result"](j)==null)',*finish(),begin("root",1,2,1,1),'print(S["solver_close"](j))',
          'print(S["solver_submit"](j,1,0)==null)']
    # A jump has opposite endpoint signs but no zero, so width alone cannot certify a root.
    src+=['''function jump(x):
    if x<0 then
        return -1
    end
    return 1
end''',begin("root",-1,1,1,1,1e-10,1e-10,50),*drive('jump(x)'),'print(s[0]=="limit" or s[0]=="stagnated")',
          'print(S["solver_result"](j)==null)',*finish()]
    for x in [-8,-2,.125,3,10]:
        k=3*x*x
        src += [f'var d=S["derivative_scaled"](cubic,{x},2,5)',
                f'print(abs(d[0]-{k})<1e-6 and abs(d[1]-{k*2/5})<1e-6)',
                'print(d[2]>=0 and d[3]>0 and d[4]==4)',
                f'print(abs(S["derivative"](cubic,{x})-d[0])<1e-5)']
    src+=['print(abs(S["root"](sq2,1,2)-1.4142135623730951)<1e-10)',
          'print(abs(S["minimize"](parabola,0,3)[0]-1.25)<1e-7)',
          'print(S["derivative_scaled"](cubic,0,0,1)==null)']
    p=root/"test.jp";p.write_text("\n".join(src)+"\n",encoding="utf8")
    r=subprocess.run([runtime,p],cwd=root,encoding="utf8",capture_output=True,timeout=45)
    checks=[line for line in src if line.startswith("print(")];res=r.stdout.splitlines()
    assert not r.returncode and res==["真"]*len(checks),([checks[i] for i,x in enumerate(res) if x!="真"][:4],r.stderr[-800:])
print(f"PASS {len(checks)} scaled root/minimum/derivative assertions; stale ticket, deadline, evaluation limit, discontinuity and cancellation")
