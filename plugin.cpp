#include "common.hpp"
#include "numeric.hpp"
#include <boost/math/differentiation/finite_difference.hpp>
#include <boost/math/quadrature/gauss_kronrod.hpp>
#include <boost/math/tools/minima.hpp>
#include <boost/math/tools/toms748_solve.hpp>

extern "C" HAJIMU_PLUGIN_EXPORT void hajimu_plugin_set_runtime(HajimuRuntime *rt){
    __hajimu_runtime=rt;
}

static double valid(double x){
    check(isfinite(x),"計算範囲外です");
    return x;
}
static Value result(double x){return hajimu_number(valid(x));}
#include "solvers.hpp"
#include "multivariate.hpp"
#include "system_root.hpp"

static auto functionOf(Value f){
    check(hajimu_runtime_available() && f.type==VALUE_FUNCTION,"はじむの関数が必要です");
    return [f](double x){
        Value fn=f, arg=result(x);
        Temporary y{hajimu_call(&fn,1,&arg)};
        return num(y.v);
    };
}
#include "quadrature.hpp"
#include "budgeted.hpp"
static Value derivative(int,Args a){
    return result(boost::math::differentiation::finite_difference_derivative(functionOf(a[0]),num(a[1])));
}
static Value second(int,Args a){
    auto f=functionOf(a[0]);
    double x=num(a[1]), h=num(a[2]);
    check(h>0 && x+h>x && x-h<x,"刻み幅が不正です");
    return result(((f(x+h)-f(x))+(f(x-h)-f(x)))/h/h);
}
static Value integral(int,Args a){
    auto f=functionOf(a[0]);
    double l=num(a[1]), r=num(a[2]), err=0;
    if(l==r) return result(0);
    double sign=l<r?1:-1;
    if(sign<0) swap(l,r);
    double half=valid(r-l)/2;
    check(half>0,"区間が小さすぎます");
    using Rule=boost::math::quadrature::gauss_kronrod<double,31>;
    double v=Rule::integrate(f,l,r,12,1e-10,&err);
    check(err*half<=1e-8*max(1.,abs(v)),"積分の推定誤差が大きすぎます");
    return result(sign*v);
}
template<class F> static double bracketRoot(F f,double l,double r,double fl,double fr){
    check(signbit(fl)!=signbit(fr),"両端で符号が同じです");
    std::uintmax_t steps=128;
    auto close=[](double x,double y){return abs(y-x)<=1e-12*max({1.,abs(x),abs(y)});};
    auto p=boost::math::tools::toms748_solve(f,l,r,fl,fr,close,steps);
    check(close(p.first,p.second),"求根が収束しません");
    return valid(p.first+(p.second-p.first)/2);
}
static Value root(int,Args a){
    auto f=functionOf(a[0]);
    double l=num(a[1]), r=num(a[2]);
    check(l<r && isfinite(r-l),"区間が不正です");
    double fl=f(l);
    if(fl==0) return result(l);
    double fr=f(r);
    if(fr==0) return result(r);
    return result(bracketRoot(f,l,r,fl,fr));
}
static Value rootsOnGrid(int,Args a){
    auto f=functionOf(a[0]);
    int n=vectorLength(a[1]);
    check(n>=2 && n<=10001,"格子は2〜10001点です");
    State x(n),roots;
    for(int i=0;i<n;i++){
        x[i]=element(a[1],i);
        if(i) check(x[i]>x[i-1] && isfinite(x[i]-x[i-1]),"格子は有限幅の狭義昇順です");
    }
    // 隣接区間で端点の評価値を共有し、格子点上の根は一度だけ返す。
    double prev=f(x[0]);
    if(prev==0) roots.push_back(x[0]);
    for(int i=1;i<n;i++){
        double y=f(x[i]);
        if(y==0) roots.push_back(x[i]);
        else if(prev!=0 && signbit(prev)!=signbit(y))
            roots.push_back(bracketRoot(f,x[i-1],x[i],prev,y));
        prev=y;
    }
    return arrayOf(roots);
}
template<int sign> static Value optimum(int,Args a){
    auto f=functionOf(a[0]);
    double l=num(a[1]), r=num(a[2]);
    check(l<r && isfinite(r-l),"区間が不正です");
    auto g=[&](double x){return sign*f(x);};
    std::uintmax_t steps=256;
    auto best=boost::math::tools::brent_find_minima(g,l,r,26,steps);
    check(steps<256,"最適化が収束しません");
    best=min({best,make_pair(l,g(l)),make_pair(r,g(r))},
             [](auto x,auto y){return x.second<y.second;});
    Value out=hajimu_array();
    hajimu_array_push(&out,result(best.first));
    hajimu_array_push(&out,result(sign*best.second));
    return out;
}

struct Samples {
    vector<double> x,y,h,d;
    explicit Samples(Args a){
        int n=vectorLength(a[0]);
        check(n>=2 && n==vectorLength(a[1]),"同じ長さで2点以上必要です");
        for(int i=0;i<n;i++){
            x.push_back(element(a[0],i));
            y.push_back(element(a[1],i));
            if(i){
                h.push_back(valid(x[i]-x[i-1]));
                check(h.back()>0,"座標は狭義昇順です");
                d.push_back(valid((y[i]-y[i-1])/h.back()));
            }
        }
    }
};
#include "pchip.hpp"
template<bool cubic> static Value interpolate(int,Args a){
    Samples s(a);
    double t=num(a[2]);
    check(t>=s.x.front() && t<=s.x.back(),"外挿はできません");
    int j=lower_bound(s.x.begin(),s.x.end(),t)-s.x.begin();
    if(t==s.x[j]) return result(s.y[j]);
    int i=j-1;
    double b=(t-s.x[i])/s.h[i], c=1-b;
    double v=c*s.y[i]+b*s.y[j];
    if(cubic){
        // 自然境界の二階微分を三重対角系から解く。
        int n=s.x.size();
        vector<double> u(n),m(n);
        for(int k=1;k<n-1;k++){
            double p=valid(2*(s.h[k-1]+s.h[k])-s.h[k-1]*u[k-1]);
            u[k]=s.h[k]/p;
            m[k]=valid((6*(s.d[k]-s.d[k-1])-s.h[k-1]*m[k-1])/p);
        }
        for(int k=n-2;k>0;k--) m[k]-=u[k]*m[k+1];
        v+=((c*c*c-c)*m[i]+(b*b*b-b)*m[j])*s.h[i]*s.h[i]/6;
    }
    return result(v);
}
static Value trapezoid(int,Args a){
    Samples s(a);
    double sum=0;
    for(size_t i=0;i<s.h.size();i++) sum+=s.h[i]*(s.y[i]/2+s.y[i+1]/2);
    return result(sum);
}
static Value gradient(int,Args a){
    Samples s(a);
    auto g=s.d;
    for(size_t i=1;i<s.h.size();i++)
        g[i]=valid((s.h[i]*s.d[i-1]+s.h[i-1]*s.d[i])/(s.h[i]+s.h[i-1]));
    g.push_back(s.d.back());
    Value out=hajimu_array();
    for(double x:g) hajimu_array_push(&out,result(x));
    return out;
}
PLUGIN("hajimu_science",
    API("尺度付き微分","derivative_scaled",Budgeted::derivative,4),
    API("尺度探索開始","solver_begin",Budgeted::begin,9),API("尺度探索状態","solver_info",Budgeted::info,1),
    API("評価値を返す","solver_submit",Budgeted::submit,3),API("尺度探索確定","solver_result",Budgeted::result,1),
    API("尺度探索中断","solver_close",Budgeted::close,1),
    API("連立求根","root_system",rootSystem,7),
    API("多変数最小化","minimize_nd",nelderMead<1>,5),
    API("多変数最大化","maximize_nd",nelderMead<-1>,5),
    API("適応常微分方程式","rk_adaptive",adaptive,7),
    API("常微分方程式","rk4",rk4,5),
    API("微分","derivative",derivative,2),
    API("二階微分","second_derivative",second,3),
    API("多変数勾配","gradient_nd",firstPartial<false>,2),
    API("ヤコビ行列","jacobian",firstPartial<true>,2),
    API("方向微分","directional_derivative",directional,3),
    API("ヘッセ行列","hessian",secondPartial<false>,2),
    API("ラプラシアン","laplacian",secondPartial<true>,2),
    API("積分","integrate",integral,3),
    API("適応積分","integrate_adaptive",adaptiveIntegral<false>,6),
    API("区分適応積分","integrate_piecewise",adaptiveIntegral<true>,5),
    API("累積台形積分","cumulative_trapezoid",sampleIntegral<false>,2),
    API("積分分位点","integral_quantile",sampleIntegral<true>,3),
    API("求根","root",root,3),
    API("格子求根","roots_on_grid",rootsOnGrid,2),
    API("最小化","minimize",optimum<1>,3),
    API("最大化","maximize",optimum<-1>,3),
    API("線形補間","linear_interp",interpolate<false>,3),
    API("スプライン補間","cubic_spline",interpolate<true>,3),
    API("形状保持補間","pchip",pchip,3),
    API("台形積分","trapezoid",trapezoid,2),
    API("勾配","gradient",gradient,2))
