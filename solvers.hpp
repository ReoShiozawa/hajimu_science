#pragma once
#include <boost/numeric/odeint/stepper/runge_kutta4.hpp>

using State=vector<double>;
static State state(const Value& v,int limit){
    int n=vectorLength(v);
    check(n>0 && n<=limit,"状態の次元が範囲外です");
    State x(n);
    for(int i=0;i<n;i++) x[i]=element(v,i);
    return x;
}
static Value arrayOf(const State& x){
    for(double v:x) valid(v);
    Value out=hajimu_array();
    for(double v:x) hajimu_array_push(&out,result(v));
    return out;
}
// 本体は呼び出し時に引数を深くコピーする。数値配列の所有権は呼び出し側に残る。
struct Temporary {
    Value v;
    ~Temporary(){
        if(v.type==VALUE_ARRAY) hostFree(v.array.elements);
        if(v.type==VALUE_NUMERIC_ARRAY) hostFree(v.numeric_array.data);
        if(v.type==VALUE_MATRIX && (!v.matrix.ref_count || --*v.matrix.ref_count==0)){
            hostFree(v.matrix.data);
            hostFree(v.matrix.ref_count);
        }
        if(v.type==VALUE_STRING) hostFree(v.string.data);
    }
};
static void checkFunction(const Value& f){
    check(hajimu_runtime_available() && f.type==VALUE_FUNCTION,"はじむの関数が必要です");
}

template<int sign> static Value nelderMead(int,Args a){
    Value f=a[0];
    checkFunction(f);
    State start=state(a[1],128);
    int n=start.size(),limit=integer(a[4],1,100000);
    double step=num(a[2]),tol=num(a[3]);
    check(step>0 && tol>0 && tol<1,"刻み幅または許容誤差が不正です");
    struct Point {State x; double y;};
    auto evaluate=[&](State x){
        Temporary arg{arrayOf(x)};
        Temporary y{hajimu_call(&f,1,&arg.v)};
        return Point{std::move(x),sign*num(y.v)};
    };
    vector<Point> p{evaluate(start)};
    for(int i=0;i<n;i++){
        State x=start;
        x[i]+=step;
        check(x[i]>start[i],"刻み幅が小さすぎます");
        p.push_back(evaluate(std::move(x)));
    }
    for(int iter=0;iter<=limit;iter++){
        sort(p.begin(),p.end(),[](const Point& l,const Point& r){return l.y<r.y;});
        const auto& best=p.front();
        auto& worst=p.back();
        bool done=worst.y-best.y<=tol*max(1.,abs(best.y));
        State center(n);
        for(int i=0;i<n;i++){
            for(int j=0;j<n;j++){
                center[j]+=p[i].x[j]/n;
                if(abs(p[i+1].x[j]-best.x[j])>tol*max(1.,abs(best.x[j]))) done=false;
            }
        }
        if(done){
            Value out=hajimu_array();
            hajimu_array_push(&out,arrayOf(best.x));
            hajimu_array_push(&out,result(sign*best.y));
            hajimu_array_push(&out,result(iter));
            return out;
        }
        if(iter==limit) break;
        // 最悪点を重心の反対側へ反射。改善しなければ収縮する。
        auto trial=[&](double factor){
            State x=center;
            for(int j=0;j<n;j++) x[j]+=factor*(center[j]-worst.x[j]);
            return evaluate(std::move(x));
        };
        auto r=trial(1);
        if(r.y<best.y){
            auto e=trial(2);
            worst=e.y<r.y?std::move(e):std::move(r);
        }else if(r.y<p[n-1].y){
            worst=std::move(r);
        }else{
            auto c=trial(r.y<worst.y?0.5:-0.5);
            if(c.y<min(r.y,worst.y)) worst=std::move(c);
            else for(int i=1;i<=n;i++){
                State x=p[i].x;
                for(int j=0;j<n;j++) x[j]=x[j]/2+best.x[j]/2;
                p[i]=evaluate(std::move(x));
            }
        }
    }
    throw runtime_error("多変数最適化が反復上限に達しました");
}

struct OdeRhs {
    Value f;
    void operator()(const State& x,State& dx,double t){
        Temporary arg{arrayOf(x)};
        Value args[]={result(t),arg.v};
        Temporary dy{hajimu_call(&f,2,args)};
        check(vectorLength(dy.v)==int(x.size()),"導関数の次元が不一致です");
        for(size_t i=0;i<x.size();i++) dx[i]=element(dy.v,i);
    }
};

struct Trajectory {
    vector<State> rows;
    void append(double t,const State& y){
        check((rows.size()+1)*(y.size()+1)<=1000000,"出力点数が多すぎます");
        for(double v:y) valid(v);
        rows.push_back({valid(t)});
        rows.back().insert(rows.back().end(),y.begin(),y.end());
    }
    Value output() const {
        Value out=hajimu_array();
        for(auto& row:rows) hajimu_array_push(&out,arrayOf(row));
        return out;
    }
};

static double midpointTime(double t,double next){
    double mid=valid(t+(next-t)/2);
    check(mid!=t && mid!=next,"刻み幅が時刻の精度を下回りました");
    return mid;
}

static Value rk4(int,Args a){
    checkFunction(a[0]);
    double t0=num(a[1]),end=num(a[2]);
    State y=state(a[3],1024);
    int steps=integer(a[4],1,100000);
    check((steps+1)*(y.size()+1)<=1000000,"出力点数が多すぎます");
    double h=valid(end-t0)/steps;
    check(h!=0,"時刻範囲が不正です");
    boost::numeric::odeint::runge_kutta4<State> solver;
    Trajectory path;
    double t=t0;
    path.append(t,y);
    for(int i=1;i<=steps;i++){
        double next=i==steps?end:valid(fma(i,h,t0));
        check(h>0?next>t:next<t,"時刻が進みません");
        midpointTime(t,next);
        solver.do_step(OdeRhs{a[0]},y,t,next-t);
        path.append(next,y);
        t=next;
    }
    return path.output();
}

// RK4の1ステップと半幅2ステップの差から局所誤差を推定する。
static Value adaptive(int,Args a){
    checkFunction(a[0]);
    double t=num(a[1]),end=num(a[2]),span=valid(end-t);
    State y=state(a[3],1024);
    double atol=num(a[4]),rtol=num(a[5]);
    int limit=integer(a[6],1,100000);
    check(span!=0 && atol>0 && rtol>=0 && rtol<1,"区間または許容誤差が不正です");
    boost::numeric::odeint::runge_kutta4<State> solver;
    OdeRhs rhs{a[0]};
    Trajectory path;
    path.append(t,y);
    double h=span/8;
    for(int attempt=0;attempt<limit;attempt++){
        double remaining=end-t;
        double next=abs(h)>=abs(remaining)?end:valid(t+h);
        next=span>0?min(next,end):max(next,end);
        double mid=midpointTime(t,next);
        midpointTime(t,mid);
        midpointTime(mid,next);
        State full=y,half=y;
        solver.do_step(rhs,full,t,next-t);
        solver.do_step(rhs,half,t,mid-t);
        solver.do_step(rhs,half,mid,next-mid);
        double error=0;
        for(size_t j=0;j<y.size();j++){
            double diff=valid(half[j]-full[j])/15;
            double scale=valid(atol+rtol*max(abs(y[j]),abs(half[j])));
            error=max(error,abs(diff)/scale);
            half[j]=valid(half[j]+diff);
        }
        double factor=error==0?4.:clamp(0.9*pow(error,-0.2),0.2,4.);
        h=copysign(min(abs(next-t)*factor,abs(span)),span);
        if(error>1) continue;
        y.swap(half);
        t=next;
        path.append(t,y);
        if(t==end) return path.output();
    }
    throw runtime_error("適応積分の試行上限に達しました");
}
