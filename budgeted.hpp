// Reverse communication: the job stores numbers, never a language callback or its lifetime.
// Root and minimum are *different* contracts; a minimum assumes a continuous unimodal objective.
#pragma once
#include <chrono>
namespace Budgeted {
using Clock=std::chrono::steady_clock;
static void push(Value& a,Value v){hajimu_array_push(&a,v);}
struct Job {
    bool minimum;
    double lo,hi,xScale,yScale,xtol,ytol;
    double xl=0,xr=0,fl=0,fr=0,flo=0,fhi=0,requested,best=0,bestF=0;
    int phase=0,used=0,limit,ticket=1;
    string state="evaluating";
    Clock::time_point deadline;
    Job(Args a):minimum(str(a[0])=="min"),lo(num(a[1])),hi(num(a[2])),xScale(num(a[3])),yScale(num(a[4])),
        xtol(num(a[5])),ytol(num(a[6])),requested(lo),limit(integer(a[7],1,100000)),
        deadline(Clock::now()+std::chrono::milliseconds(integer(a[8],0,600000))){
        check(minimum || str(a[0])=="root","方式はroot/minです");
        check(lo<hi && isfinite(hi-lo) && xScale>0&&yScale>0 && xtol>0&&xtol<=1&&ytol>0&&ytol<=1,
              "区間、正の尺度、または許容誤差が不正です");
    }
    void expire(){if(state=="evaluating"&&Clock::now()>=deadline)state="deadline";}
    double widthRatio()const{return (hi-lo)/xScale;}
    void request(double x,int next){
        if(used>=limit){state="limit";return;}
        if(!(x>lo&&x<hi) && next!=1){state="stagnated";return;}
        requested=x;phase=next;++ticket;
    }
    void feed(double value){
        constexpr double part=.3819660112501051518;
        if(!used || (minimum?value<bestF:abs(value)<abs(bestF))){best=requested;bestF=value;}
        ++used;
        if(!minimum && value==0){lo=hi=best=requested;bestF=value;state="converged";return;}
        if(phase==0){flo=value;request(hi,1);return;}
        if(phase==1){
            fhi=value;
            if(!minimum){
                if(signbit(flo)==signbit(fhi)){state="not_bracketed";return;}
                if(widthRatio()<=xtol && abs(bestF)/yScale<=ytol){state="converged";return;}
                request(lo+(hi-lo)*.5,2);return;
            }
            xl=lo+(hi-lo)*part;xr=hi-(hi-lo)*part;
            if(!(xl<xr)){state="stagnated";return;}request(xl,2);return;
        }
        if(!minimum){
            if(signbit(value)==signbit(flo)){lo=requested;flo=value;}else{hi=requested;fhi=value;}
            // Choose a value inside the current bracket, not a discarded historical near-zero value.
            if(abs(flo)<=abs(fhi)){best=lo;bestF=flo;}else{best=hi;bestF=fhi;}
            if(widthRatio()<=xtol && abs(bestF)/yScale<=ytol){state="converged";return;}
            request(lo+(hi-lo)*.5,2);return;
        }
        if(phase==2){fl=value;request(xr,3);return;}
        if(phase==3)fr=value;else fl=value;
        if(widthRatio()<=xtol && abs(fr-fl)/yScale<=ytol){state="converged";return;}
        if(fl<=fr){
            hi=xr;fhi=fr;xr=xl;fr=fl;xl=lo+(hi-lo)*part;
            if(!(xl<xr)){state="stagnated";return;}request(xl,4);
        }else{
            lo=xl;flo=fl;xl=xr;fl=fr;xr=hi-(hi-lo)*part;
            if(!(xl<xr)){state="stagnated";return;}request(xr,3);
        }
        // For equal or nearly equal minima, keep the reported point inside the retained interval.
        if(best<lo || best>hi){
            if(flo<=fhi){best=lo;bestF=flo;}else{best=hi;bestF=fhi;}
            if(fr<=bestF && xr>=lo&&xr<=hi && phase==4){best=xr;bestF=fr;}
            if(fl<=bestF && xl>=lo&&xl<=hi && phase==3){best=xl;bestF=fl;}
        }
    }
    Value report(){expire();auto out=hajimu_array();push(out,textValue(state));bool pending=state=="evaluating";
        push(out,pending?hajimu_number(ticket):hajimu_null());push(out,pending?hajimu_number(requested):hajimu_null());
        push(out,hajimu_number(used));push(out,hajimu_number(lo));push(out,hajimu_number(hi));return out;}
};
static thread_local Handles<unique_ptr<Job>> jobs;
static Value begin(int,Args a){check(jobs.objects.size()<64,"探索を解放してください");return jobs.add(make_unique<Job>(a));}
static Value info(int,Args a){return jobs.get(a[0])->report();}
static Value submit(int,Args a){
    auto& j=*jobs.get(a[0]);j.expire();
    check(j.state=="evaluating" && integer(a[1])==j.ticket,"要求番号が古いか探索が終了しています");
    if(a[2].type!=VALUE_NUMBER||!isfinite(a[2].number))j.state="invalid_value";else j.feed(a[2].number);
    return j.report();
}
static Value result(int,Args a){
    auto& j=*jobs.get(a[0]);j.expire();check(j.state=="converged","未収束の値は確定できません");
    auto out=hajimu_array();for(double x:{j.best,j.bestF,j.lo,j.hi,double(j.used)})push(out,hajimu_number(x));return out;
}
static Value close(int,Args a){return jobs.close(a[0]);}
static Value derivative(int,Args a){
    auto f=functionOf(a[0]);double x=num(a[1]),xs=num(a[2]),ys=num(a[3]);
    check(xs>0&&ys>0,"尺度は正の有限値です");
    double h=cbrt(numeric_limits<double>::epsilon())*max(abs(x),xs);
    auto slope=[&](double step){double l=valid(x-step),r=valid(x+step);
        check(l<x&&r>x&&isfinite(r-l),"丸めにより差分点を区別できません");
        double left=f(l),right=f(r);
        return valid((right-left)/(r-l));};
    double coarse=slope(h),fine=slope(h*.5),err=valid((fine-coarse)/3);
    double physical=valid(fine+err);auto out=hajimu_array();
    // Compute dimensionless sensitivity with separate exponents so intermediate products do not overflow.
    int e1=0,e2=0,e3=0;double m1=frexp(physical,&e1),m2=frexp(xs,&e2),m3=frexp(ys,&e3);
    for(double v:{physical,valid(ldexp(m1*m2/m3,e1+e2-e3)),abs(err),h,4.0})push(out,hajimu_number(v));
    return out;
}
}
