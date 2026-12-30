#pragma once
#include <queue>

struct IntegralSum {
    double sum=0,correction=0;
    void add(double v){
        double next=valid(sum+v);
        correction+=abs(sum)>=abs(v)?(sum-next)+v:(v-next)+sum;
        sum=next;
    }
    double value() const {return valid(sum+correction);}
};

struct Panel {
    double l,r,value,error;
    bool operator<(const Panel& rhs) const {return error<rhs.error;}
};

template<bool pieces> static Value adaptiveIntegral(int,Args a){
    auto f=functionOf(a[0]);
    int offset=pieces?2:3;
    double atol=num(a[offset]),rtol=num(a[offset+1]);
    int limit=integer(a[offset+2],1,10000);
    check(atol>=0 && rtol>=0 && rtol<1 && (atol>0 || rtol>0),"許容誤差が不正です");
    State x;
    double sign=1;
    if constexpr(pieces) x=state(a[1],limit+1);
    else {
        x={num(a[1]),num(a[2])};
        if(x[0]==x[1]) return arrayOf({0,0,0,0});
        if(x[0]>x[1]){swap(x[0],x[1]); sign=-1;}
    }
    check(x.size()>=2,"区切り点は2点以上必要です");
    for(size_t i=1;i<x.size();++i)
        check(x[i]>x[i-1] && isfinite(x[i]-x[i-1]),"区切り点は有限幅の狭義昇順です");

    priority_queue<Panel> panels;
    IntegralSum total,errors;
    int calls=0;
    auto add=[&](double l,double r){
        double mid=midpointTime(l,r),half=(r-l)/2,error=0;
        // 標準区間へ写し、値と推定誤差の両方に区間の尺度を反映する。
        auto scaled=[&](double u){
            ++calls;
            return valid(half*f(clamp(fma(half,u,mid),l,r)));
        };
        using Rule=boost::math::quadrature::gauss_kronrod<double,31>;
        double v=valid(Rule::integrate(scaled,-1.,1.,0,0.,&error));
        total.add(v);
        errors.add(valid(error));
        panels.push({l,r,v,error});
    };
    for(size_t i=1;i<x.size();++i) add(x[i-1],x[i]);
    for(;;){
        double value=total.value(),err=max(0.,errors.value());
        if(err<=max(atol,rtol*abs(value)))
            return arrayOf({sign*value,err,double(panels.size()),double(calls)});
        check(int(panels.size())<limit,"適応積分が区間数の上限に達しました");
        // 全区間の誤差の和を監視し、最大誤差の区間だけを二分する。
        Panel p=panels.top();
        panels.pop();
        total.add(-p.value);
        errors.add(-p.error);
        double mid=midpointTime(p.l,p.r);
        add(p.l,mid);
        add(mid,p.r);
    }
}

template<bool quantile> static Value sampleIntegral(int,Args a){
    int n=vectorLength(a[0]);
    check(n>=2 && n<=1000000 && n==vectorLength(a[1]),"同じ長さで2〜100万点必要です");
    State x=state(a[0],n),y=state(a[1],n),areas(n);
    if constexpr(quantile)
        for(double v:y) check(v>=0,"積分分位点には非負の標本が必要です");
    IntegralSum total;
    for(int i=1;i<n;++i){
        double h=valid(x[i]-x[i-1]);
        check(h>0,"座標は狭義昇順です");
        double left=y[i-1],right=y[i];
        double mean=signbit(left)==signbit(right)?left+(right-left)/2:(left+right)/2;
        total.add(valid(h*mean));
        areas[i]=total.value();
    }
    if constexpr(!quantile) return arrayOf(areas);
    double q=num(a[2]);
    check(q>=0 && q<=1 && areas.back()>0,"分位は0〜1、総面積は正である必要があります");
    double target=q*areas.back();
    if(target==0) return result(x.front());
    int j=lower_bound(areas.begin(),areas.end(),target)-areas.begin();
    if(areas[j]==target) return result(x[j]);
    int i=j-1;
    // 区分線形の高さを積分した二次式を、桁落ちしない形で逆算する。
    double p=(target-areas[i])/(areas[j]-areas[i]);
    double scale=max(y[i],y[j]),l=y[i]/scale,r=y[j]/scale;
    double u=p*(l+r)/(l+sqrt((1-p)*l*l+p*r*r));
    return result(clamp(fma(u,x[j]-x[i],x[i]),x[i],x[j]));
}
