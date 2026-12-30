#pragma once

// 隣接する区間の幅を共通の尺度で割り、和の桁あふれを避ける。
static double widthRatio(double h,double next){
    double scale=max(h,next);
    return (h/scale)/(h/scale+next/scale);
}
static double endSlope(double h,double next,double d,double other){
    if(d==0) return 0;
    double r=widthRatio(h,next);
    double m=d+(r*d-r*other);
    if(signbit(m)!=signbit(d)) return 0;
    if(signbit(d)!=signbit(other) && abs(m)>3*abs(d)) return valid(3*d);
    return valid(m);
}

static Value pchip(int,Args a){
    int count=vectorLength(a[2]);
    check(count>0 && count<=1000000,"補間先は1〜100万点です");
    check(vectorLength(a[0])<=1000000,"標本は100万点以下です");
    Samples s(a);
    int n=s.x.size();
    State m(n),values(count);
    if(n>2){
        m[0]=endSlope(s.h[0],s.h[1],s.d[0],s.d[1]);
        m[n-1]=endSlope(s.h[n-2],s.h[n-3],s.d[n-2],s.d[n-3]);
    }
    for(int i=1;i<n-1;i++){
        double left=s.d[i-1],right=s.d[i];
        // 極値・平坦部は傾きゼロ。それ以外は幅で重み付けした調和平均。
        if(left==0 || right==0 || signbit(left)!=signbit(right)) continue;
        double w=(1+widthRatio(s.h[i],s.h[i-1]))/3;
        double small=min(abs(left),abs(right));
        m[i]=valid(small/(w*(small/left)+(1-w)*(small/right)));
    }
    for(int k=0;k<count;k++){
        double t=element(a[2],k);
        check(t>=s.x.front() && t<=s.x.back(),"外挿はできません");
        int j=lower_bound(s.x.begin(),s.x.end(),t)-s.x.begin();
        if(t==s.x[j]){
            values[k]=s.y[j];
            continue;
        }
        int i=j-1;
        double h=s.h[i],d=s.d[i];
        // 近い端から評価し、小さな変化を 1 との差で失わないようにする。
        if(s.x[j]-t<t-s.x[i]) swap(i,j);
        double u=abs(t-s.x[i])/h,v=1-u;
        double fraction=u;
        if(n>2 && d!=0)
            fraction=u*(u*(u+v*(3-m[j]/d))+v*v*(m[i]/d));
        double y=fma(fraction,s.y[j]-s.y[i],s.y[i]);
        values[k]=clamp(y,min(s.y[i],s.y[j]),max(s.y[i],s.y[j]));
    }
    return arrayOf(values);
}
