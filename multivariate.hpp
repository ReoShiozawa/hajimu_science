#pragma once

struct Field {
    Value fn;
    explicit Field(const Value& f):fn(f){checkFunction(fn);}
    double scalar(const State& point){
        Temporary arg{arrayOf(point)};
        Temporary value{hajimu_call(&fn,1,&arg.v)};
        return num(value.v);
    }
    State vectorAt(const State& point){
        Temporary arg{arrayOf(point)};
        Temporary value{hajimu_call(&fn,1,&arg.v)};
        return state(value.v,256);
    }
};

static double axisStep(double x,int bits){
    // 座標の桁に合わせた2の累乗で、加減算による刻みのずれを抑える。
    return scalbn(1.,ilogb(max(1.,abs(x)))-bits);
}
static double extrapolate(double coarse,double fine){
    return valid(fine+(fine-coarse)/3);
}
static double centered(double plus,double minus,double h){
    if(signbit(plus)!=signbit(minus)) return valid((plus/2-minus/2)/h);
    return valid((plus-minus)/h/2);
}
static Value fieldMatrix(const vector<State>& rows){
    Value out=hajimu_array();
    for(const auto& row:rows) hajimu_array_push(&out,arrayOf(row));
    return out;
}

template<bool jacobian> static Value firstPartial(int,Args a){
    Field f(a[0]);
    State x=state(a[1],128);
    auto evaluate=[&](){
        if constexpr(jacobian) return f.vectorAt(x);
        else return State{f.scalar(x)};
    };
    size_t rows=evaluate().size();
    vector<State> derivatives(rows,State(x.size()));
    for(size_t i=0;i<x.size();i++){
        double origin=x[i],h=axisStep(origin,10);
        auto difference=[&](double step){
            x[i]=valid(origin+step);
            State plus=evaluate();
            x[i]=valid(origin-step);
            State minus=evaluate();
            x[i]=origin;
            check(plus.size()==rows && minus.size()==rows,"関数の出力次元が変化しました");
            for(size_t j=0;j<rows;j++) plus[j]=centered(plus[j],minus[j],step);
            return plus;
        };
        // 各評価点で全出力をまとめて取得する。
        State coarse=difference(h),fine=difference(h/2);
        for(size_t j=0;j<rows;j++) derivatives[j][i]=extrapolate(coarse[j],fine[j]);
    }
    if constexpr(jacobian) return fieldMatrix(derivatives);
    return arrayOf(derivatives.front());
}

static Value directional(int,Args a){
    Field f(a[0]);
    State x=state(a[1],128),v=state(a[2],128);
    check(v.size()==x.size(),"方向と座標の次元が一致しません");
    double scale=0;
    for(size_t i=0;i<x.size();i++) scale=max(scale,abs(v[i])/max(1.,abs(x[i])));
    check(scale>0,"方向がゼロまたは小さすぎます");
    // 直線上の一変数微分に帰着し、最後に方向ベクトルの倍率を戻す。
    for(double& d:v) d=valid(d/scale);
    auto line=[&](double t){
        State p(x.size());
        for(size_t i=0;i<x.size();i++) p[i]=valid(fma(t,v[i],x[i]));
        return f.scalar(p);
    };
    return result(scale*boost::math::differentiation::finite_difference_derivative(line,0.));
}

template<bool traceOnly> static Value secondPartial(int,Args a){
    Field f(a[0]);
    State x=state(a[1],traceOnly?128:48);
    size_t n=x.size();
    vector<State> matrix;
    if constexpr(!traceOnly) matrix.resize(n,State(n));
    double base=f.scalar(x),trace=0;
    for(size_t i=0;i<n;i++){
        double xi=x[i],hi=axisStep(xi,8);
        auto diagonal=[&](double h){
            x[i]=valid(xi+h);
            double plus=f.scalar(x);
            x[i]=valid(xi-h);
            double minus=f.scalar(x);
            x[i]=xi;
            return valid(((plus-base)/h+(minus-base)/h)/h);
        };
        double coarse=diagonal(hi),fine=diagonal(hi/2);
        double d=extrapolate(coarse,fine);
        if constexpr(traceOnly){
            trace+=d;
            continue;
        }
        matrix[i][i]=d;
        // 混合偏微分は対称な2要素で評価を共有する。
        for(size_t j=0;j<i;j++){
            double xj=x[j],hj=axisStep(xj,8);
            auto mixed=[&](double h,double k){
                auto alongJ=[&](double delta){
                    x[i]=valid(xi+delta);
                    x[j]=valid(xj+k);
                    double plus=f.scalar(x);
                    x[j]=valid(xj-k);
                    double minus=f.scalar(x);
                    return centered(plus,minus,k);
                };
                double plus=alongJ(h),minus=alongJ(-h);
                x[i]=xi;
                x[j]=xj;
                return centered(plus,minus,h);
            };
            double wide=mixed(hi,hj),narrow=mixed(hi/2,hj/2);
            matrix[i][j]=matrix[j][i]=extrapolate(wide,narrow);
        }
    }
    if constexpr(traceOnly) return result(trace);
    return fieldMatrix(matrix);
}
