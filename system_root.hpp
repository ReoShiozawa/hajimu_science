#pragma once
// 小規模の非線形拘束をスケール付きNewton法で解く。収束判定は指定の無次元残差で行う。
// 特異・停滞・予算違反では不完全な解を確定値として返さない。
static double infNorm(const State& r){double n=0;for(double v:r)n=max(n,abs(v));return n;}
static State linearStep(vector<State> jac,State rhs){
    const size_t n=rhs.size();
    double scale=0;for(auto& row:jac)scale=max(scale,infNorm(row));
    check(scale>0,"ヤコビ行列が零です");
    double threshold=scale*numeric_limits<double>::epsilon()*n*32;
    for(size_t k=0;k<n;++k){
        size_t pivot=k;
        for(size_t i=k+1;i<n;++i)if(abs(jac[i][k])>abs(jac[pivot][k]))pivot=i;
        check(abs(jac[pivot][k])>threshold,"ヤコビ行列が特異か悪条件です");
        swap(jac[pivot],jac[k]);swap(rhs[pivot],rhs[k]);
        for(size_t i=k+1;i<n;++i){
            double factor=jac[i][k]/jac[k][k];
            for(size_t j=k+1;j<n;++j)jac[i][j]=valid(fma(-factor,jac[k][j],jac[i][j]));
            rhs[i]=valid(fma(-factor,rhs[k],rhs[i]));
        }
    }
    State step(n);
    for(size_t i=n;i--!=0;){
        double value=rhs[i];
        for(size_t j=i+1;j<n;++j)value=valid(fma(-jac[i][j],step[j],value));
        step[i]=valid(value/jac[i][i]);
    }
    return step;
}
static Value rootSystem(int,Args a){
    Field function(a[0]);State x=state(a[1],64),xs=state(a[2],64),fs=state(a[3],64);
    size_t n=x.size();
    check(xs.size()==n&&fs.size()==n,"入力・残差の尺度数が必要です");
    for(size_t i=0;i<n;++i){check(xs[i]>0&&fs[i]>0,"尺度は正の数です");x[i]=valid(x[i]/xs[i]);}
    double tol=num(a[4]);check(tol>0&&tol<1,"許容残差は0より大きく1未満です");
    int limit=integer(a[5],1,1000),budget=integer(a[6],1,20000),used=0;
    auto physical=[&](const State& y){State out(n);for(size_t i=0;i<n;++i)out[i]=valid(y[i]*xs[i]);return out;};
    auto evaluate=[&](const State& y){
        check(used<budget,"関数評価予算に達しました");++used;
        State r=function.vectorAt(physical(y));check(r.size()==n,"正方の連立方程式が必要です");
        for(size_t i=0;i<n;++i)r[i]=valid(r[i]/fs[i]);
        return r;
    };
    State r=evaluate(x);
    for(int k=0;k<=limit;++k){
        auto norm=infNorm(r);
        if(norm<=tol){
            State point=physical(x);auto actual=evaluate(x);
            check(infNorm(actual)<=tol,"最終残差の再検算に失敗しました");
            State unscaled(n);for(size_t i=0;i<n;++i)unscaled[i]=valid(actual[i]*fs[i]);
            Value out=hajimu_array();hajimu_array_push(&out,arrayOf(point));hajimu_array_push(&out,result(infNorm(actual)));
            hajimu_array_push(&out,arrayOf(unscaled));hajimu_array_push(&out,result(k));hajimu_array_push(&out,result(used));return out;
        }
        check(k<limit,"連立求根の反復上限に達しました");
        vector<State> jac(n,State(n));
        for(size_t j=0;j<n;++j){
            double h=axisStep(x[j],16);State plus=x,minus=x;
            plus[j]=valid(x[j]+h);minus[j]=valid(x[j]-h);
            check(plus[j]!=minus[j],"差分刻みが不正");
            auto fplus=evaluate(plus),fminus=evaluate(minus);
            for(size_t i=0;i<n;++i)jac[i][j]=centered(fplus[i],fminus[i],h);
        }
        State rhs=r;for(auto& v:rhs)v=-v;
        auto step=linearStep(std::move(jac),std::move(rhs));
        bool accepted=false;
        for(int j=0;j<24;++j){
            double lambda=scalbn(1.,-j);State next(n);
            for(size_t i=0;i<n;++i)next[i]=valid(fma(lambda,step[i],x[i]));
            if(next==x)continue;
            auto candidate=evaluate(next);
            if(infNorm(candidate)<norm){x=std::move(next);r=std::move(candidate);accepted=true;break;}
        }
        check(accepted,"減衰Newton法で残差が改善しません");
    }
    throw runtime_error("連立求根が収束しません");
}
