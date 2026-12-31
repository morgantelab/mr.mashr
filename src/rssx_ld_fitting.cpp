#include "rssx_ld_core.h"
#include <mutex>
#include <functional>
#include <atomic>
#include <exception>
#include <deque>
#include <memory>
#include <condition_variable>
#include <thread>
// [[Rcpp::plugins(cpp11)]]
// [[Rcpp::depends(RcppParallel)]]
#include <RcppParallel.h>

namespace rssx_fit {
using Vec = std::vector<double>;
using rssx_ld::LDView;
using rssx_ld::Block;

// Workers use only C++ memory and arithmetic. All R validation/allocation and
// interrupt checks happen on the calling thread, outside worker tasks.
// RcppParallel owns threads and task scheduling. A bounded number of worker
// opportunities drain an atomic task queue, retaining dynamic load balancing
// between unequal LD regions and capping concurrency even on TinyThread.
struct TaskWorker : public RcppParallel::Worker {
    const std::function<void(int)>& task;
    const int count;
    std::atomic<int>& next;
    std::atomic<bool>& cancelled;
    std::exception_ptr& failure;
    std::mutex& failure_mutex;
    TaskWorker(const std::function<void(int)>& task_,int count_,std::atomic<int>& next_,
               std::atomic<bool>& cancelled_,std::exception_ptr& failure_,std::mutex& mutex_)
        :task(task_),count(count_),next(next_),cancelled(cancelled_),failure(failure_),failure_mutex(mutex_) {}
    void operator()(std::size_t begin,std::size_t end) {
        if(begin==end) return;
        while(!cancelled.load(std::memory_order_relaxed)) {
            int j=next.fetch_add(1,std::memory_order_relaxed);
            if(j>=count) break;
            try {task(j);}
            catch(...) {
                std::lock_guard<std::mutex> guard(failure_mutex);
                if(!failure) failure=std::current_exception();
                cancelled.store(true,std::memory_order_relaxed);
                break;
            }
        }
    }
};
// One flat RcppParallel worker team serves blocks and mixture components.
// Root workers claim independent blocks first. A block waiting for its mixture
// tasks cooperatively executes component tasks; it never starts another block.
// Thus dependencies stay sequential, with no nested parallelFor or thread pools.
class SharedTasks {
    struct Batch {std::atomic<int> remaining; explicit Batch(int n):remaining(n) {}};
    std::mutex mutex;
    std::condition_variable changed;
    std::deque<std::function<void()>> components;
    std::exception_ptr failure;
    std::atomic<bool> cancelled{false};
    const int workers;
    std::atomic<int>& blocks_remaining;
    bool help() {
        std::function<void()> f;
        {std::lock_guard<std::mutex> lock(mutex);
            if(components.empty())return false;
            f=std::move(components.front());components.pop_front();}
        f();return true;
    }
    void fail() {
        std::lock_guard<std::mutex> lock(mutex);
        if(!failure)failure=std::current_exception();
        cancelled.store(true);changed.notify_all();
    }
    void wait(const std::function<bool()>& done) {
        std::unique_lock<std::mutex> lock(mutex);
        changed.wait(lock,[&](){return !components.empty() || done();});
    }
public:
    SharedTasks(int n,std::atomic<int>& remaining):workers(n),blocks_remaining(remaining) {}
    void run(int n,const std::function<void(int)>& task) {
        if(cancelled.load()) {std::exception_ptr e;{std::lock_guard<std::mutex> lock(mutex);e=failure;}std::rethrow_exception(e);}
        // When every worker can own a block, keep that coarse parallelism and
        // avoid creating a queue of tiny component tasks for each coordinate.
        int pending=blocks_remaining.load();
        if(pending>=workers) {for(int i=0;i<n;++i)task(i);return;}
        int slots=std::min(n,workers-std::max(0,pending-1));
        auto batch=std::make_shared<Batch>(slots);
        {std::lock_guard<std::mutex> lock(mutex);
            for(int slot=0;slot<slots;++slot)components.push_back([this,batch,task,slot,slots,n]() {
                try {if(!cancelled.load())for(int i=n*slot/slots;i<n*(slot+1)/slots;++i)task(i);}catch(...){fail();}
                {std::lock_guard<std::mutex> lock(mutex);batch->remaining.fetch_sub(1);}
                changed.notify_all();
            });}
        changed.notify_all();
        // Keep captured numeric state alive until every task in this batch exits,
        // including cancellation and exceptions on another worker.
        while(batch->remaining.load()>0)if(!help())wait([&](){return batch->remaining.load()==0;});
        if(cancelled.load()) {std::exception_ptr e;{std::lock_guard<std::mutex> lock(mutex);e=failure;}std::rethrow_exception(e);}
    }
    void worker(int n,std::atomic<int>& next,std::atomic<int>& remaining,const std::function<void(int)>& block) {
        while(!cancelled.load() && remaining.load()>0) {
            int i=next.fetch_add(1);
            if(i<n) {
                try {block(i);}catch(...){fail();}
                {std::lock_guard<std::mutex> lock(mutex);remaining.fetch_sub(1);}
                changed.notify_all();
            } else if(!help())wait([&](){return cancelled.load() || remaining.load()==0;});
        }
    }
    void rethrow() {if(failure)std::rethrow_exception(failure);}
};
// A sweep-scoped fixed team serves successive mixture batches.
// Idle workers yield briefly and then sleep until another batch arrives.
class MixturePool {
    int slots,n=0;
    std::vector<std::thread> workers;
    std::atomic<unsigned> epoch{0};
    std::atomic<int> pending{0};
    std::atomic<bool> stop{false},cancelled{false};
    const std::function<void(int)>* task=nullptr;
    std::exception_ptr failure;
    std::mutex failure_mutex,epoch_mutex;
    std::condition_variable epoch_changed;
    void signal() {
        {std::lock_guard<std::mutex> lock(epoch_mutex);epoch.fetch_add(1,std::memory_order_release);}
        epoch_changed.notify_all();
    }
    void perform(int slot) {
        try {for(int k=n*slot/slots;k<n*(slot+1)/slots && !cancelled.load(std::memory_order_relaxed);++k)(*task)(k);}
        catch(...) {std::lock_guard<std::mutex> lock(failure_mutex);if(!failure)failure=std::current_exception();cancelled.store(true);}
    }
public:
    explicit MixturePool(int slots_):slots(slots_) {
        try {for(int id=1;id<slots;++id) workers.emplace_back([this,id] {
            unsigned seen=0;
            for(;;) {
                unsigned current=epoch.load(std::memory_order_acquire);
                for(int spin=0;current==seen && spin<128;++spin) {std::this_thread::yield();current=epoch.load(std::memory_order_acquire);}
                if(current==seen) {
                    std::unique_lock<std::mutex> lock(epoch_mutex);
                    epoch_changed.wait(lock,[&](){return epoch.load(std::memory_order_acquire)!=seen;});
                    current=epoch.load(std::memory_order_acquire);
                }
                seen=current;if(stop.load(std::memory_order_acquire))break;
                perform(id);pending.fetch_sub(1,std::memory_order_release);
            }
        });}
        catch(...) {stop.store(true);signal();for(auto& w:workers)w.join();throw;}
    }
    ~MixturePool() {stop.store(true,std::memory_order_release);signal();for(auto& w:workers)w.join();}
    void run(int count,const std::function<void(int)>& f) {
        n=count;task=&f;failure=nullptr;cancelled.store(false);pending.store(slots-1);
        signal();perform(0);
        while(pending.load(std::memory_order_acquire)>0)std::this_thread::yield();
        if(failure)std::rethrow_exception(failure);
    }
};
class ParallelExecutor {
    const int limit;
    SharedTasks* shared;
    std::unique_ptr<MixturePool> pool;
public:
    explicit ParallelExecutor(int n,SharedTasks* q=nullptr,bool persistent=false):limit(std::max(1,n)),shared(q) {
        if(persistent && limit>1)pool.reset(new MixturePool(limit));
    }
    void run(int n,const std::function<void(int)>& task) {
        if(shared && n>1) {shared->run(n,task);return;}
        if(pool && n>1) {pool->run(n,task);return;}
        if(limit<=1 || n<2) {for(int i=0;i<n;++i)task(i);return;}
        const int slots=std::min(n,limit);
        std::atomic<int> next(0);
        std::atomic<bool> cancelled(false);
        std::exception_ptr failure;
        std::mutex failure_mutex;
        TaskWorker worker(task,n,next,cancelled,failure,failure_mutex);
        // Explicit per-call thread limit; no persistent global R options change.
        RcppParallel::parallelFor(0,static_cast<std::size_t>(slots),worker,1,slots);
        // No exception is allowed to escape a worker (TinyThread swallows them).
        if(failure) std::rethrow_exception(failure);
    }
};
void dispatch_blocks(int count,int nt,const std::string& mode,int K,
                     const std::function<void(int,ParallelExecutor*)>& block) {
    if(mode=="both" && nt>1) {
        // A single prepared block uses the existing mixture dispatcher directly.
        if(count==1) {ParallelExecutor mixtures(std::min(nt,K),nullptr,true);block(0,&mixtures);return;}
        std::atomic<int> next(0),remaining(count);
        SharedTasks shared(nt,remaining);ParallelExecutor mixtures(nt,&shared),team(std::min(nt,count*K));
        team.run(std::min(nt,count*K),[&](int){shared.worker(count,next,remaining,[&](int b){block(b,&mixtures);});});
        shared.rethrow();
    } else if(mode=="blocks") {
        ParallelExecutor team(nt);team.run(count,[&](int b){block(b,nullptr);});
    } else {
        ParallelExecutor mixtures(std::min(nt,K),nullptr,mode=="mixtures");
        for(int b=0;b<count;++b)block(b,mode=="mixtures"?&mixtures:nullptr);
    }
}
Vec vector(SEXP x,int n,const char* label,bool positive=false) {
    // Model v/w0 may be column matrices, matching existing public fit outputs.
    if(TYPEOF(x)!=REALSXP && TYPEOF(x)!=INTSXP) Rcpp::stop(std::string(label)+" must be numeric");
    if(XLENGTH(x)!=n) Rcpp::stop(std::string(label)+" has wrong length");
    Vec out(n);for(int i=0;i<n;++i) {out[i]=TYPEOF(x)==REALSXP?REAL(x)[i]:INTEGER(x)[i];
        if(!std::isfinite(out[i]) || (TYPEOF(x)==INTSXP && INTEGER(x)[i]==NA_INTEGER) || (positive && out[i]<=0))
            Rcpp::stop(std::string(label)+" contains invalid values");}
    return out;
}
Vec matrix(SEXP x,int p,int r,const char* label) {
    Rcpp::IntegerVector dim=Rf_getAttrib(x,R_DimSymbol);
    if(dim.size()!=2 || dim[0]!=p || dim[1]!=r) Rcpp::stop(std::string(label)+" has wrong dimension");
    return vector(x,p*r,label);
}
struct Priors {int R,K;std::vector<Vec> S;std::vector<bool> zero;
    Priors(Rcpp::List source,int r):R(r),K(source.size()) {
        if(K<1) Rcpp::stop("S0 must contain at least one covariance");
        for(int k=0;k<K;++k) {
            Vec s=matrix(source[k],R,R,"S0 covariance");bool z=true;
            for(int i=0;i<R;++i) for(int j=0;j<R;++j) {
                if(std::abs(s[i+R*j]-s[j+R*i])>1e-12*(1+std::abs(s[i+R*j]))) Rcpp::stop("S0 must be symmetric");
                if(s[i+R*j]!=0) z=false;
            }
            S.push_back(std::move(s));zero.push_back(z);
        }
    }
};
struct State {int p,R,K;Vec B,S,W,KL,XR;
    State(int p_,int r_,int k_):p(p_),R(r_),K(k_),B(p*R),S(static_cast<size_t>(p)*R*R),W(p*K),KL(p),XR(p*R) {}
};
Rcpp::NumericMatrix rmatrix(const Vec& x,int p,int r) {Rcpp::NumericMatrix out(p,r);std::copy(x.begin(),x.end(),out.begin());return out;}
Rcpp::List rstate(const State& s,bool include_residual=true) {
    Rcpp::List Sj(s.p);for(int j=0;j<s.p;++j) {
        Rcpp::NumericMatrix a(s.R,s.R);std::copy(s.S.begin()+static_cast<size_t>(j)*s.R*s.R,s.S.begin()+static_cast<size_t>(j+1)*s.R*s.R,a.begin());Sj[j]=a;
    }
    auto out=Rcpp::List::create(Rcpp::_ ["B"]=rmatrix(s.B,s.p,s.R),Rcpp::_ ["Sj"]=Sj,
        Rcpp::_ ["W"]=rmatrix(s.W,s.p,s.K),Rcpp::_ ["KL"]=Rcpp::wrap(s.KL));
    if(include_residual) out["XR"]=rmatrix(s.XR,s.p,s.R);
    return out;
}
std::vector<int> prepared_ends(SEXP input,int p) {
    if(input==R_NilValue)return std::vector<int>{p};
    rssx_ld::NumberView x(input,"prepared block ends");
    if(x.size<1) Rcpp::stop("Prepared block ends must be nonempty");
    std::vector<int> ends;ends.reserve(x.size);
    for(R_xlen_t j=0;j<x.size;++j) {
        double a=x[j];if(!R_FINITE(a)||a<1||a>p||a!=std::floor(a))Rcpp::stop("Invalid prepared block ends");
        ends.push_back(static_cast<int>(a));
    }
    return rssx_ld::checked_block_ends(ends,p);
}
std::vector<LDView> parse_ld(Rcpp::List input,int p,int R,const std::vector<int>& ends={}) {
    if(input.size()!=R) Rcpp::stop("LD must contain one object per population");
    std::vector<LDView> out;out.reserve(R);for(int r=0;r<R;++r) {
        SEXP population = input[r];out.emplace_back(population,ends);if(out.back().p!=p) Rcpp::stop("LD dimension differs from B");}
    return out;
}
Vec multiply(const LDView& ld,const double* scale,const double* x) {
    Vec y(ld.p);for(int j=0;j<ld.p;++j) y[j]=(scale[j]*scale[j])*x[j];
    for(const auto& b:ld.blocks) for(int l=0;l<b.size;++l) {
        int j=b.start+l;auto first=b.begin(l);long double sum=0;
        for(auto t=first,stop=b.end(l);t<stop;++t) {int k=b.edge_row(l,t,first);double g=(scale[j]*scale[k])*b.value(t);y[k]+=g*x[j];sum+=g*x[k];}
        y[j]+=static_cast<double>(sum);
    }
    return y;
}
void initial(State& s,const std::vector<LDView>& ld,const Vec& scale,const Vec& XY) {
    s.XR=XY;for(int r=0;r<s.R;++r) {Vec y=multiply(ld[r],scale.data()+r*s.p,s.B.data()+r*s.p);
        for(int j=0;j<s.p;++j) s.XR[j+s.p*r]-=y[j];}
}
// Fit-scoped owner: keep R LD objects rooted while their zero-copy views are in use.
// The caller must not mutate the LD, scales or sufficient statistics during a fit.
struct FitContext {
    Rcpp::List source;
    int p,R;
    std::vector<int> ends;
    std::vector<LDView> ld;
    Vec scale,xy,residual,previous_B;
    int sweeps;
    FitContext(Rcpp::List source_,Rcpp::NumericMatrix scale_,Rcpp::NumericMatrix XY_,SEXP block_ends)
      :source(source_),p(scale_.nrow()),R(scale_.ncol()),ends(prepared_ends(block_ends,p)),ld(parse_ld(source,p,R,ends)),
       scale(matrix(scale_,p,R,"scale")),xy(matrix(XY_,p,R,"XY")),sweeps(0) {
        if(p<1 || R<1) Rcpp::stop("scale must be nonempty");
        for(double x:scale) if(!(x>0)) Rcpp::stop("scale must be positive");
    }
};
FitContext& checked_context(SEXP x) {
    if(TYPEOF(x)!=EXTPTRSXP || R_ExternalPtrTag(x)!=Rf_install("rssx_fit_context") ||
       R_ExternalPtrAddr(x)==nullptr) Rcpp::stop("Invalid or released fitting context");
    return *static_cast<FitContext*>(R_ExternalPtrAddr(x));
}
// Lower Cholesky and triangular solves, small population covariance matrices.
// No BLAS calls in workers, avoiding nested library thread pools.
Vec chol(Vec a,int R) {
    Vec l(R*R,0);for(int j=0;j<R;++j) for(int i=j;i<R;++i) {
        double val=a[i+R*j];for(int k=0;k<j;++k) val-=l[i+R*k]*l[j+R*k];
        if(i==j) {if(!(val>0) || !std::isfinite(val)) throw std::runtime_error("Cholesky decomposition failed: prior plus sampling covariance must be positive definite");l[i+R*j]=std::sqrt(val);}
        else l[i+R*j]=val/l[j+R*j];
    }
    return l;
}
Vec forward(const Vec& l,Vec x,int R) {for(int i=0;i<R;++i){for(int k=0;k<i;++k)x[i]-=l[i+R*k]*x[k];x[i]/=l[i+R*i];}return x;}
Vec backward(const Vec& l,Vec x,int R) {for(int i=R-1;i>=0;--i){for(int k=i+1;k<R;++k)x[i]-=l[k+R*i]*x[k];x[i]/=l[i+R*i];}return x;}
struct Posterior {Vec b,S,w;double KL;};
// One workspace per independently processed joint block. Workers write only
// their own component slices; no mutable buffer is shared across blocks.
struct MixtureScratch {
    Vec bh,sh,precision,S1,b1,bf,L,z,x,col;
    MixtureScratch(int R,int K):bh(R),sh(R),precision(R),
        S1(static_cast<size_t>(K)*R*R),b1(static_cast<size_t>(K)*R),bf(K),
        L(static_cast<size_t>(K)*R*R),z(static_cast<size_t>(K)*R),
        x(static_cast<size_t>(K)*R),col(static_cast<size_t>(K)*R) {}
};
Vec log_weights(const Vec& w) {Vec out(w.size());for(size_t k=0;k<w.size();++k)out[k]=std::log(w[k]);return out;}
Posterior bmsr(const Vec& xr,const Vec& xx,const Vec& v,const Priors& priors,const Vec& logw,bool chunk,ParallelExecutor* executor,MixtureScratch& scratch) {
    int R=priors.R,K=priors.K;Vec& bh=scratch.bh;Vec& sh=scratch.sh;Vec& precision=scratch.precision;long double ld=0,quad=0;
    for(int r=0;r<R;++r) {bh[r]=xr[r]/xx[r];precision[r]=xx[r]/v[r];sh[r]=chunk?1/precision[r]:v[r]/xx[r];ld+=chunk?-std::log(precision[r]):std::log(sh[r]);quad+=(bh[r]*bh[r])*precision[r];}
    Vec& S1=scratch.S1;Vec& b1=scratch.b1;Vec& bf=scratch.bf;
    std::fill(S1.begin(),S1.end(),0);std::fill(b1.begin(),b1.end(),0);std::fill(bf.begin(),bf.end(),0);
    auto component=[&](int k) {
        if(priors.zero[k]) return;
        const size_t mm=static_cast<size_t>(k)*R*R,vr=static_cast<size_t>(k)*R;
        double* l=scratch.L.data()+mm;double* z=scratch.z.data()+vr;double* x=scratch.x.data()+vr;double* col=scratch.col.data()+vr;
        std::fill(l,l+R*R,0);
        for(int j=0;j<R;++j)for(int i=j;i<R;++i) {
            double val=priors.S[k][i+R*j];if(i==j)val+=sh[i];
            for(int t=0;t<j;++t)val-=l[i+R*t]*l[j+R*t];
            if(i==j) {if(!(val>0) || !std::isfinite(val))throw std::runtime_error("Cholesky decomposition failed: prior plus sampling covariance must be positive definite");l[i+R*j]=std::sqrt(val);}
            else l[i+R*j]=val/l[j+R*j];
        }
        for(int c=0;c<R;++c) {
            std::fill(col,col+R,0);col[c]=sh[c];
            for(int i=0;i<R;++i){for(int t=0;t<i;++t)col[i]-=l[i+R*t]*col[t];col[i]/=l[i+R*i];}
            for(int i=R-1;i>=0;--i){for(int t=i+1;t<R;++t)col[i]-=l[t+R*i]*col[t];col[i]/=l[i+R*i];}
            for(int r=0;r<R;++r)for(int t=0;t<R;++t)S1[mm+r+R*c]+=priors.S[k][r+R*t]*col[t];
        }
        std::copy(bh.begin(),bh.end(),z);
        for(int i=0;i<R;++i){for(int t=0;t<i;++t)z[i]-=l[i+R*t]*z[t];z[i]/=l[i+R*i];}
        if(!chunk){std::copy(z,z+R,x);for(int i=R-1;i>=0;--i){for(int t=i+1;t<R;++t)x[i]-=l[t+R*i]*x[t];x[i]/=l[i+R*i];}}
        for(int r=0;r<R;++r)for(int t=0;t<R;++t)b1[vr+r]+=chunk?S1[mm+r+R*t]*(precision[t]*bh[t]):priors.S[k][r+R*t]*x[t];
        long double det=0,q=0;for(int r=0;r<R;++r){det+=std::log(l[r+R*r]);q+=z[r]*z[r];}
        bf[k]=0.5*static_cast<double>(ld)-static_cast<double>(det)-0.5*static_cast<double>(q)+0.5*static_cast<double>(quad);
    };
    if(executor) executor->run(K,component);else for(int k=0;k<K;++k)component(k);
    Posterior out;out.b.assign(R,0);out.S.assign(R*R,0);out.w.resize(K);
    double maximum=-std::numeric_limits<double>::infinity();for(int k=0;k<K;++k){bf[k]+=logw[k];maximum=std::max(maximum,bf[k]);}
    long double total=0;for(int k=0;k<K;++k){out.w[k]=std::exp(bf[k]-maximum);total+=out.w[k];}
    if(!std::isfinite(maximum) || !(total>0)) throw std::runtime_error("Invalid posterior mixture weights");
    for(int k=0;k<K;++k) {out.w[k]/=static_cast<double>(total);for(int r=0;r<R;++r)out.b[r]+=b1[static_cast<size_t>(k)*R+r]*out.w[k];}
    for(int k=0;k<K;++k)for(int c=0;c<R;++c)for(int r=0;r<R;++r)out.S[r+R*c]+=out.w[k]*(S1[static_cast<size_t>(k)*R*R+r+R*c]+b1[static_cast<size_t>(k)*R+r]*b1[static_cast<size_t>(k)*R+c]);
    for(int c=0;c<R;++c)for(int r=0;r<R;++r)out.S[r+R*c]-=out.b[r]*out.b[c];
    long double d=0;for(int r=0;r<R;++r)d+=(-2*out.b[r]*xr[r]+xx[r]*(out.S[r+R*r]+out.b[r]*out.b[r]))/v[r];
    out.KL=-0.5*static_cast<double>(d)-(maximum+std::log(static_cast<double>(total)));return out;
}

void store(State& s,int j,const Posterior& a) {
    for(int r=0;r<s.R;++r)s.B[j+s.p*r]=a.b[r];
    std::copy(a.S.begin(),a.S.end(),s.S.begin()+static_cast<size_t>(j)*s.R*s.R);
    for(int k=0;k<s.K;++k)s.W[j+s.p*k]=a.w[k];s.KL[j]=a.KL;
}
void coordinate_range(State& s,int first,int end,const std::vector<LDView>& ld,const Vec& scale,const Vec& v,const Priors& priors,const Vec& w0,ParallelExecutor* mixtures) {
    int p=s.p,R=s.R,m=end-first;Vec delta(m*R,0);MixtureScratch scratch(R,priors.K);
    // Sparse CSC stores the lower half. Build reverse links for full-column
    // updates, matching version 9 without converting the LD to native format.
    using Edge=std::pair<int,R_xlen_t>;
    std::vector<std::vector<std::vector<Edge>>> reverse(R);
    for(int r=0;r<R;++r) {
        if(ld[r].blocks[ld[r].block_for(first)].matrix_kind!=2) continue;
        reverse[r].resize(m);
        for(int j=first;j<end;++j) {
            const auto& b=ld[r].blocks[ld[r].block_for(j)];int l=ld[r].local_for(j);auto begin=b.begin(l);
            for(auto t=begin,stop=b.end(l);t<stop;++t) reverse[r][b.edge_row(l,t,begin)-first].push_back({j,t});
        }
    }
    for(int j=first;j<end;++j) {
        Vec xx(R),xr(R),old(R);for(int r=0;r<R;++r){old[r]=s.B[j+p*r];xx[r]=scale[j+p*r]*scale[j+p*r];xr[r]=s.XR[j+p*r]+xx[r]*old[r];}
        auto a=bmsr(xr,xx,v,priors,w0,false,mixtures,scratch);store(s,j,a);
        for(int r=0;r<R;++r) {
            double d=a.b[r]-old[r];delta[j-first+m*r]=d;s.XR[j+p*r]-=xx[r]*d;
            const auto& b=ld[r].blocks[ld[r].block_for(j)];int l=ld[r].local_for(j);auto begin=b.begin(l);
            if(b.matrix_kind==1) {
                // Dense input: update the entire column immediately, as in v9.
                for(int k=b.start;k<j;++k) {
                    double g=(scale[j+p*r]*scale[k+p*r])*b.value(static_cast<R_xlen_t>(k)*b.matrix_stride+j);
                    s.XR[k+p*r]-=g*d;
                }
            } else if(b.matrix_kind==2) {
                for(const auto& edge:reverse[r][j-first]) {
                    int k=edge.first;const auto& previous=ld[r].blocks[ld[r].block_for(k)];
                    double g=(scale[j+p*r]*scale[k+p*r])*previous.value(edge.second);s.XR[k+p*r]-=g*d;
                }
            }
            auto stop=b.end(l);
            if(b.matrix_kind==0 && b.interval && b.data.doubles) {
                const double* data=b.data.doubles;const double factor=b.offdiag_factor;
                int k=b.start+l+1;
                for(auto t=begin;t<stop;++t,++k) {double g=(scale[j+p*r]*scale[k+p*r])*(factor*data[t]);s.XR[k+p*r]-=g*d;}
            } else for(auto t=begin;t<stop;++t){int k=b.edge_row(l,t,begin);double g=(scale[j+p*r]*scale[k+p*r])*b.value(t);s.XR[k+p*r]-=g*d;}
        }
    }
    for(int j=first;j<end;++j) for(int r=0;r<R;++r) {
        const auto& b=ld[r].blocks[ld[r].block_for(j)];if(b.matrix_kind!=0)continue;
        int l=ld[r].local_for(j);auto begin=b.begin(l);long double correction=0;
        auto stop=b.end(l);
        if(b.interval && b.data.doubles) {
            const double* data=b.data.doubles;const double factor=b.offdiag_factor;int k=b.start+l+1;
            for(auto t=begin;t<stop;++t,++k){double g=(scale[j+p*r]*scale[k+p*r])*(factor*data[t]);correction+=g*delta[k-first+m*r];}
        } else for(auto t=begin;t<stop;++t){int k=b.edge_row(l,t,begin);double g=(scale[j+p*r]*scale[k+p*r])*b.value(t);correction+=g*delta[k-first+m*r];}s.XR[j+p*r]-=static_cast<double>(correction);
    }
}
void check_weights(const Vec& w) {double sum=0;for(double x:w){if(x<0)Rcpp::stop("w0 must be nonnegative");sum+=x;}if(!(sum>0))Rcpp::stop("w0 must have positive sum");}
void check_scale(const Vec& s) {for(double x:s)if(!(x>0))Rcpp::stop("scale must be positive for fitting");}
int threads(int n,const std::string& mode) {if(n<1 || n>1024)Rcpp::stop("nthreads must be in 1:1024");if(mode!="none"&&mode!="blocks"&&mode!="mixtures"&&mode!="both")Rcpp::stop("Invalid parallel mode");return mode=="none"?1:n;}

// Dense chunk matrices are bounded by chunk_size; full LD stays in its input representation.
std::vector<Vec> extract(const std::vector<LDView>& ld,const Vec& scale,int p,int first,int end) {
    int m=end-first;std::vector<Vec> X(ld.size(),Vec(static_cast<size_t>(m)*m,0));
    for(size_t r=0;r<ld.size();++r)for(int j=first;j<end;++j) {
        int c=j-first;X[r][c+m*c]=scale[j+p*r]*scale[j+p*r];const auto& b=ld[r].blocks[ld[r].block_for(j)];int l=ld[r].local_for(j);auto begin=b.begin(l);
        for(auto t=begin,stop=b.end(l);t<stop;++t){int k=b.edge_row(l,t,begin);if(k>=end)break;int row=k-first;double g=b.value(t)*(scale[j+p*r]*scale[k+p*r]);X[r][row+m*c]=X[r][c+m*row]=g;}
    }
    return X;
}
struct Sweep {State state;Vec delta;double deltaKL,gain;
    Sweep(int m,int R,int K):state(m,R,K),delta(R),deltaKL(0),gain(0) {}
};
Sweep chunk_sweep(const Vec& theta,const State& start,const std::vector<Vec>& X,const Vec& diag,const Vec& v,const Priors& priors,const Vec& w0,ParallelExecutor* mixtures,MixtureScratch& scratch) {
    int m=start.p,R=start.R;Sweep out(m,R,priors.K);State& s=out.state;s.B=theta;s.XR=start.XR;
    for(int r=0;r<R;++r)for(int j=0;j<m;++j) {double d=0;for(int c=0;c<m;++c)d+=X[r][j+m*c]*(start.B[c+m*r]-theta[c+m*r]);s.XR[j+m*r]+=d;}
    for(int j=0;j<m;++j) {
        Vec xx(R),xr(R),old(R);for(int r=0;r<R;++r){xx[r]=diag[j+m*r];old[r]=s.B[j+m*r];xr[r]=s.XR[j+m*r]+xx[r]*old[r];}
        auto a=bmsr(xr,xx,v,priors,w0,true,mixtures,scratch);store(s,j,a);
        for(int r=0;r<R;++r) {
            double d=a.b[r]-old[r];
            // Version 9 updates the entire chunk residual immediately.
            for(int i=0;i<m;++i)s.XR[i+m*r]-=X[r][i+m*j]*d;
        }
    }
    for(int r=0;r<R;++r) {
        long double linear=0,quad=0,variance=0;Vec d(m);
        for(int j=0;j<m;++j){d[j]=s.B[j+m*r]-start.B[j+m*r];linear+=d[j]*start.XR[j+m*r];variance+=diag[j+m*r]*(s.S[static_cast<size_t>(j)*R*R+r+R*r]-start.S[static_cast<size_t>(j)*R*R+r+R*r]);}
        for(int j=0;j<m;++j){double x=0;for(int c=0;c<m;++c)x+=X[r][j+m*c]*d[c];quad+=d[j]*x;}
        out.delta[r]=-2*static_cast<double>(linear)+static_cast<double>(quad)+static_cast<double>(variance);
    }
    long double kl=0,er=0;for(int j=0;j<m;++j)kl+=s.KL[j]-start.KL[j];for(int r=0;r<R;++r)er+=out.delta[r]/v[r];
    out.deltaKL=kl;out.gain=-0.5*static_cast<double>(er)-out.deltaKL;return out;
}
// Native chunk sweeps traverse the stored strict lower triangle directly.
// The input XR is already repaired for theta and is reused across local sweeps.
Sweep native_chunk_sweep(const Vec& theta,const Vec& current_XR,const State& start,
                         const std::vector<LDView>& ld,const Vec& scale,int p,int first,int end,
                         const Vec& v,const Priors& priors,const Vec& w0,ParallelExecutor* mixtures,MixtureScratch& scratch) {
    int m=end-first,R=start.R;Sweep out(m,R,priors.K);State& s=out.state;s.B=theta;s.XR=current_XR;
    Vec sweep_delta(m*R,0);
    for(int j=0;j<m;++j) {
        int global=first+j;Vec xx(R),xr(R),old(R);
        for(int r=0;r<R;++r){double sj=scale[global+p*r];xx[r]=sj*sj;old[r]=s.B[j+m*r];xr[r]=s.XR[j+m*r]+xx[r]*old[r];}
        auto a=bmsr(xr,xx,v,priors,w0,true,mixtures,scratch);store(s,j,a);
        for(int r=0;r<R;++r) {
            double d=a.b[r]-old[r];sweep_delta[j+m*r]=d;s.XR[j+m*r]-=xx[r]*d;
            const Block& block=ld[r].blocks[ld[r].block_for(global)];int local=ld[r].local_for(global);
            auto begin=block.begin(local),stop=block.end(local);
            for(auto t=begin;t<stop;++t) {int k=block.edge_row(local,t,begin);if(k>=end)break;
                double g=(scale[global+p*r]*scale[k+p*r])*block.value(t);s.XR[k-first+m*r]-=g*d;}
        }
    }
    // Repair earlier rows using the same native lower-triangle data.
    for(int j=0;j<m;++j) for(int r=0;r<R;++r) {
        int global=first+j;const Block& block=ld[r].blocks[ld[r].block_for(global)];int local=ld[r].local_for(global);
        auto begin=block.begin(local),stop=block.end(local);long double correction=0;
        for(auto t=begin;t<stop;++t){int k=block.edge_row(local,t,begin);if(k>=end)break;
            double g=(scale[global+p*r]*scale[k+p*r])*block.value(t);correction+=g*sweep_delta[k-first+m*r];}
        s.XR[j+m*r]-=static_cast<double>(correction);
    }
    // XR_final = XR_start - G_chunk * (B_final-B_start).
    for(int r=0;r<R;++r) {
        long double change=0,variance=0;
        for(int j=0;j<m;++j){int pos=j+m*r;double d=s.B[pos]-start.B[pos],sj=scale[first+j+p*r];
            change-=static_cast<long double>(d)*(start.XR[pos]+s.XR[pos]);
            variance+=static_cast<long double>(sj*sj)*(s.S[static_cast<size_t>(j)*R*R+r+R*r]-start.S[static_cast<size_t>(j)*R*R+r+R*r]);}
        out.delta[r]=static_cast<double>(change+variance);
    }
    long double kl=0,er=0;for(int j=0;j<m;++j)kl+=s.KL[j]-start.KL[j];for(int r=0;r<R;++r)er+=out.delta[r]/v[r];
    out.deltaKL=static_cast<double>(kl);out.gain=-0.5*static_cast<double>(er)-out.deltaKL;return out;
}

// Periodic reconstruction within a repeatedly optimized chunk bounds drift.
Vec native_chunk_residual(const Vec& theta,const State& start,const std::vector<LDView>& ld,
                          const Vec& scale,int p,int first,int end) {
    int m=end-first,R=start.R;Vec XR=start.XR,delta(m*R);
    for(int r=0;r<R;++r)for(int j=0;j<m;++j){int pos=j+m*r,g=first+j;delta[pos]=theta[pos]-start.B[pos];XR[pos]-=scale[g+p*r]*scale[g+p*r]*delta[pos];}
    for(int r=0;r<R;++r)for(int j=0;j<m;++j){int global=first+j;const Block& block=ld[r].blocks[ld[r].block_for(global)];int local=ld[r].local_for(global);auto begin=block.begin(local),stop=block.end(local);
        for(auto t=begin;t<stop;++t){int k=block.edge_row(local,t,begin);if(k>=end)break;double g=(scale[global+p*r]*scale[k+p*r])*block.value(t);
            XR[k-first+m*r]-=g*delta[j+m*r];XR[j+m*r]-=g*delta[k-first+m*r];}}
    return XR;
}

void load_sj(State& s,Rcpp::List Sj) {
    if(Sj.size()!=s.p) Rcpp::stop("Sj has wrong length");for(int j=0;j<s.p;++j) if(static_cast<SEXP>(Sj[j])!=R_NilValue){Vec a=matrix(Sj[j],s.R,s.R,"Sj");std::copy(a.begin(),a.end(),s.S.begin()+static_cast<size_t>(j)*s.R*s.R);}
}
State slice(const State& s,int first,int end) {
    int m=end-first;State a(m,s.R,s.K);for(int r=0;r<s.R;++r)for(int j=0;j<m;++j){a.B[j+m*r]=s.B[first+j+s.p*r];a.XR[j+m*r]=s.XR[first+j+s.p*r];}
    for(int j=0;j<m;++j){a.KL[j]=s.KL[first+j];std::copy(s.S.begin()+static_cast<size_t>(first+j)*s.R*s.R,s.S.begin()+static_cast<size_t>(first+j+1)*s.R*s.R,a.S.begin()+static_cast<size_t>(j)*s.R*s.R);}return a;
}
// First stored edge whose global row is >= target. Interval storage gives
// its position directly; indexed storage uses a binary search, without scans.
R_xlen_t lower_edge(const Block& b,int column,R_xlen_t begin,R_xlen_t end,int target) {
    if(b.interval) {
        R_xlen_t offset=std::max(0,target-(b.start+column+1));
        return begin+std::min(offset,end-begin);
    }
    R_xlen_t lo=begin,hi=end;
    while(lo<hi) {R_xlen_t mid=lo+(hi-lo)/2;
        if(b.edge_row(column,mid,begin)<target)lo=mid+1;else hi=mid;
    }
    return lo;
}
void propagate(State& s,const std::vector<LDView>& ld,const Vec& scale,int first,int end,const Vec& delta,int groupfirst,int groupend) {
    int m=end-first,p=s.p,gsize=groupend-groupfirst;
    for(int r=0;r<s.R;++r) {
        Vec y(gsize,0);
        for(int j=first;j<end;++j)y[j-groupfirst]=(scale[j+p*r]*scale[j+p*r])*delta[j-first+m*r];
        if(ld[r].sparse_columns.present) {
            // Update only changed CSC columns; no searches through earlier columns.
            // The inner chunk sweep and the order of chunks remain unchanged.
            auto scatter=[&](const rssx_ld::SparseColumns& c) {
                if(!c.present)return;
                for(int j=first;j<end;++j) {
                    double d=delta[j-first+m*r];
                    for(R_xlen_t k=c.ptr[j];k<c.ptr[j+1];++k) {
                        int i=c.rows[k];if(i==j || i<groupfirst || i>=groupend)continue;
                        double val=(scale[j+p*r]*scale[i+p*r])*(ld[r].sparse_factor*c.values[k]);
                        y[i-groupfirst]+=val*d;
                    }
                }
            };
            scatter(ld[r].sparse_columns);scatter(ld[r].sparse_transpose);
        } else for(const auto& b:ld[r].blocks) {
            if(b.start>=end || b.start+b.size<=first)continue;
            // Columns after the chunk cannot have an endpoint in the chunk.
            int last_column=std::min(b.size,end-b.start);
            for(int l=0;l<last_column;++l) {
                int j=b.start+l;bool in=j>=first;
                auto begin=b.begin(l),stop=b.end(l),from=begin,to=stop;
                if(!in) {
                    from=lower_edge(b,l,begin,stop,first);
                    to=lower_edge(b,l,begin,stop,end);
                }
                long double col=0;
                for(auto t=from;t<to;++t) {
                    int k=b.edge_row(l,t,begin);
                    double val=(scale[j+p*r]*scale[k+p*r])*b.value(t);
                    if(in)y[k-groupfirst]+=val*delta[j-first+m*r];
                    if(k<end)col+=val*delta[k-first+m*r];
                }
                y[j-groupfirst]+=static_cast<double>(col);
            }
        }
        for(int j=groupfirst;j<groupend;++j)s.XR[j+p*r]-=y[j-groupfirst];
    }
}

} // namespace

// Construct once on the main R thread; the finalizer releases preserved LD roots.
// [[Rcpp::export]]
SEXP rssx_create_fit_context(Rcpp::List LD,Rcpp::NumericMatrix scale,Rcpp::NumericMatrix XY,SEXP block_ends) {
    Rcpp::XPtr<rssx_fit::FitContext> ptr(new rssx_fit::FitContext(LD,scale,XY,block_ends),true);
    R_SetExternalPtrTag(ptr,Rf_install("rssx_fit_context"));
    return ptr;
}

// Reuse the same parsed arrays for initial, periodic and final residual checks.
// [[Rcpp::export]]
Rcpp::NumericVector rssx_fit_multiply(SEXP fit_context, int population, SEXP x) {
    auto& ctx=rssx_fit::checked_context(fit_context);
    if(population<1 || population>ctx.R) Rcpp::stop("Invalid population index");
    auto value=rssx_fit::vector(x,ctx.p,"x");
    return Rcpp::wrap(rssx_fit::multiply(ctx.ld[population-1],
        ctx.scale.data()+ctx.p*(population-1),value.data()));
}

// Release fit-scoped roots promptly; a later GC finalizer sees a null pointer.
// [[Rcpp::export]]
void rssx_release_fit_context(SEXP fit_context) {
    if(TYPEOF(fit_context)!=EXTPTRSXP || R_ExternalPtrTag(fit_context)!=Rf_install("rssx_fit_context"))
        Rcpp::stop("Invalid fitting context");
    auto* context=static_cast<rssx_fit::FitContext*>(R_ExternalPtrAddr(fit_context));
    if(context) {R_ClearExternalPtr(fit_context);delete context;}
}

// [[Rcpp::export]]
Rcpp::List rssx_update_map_coordinate_cached(Rcpp::NumericMatrix B,SEXP w0,SEXP v,
    SEXP fit_context,SEXP YY,SEXP n,Rcpp::List S0,std::string parallel="none",
    int nthreads=1,bool update_V=true) {
    using namespace rssx_fit;
    FitContext& ctx=checked_context(fit_context);
    int p=B.nrow(),R=B.ncol();if(p!=ctx.p || R!=ctx.R)Rcpp::stop("Fitting context dimensions differ");
    Priors priors(S0,R);State s(p,R,priors.K);s.B=matrix(B,p,R,"B");
    Vec vv=vector(v,R,"v",true),w=vector(w0,priors.K,"w0"),yy=vector(YY,R,"YY"),nn=vector(n,R,"n",true);
    check_weights(w);Vec logw=log_weights(w);
    // Rebuild for the first sweep, every 25 sweeps, or if B changed externally.
    if(ctx.residual.size()!=s.B.size() || ctx.previous_B!=s.B || ctx.sweeps%25==0)
        initial(s,ctx.ld,ctx.scale,ctx.xy);
    else s.XR=ctx.residual;
    const auto& ends=ctx.ends;int nt=threads(nthreads,parallel);
    std::vector<int> order(ends.size());for(size_t i=0;i<order.size();++i)order[i]=i;
    if(parallel=="blocks" || parallel=="both")std::stable_sort(order.begin(),order.end(),[&](int a,int b){return ends[a]-(a?ends[a-1]:0)>ends[b]-(b?ends[b-1]:0);});
    dispatch_blocks(ends.size(),nt,parallel,priors.K,[&](int i,ParallelExecutor* mixtures){
        int b=order[i];coordinate_range(s,b?ends[b-1]:0,ends[b],ctx.ld,ctx.scale,vv,priors,logw,mixtures);
    });
    Rcpp::checkUserInterrupt();
    Vec ERSS(R),vnew(R),wnew(priors.K,0);
    for(int k=0;k<priors.K;++k){long double total=0;for(int j=0;j<p;++j)total+=s.W[j+p*k];wnew[k]=static_cast<double>(total/p);}
    // XR = XY - G B, so B' G B = B' (XY - XR).
    for(int r=0;r<R;++r){long double value=yy[r];for(int j=0;j<p;++j){
        int pos=j+p*r;value-=static_cast<long double>(s.B[pos])*(ctx.xy[pos]+s.XR[pos]);
        value+=static_cast<long double>(ctx.scale[pos]*ctx.scale[pos])*s.S[static_cast<size_t>(j)*R*R+r+R*r];
    } ERSS[r]=static_cast<double>(value);vnew[r]=update_V?ERSS[r]/nn[r]:vv[r];}
    ctx.residual=s.XR;ctx.previous_B=s.B;++ctx.sweeps;
    auto out=rstate(s);out["v"]=Rcpp::wrap(vnew);out["w0"]=Rcpp::wrap(wnew);out["ERSS"]=Rcpp::wrap(ERSS);
    return out;
}

// [[Rcpp::export]]
Rcpp::List rssx_chunk_epoch(Rcpp::NumericMatrix B,Rcpp::List Sj,Rcpp::NumericMatrix W,SEXP KL,Rcpp::NumericMatrix XR,Rcpp::List LD,Rcpp::NumericMatrix scale,SEXP v,Rcpp::List S0,SEXP w0,SEXP active,int chunk_size,int max_sweeps,double chunk_tol,std::string parallel="none",int nthreads=1,SEXP fit_context=R_NilValue,SEXP block_ends=R_NilValue) {
    using namespace rssx_fit;int p=B.nrow(),R=B.ncol();if(p<1||R<1||chunk_size<1||max_sweeps<1||!std::isfinite(chunk_tol))Rcpp::stop("Invalid chunk controls");Priors priors(S0,R);State s(p,R,priors.K);s.B=matrix(B,p,R,"B");s.W=matrix(W,p,priors.K,"W");s.KL=vector(KL,p,"KL");s.XR=matrix(XR,p,R,"XR");load_sj(s,Sj);
    Vec sc=matrix(scale,p,R,"scale"),vv=vector(v,R,"v",true),w=vector(w0,priors.K,"w0");check_weights(w);check_scale(sc);Vec logw=log_weights(w);
    std::vector<LDView> uncached;
    FitContext* context=nullptr;
    if(fit_context!=R_NilValue) {
        context=&checked_context(fit_context);
        if(!context || context->p!=p || context->R!=R || context->scale!=sc)
            Rcpp::stop("Invalid fitting context");
    } else uncached=parse_ld(LD,p,R,prepared_ends(block_ends,p));
    const std::vector<LDView>& ld=context ? context->ld : uncached;
    const Rcpp::List& input=context ? context->source : LD;
    bool all_native=true;for(int r=0;r<R;++r)if(!Rf_inherits(input[r],"native_ld"))all_native=false;
    const auto ends=context ? context->ends : prepared_ends(block_ends,p);
    struct Chunk {int first,end;};std::vector<Chunk> chunks;
    std::vector<std::vector<int>> block_chunks(ends.size());
    int groupfirst=0;
    for(size_t g=0;g<ends.size();++g) {
        for(int first=groupfirst;first<ends[g];first+=chunk_size) {
            block_chunks[g].push_back(chunks.size());
            chunks.push_back({first,std::min(ends[g],first+chunk_size)});
        }
        groupfirst=ends[g];
    }
    int nb=chunks.size();Vec act=vector(active,XLENGTH(active),"active");std::vector<bool> enabled(nb,false);int prev=0;for(double x:act){if(x<1||x>nb||x!=std::floor(x)||x<=prev)Rcpp::stop("active chunks must be ordered unique valid indices");enabled[x-1]=true;prev=x;}
    Vec gain(nb,NA_REAL);std::vector<int> sweeps(nb,0),capped(nb,0);
    int nt=threads(nthreads,parallel);
    auto group=[&](int g,ParallelExecutor* mixtures) {int gf=g?ends[g-1]:0,ge=ends[g];MixtureScratch scratch(R,priors.K);for(int b:block_chunks[g])if(enabled[b]) {
        int first=chunks[b].first,end=chunks[b].end,m=end-first;State start=slice(s,first,end);
        std::vector<Vec> X;Vec diag;
        if(!all_native) {X=extract(ld,sc,p,first,end);diag.resize(m*R);for(int r=0;r<R;++r)for(int j=0;j<m;++j)diag[j+m*r]=sc[first+j+p*r]*sc[first+j+p*r];}
        Vec theta=start.B,current_XR=start.XR;double previous=0,increment=0;Sweep result(m,R,priors.K);
        for(int z=1;z<=max_sweeps;++z) {
            if(all_native) {
                if(z>1 && (z-1)%25==0)current_XR=native_chunk_residual(theta,start,ld,sc,p,first,end);
                result=native_chunk_sweep(theta,current_XR,start,ld,sc,p,first,end,vv,priors,logw,mixtures,scratch);
                current_XR=result.state.XR;
            } else result=chunk_sweep(theta,start,X,diag,vv,priors,logw,mixtures,scratch);
            theta=result.state.B;increment=result.gain-previous;previous=result.gain;sweeps[b]=z;if(increment<=chunk_tol)break;
        }
        capped[b]=sweeps[b]>=max_sweeps&&increment>chunk_tol;gain[b]=result.gain;Vec delta(m*R);for(int r=0;r<R;++r){for(int j=0;j<m;++j){delta[j+m*r]=result.state.B[j+m*r]-start.B[j+m*r];s.B[first+j+p*r]=result.state.B[j+m*r];}}
        for(int j=0;j<m;++j){s.KL[first+j]=result.state.KL[j];for(int k=0;k<priors.K;++k)s.W[first+j+p*k]=result.state.W[j+m*k];std::copy(result.state.S.begin()+static_cast<size_t>(j)*R*R,result.state.S.begin()+static_cast<size_t>(j+1)*R*R,s.S.begin()+static_cast<size_t>(first+j)*R*R);}
        propagate(s,ld,sc,first,end,delta,gf,ge);
    }};
    std::vector<int> active_groups;
    for(size_t g=0;g<block_chunks.size();++g) {
        for(int b:block_chunks[g])if(enabled[b]){active_groups.push_back(g);break;}
    }
    if(parallel=="blocks" || parallel=="both")std::stable_sort(active_groups.begin(),active_groups.end(),[&](int a,int b){
        int na=0,nb=0;for(int x:block_chunks[a])if(enabled[x])++na;for(int x:block_chunks[b])if(enabled[x])++nb;
        return static_cast<long long>(ends[a]-(a?ends[a-1]:0))*na>static_cast<long long>(ends[b]-(b?ends[b-1]:0))*nb;
    });
    dispatch_blocks(active_groups.size(),nt,parallel,priors.K,[&](int i,ParallelExecutor* mixtures){group(active_groups[i],mixtures);});
    Rcpp::checkUserInterrupt();auto out=rstate(s,true);out["gains"]=Rcpp::wrap(gain);out["sweeps"]=Rcpp::wrap(sweeps);out["capped"]=Rcpp::wrap(capped);return out;
}

// [[Rcpp::export]]
std::string rssx_parallel_backend() {return "RcppParallel";}




// Numerical operators read storage directly; they do not detect modelling blocks.
// [[Rcpp::plugins(cpp11)]]

// [[Rcpp::export]]
Rcpp::NumericVector rssx_xx_multiply(SEXP LD, SEXP scale, SEXP x, SEXP block_ends=R_NilValue) {
    rssx_ld::LDView view(LD, rssx_ld::block_ends_input(block_ends));
    return rssx_ld::multiply(view, rssx_ld::operand(scale, view.p, "scale"), rssx_ld::operand(x, view.p, "x"));
}

// [[Rcpp::export]]
double rssx_xx_quadratic(SEXP LD, SEXP scale, SEXP x, SEXP block_ends=R_NilValue) {
    rssx_ld::LDView view(LD, rssx_ld::block_ends_input(block_ends));
    return rssx_ld::quadratic(view, rssx_ld::operand(scale, view.p, "scale"), rssx_ld::operand(x, view.p, "x"));
}

