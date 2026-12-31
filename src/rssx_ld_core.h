#pragma once
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <string>
#include <vector>

// [[Rcpp::plugins(cpp11)]]

namespace rssx_ld {

// Views retain R's integer/double storage without converting compressed arrays.
// They live only during an exported call; the R arguments keep that storage
// rooted. Parsing/validation happens on the R thread, before numerical work.
struct NumberView {
    const double* doubles;
    const int* integers;
    R_xlen_t size;

    NumberView() : doubles(NULL), integers(NULL), size(0) {}
    NumberView(SEXP x, const std::string& label) : doubles(NULL), integers(NULL), size(0) {
        if ((TYPEOF(x) != REALSXP && TYPEOF(x) != INTSXP) ||
            Rf_getAttrib(x, R_DimSymbol) != R_NilValue || Rf_inherits(x, "factor")) {
            Rcpp::stop(label + " must be a real numeric vector");
        }
        size = XLENGTH(x);
        if (TYPEOF(x) == REALSXP) doubles = REAL(x);
        else integers = INTEGER(x);
    }
    double operator[](R_xlen_t i) const {
        if (doubles) return doubles[i];
        return integers[i] == NA_INTEGER ? NA_REAL : static_cast<double>(integers[i]);
    }
};

SEXP field(SEXP object, const char* name) {
    if (TYPEOF(object) != VECSXP) Rcpp::stop("native LD metadata must be lists");
    Rcpp::List x(object);
    return x.containsElementNamed(name) ? static_cast<SEXP>(x[name]) : R_NilValue;
}

double integer_scalar(SEXP x, double low, double high, const std::string& label) {
    NumberView value(x, label);
    if (value.size != 1 || !R_FINITE(value[0]) || value[0] < low ||
        value[0] > high || std::floor(value[0]) != value[0]) {
        Rcpp::stop(label + " must be an integer in range");
    }
    return value[0];
}

NumberView operand(SEXP x, R_xlen_t length, const std::string& label) {
    NumberView value(x, label);
    if (value.size != length) Rcpp::stop(label + " has wrong length");
    for (R_xlen_t i = 0; i < length; ++i) {
        if (!R_FINITE(value[i])) Rcpp::stop(label + " contains non-finite values");
    }
    return value;
}

struct Block {
    int size;
    int start;
    bool interval;
    int matrix_kind = 0; // 0 native, 1 dense, 2 sparse
    int matrix_stride = 0; // full dense matrix dimension
    int native_column_offset = 0, native_row_origin = 0;
    bool native_subblock = false;
    std::vector<R_xlen_t> offsets, limits;
    double offdiag_factor = 1.0;
    double value(R_xlen_t pos) const {double x=data[pos]; return offdiag_factor*x;}
    NumberView data;
    NumberView indptr;
    NumberView rows;

    R_xlen_t begin(int j) const { return matrix_kind==1 ? static_cast<R_xlen_t>(start+j)*matrix_stride+start+j+1 : matrix_kind==2 ? offsets[j] : static_cast<R_xlen_t>(indptr[j+native_column_offset]); }
    R_xlen_t end(int j) const {
        if(matrix_kind==1) return static_cast<R_xlen_t>(start+j)*matrix_stride+start+size;
        if(matrix_kind==2) return limits[j];
        R_xlen_t first=begin(j),stop=static_cast<R_xlen_t>(indptr[j+native_column_offset+1]);
        if(!native_subblock) return stop;
        if(interval) return std::min(stop,first+size-j-1);
        // Indexed rows are sorted in the original block; exclude rows outside
        // this derived sub-block (which can only be explicit zero entries).
        double upper=start+size-native_row_origin;R_xlen_t lo=first,hi=stop;
        while(lo<hi) {R_xlen_t mid=lo+(hi-lo)/2;if(rows[mid]<upper)lo=mid+1;else hi=mid;}
        return lo;
    }
    int edge_row(int j, R_xlen_t pos, R_xlen_t first) const {
        if(matrix_kind==2) return interval ? start+j+1+static_cast<int>(pos-first) : static_cast<int>(rows[pos]);
        return interval ? start + j + 1 + static_cast<int>(pos - first)
                        : native_row_origin + static_cast<int>(rows[pos]);
    }
};

// Supplied modelling boundaries are authoritative; an unprepared operator
// view uses one full matrix range and never discovers independence.
std::vector<int> checked_block_ends(const std::vector<int>& input,int p) {
    if(p<1) Rcpp::stop("LD must be nonempty");
    if(input.empty()) return std::vector<int>{p};
    int previous=0;
    for(int end:input) {if(end<=previous || end>p) Rcpp::stop("Invalid prepared block ends");previous=end;}
    if(previous!=p) Rcpp::stop("Prepared blocks must cover all SNPs");
    return input;
}
std::vector<int> block_ends_input(SEXP input) {
    if(input==R_NilValue)return {};
    NumberView x(input,"prepared block ends");
    if(x.size<1)Rcpp::stop("Prepared block ends must be nonempty");
    std::vector<int> ends;ends.reserve(x.size);int previous=0;
    for(R_xlen_t j=0;j<x.size;++j) {
        double a=x[j];
        if(!R_FINITE(a)||a<=previous||a>std::numeric_limits<int>::max()||a!=std::floor(a))
            Rcpp::stop("Invalid prepared block ends");
        previous=static_cast<int>(a);ends.push_back(previous);
    }
    return ends;
}

// A symmetric CSC input needs one transpose for access to both halves.
// General CSC inputs are borrowed directly, without copying their edge arrays.
struct SparseStorage {
    std::vector<int> ptr, rows;
    std::vector<double> values;
};
struct SparseColumns {
    NumberView ptr, rows, values;
    bool present = false;
};
struct LDView {
    int p;
    NumberView block_id;
    NumberView local_index;
    std::vector<Block> blocks;
    bool derived_index = false;
    SparseColumns sparse_columns, sparse_transpose;
    std::shared_ptr<SparseStorage> sparse_owner;
    double sparse_factor = 1.0;
    std::vector<int> matrix_block_id, matrix_local_index;

    int block_for(int j) const {return derived_index ? matrix_block_id[j] : blocks.size()==1 ? 0 : static_cast<int>(block_id[j])-1;}
    int local_for(int j) const {return derived_index ? matrix_local_index[j] : blocks.size()==1 ? j : static_cast<int>(local_index[j])-1;}
    explicit LDView(SEXP input,const std::vector<int>& model_ends={}) {
        if (Rf_isMatrix(input) || Rf_inherits(input,"dgCMatrix") || Rf_inherits(input,"dsCMatrix")) {
            double factor=1.0; SEXP shrink=Rf_getAttrib(input,Rf_install("rssx_working_lambda"));
            if(shrink!=R_NilValue) {NumberView l(shrink,"lambda"); if(l.size!=1 || !R_FINITE(l[0]) || l[0]<0 || l[0]>=1) Rcpp::stop("Invalid lambda"); factor=1-l[0];}
            bool dense=Rf_isMatrix(input);NumberView values, sparse_rows, sparse_ptr;
            if(dense) {
                SEXP dims=Rf_getAttrib(input,R_DimSymbol);p=INTEGER(dims)[0];
                if(p<1 || INTEGER(dims)[1]!=p || (TYPEOF(input)!=REALSXP && TYPEOF(input)!=INTSXP)) Rcpp::stop("Invalid dense LD");
                values.size=XLENGTH(input);
                if(TYPEOF(input)==REALSXP)values.doubles=REAL(input);else values.integers=INTEGER(input);
            } else {
                Rcpp::S4 x(input); Rcpp::IntegerVector dims=x.slot("Dim");p=dims[0];
                if(p<1 || dims[1]!=p) Rcpp::stop("Invalid sparse LD");
                SparseColumns original;
                original.ptr=NumberView(x.slot("p"),"sparse column pointers");
                original.rows=NumberView(x.slot("i"),"sparse row indices");
                original.values=NumberView(x.slot("x"),"sparse LD values");original.present=true;
                if(original.ptr.size!=p+1 || original.ptr[0]!=0 || original.ptr[p]!=original.values.size || original.rows.size!=original.values.size)
                    Rcpp::stop("Invalid sparse column pointers");
                for(int j=0;j<p;++j) {
                    if(original.ptr[j]>original.ptr[j+1]) Rcpp::stop("Invalid sparse column pointers");
                    int previous=-1;
                    for(R_xlen_t k=original.ptr[j];k<original.ptr[j+1];++k) {
                        int i=original.rows[k];if(i<=previous || i>=p) Rcpp::stop("Invalid sparse row index");previous=i;
                    }
                }
                sparse_columns=original;sparse_factor=factor;
                bool symmetric=Rf_inherits(input,"dsCMatrix");
                bool upper=symmetric && Rcpp::as<std::string>(x.slot("uplo"))=="U";
                if(symmetric) {
                    // Counting transpose: O(nnz), already sorted; no pair lists or sort.
                    sparse_owner=std::make_shared<SparseStorage>();auto& t=*sparse_owner;
                    t.ptr.assign(p+1,0);
                    for(int j=0;j<p;++j) for(R_xlen_t k=original.ptr[j];k<original.ptr[j+1];++k)
                        if(original.rows[k]!=j && original.values[k]!=0) ++t.ptr[static_cast<int>(original.rows[k])+1];
                    for(int j=0;j<p;++j)t.ptr[j+1]+=t.ptr[j];
                    t.rows.resize(t.ptr[p]);t.values.resize(t.ptr[p]);std::vector<int> next=t.ptr;
                    for(int j=0;j<p;++j) for(R_xlen_t k=original.ptr[j];k<original.ptr[j+1];++k) {
                        int i=original.rows[k];if(i==j || original.values[k]==0)continue;
                        int dest=next[i]++;t.rows[dest]=j;t.values[dest]=original.values[k];
                    }
                    sparse_transpose.present=true;
                    sparse_transpose.ptr.integers=t.ptr.data();sparse_transpose.ptr.size=t.ptr.size();
                    sparse_transpose.rows.integers=t.rows.data();sparse_transpose.rows.size=t.rows.size();
                    sparse_transpose.values.doubles=t.values.data();sparse_transpose.values.size=t.values.size();
                }
                const auto& lower=upper?sparse_transpose:sparse_columns;
                values=lower.values;sparse_rows=lower.rows;sparse_ptr=lower.ptr;
            }
            const auto ends=checked_block_ends(model_ends,p);
            derived_index=true;matrix_block_id.resize(p);matrix_local_index.resize(p);
            int first=0;
            for(size_t bi=0;bi<ends.size();++bi) {
                int end=ends[bi];Block b;b.start=first;b.size=end-first;b.offdiag_factor=factor;
                b.matrix_kind=dense?1:2;b.matrix_stride=p;b.interval=dense;b.data=values;
                if(!dense) {
                    b.rows=sparse_rows;b.interval=true;
                    for(int j=first;j<end;++j) {
                        R_xlen_t from=sparse_ptr[j],stop=sparse_ptr[j+1];
                        while(from<stop && sparse_rows[from]<=j)++from;
                        R_xlen_t to=from;
                        while(to<stop && sparse_rows[to]<end)++to;
                        for(R_xlen_t k=to;k<stop;++k)if(values[k]!=0)
                            Rcpp::stop("Nonzero LD crosses prepared blocks; prepare the original LD again");
                        b.offsets.push_back(from);b.limits.push_back(to);
                        if(to-from!=end-j-1)b.interval=false;
                    }
                }
                for(int j=first;j<end;++j) {matrix_block_id[j]=bi;matrix_local_index[j]=j-first;}
                blocks.push_back(std::move(b));first=end;
            }
            return;
        }
        if (TYPEOF(input) != VECSXP || !Rf_inherits(input, "native_ld")) {
            Rcpp::stop("LD must be a native_ld object");
        }
        double factor=1.0;
        SEXP shrinkage=Rf_getAttrib(input,Rf_install("rssx_working_lambda"));
        if(shrinkage!=R_NilValue) {
            NumberView lambda(shrinkage,"lambda");
            if(lambda.size!=1 || !R_FINITE(lambda[0]) || lambda[0]<0 || lambda[0]>=1)
                Rcpp::stop("lambda must be in [0,1)");
            factor=1.0-lambda[0];
        }
        p = static_cast<int>(integer_scalar(field(input, "p"), 1,
            std::numeric_limits<int>::max(), "native LD p"));
        double correlation_tol=1e-12;
        if(field(input,"metadata")!=R_NilValue) {
            SEXP norm=field(field(input,"metadata"),"normalization");
            NumberView tolerance(field(norm,"correlation_tol"),"correlation_tol");
            if(tolerance.size!=1 || !R_FINITE(tolerance[0]) || tolerance[0]<0) Rcpp::stop("Invalid correlation tolerance");
            correlation_tol=tolerance[0];
        }
        SEXP block_sexp = field(input, "blocks");
        if (TYPEOF(block_sexp) != VECSXP || XLENGTH(block_sexp) == 0 || XLENGTH(block_sexp) > p) {
            Rcpp::stop("native LD must contain a valid non-empty blocks list");
        }
        Rcpp::List source_blocks(block_sexp);
        block_id = NumberView(field(input, "block_id"), "native LD block_id");
        local_index = NumberView(field(input, "local_index"), "native LD local_index");
        if (block_id.size != p || local_index.size != p) {
            Rcpp::stop("native LD index maps must have length p");
        }
        blocks.reserve(source_blocks.size());
        R_xlen_t expected_start = 0;
        for (R_xlen_t b = 0; b < source_blocks.size(); ++b) {
            Rcpp::checkUserInterrupt();
            SEXP object = source_blocks[b];
            const std::string label = "native LD block " + std::to_string(b + 1) + ": ";
            Block block;
            block.offdiag_factor=factor;
            block.size = static_cast<int>(integer_scalar(field(object, "size"), 1, p, label + "size"));
            block.start = static_cast<int>(integer_scalar(field(object, "global_start"), 0, p - 1, label + "global_start"));
            block.native_row_origin=block.start;
            if (block.start != expected_start || expected_start + block.size > p) {
                Rcpp::stop(label + "blocks must form an ordered contiguous partition of 1:p");
            }
            SEXP layout = field(object, "layout");
            if (TYPEOF(layout) != STRSXP || XLENGTH(layout) != 1 || STRING_ELT(layout, 0) == NA_STRING) {
                Rcpp::stop(label + "invalid layout");
            }
            std::string kind = Rcpp::as<std::string>(layout);
            if (kind != "interval_triangular" && kind != "indexed_triangular") {
                Rcpp::stop(label + "unknown layout");
            }
            block.interval = kind == "interval_triangular";
            block.data = NumberView(field(object, "data"), label + "data");
            if(field(input,"metadata")!=R_NilValue && TYPEOF(field(object,"data"))!=REALSXP) Rcpp::stop("LD data must be float64");
            block.indptr = NumberView(field(object, "indptr"), label + "indptr");
            if (block.indptr.size != static_cast<R_xlen_t>(block.size) + 1) {
                Rcpp::stop(label + "indptr must have length size+1");
            }
            double previous = 0;
            for (R_xlen_t j = 0; j < block.indptr.size; ++j) {
                double current = block.indptr[j];
                if (!R_FINITE(current) || current < previous || current < 0 ||
                    current > block.data.size || std::floor(current) != current ||
                    (j == 0 && current != 0) || (j == block.size && current != block.data.size)) {
                    Rcpp::stop(label + "invalid zero-based indptr offsets");
                }
                previous = current;
            }
            for (R_xlen_t pos = 0; pos < block.data.size; ++pos) {
                if (!R_FINITE(block.data[pos])) Rcpp::stop(label + "data contains non-finite values");
                if(std::abs(block.data[pos])>1+correlation_tol) Rcpp::stop(label+"correlation out of range");
            }
            SEXP row_sexp = field(object, "row_index");
            if (block.interval) {
                if (row_sexp != R_NilValue) {
                    block.rows = NumberView(row_sexp, label + "row_index");
                    if (block.rows.size != 0) Rcpp::stop(label + "interval row_index must be absent or empty");
                }
            } else {
                block.rows = NumberView(row_sexp, label + "row_index");
                if (block.rows.size != block.data.size) Rcpp::stop(label + "row_index length must match data");
            }
            for (int j = 0; j < block.size; ++j) {
                if ((j & 8191) == 0) Rcpp::checkUserInterrupt();
                if (block.end(j) - block.begin(j) > block.size - j - 1) {
                    Rcpp::stop(label + "column exceeds the strict lower triangle");
                }
                if (!block.interval) {
                    double last = j;
                    for (R_xlen_t pos = block.begin(j); pos < block.end(j); ++pos) {
                        double row = block.rows[pos];
                        if (!R_FINITE(row) || std::floor(row) != row || row <= last || row >= block.size) {
                            Rcpp::stop(label + "row_index must be increasing zero-based rows below the diagonal");
                        }
                        last = row;
                    }
                }
                R_xlen_t global = expected_start + j;
                if (block_id[global] != b + 1 || local_index[global] != j + 1) {
                    Rcpp::stop(label + "index maps are inconsistent with block boundaries");
                }
            }
            expected_start += block.size;
            blocks.push_back(block);
        }
        if (expected_start != p) Rcpp::stop("native LD blocks do not cover all SNPs");
        const auto ends=checked_block_ends(model_ends,p);
        if(ends.size()==1) return;
        // Storage blocks may be finer OR coarser than the model partition.
        // Split views only at supplied cuts; do not inspect zeros or refine it.
        std::vector<Block> original=std::move(blocks);blocks.clear();
        derived_index=true;matrix_block_id.resize(p);matrix_local_index.resize(p);
        for(const Block& parent:original) {
            int first=0;
            while(first<parent.size) {
                auto next=std::upper_bound(ends.begin(),ends.end(),parent.start+first);
                int end=std::min(parent.start+parent.size,*next);
                Block child=parent;child.start=parent.start+first;child.size=end-child.start;
                child.native_column_offset=first;child.native_row_origin=parent.start;
                child.native_subblock=(first!=0 || child.size!=parent.size);
                int id=static_cast<int>(blocks.size());
                for(int k=0;k<child.size;++k){matrix_block_id[child.start+k]=id;matrix_local_index[child.start+k]=k;}
                blocks.push_back(std::move(child));first=end-parent.start;
            }
        }
    }
};

Rcpp::NumericVector multiply(const LDView& LD, const NumberView& scale, const NumberView& x) {
    Rcpp::NumericVector y(LD.p);
    for (int j = 0; j < LD.p; ++j) y[j] = (scale[j] * scale[j]) * x[j];
    for (const Block& block : LD.blocks) {
        for (int jl = 0; jl < block.size; ++jl) {
            if ((jl & 8191) == 0) Rcpp::checkUserInterrupt();
            int j = block.start + jl;
            R_xlen_t first = block.begin(jl);
            long double contribution = 0;
            for (R_xlen_t pos = first, stop = block.end(jl); pos < stop; ++pos) {
                int k = block.edge_row(jl, pos, first);
                double g = (scale[j] * scale[k]) * block.value(pos);
                y[k] += g * x[j];
                contribution += static_cast<long double>(g * x[k]);
            }
            y[j] += static_cast<double>(contribution);
        }
    }
    return y;
}

double quadratic(const LDView& LD, const NumberView& scale, const NumberView& x) {
    long double diagonal = 0;
    for (int j = 0; j < LD.p; ++j) {
        diagonal += static_cast<long double>((scale[j] * scale[j]) * (x[j] * x[j]));
    }
    double answer = static_cast<double>(diagonal);
    for (const Block& block : LD.blocks) {
        for (int jl = 0; jl < block.size; ++jl) {
            if ((jl & 8191) == 0) Rcpp::checkUserInterrupt();
            int j = block.start + jl;
            R_xlen_t first = block.begin(jl);
            long double contribution = 0;
            for (R_xlen_t pos = first, stop = block.end(jl); pos < stop; ++pos) {
                int k = block.edge_row(jl, pos, first);
                double g = (scale[j] * scale[k]) * block.value(pos);
                contribution += static_cast<long double>((g * x[j]) * x[k]);
            }
            answer += 2 * static_cast<double>(contribution);
        }
    }
    return answer;
}

} // namespace rssx_ld

// Exported entry points validate their own arguments. The reusable numerical
// kernels above can later be called from a C++ fitter after parsing LD once.

