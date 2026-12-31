#' @title  Multiple Regression with Multivariate Adaptive SHrinkage
#'  from Summary data with multiple populations.
#' 
#' @description Performs multivariate multiple regression with
#'   mixture-of-normals prior with multiple populations.
#'
#' @param Bhat,Shat Matrices of marginal effect estimates and standard errors,
#'   with SNPs in rows and populations in columns, in the same order as LD.
#' @param LD A `prepared_ld` object obtained from prepare_ld_blocks(), or a list of dense, sparse, or native LD
#'   objects (one per population), or a single LD object for one population.
#'   Raw LD is used as one full block and retains its storage representation.
#' @param YY Vector of centered phenotype sums of squares for each population.
#' @param n Vector of sample sizes for each population.
#' @param S0 List of prior covariance matrices, one per mixture component.
#' @param B0 Optional matrix of initial effects.
#' @param w0 Initial mixture weights.
#' @param maxIter Maximum number of outer iterations.
#' @param tol Absolute ELBO convergence tolerance.
#' @param update_scheme Coordinate or chunkwise fitting.
#' @param chunk_size Maximum number of SNPs per chunk.
#' @param chunk_tol Gain threshold for chunk selection and inner sweeps.
#' @param max_chunk_sweeps Maximum sweeps per chunk per iteration.
#' @param negative_gain_patience Consecutive negative gains allowed before a
#'   chunk is excluded from future iterations.
#' @param acceleration Mixture-weight acceleration: none, SQUAREM, or DAAREM.
#' @param daarem_order Maximum DAAREM history length.
#' @param daarem_damping Initial DAAREM damping factor.
#' @param verbose Print progress during fitting.
#' @param version Use the R or compiled implementation.
#' @param parallel Parallelize none, blocks, mixtures, or both.
#' @param nthreads Maximum number of fitting threads.
#' @param lambda LD shrinkage factor, scalar or one per population.
#' @param update_V Update residual variances during fitting.
#' @param V_init Optional positive initial residual variance per population.
#' @return A list with posterior effects `B`, mixture weights, ELBO and its
#'   trace, convergence information, and the prepared LD partition.
#' @importFrom stats setNames
#' @importFrom utils head read.table tail
#' @md
#' @export
mr.mash.rssx=function(Bhat, Shat, LD, YY, n, S0, B0=NULL, w0=rep(1/length(S0), length(S0)),
                      maxIter=50, tol=1e-4, update_scheme=c("coordinate", "chunkwise"),
                      chunk_size=256, chunk_tol=tol, max_chunk_sweeps=100, negative_gain_patience=2,
                      acceleration=c("none", "squarem", "daarem"), daarem_order=10, daarem_damping=0.5,
                      verbose=TRUE, version=c("R","Rcpp"),
                      parallel=c("none","blocks","mixtures","both"), nthreads=1L, lambda=0,
                      update_V=TRUE, V_init=NULL) {

    update_scheme=match.arg(update_scheme,c("coordinate","chunkwise"))
    acceleration=match.arg(acceleration)
    version=match.arg(version)
    parallel=match.arg(parallel)
    if (!is.logical(update_V) || length(update_V)!=1L || is.na(update_V)) stop("update_V must be TRUE or FALSE")
    if (length(tol)!=1L || !is.finite(tol) || tol<0) stop("tol must be finite and nonnegative")
    if (length(nthreads)!=1L || !is.numeric(nthreads) || !is.finite(nthreads) ||
        nthreads<1 || nthreads>1024 || nthreads!=floor(nthreads)) stop("nthreads must be an integer in 1:1024")
    nthreads=as.integer(nthreads)
    if (version=="R" && parallel!="none") stop("Parallel fitting requires version='Rcpp'")
    if (length(maxIter)!=1L || !is.finite(maxIter) || maxIter<1 || maxIter!=floor(maxIter)) stop("maxIter must be a positive integer")
    if (version=="Rcpp") {
        invisible(NULL)
        update_map_coordinate.ld=function(B,w0,v,LD,scale,XY,YY,n,S0,update_V=TRUE,column_readers=NULL) {
            rssx_update_map_coordinate_cached(B,w0,v,fit_context,YY,n,S0,parallel,nthreads,update_V)
        }
        XX_multiply.ld=function(LD,scale,x) rssx_xx_multiply(LD,scale,x,block_ends)
        XX_quadratic.ld=function(LD,scale,x) rssx_xx_quadratic(LD,scale,x,block_ends)
    }

    p=nrow(Bhat)
    R=ncol(Bhat)
    K=length(S0)

    if (!all(dim(Shat)==c(p,R))) {stop("Shat has wrong dimension")}
    if (!inherits(LD,"prepared_ld"))
        LD=prepare_ld_blocks(LD,method="none")
    if (length(YY)!=R | length(n)!=R) {stop("YY and n must have length R")}

    if (is.null(B0)) {
        B=matrix(0, p, R)
    } else {
        if (!all(dim(B0)==c(p,R))) {stop("B0 has wrong dimension")}
        B=B0
    }

    if (length(w0)!=K || any(!is.finite(w0)) | any(w0<0) | sum(w0)<=0) {stop("Invalid w0")}
    if (length(daarem_order)!=1L | !is.finite(daarem_order) | daarem_order<1 | daarem_order!=as.integer(daarem_order)) {
        stop("daarem_order must be a positive integer")
    }
    if (length(daarem_damping)!=1L | !is.finite(daarem_damping) | daarem_damping<=0 | daarem_damping>1) {
        stop("daarem_damping must be in (0,1]")
    }

    daarem_order=as.integer(daarem_order)

    w0=w0/sum(w0)

    ss=getSSx.ld(Bhat=Bhat, Shat=Shat, LD=LD, YY=YY, n=n, lambda=lambda)

    working_LD=ss$working_LD
    column_readers=if(version=="R" && update_scheme=="coordinate") lapply(working_LD,.rssx_sparse_reader) else NULL
    scale=ss$scale
    XY=ss$XY
    block_ends=as.integer(ss$partition$ranges[,"end"])
    # Keep validated LD arrays rooted and reuse their parsed C++ views for this fit.
    if (version=="Rcpp") {
        fit_context=rssx_create_fit_context(working_LD,scale,XY,block_ends)
        on.exit(rssx_release_fit_context(fit_context),add=TRUE)
    }

    if (is.null(V_init)) {
        v=YY/n
    } else {
        if (!is.numeric(V_init) || length(V_init)!=R || any(!is.finite(V_init)) || any(V_init<=0) ||
            (!is.null(dim(V_init)) && !identical(dim(V_init),c(R,1L))))
            stop("V_init must be a positive finite vector of length R or an R-by-1 matrix")
        if (!is.null(names(V_init)) && !is.null(colnames(Bhat))) {
            if (anyDuplicated(names(V_init)) || !setequal(names(V_init),colnames(Bhat))) stop("V_init population names must match Bhat")
            V_init=V_init[colnames(Bhat)]
        }
        v=as.numeric(V_init)
    }
    .check_variance.ld(v)
    initial_V=v
    variance_trace=matrix(NA_real_,R,maxIter)
    elapsed_trace=numeric(maxIter)
    fit_started=proc.time()[3]

    #########################
    ## Coordinate algorithm
    #########################

    if (update_scheme=="coordinate") {
        converged=FALSE
        convergence_reason="max_iterations"
        ELBO=numeric(maxIter)

        if (acceleration!="none") {
            w0_residual_trace=numeric(maxIter)
            acceleration_accepted_trace=logical(maxIter)
        }

        if (acceleration=="squarem") {
            squarem_state=list(phase=0L,
                               w00=NULL,
                               w01=NULL)
            alpha_trace=rep(NA_real_, maxIter)
        }

        if (acceleration=="daarem") {
            daarem_state=list(w0=list(),
                              residual=list(),
                              since_restart=0L)
            daarem_order_trace=integer(maxIter)
            daarem_damping_trace=numeric(maxIter)
            daarem_restart_trace=logical(maxIter)
        }

        for (iter in seq_len(maxIter)) {
            timeIn=proc.time()[3]
            w0_old=w0

            tmp=update_map_coordinate.ld(B=B, w0=w0, v=v, LD=working_LD, scale=scale,
                                         XY=XY, YY=YY, n=n, S0=S0, update_V=update_V,column_readers=column_readers)

            B=tmp$B
            W=tmp$W
            Sj=tmp$Sj
            KL=tmp$KL
            ERSS=tmp$ERSS

            w0_raw=tmp$w0
            if (update_V) v=as.numeric(tmp$v)
            .check_variance.ld(v)

            w0_residual=max(abs(w0_raw-w0_old))

            if (acceleration=="none") {
                w0=w0_raw

            } else if (acceleration=="squarem") {
                tmp_acc=squarem_w0.rssx(w0=w0_old, w0_raw=w0_raw, state=squarem_state)

                w0=tmp_acc$w0
                squarem_state=tmp_acc$state
                alpha_trace[iter]=tmp_acc$alpha
                acceleration_accepted_trace[iter]=tmp_acc$accelerated

            } else if (acceleration=="daarem") {
                tmp_acc=daarem_w0.rssx(w0=w0_old, w0_raw=w0_raw, state=daarem_state,
                                       order=daarem_order, damping=daarem_damping)

                w0=tmp_acc$w0
                daarem_state=tmp_acc$state
                daarem_order_trace[iter]=tmp_acc$order
                daarem_damping_trace[iter]=tmp_acc$damping
                daarem_restart_trace[iter]=tmp_acc$restarted
                acceleration_accepted_trace[iter]=tmp_acc$accelerated
            }

            if (acceleration!="none") {
                w0_residual_trace[iter]=w0_residual
            }

            guarded=.accept_weights.ld(w0_old,w0_raw,w0,W,KL)
            w0=guarded$w0; KL=guarded$KL
            if (acceleration!="none" && !guarded$accepted) {
                acceleration_accepted_trace[iter]=FALSE
                if(acceleration=="squarem") squarem_state=list(phase=0L,w00=NULL,w01=NULL)
                if(acceleration=="daarem") {
                    daarem_state=list(w0=list(),residual=list(),since_restart=0L)
                    daarem_restart_trace[iter]=TRUE
                }
            }
            variance_trace[,iter]=v
            ELBO[iter]=.checked_elbo.ld(v,ERSS,KL,n,iter)

            if (iter==1) {
                delta_ELBO=NA_real_
            } else {
                delta_ELBO=ELBO[iter]-ELBO[iter-1L]
            }

            timeOut=proc.time()[3]
            elapsed_trace[iter]=timeOut-fit_started

            if (verbose) {
                cat("iteration =", iter,
                    "| ELBO =", round(ELBO[iter],3),
                    "| delta =", round(delta_ELBO,3),
                    "| time/iter =", round(timeOut-timeIn,3), "s\n")
            }

            if (iter>1 && abs(delta_ELBO)<tol) {
                converged=TRUE;convergence_reason="elbo_tolerance"
                break
            }
        }

        ELBO=ELBO[seq_len(iter)]

        res=list(B=B,
                 v=v,
                 w0=w0,
                 w1=W,
                 Sj=Sj,
                 ELBO=ELBO[length(ELBO)],
                 ELBO_trace=ELBO,
                 iterations=iter,
                 update_scheme="coordinate",
                 converged=converged,convergence_reason=convergence_reason,
                 acceleration=acceleration,
                 partition=ss$partition,ld_method=ss$ld_method,
                 scale=scale,
                 XY=XY)

        if (acceleration!="none") {
            res$w0_residual_trace=w0_residual_trace[seq_len(iter)]
            res$acceleration_accepted_trace=acceleration_accepted_trace[seq_len(iter)]
        }

        if (acceleration=="squarem") {
            res$alpha_trace=alpha_trace[seq_len(iter)]
        }

        if (acceleration=="daarem") {
            res$daarem_order_trace=daarem_order_trace[seq_len(iter)]
            res$daarem_damping_trace=daarem_damping_trace[seq_len(iter)]
            res$daarem_restart_trace=daarem_restart_trace[seq_len(iter)]
        }

    #########################
    ## Chunkwise algorithm
    #########################

    } else if (update_scheme=="chunkwise") {

        if (length(chunk_tol)!=1L || !is.finite(chunk_tol) || chunk_tol<0) stop("chunk_tol must be finite and nonnegative")
        if (length(chunk_size)!=1L || !is.finite(chunk_size) || chunk_size<1 || chunk_size!=floor(chunk_size)) stop("chunk_size must be a positive integer")
        if (length(max_chunk_sweeps)!=1L || !is.finite(max_chunk_sweeps) || max_chunk_sweeps<1 || max_chunk_sweeps!=floor(max_chunk_sweeps)) stop("max_chunk_sweeps must be a positive integer")

        if (length(negative_gain_patience)!=1L | !is.finite(negative_gain_patience) |
            negative_gain_patience<1 | negative_gain_patience!=as.integer(negative_gain_patience)) {
            stop("negative_gain_patience must be a positive integer")
        }

        negative_gain_patience=as.integer(negative_gain_patience)

        chunk_partition=chunks.ld(ss$partition,chunk_size)
        chunks=chunk_partition$chunks
        n_chunks=length(chunks)

        XX_diag=scale^2

        Sj=vector("list", p)
        W=matrix(0, nrow=p, ncol=K)
        KL=numeric(p)

        ELBO=numeric(maxIter)

        chunk_gain_trace=matrix(NA_real_, nrow=n_chunks, ncol=maxIter)
        active_chunks_trace=integer(maxIter)
        negative_gain_streak=integer(n_chunks)
        chunk_evaluations_trace=matrix(0L, nrow=n_chunks, ncol=maxIter)
        chunk_active_trace=matrix(FALSE,n_chunks,maxIter)
        active_ld_blocks_trace=integer(maxIter)
        converged=FALSE
        convergence_reason="max_iterations"

        if (acceleration!="none") {
            w0_residual_trace=numeric(maxIter)
            acceleration_accepted_trace=logical(maxIter)
        }

        if (acceleration=="squarem") {
            squarem_state=list(phase=0L,
                               w00=NULL,
                               w01=NULL)
            alpha_trace=rep(NA_real_, maxIter)
        }

        if (acceleration=="daarem") {
            daarem_state=list(w0=list(),
                              residual=list(),
                              since_restart=0L)
            daarem_order_trace=integer(maxIter)
            daarem_damping_trace=numeric(maxIter)
            daarem_restart_trace=logical(maxIter)
        }

        elbo_old=-Inf

        for (iter in seq_len(maxIter)) {
            timeIn=proc.time()[3]
            w0_old=w0

            if(iter<=2L) {
                active_chunks=seq_len(n_chunks)
            } else {
                active_chunks=.select_chunks.ld(chunk_gain_trace[,iter-1L],
                    chunk_tol,negative_gain_streak,negative_gain_patience)
            }
            if(!length(active_chunks)) {
                if(verbose) cat("No active chunks remain at iteration",iter,"\n")
                converged=FALSE;convergence_reason="no_active_chunks"
                iter=iter-1L
                break
            }
            if (version=="R" || iter==1L || iter%%25L==0L) {
                XR_bar=matrix(0, nrow=p, ncol=R)
                for (r in seq_len(R)) {
                    XR_bar[,r]=XY[,r]-(if(version=="Rcpp") rssx_fit_multiply(fit_context,r,B[,r]) else
                        XX_multiply.ld(working_LD[[r]],scale[,r],B[,r]))
                }
            }

            chunk_active_trace[active_chunks,iter]=TRUE
            active_ld_blocks_trace[iter]=length(unique(chunk_partition$ranges$ld_block[active_chunks]))

            if (version=="Rcpp") {
                epoch=rssx_chunk_epoch(B,Sj,W,KL,XR_bar,working_LD,scale,v,S0,w0,
                    as.integer(active_chunks),as.integer(chunk_size),as.integer(max_chunk_sweeps),chunk_tol,parallel,nthreads,fit_context)
                XR_bar=epoch$XR
                B=epoch$B; Sj=epoch$Sj; W=epoch$W; KL=epoch$KL
                for (b in active_chunks) {
                    chunk_evaluations_trace[b,iter]=epoch$sweeps[b]
                    if(epoch$capped[b]) warning("Maximum number of sweeps reached for chunk ", b, " at iteration ", iter, ".")
                    chunk_gain_b=epoch$gains[b]
                    chunk_gain_trace[b,iter]=chunk_gain_b
                    if(is.finite(chunk_gain_b) && chunk_gain_b<0) negative_gain_streak[b]=negative_gain_streak[b]+1L
                    else if(is.finite(chunk_gain_b)) negative_gain_streak[b]=0L
                }
            } else {
            for (b in active_chunks) {
                idx=chunks[[b]]

                B_chunk_start=B[idx,,drop=FALSE]
                Sj_chunk_start=Sj[idx]
                KL_chunk_start=KL[idx]

                XR_chunk_start=vector("list", R)

                for (r in seq_len(R)) {
                    XR_chunk_start[[r]]=XR_bar[idx,r]
                }

                XX_chunk=vector("list", R)

                for (r in seq_len(R)) {
                    XX_chunk[[r]]=XX_block.ld(LD=working_LD[[r]],
                                                  scale=scale[,r],
                                                  idx=idx)
                }

                XX_chunk_diag=XX_diag[idx,,drop=FALSE]

                chunk_theta=as.vector(B_chunk_start)

                previous_gain=0
                chunk_gain_b=0

                for (sweep in seq_len(max_chunk_sweeps)) {
                    tmp_chunk=update_map_chunk.ld(chunk_theta=chunk_theta,
                                                      B_chunk_start=B_chunk_start,
                                                      Sj_chunk_start=Sj_chunk_start,
                                                      KL_chunk_start=KL_chunk_start,
                                                      XR_chunk_start=XR_chunk_start,
                                                      XX_chunk=XX_chunk,
                                                      XX_chunk_diag=XX_chunk_diag,
                                                      v=v, S0=S0, w0=w0,
                                                      native_sweep=all(vapply(working_LD,inherits,logical(1),"native_ld")))

                    chunk_theta=tmp_chunk$theta

                    chunk_gain_sweep=tmp_chunk$chunk_gain-previous_gain
                    previous_gain=tmp_chunk$chunk_gain
                    chunk_gain_b=tmp_chunk$chunk_gain

                    if (chunk_gain_sweep<=chunk_tol) {break}
                }

                chunk_evaluations_trace[b,iter]=sweep

                if (sweep>=max_chunk_sweeps & chunk_gain_sweep>chunk_tol) {
                    warning("Maximum number of sweeps reached for chunk ", b, " at iteration ", iter, ".")
                }

                B[idx,]=tmp_chunk$B
                Sj[idx]=tmp_chunk$Sj
                W[idx,]=tmp_chunk$W
                KL[idx]=tmp_chunk$KL

                delta_B=B[idx,,drop=FALSE]-B_chunk_start

                for (r in seq_len(R)) {
                    delta_full=numeric(p)
                    delta_full[idx]=delta_B[,r]

                    XR_bar[,r]=XR_bar[,r]-XX_multiply.ld(LD=working_LD[[r]], scale=scale[,r], x=delta_full)
                }


                chunk_gain_trace[b,iter]=chunk_gain_b

                if (is.finite(chunk_gain_b) & chunk_gain_b<0) {
                    negative_gain_streak[b]=negative_gain_streak[b]+1L
                } else if (is.finite(chunk_gain_b)) {
                    negative_gain_streak[b]=0L
                }
            }

            }

            active_chunks_trace[iter]=length(active_chunks)

            w0_raw=colMeans(W)
            ERSS=numeric(R)
            for(r in seq_len(R)) {
                br=B[,r]
                variances=vapply(Sj,function(s)s[r,r],numeric(1))
                if (version=="Rcpp") {
                    # B' G B = B' (XY - XR), with repaired XR from this epoch.
                    ERSS[r]=YY[r]-sum(br*(XY[,r]+XR_bar[,r]))+sum(XX_diag[,r]*variances)
                } else {
                    ERSS[r]=YY[r]-2*sum(br*XY[,r])+
                        XX_quadratic.ld(working_LD[[r]],scale[,r],br)+sum(XX_diag[,r]*variances)
                }
            }
            if (update_V) v=ERSS/n
            .check_variance.ld(v)

            w0_residual=max(abs(w0_raw-w0_old))

            if (acceleration=="none") {
                w0=w0_raw

            } else if (acceleration=="squarem") {
                tmp_acc=squarem_w0.rssx(w0=w0_old, w0_raw=w0_raw, state=squarem_state)

                w0=tmp_acc$w0
                squarem_state=tmp_acc$state
                alpha_trace[iter]=tmp_acc$alpha
                acceleration_accepted_trace[iter]=tmp_acc$accelerated

            } else if (acceleration=="daarem") {
                tmp_acc=daarem_w0.rssx(w0=w0_old, w0_raw=w0_raw, state=daarem_state,
                                       order=daarem_order, damping=daarem_damping)

                w0=tmp_acc$w0
                daarem_state=tmp_acc$state
                daarem_order_trace[iter]=tmp_acc$order
                daarem_damping_trace[iter]=tmp_acc$damping
                daarem_restart_trace[iter]=tmp_acc$restarted
                acceleration_accepted_trace[iter]=tmp_acc$accelerated
            }

            if (acceleration!="none") {
                w0_residual_trace[iter]=w0_residual
            }

            guarded=.accept_weights.ld(w0_old,w0_raw,w0,W,KL)
            w0=guarded$w0; KL=guarded$KL
            if (acceleration!="none" && !guarded$accepted) {
                acceleration_accepted_trace[iter]=FALSE
                if(acceleration=="squarem") squarem_state=list(phase=0L,w00=NULL,w01=NULL)
                if(acceleration=="daarem") {
                    daarem_state=list(w0=list(),residual=list(),since_restart=0L)
                    daarem_restart_trace[iter]=TRUE
                }
            }
            variance_trace[,iter]=v
            ELBO[iter]=.checked_elbo.ld(v,ERSS,KL,n,iter)

            if (iter==1) {
                delta_ELBO=NA_real_
            } else {
                delta_ELBO=ELBO[iter]-elbo_old
            }

            timeOut=proc.time()[3]
            elapsed_trace[iter]=timeOut-fit_started

            if (verbose) {
                cat("iteration =", iter,
                    "| ELBO =", round(ELBO[iter],3),
                    "| delta =", round(delta_ELBO,3),
                    "| LD blocks =", length(ss$partition$blocks),
                    "| chunks processed =", length(active_chunks),
                    "| time/iter =", round(timeOut-timeIn,3), "s\n")
            }

            if (iter>1 && abs(delta_ELBO)<tol) {
                converged=TRUE;convergence_reason="elbo_tolerance"
                break
            }

            elbo_old=ELBO[iter]
        }

        ELBO=ELBO[seq_len(iter)]

        chunk_gain_trace=chunk_gain_trace[,seq_len(iter),drop=FALSE]
        active_chunks_trace=active_chunks_trace[seq_len(iter)]
        chunk_evaluations_trace=chunk_evaluations_trace[,seq_len(iter),drop=FALSE]

        res=list(B=B,
                 v=matrix(v, ncol=1),
                 w0=matrix(w0, ncol=1),
                 w1=W,
                 Sj=Sj,
                 ELBO=ELBO[length(ELBO)],
                 ELBO_trace=ELBO,
                 iterations=iter,
                 update_scheme="chunkwise",
                 acceleration=acceleration,
                 chunk_size=chunk_size,
                 chunk_gain_trace=chunk_gain_trace,
                 active_chunks=active_chunks_trace,
                 chunk_evaluations_trace=chunk_evaluations_trace,
                 chunk_active_trace=chunk_active_trace[,seq_len(iter),drop=FALSE],
                 active_ld_blocks_trace=active_ld_blocks_trace[seq_len(iter)],
                 converged=converged,convergence_reason=convergence_reason,
                 negative_gain_patience=negative_gain_patience,
                 partition=ss$partition,ld_method=ss$ld_method,
                 scale=scale,
                 XY=XY)

        if (acceleration!="none") {
            res$w0_residual_trace=w0_residual_trace[seq_len(iter)]
            res$acceleration_accepted_trace=acceleration_accepted_trace[seq_len(iter)]
        }

        if (acceleration=="squarem") {
            res$alpha_trace=alpha_trace[seq_len(iter)]
        }

        if (acceleration=="daarem") {
            res$daarem_order_trace=daarem_order_trace[seq_len(iter)]
            res$daarem_damping_trace=daarem_damping_trace[seq_len(iter)]
            res$daarem_restart_trace=daarem_restart_trace[seq_len(iter)]
        }
    }

    nb=length(ss$partition$blocks)
    tasks=switch(parallel,none=1L,blocks=nb,mixtures=K,both=nb*K)
    res$execution=list(version=version,parallel=parallel,nthreads=nthreads,
        effective_threads=if(version=="R") 1L else min(nthreads,tasks),parallel_tasks=tasks,
        ld_blocks=nb,block_threads=if(parallel %in% c("blocks","both")) min(nthreads,nb) else 1L,
        mixture_threads=if(parallel %in% c("mixtures","both")) min(nthreads,K) else 1L,
        scheduling=if(parallel=="both") "shared_budget_blocks_first" else parallel,
        parallel_backend=if(version=="Rcpp") rssx_parallel_backend() else "serial R")
    if(version=="Rcpp") res$execution$RcppParallel_version=as.character(utils::packageVersion("RcppParallel"))
    res$v=matrix(v,ncol=1L)
    res$w0=matrix(w0,ncol=1L)
    res$ERSS=ERSS;res$KL=KL
    res$update_V=update_V;res$V_init=matrix(initial_V,ncol=1L)
    res$variance_trace=variance_trace[,seq_len(iter),drop=FALSE]
    res$XR=do.call(cbind,lapply(seq_len(R),function(r) XY[,r]-(if(version=="Rcpp")
        rssx_fit_multiply(fit_context,r,B[,r]) else XX_multiply.ld(working_LD[[r]],scale[,r],B[,r]))))
    if(update_scheme=="chunkwise") {
        res$chunk_partition=chunk_partition$ranges
        res$chunk_tol=chunk_tol;res$max_chunk_sweeps=max_chunk_sweeps
    }
    res$lambda=ss$lambda
    res$map_evaluations=iter
    res$map_evaluations_trace=rep(1L,iter)
    res$sweep_evaluations_trace=if(update_scheme=="coordinate") rep(1L,iter) else colSums(res$chunk_evaluations_trace)
    res$sweep_evaluations=sum(res$sweep_evaluations_trace)
    res$elapsed_trace=elapsed_trace[seq_len(iter)]
    res
}

