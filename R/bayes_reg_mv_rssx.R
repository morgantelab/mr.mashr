# Bayesian regression updates for mr.mash.rssx.

# Update posterior quantities for one SNP across mixture components.
BMSR.rssx.ld=function(XRj_bar, xx, v, S0, w0) {
    K=length(S0)
    R=length(xx)

    bj_hat=XRj_bar/xx

    Sj_hat=diag(v/xx,nrow=R,ncol=R)

    S1_j=vector("list",K)
    b1_j=matrix(0,nrow=R,ncol=K)
    logBF=numeric(K)

    log_det_Sj_hat=sum(log(v/xx))
    quad_Sj_hat=sum(bj_hat^2*(xx/v))

    for (k in seq_len(K)) {
        if (max(abs(S0[[k]]))==0) {
            S1_j[[k]]=matrix(0,R,R)

            b1_j[,k]=0
            logBF[k]=0

        } else {
            A=S0[[k]]+Sj_hat
            U=chol(A)

            S1_j[[k]]=S0[[k]]%*%backsolve(U,forwardsolve(t(U),Sj_hat))

            z=forwardsolve(t(U),bj_hat)

            b1_j[,k]=S0[[k]]%*%backsolve(U,z)

            log_det_A=2*sum(log(diag(U)))

            logBF[k]=0.5*log_det_Sj_hat-0.5*log_det_A-
                     0.5*sum(z^2)+0.5*quad_Sj_hat
        }
    }

    log_post=log(w0)+logBF

    m=max(log_post)

    w1=softmax(log_post)

    logBF_mix=m+log(sum(exp(log_post-m)))

    bj_bar=drop(b1_j%*%w1)

    Sj_j=matrix(0,nrow=R,ncol=R)

    for (k in seq_len(K)) {
        bk=b1_j[,k]

        Sj_j=Sj_j+w1[k]*(S1_j[[k]]+tcrossprod(bk))
    }

    Sj_j=Sj_j-tcrossprod(bj_bar)

    delta_ERSS=-2*bj_bar*XRj_bar+xx*(diag(Sj_j)+bj_bar^2)

    KL_j=-0.5*sum(delta_ERSS/v)-logBF_mix

    list(b=bj_bar,
         S=Sj_j,
         w=w1,
         KL=KL_j,
         bj_hat=bj_hat,
         Sj_hat=Sj_hat,
         logBF=logBF,
         logBF_mix=logBF_mix)
}


#########################
## Chunkwise BMSR update
#########################

# Update one SNP within a chunk using its local sufficient statistics.
BMSR.rssx.chunkwise.ld=function(XX, XX_diag, j, XR_bar, bj, v, S0, w0, future_only=FALSE) {

    K=length(S0)
    R=length(bj)

    xx=XX_diag[j,]

    XRj_bar=numeric(R)

    for (r in seq_len(R)) {
        XRj_bar[r]=XR_bar[[r]][j]+xx[r]*bj[r]
    }

    bj_hat=XRj_bar/xx

    precision=xx/v
    Sj_hat=diag(1/precision,nrow=R,ncol=R)

    S1_j=vector("list",K)
    b1_j=matrix(0,nrow=R,ncol=K)
    logBF=numeric(K)

    for (k in seq_len(K)) {
        if (max(abs(S0[[k]]))==0) {
            S1_j[[k]]=matrix(0,R,R)
            b1_j[,k]=0
            logBF[k]=0

        } else {
            S0_plus_Shat=S0[[k]]+Sj_hat
            S0_plus_Shat_chol=chol(S0_plus_Shat)

            S1_j[[k]]=S0[[k]]%*%
                       backsolve(S0_plus_Shat_chol,
                                 forwardsolve(t(S0_plus_Shat_chol),Sj_hat))

            b1_j[,k]=S1_j[[k]]%*%(precision*bj_hat)

            log_det_S0_plus_Shat=2*sum(log(diag(S0_plus_Shat_chol)))

            logBF[k]=-0.5*sum(log(precision))-0.5*log_det_S0_plus_Shat+
                     0.5*sum(bj_hat^2*precision)-
                     0.5*sum((forwardsolve(t(S0_plus_Shat_chol),bj_hat))^2)
        }
    }

    log_post=log(w0)+logBF

    m=max(log_post)

    w1=softmax(log_post)

    logBF_mix=m+log(sum(exp(log_post-m)))

    bj_bar=drop(b1_j%*%w1)

    Sj_j=matrix(0,nrow=R,ncol=R)

    for (k in seq_len(K)) {
        bk=b1_j[,k]

        Sj_j=Sj_j+w1[k]*(S1_j[[k]]+tcrossprod(bk))
    }

    Sj_j=Sj_j-tcrossprod(bj_bar)

    ERSS_j_new=-2*bj_bar*XRj_bar+
               xx*(diag(Sj_j)+bj_bar^2)

    KL_j=-0.5*sum(ERSS_j_new/v)-logBF_mix

    bj_old=bj

    XR_bar_new=vector("list",R)

    for (r in seq_len(R)) {
        XR_bar_new[[r]]=XR_bar[[r]]
        rows=if (future_only) seq.int(j,nrow(XX[[r]])) else seq_len(nrow(XX[[r]]))
        XR_bar_new[[r]][rows]=XR_bar[[r]][rows]+
                             XX[[r]][rows,j]*(bj_old[r]-bj_bar[r])
    }

    list(b=bj_bar,
         S=Sj_j,
         w=w1,
         KL=KL_j,
         XR=XR_bar_new)
}


#########################
## Coordinate update
#########################

# Perform a coordinate sweep over the SNPs.
update_coordinate.ld=function(LD, scale, XY, B, v, S0, w0, column_readers=NULL) {
    p=nrow(B)
    R=ncol(B)
    K=length(S0)

    Sj=vector("list",p)
    W=matrix(0,nrow=p,ncol=K)
    KL=numeric(p)

    XR_bar=matrix(0,nrow=p,ncol=R)

    # Initial XR = XY - XX B
    for (r in seq_len(R)) {
        XR_bar[,r]=XY[,r]-XX_multiply.ld(LD=LD[[r]], scale=scale[,r], x=B[,r])
    }

    if(is.null(column_readers)) column_readers=lapply(LD,.rssx_sparse_reader)

    # Changes during sweep
    delta_B=matrix(0,nrow=p,ncol=R)

    # Ascending sweep
    for (j in seq_len(p)) {
        bj_old=B[j,]

        xx=scale[j,]^2

        XRj_bar=XR_bar[j,]+xx*bj_old

        tmp=BMSR.rssx.ld(XRj_bar=XRj_bar, xx=xx, v=v, S0=S0, w0=w0)

        B[j,]=tmp$b
        Sj[[j]]=tmp$S
        W[j,]=tmp$w
        KL[j]=tmp$KL

        d=tmp$b-bj_old

        delta_B[j,]=d

        for (r in seq_len(R)) {
            if (inherits(LD[[r]],"native_ld")) {
                XR_bar[j,r]=XR_bar[j,r]-xx[r]*d[r]
                edge=ld_column(LD[[r]],j)
                k=edge$row
                if(length(k)) XR_bar[k,r]=XR_bar[k,r]-scale[j,r]*scale[k,r]*edge$value*d[r]
            } else if(!is.null(column_readers[[r]])) {
                # Same immediate full-column update, visiting only stored entries.
                edge=column_readers[[r]](j); k=edge$row
                XR_bar[k,r]=XR_bar[k,r]-scale[j,r]*scale[k,r]*edge$value*d[r]
            } else {
                col=as.numeric(LD[[r]][,j])
                lambda=attr(LD[[r]],"rssx_working_lambda",exact=TRUE)
                if(!is.null(lambda)) col=col*(1-lambda)
                col[j]=1
                XR_bar[,r]=XR_bar[,r]-scale[j,r]*scale[,r]*col*d[r]
            }
        }
    }

    # Only native LD leaves earlier coordinates to be repaired.
    for (j in seq_len(p)) for (r in seq_len(R)) {
        if (!inherits(LD[[r]],"native_ld")) next
        edge=ld_column(LD[[r]],j)
        k=edge$row
        if(length(k)) XR_bar[j,r]=XR_bar[j,r]-sum(scale[j,r]*scale[k,r]*edge$value*delta_B[k,r])
    }

    list(B=B,
         Sj=Sj,
         W=W,
         KL=KL,
         XR=XR_bar)
}


#########################
## One chunk sweep
#########################

# Update posterior quantities within one chunk.
update_map_chunk.ld=function(chunk_theta, B_chunk_start, Sj_chunk_start, KL_chunk_start, XR_chunk_start,
                             XX_chunk, XX_chunk_diag, v, S0, w0, native_sweep=FALSE) {

    m=nrow(B_chunk_start)
    R=ncol(B_chunk_start)
    K=length(S0)

    B_chunk=matrix(chunk_theta,nrow=m,ncol=R)

    XR_chunk=vector("list",R)

    for (r in seq_len(R)) {
        XR_chunk[[r]]=XR_chunk_start[[r]]+
                      XX_chunk[[r]]%*%(B_chunk_start[,r]-B_chunk[,r])
    }

    Sj_chunk=vector("list",m)
    W_chunk=matrix(0,nrow=m,ncol=K)
    KL_chunk=numeric(m)

    sweep_start=B_chunk
    for (j_local in seq_len(m)) {
        tmp=BMSR.rssx.chunkwise.ld(XX=XX_chunk, XX_diag=XX_chunk_diag, j=j_local, XR_bar=XR_chunk,
                                   bj=B_chunk[j_local,], v=v, S0=S0, w0=w0, future_only=native_sweep)

        B_chunk[j_local,]=tmp$b
        Sj_chunk[[j_local]]=tmp$S
        W_chunk[j_local,]=tmp$w
        KL_chunk[j_local]=tmp$KL
        XR_chunk=tmp$XR
    }

    # Lower-only streaming leaves earlier rows stale. Repair before another sweep.
    sweep_delta=B_chunk-sweep_start
    if (native_sweep && m>1L) for (r in seq_len(R)) for (j in seq_len(m-1L)) {
        future=seq.int(j+1L,m)
        XR_chunk[[r]][j]=XR_chunk[[r]][j]-sum(XX_chunk[[r]][future,j]*sweep_delta[future,r])
    }

    delta_ERSS=chunk_delta_ERSS.ld(XX_chunk=XX_chunk, XX_diag_chunk=XX_chunk_diag, XR_chunk_start=XR_chunk_start,
                                   B_start=B_chunk_start, B_end=B_chunk, Sj_start=Sj_chunk_start, Sj_end=Sj_chunk)

    delta_KL=sum(KL_chunk-KL_chunk_start)

    chunk_gain=-0.5*sum(delta_ERSS/v)-delta_KL

    list(theta=as.vector(B_chunk),
         B=B_chunk,
         Sj=Sj_chunk,
         W=W_chunk,
         KL=KL_chunk,
         XR=XR_chunk,
         delta_ERSS=delta_ERSS,
         delta_KL=delta_KL,
         chunk_gain=chunk_gain)
}


#########################
## ERSS change in chunk
#########################

# Calculate the change in residual sum of squares for a chunk.
chunk_delta_ERSS.ld=function(XX_chunk, XX_diag_chunk, XR_chunk_start, B_start, B_end, Sj_start, Sj_end) {

    R=ncol(B_end)

    delta_B=B_end-B_start
    delta_ERSS=numeric(R)

    for (r in seq_len(R)) {
        d=delta_B[,r]

        sj_start=vapply(Sj_start,
                        function(s) {
                            if (is.null(s)) 0 else s[r,r]
                        },
                        numeric(1))

        sj_end=vapply(Sj_end,
                      function(s) {
                          if (is.null(s)) 0 else s[r,r]
                      },
                      numeric(1))

        delta_ERSS[r]=-2*sum(d*XR_chunk_start[[r]])+
                      drop(crossprod(d,XX_chunk[[r]]%*%d))+
                      sum(XX_diag_chunk[,r]*(sj_end-sj_start))
    }

    delta_ERSS
}


#########################
## Residual variance update
#########################

# Update population residual variances.
updateV.rssx.ld=function(LD, scale, XY, YY, B, Sj, n) {
    p=nrow(B)
    R=ncol(B)

    ERSS=numeric(R)

    for (r in seq_len(R)) {
        br=B[,r]

        ERSS[r]=YY[r]-2*sum(br*XY[,r])+XX_quadratic.ld(LD=LD[[r]], scale=scale[,r], x=br)

        for (j in seq_len(p)) {
            ERSS[r]=ERSS[r]+scale[j,r]^2*Sj[[j]][r,r]
        }
    }

    list(v=ERSS/n,
         ERSS=ERSS)
}


#########################
## One coordinate iteration
#########################

# Perform a coordinate update of the model state.
update_map_coordinate.ld=function(B, w0, v, LD, scale, XY, YY, n, S0, update_V=TRUE, column_readers=NULL) {
    tmp=update_coordinate.ld(LD=LD, scale=scale, XY=XY, B=B, v=v, S0=S0, w0=w0, column_readers=column_readers)

    B=tmp$B
    Sj=tmp$Sj
    W=tmp$W
    KL=tmp$KL

    w0=colMeans(W)

    tmp_v=updateV.rssx.ld(LD=LD, scale=scale, XY=XY, YY=YY, B=B, Sj=Sj, n=n)

    list(B=B,
         v=if(update_V) tmp_v$v else v,
         w0=w0,
         W=W,
         Sj=Sj,
         KL=KL,
         ERSS=tmp_v$ERSS)
}


#########################
## SQUAREM
#########################

# Propose accelerated mixture weights using SQUAREM.
squarem_w0.rssx=function(w0, w0_raw, state) {
    K=length(w0)

    w0=pmax(w0,0)

    if (any(!is.finite(w0)) | sum(w0)<=0) {
        w0=rep(1/K,K)
    } else {
        w0=w0/sum(w0)
    }

    w0_raw=pmax(w0_raw,0)

    if (any(!is.finite(w0_raw)) | sum(w0_raw)<=0) {
        w0_raw=rep(1/K,K)
    } else {
        w0_raw=w0_raw/sum(w0_raw)
    }

    alpha=NA_real_
    accelerated=FALSE

    if (state$phase==0L) {
        state$w00=w0
        state$w01=w0_raw
        state$phase=1L

        w0_next=w0_raw

    } else {
        r=state$w01-state$w00
        u=(w0_raw-w0)-r

        nr=sqrt(sum(r^2))
        nu=sqrt(sum(u^2))

        if (is.finite(nr) & is.finite(nu) & nu>0) {
            alpha=min(-1,-nr/nu)

            w0_square=state$w00-2*alpha*r+alpha^2*u

            w0_square=pmax(w0_square,0)

            if (all(is.finite(w0_square)) & sum(w0_square)>0) {
                w0_next=w0_square/sum(w0_square)
                accelerated=TRUE
            } else {
                w0_next=w0_raw
            }

        } else {
            w0_next=w0_raw
        }

        state$w00=NULL
        state$w01=NULL
        state$phase=0L
    }

    list(w0=w0_next,
         state=state,
         alpha=alpha,
         accelerated=accelerated)
}


#########################
## DAAREM
#########################

# Propose accelerated mixture weights using DAAREM.
daarem_w0.rssx=function(w0, w0_raw, state, order=10, damping=0.5) {
    K=length(w0)

    w0=pmax(w0,0)

    if (any(!is.finite(w0)) | sum(w0)<=0) {
        w0=rep(1/K,K)
    } else {
        w0=w0/sum(w0)
    }

    w0_raw=pmax(w0_raw,0)

    if (any(!is.finite(w0_raw)) | sum(w0_raw)<=0) {
        w0_raw=rep(1/K,K)
    } else {
        w0_raw=w0_raw/sum(w0_raw)
    }

    residual=w0_raw-w0

    accelerated=FALSE
    restarted=FALSE
    order_used=0L
    damping_used=0

    if (state$since_restart>=2*order) {
        state$w0=list()
        state$residual=list()
        state$since_restart=0L
        restarted=TRUE
    }

    w0_history=c(state$w0,list(w0))
    residual_history=c(state$residual,list(residual))

    nh=length(residual_history)

    order_used=min(order,nh-1L)

    w0_next=w0_raw

    if (order_used>0) {
        idx=(nh-order_used):(nh-1L)

        X=matrix(0,nrow=K,ncol=order_used)
        Rmat=matrix(0,nrow=K,ncol=order_used)

        for (j in seq_len(order_used)) {
            i=idx[j]

            X[,j]=w0_history[[i+1L]]-w0_history[[i]]
            Rmat[,j]=residual_history[[i+1L]]-residual_history[[i]]
        }

        RtR=crossprod(Rmat)

        scale=mean(diag(RtR))

        if (!is.finite(scale) | scale<=0) {
            scale=1
        }

        ridge=1e-8*scale

        gamma=try(solve(RtR+diag(ridge,order_used),
                        crossprod(Rmat,residual)),
                  silent=TRUE)

        if (!inherits(gamma,"try-error") & all(is.finite(gamma))) {
            damping_used=damping+
                         (1-damping)*
                         min(1,state$since_restart/max(1,order))

            w0_daarem=w0_raw-
                      damping_used*
                      drop((X+Rmat)%*%gamma)

            w0_daarem=pmax(w0_daarem,0)

            if (all(is.finite(w0_daarem)) & sum(w0_daarem)>0) {
                w0_next=w0_daarem/sum(w0_daarem)
                accelerated=TRUE

            } else {
                state$w0=list()
                state$residual=list()
                state$since_restart=0L
                restarted=TRUE
            }

        } else {
            state$w0=list()
            state$residual=list()
            state$since_restart=0L
            restarted=TRUE
        }
    }

    state$w0=c(state$w0,list(w0))
    state$residual=c(state$residual,list(residual))

    if (length(state$w0)>order+1L) {
        keep=(length(state$w0)-order):length(state$w0)

        state$w0=state$w0[keep]
        state$residual=state$residual[keep]
    }

    state$since_restart=state$since_restart+1L

    list(w0=w0_next,
         state=state,
         order=order_used,
         damping=damping_used,
         accelerated=accelerated,
         restarted=restarted)
}


#########################
## ELBO
#########################

# Compute the evidence lower bound from residual and KL terms.
ELBO.rssx=function(v, ERSS, KL, n) {
    -0.5*sum(n*log(2*pi*v))-
    0.5*sum(ERSS/v)-
    sum(KL)
}


# Fitting and chunk-selection helpers.
# Internal fitting, sufficient-statistic, and LD operator helpers.
# Check that residual variances are finite and positive.
.check_variance.ld=function(v) {
    if (!is.numeric(v) || any(!is.finite(v)) || any(v<=0))
        stop("Nonpositive or nonfinite residual variance; GWAS, LD and YY may be incompatible. ",
             "Check harmonization or use update_V=FALSE with a justified positive V_init.",call.=FALSE)
    invisible(TRUE)
}

# Accept an accelerated proposal only if it does not reduce the ELBO for
# the fixed posterior factors. This comparison only needs mixture counts;
# ERSS and all other ELBO terms are unchanged by the proposed weights.
# Accept mixture weights only when the fixed-posterior objective does not decrease.
.accept_weights.ld=function(old,raw,candidate,W,KL) {
    old=as.numeric(old);raw=as.numeric(raw);candidate=as.numeric(candidate)
    counts=colSums(W);used=counts>0
    if(any(!is.finite(raw))||any(raw<0)||sum(raw)<=0)stop('Invalid raw mixture weights')
    if(any(!is.finite(W))||any(W<0)||any(!is.finite(KL)))stop('Invalid posterior factors')
    if(any(!is.finite(old))||any(old[used]<=0))stop('Invalid prior support')
    raw[used&raw==0]=.Machine$double.xmin;raw=raw/sum(raw)
    accepted=all(is.finite(candidate))&&all(candidate>=0)&&sum(candidate)>0
    if(accepted) {
        candidate[used&candidate==0]=.Machine$double.xmin
        candidate=candidate/sum(candidate)
        gain=sum(counts[used]*(log(candidate[used])-log(old[used])))
        accepted=is.finite(gain) && gain>=-1e-10
    }
    if(!accepted)candidate=raw
    change=numeric(length(old));change[used]=log(old[used])-log(candidate[used])
    list(w0=candidate,KL=drop(KL+W%*%change),accepted=accepted)
}

# Evaluate the ELBO and reject invalid values.
.checked_elbo.ld=function(v,ERSS,KL,n,iter) {
    bad=which(!is.finite(ERSS))
    if(length(bad)) stop("Nonfinite ERSS at iteration ",iter," in population(s): ",paste(bad,collapse=", "),call.=FALSE)
    bad=which(!is.finite(KL))
    if(length(bad)) stop("Nonfinite KL at iteration ",iter," for SNP(s): ",paste(head(bad,10L),collapse=", "),call.=FALSE)
    value=ELBO.rssx(v=v,ERSS=ERSS,KL=KL,n=n)
    if(!is.finite(value)) stop("Nonfinite ELBO at iteration ",iter," despite finite ERSS and KL; inspect v and n",call.=FALSE)
    value
}

# Version 9's outer-iteration active-set rule; chunk_tol also controls inner sweeps.
# Select chunks using gains and the negative-gain patience rule.
.select_chunks.ld=function(previous_gain,chunk_tol,negative_gain_streak,negative_gain_patience) {
    which(is.finite(previous_gain) & ((previous_gain>chunk_tol) |
        (previous_gain<0 & negative_gain_streak<negative_gain_patience)))
}

# Chunks follow the final prepared blocks, without inferring new boundaries.
# Partition each prepared LD block into contiguous chunks.
chunks.ld=function(partition,chunk_size=256L) {
    if(length(chunk_size)!=1L || !is.numeric(chunk_size) || !is.finite(chunk_size) ||
       chunk_size<1 || chunk_size!=floor(chunk_size)) stop("chunk_size must be a positive integer")
    ranges=partition$ranges
    out=list(); groups=integer();first=integer();last=integer()
    for(b in seq_len(nrow(ranges))) {
        starts=seq.int(ranges[b,"start"],ranges[b,"end"],by=chunk_size)
        for(a in starts) {
            z=min(ranges[b,"end"],a+chunk_size-1L)
            out[[length(out)+1L]]=seq.int(a,z)
            groups=c(groups,b);first=c(first,a);last=c(last,z)
        }
    }
    list(chunks=out,ranges=data.frame(chunk=seq_along(out),ld_block=groups,
                                    start=first,end=last,size=last-first+1L))
}