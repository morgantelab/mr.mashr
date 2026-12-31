# Shared dense, sparse, and native LD operations.

# Create a full-column reader for sparse LD.
.rssx_sparse_reader <- function(LD) {
    if(!inherits(LD,"sparseMatrix")) return(NULL)
    parts=list(LD)
    if(inherits(LD,"dsCMatrix")) parts[[2L]]=Matrix::t(LD)
    parts=lapply(parts,function(x) list(p=x@p,i=x@i,x=x@x))
    lambda=attr(LD,"rssx_working_lambda",exact=TRUE)
    factor=if(is.null(lambda)) 1 else 1-lambda
    function(j) {
        rows=integer(); values=numeric()
        for(h in seq_along(parts)) {
            x=parts[[h]]; a=x$p[j]+1L; b=x$p[j+1L]
            if(a>b) next
            k=seq.int(a,b); ii=x$i[k]+1L
            keep=if(h==1L) which(x$x[k]!=0) else which(ii!=j & x$x[k]!=0)
            rows=c(rows,ii[keep]); values=c(values,x$x[k[keep]])
        }
        values=values*factor; values[rows==j]=1
        list(row=rows,value=values)
    }
}
# Orient symmetric sparse LD for lower-triangle access.
.rssx_lower_sparse <- function(LD) {
    if(inherits(LD,"dsCMatrix") && LD@uplo=="U") {
        lambda=attr(LD,"rssx_working_lambda",exact=TRUE)
        LD=Matrix::t(LD)
        if(!is.null(lambda)) attr(LD,"rssx_working_lambda")=lambda
    }
    LD
}

# Create a working LD view with optional shrinkage.
working_ld.ld <- function(LD,lambda=NULL) {
    if(inherits(LD,"native_ld")) {
        if(is.null(lambda)) return(LD)
        lambda=.native_ld_lambda(lambda)
        if(lambda==0) attr(LD,"rssx_working_lambda")=NULL
        else attr(LD,"rssx_working_lambda")=lambda
        return(LD)
    }
    if(is.null(lambda) || lambda==0) return(LD)
    attr(LD,"rssx_working_lambda")=.native_ld_lambda(lambda)
    LD
}

# Read nonzero entries below a SNP in an LD column.
ld_column <- function(LD,j,lambda=NULL) {
    if(inherits(LD,"native_ld")) {
        LD=working_ld.ld(LD,lambda)
        block=LD$blocks[[LD$block_id[j]]]
        jl=LD$local_index[j]
        begin=block$indptr[jl]+1L; end=block$indptr[jl+1L]
        if(end<begin) return(list(row=integer(),value=numeric()))
        pos=begin:end
        row_local=if(block$layout=="interval_triangular") jl+seq_along(pos) else block$row_index[pos]+1L
        lam=attr(LD,"rssx_working_lambda",exact=TRUE)
        values=block$data[pos]
        if(!is.null(lam)) values=values*(1-lam)
        return(list(row=block$global_start+row_local,value=values))
    }
    p=nrow(LD); if(j==p) return(list(row=integer(),value=numeric()))
    if(inherits(LD,"sparseMatrix")) {
        LD=.rssx_lower_sparse(LD)
        a=LD@p[j]+1L; b=LD@p[j+1L]
        if(a>b) return(list(row=integer(),value=numeric()))
        k=seq.int(a,b); rows=LD@i[k]+1L; z=LD@x[k]
        keep=which(rows>j & z!=0)
    } else {
        rows=seq.int(j+1L,p); z=as.numeric(LD[rows,j]); keep=which(z!=0)
    }
    factor=1-if(is.null(lambda)) {a=attr(LD,"rssx_working_lambda",exact=TRUE); if(is.null(a)) 0 else a} else .native_ld_lambda(lambda)
    list(row=rows[keep],value=z[keep]*factor)
}

# Extract an LD submatrix for contiguous selected SNPs.
LD_block.ld <- function(LD,idx,lambda=NULL) {
    if(inherits(LD,"native_ld")) {
        LD=working_ld.ld(LD,lambda)
        m=length(idx); out=diag(1,m)
        if(m==1L) return(out)
        idx_start=idx[1]; idx_end=idx[m]
        for(j_local in seq_len(m-1L)) {
            tmp=ld_column(LD,idx[j_local])
            if(length(tmp$row)==0) next
            keep=which(tmp$row>=idx_start & tmp$row<=idx_end)
            if(length(keep)==0) next
            row_local=tmp$row[keep]-idx_start+1L
            out[row_local,j_local]=tmp$value[keep]
            out[j_local,row_local]=tmp$value[keep]
        }
        return(out)
    }
    factor=1-if(is.null(lambda)) {a=attr(LD,"rssx_working_lambda",exact=TRUE);if(is.null(a)) 0 else a} else .native_ld_lambda(lambda)
    z=as.matrix(LD[idx,idx,drop=FALSE])*factor; diag(z)=1; z
}

# Construct a scaled Gram submatrix for selected SNPs.
XX_block.ld <- function(LD,scale,idx,lambda=NULL) {
    LD_block=LD_block.ld(working_ld.ld(LD,lambda),idx)
    s=scale[idx]
    LD_block*outer(s,s)
}

# Multiply a scaled Gram matrix by a vector.
XX_multiply.ld <- function(LD,scale,x,lambda=NULL) {
    if(inherits(LD,"native_ld")) {
        LD=working_ld.ld(LD,lambda); p=LD$p
        stopifnot(length(scale)==p,length(x)==p)
        y=scale^2*x
        for(j in seq_len(p)) {
            tmp=ld_column(LD,j)
            if(length(tmp$row)==0) next
            k=tmp$row; g=scale[j]*scale[k]*tmp$value
            y[k]=y[k]+g*x[j]; y[j]=y[j]+sum(g*x[k])
        }
        return(y)
    }
    factor=1-if(is.null(lambda)) {a=attr(LD,"rssx_working_lambda",exact=TRUE);if(is.null(a)) 0 else a} else .native_ld_lambda(lambda)
    u=scale*x; scale*(factor*as.numeric(LD %*% u)+(1-factor)*u)
}

# Evaluate a scaled Gram quadratic form.
XX_quadratic.ld <- function(LD,scale,x,lambda=NULL) {
    if(inherits(LD,"native_ld")) {
        LD=working_ld.ld(LD,lambda); p=LD$p
        stopifnot(length(scale)==p,length(x)==p)
        ans=sum(scale^2*x^2)
        for(j in seq_len(p)) {
            tmp=ld_column(LD,j)
            if(length(tmp$row)==0) next
            k=tmp$row; g=scale[j]*scale[k]*tmp$value
            ans=ans+2*sum(g*x[j]*x[k])
        }
        return(ans)
    }
    sum(x*XX_multiply.ld(LD,scale,x,lambda))
}


# GWAS, LD, and Berisa–Pickrell utilities.

#' Apply published Berisa--Pickrell LD blocks
#'
#' @param LD A correlation matrix or list of matrices matching the variants.
#' @param variants A BIM path or data frame with `CHR`, `POS`, and optionally `ID`.
#' @param bed Optional boundary BED path or data frame; if omitted, BRIER is used.
#' @param output Output representation: dense, sparse, or native.
#' @param snp_indices Optional indices selecting variants in LD order.
#' @param expected_bim_rows Optional expected BIM row count.
#' @param check_ids Check matrix names against variant IDs when available.
#' @param ancestry BRIER ancestry: `EUR`, `AFR`, or `EAS`.
#' @param build BRIER genome build: `hg38` or `hg19`.
#' @param snp_ids Optional IDs selecting variants in LD order.
#' @return A list with population LD, blocks, and selected variant records.
#' @md
#' @export
berisa_pickrell_block_ld <- function(LD, variants, bed=NULL, output=c('dense','sparse','native'),
                                     snp_indices=NULL, expected_bim_rows=NULL, check_ids=TRUE,
                                     ancestry='EUR', build='hg38', snp_ids=NULL) {
    output <- match.arg(output)
    if (!is.logical(check_ids) || length(check_ids)!=1L || is.na(check_ids))
        stop('check_ids must be TRUE or FALSE')
    if (is.character(variants) && length(variants)==1L && !is.na(variants)) {
        bim <- read.table(variants, header=FALSE, stringsAsFactors=FALSE,
                          colClasses='character', comment.char='', quote='')
        if (ncol(bim)!=6L) stop('BIM must have six columns')
        if (!is.null(expected_bim_rows) && nrow(bim)!=expected_bim_rows)
            stop('BIM has ',nrow(bim),' rows but X has ',expected_bim_rows,
                 ' columns. If BIM includes extra SNPs, X needs matching SNP IDs as column names; ',
                 'otherwise supply a BIM filtered and ordered to match X.')
        variants <- data.frame(CHR=bim[[1]], ID=bim[[2]], POS=bim[[4]], stringsAsFactors=FALSE)
    }
    if (!is.null(snp_ids)) {
        if (!is.null(snp_indices)) stop('Specify snp_ids or snp_indices, not both')
        if (!is.data.frame(variants) || !'ID' %in% names(variants))
            stop('SNP ID matching requires BIM data with an ID column')
        snp_ids <- as.character(snp_ids)
        if (!length(snp_ids) || anyNA(snp_ids) || any(!nzchar(snp_ids)) || anyDuplicated(snp_ids))
            stop('Selected SNP IDs must be unique and nonempty')
        candidate_ids <- variants$ID[!is.na(variants$ID) & variants$ID %in% snp_ids]
        if (anyDuplicated(candidate_ids))
            stop('Selected SNP IDs have multiple BIM matches; resolve these ambiguous variants')
        hits <- match(snp_ids,variants$ID)
        if (anyNA(hits)) stop(sum(is.na(hits)), ' selected SNP IDs were not found in the BIM file; first missing: ',
                              paste(head(snp_ids[is.na(hits)],3L),collapse=', '))
        variants <- variants[hits,,drop=FALSE]
    }
    if (!is.null(snp_indices)) {
        if (!is.data.frame(variants) || !is.numeric(snp_indices) || !length(snp_indices) ||
            anyNA(snp_indices) || any(!is.finite(snp_indices)) ||
            any(snp_indices!=floor(snp_indices)) || any(snp_indices<1) ||
            any(snp_indices>nrow(variants)) || anyDuplicated(snp_indices))
            stop('snp_indices must contain unique valid BIM row indices in LD order')
        variants <- variants[snp_indices,,drop=FALSE]
    }
    if (!is.data.frame(variants) || !all(c('CHR','POS') %in% names(variants)))
        stop('variants must be a BIM path or a data frame with CHR and 1-based POS columns')
    if ('ID' %in% names(variants) &&
        (anyNA(variants$ID) || any(!nzchar(variants$ID)) || anyDuplicated(variants$ID)))
        stop('Selected BIM variant IDs must be unique and nonempty')
    if (is.null(bed)) {
        if (!requireNamespace('BRIER',quietly=TRUE)) stop('Install BRIER to load published LD blocks')
        ancestry <- match.arg(ancestry,c('EUR','AFR','EAS'))
        build <- match.arg(build,c('hg19','hg38'))
        bed <- BRIER::getLDB(ancestry=ancestry,build=build)
    }
    if (is.character(bed) && length(bed)==1L) {
        bed <- read.table(bed, header=FALSE, comment.char='#', stringsAsFactors=FALSE,
                          colClasses='character')
        if (nrow(bed)>0L && tolower(bed[[1]][1L]) %in% c('chr','chrom','chromosome') &&
            tolower(bed[[2]][1L]) %in% c('start','begin')) bed <- bed[-1L,,drop=FALSE]
    }
    if (!is.data.frame(bed) || ncol(bed)<3L) stop('bed must contain chromosome, start, end')
    chr <- function(x) sub('^chr','',as.character(x),ignore.case=TRUE)
    bc <- chr(bed[[1]]); start <- suppressWarnings(as.numeric(bed[[2]])); end <- suppressWarnings(as.numeric(bed[[3]]))
    vc <- chr(variants$CHR); pos <- suppressWarnings(as.numeric(variants$POS))
    if (anyNA(bc) || anyNA(vc) || any(!nzchar(bc)) || any(!nzchar(vc)) ||
        any(!is.finite(start) | !is.finite(end) | start<0 | end<=start | start!=floor(start) | end!=floor(end)) ||
        any(!is.finite(pos) | pos<1 | pos!=floor(pos))) stop('Invalid chromosome or position')
    ord <- order(bc,end,start); bc <- bc[ord]; start <- start[ord]; end <- end[ord]
    assignment <- integer(length(pos))
    for (ch in unique(vc)) {
        vi <- which(vc==ch); bi <- which(bc==ch)
        if (!length(bi)) stop('No BRIER boundary intervals for chromosome ',ch)
        if (is.unsorted(pos[vi])) stop('SNP positions must be sorted within each chromosome')
        # findInterval counts stops <= position, matching BRIER upper_bound.
        hit <- pmin(findInterval(pos[vi],end[bi])+1L,length(bi))
        assignment[vi] <- bi[hit]
    }
    if (anyDuplicated(rle(vc)$values)) stop('Each chromosome must occupy one contiguous SNP range')
    runs <- rle(assignment)
    if (anyDuplicated(runs$values)) stop('SNP block assignments must be contiguous')
    ends <- cumsum(runs$lengths); starts <- c(1L, head(ends,-1L)+1L)
    blocks <- Map(seq.int,starts,ends)
    if (!is.list(LD) || inherits(LD,'Matrix') || is.matrix(LD)) LD <- list(LD)
    p <- nrow(variants)
    if (!length(LD) || any(!vapply(LD,function(x) length(dim(x))==2L && all(dim(x)==c(p,p)),TRUE)))
        stop('Each LD matrix must be square and match variants order')
    if (check_ids && 'ID' %in% names(variants)) for (x in LD) {
        dn <- dimnames(x)
        if ((!is.null(dn[[1]]) && !identical(as.character(dn[[1]]),as.character(variants$ID))) ||
            (!is.null(dn[[2]]) && !identical(as.character(dn[[2]]),as.character(variants$ID))))
            stop('LD names differ from variants IDs or order')
    }
    result <- lapply(LD,function(x) {
        if (output=='sparse') {
            if (!requireNamespace('Matrix',quietly=TRUE)) stop('Matrix package required')
            z <- Matrix::bdiag(lapply(blocks,function(i) Matrix::Matrix(x[i,i,drop=FALSE],sparse=TRUE)))
        } else {
            z <- matrix(0,p,p)
            for (i in blocks) z[i,i] <- as.matrix(x[i,i,drop=FALSE])
        }
        dimnames(z) <- dimnames(x)
        if (output=='native') {
            if (!exists('compress_ld',mode='function',inherits=TRUE)) stop('Source version 10 to use native output')
            z <- compress_ld(z)
        }
        z
    })
    names(result) <- names(LD)
    selected_variants <- data.frame(CHR=vc, POS=pos, stringsAsFactors=FALSE)
    if ('ID' %in% names(variants)) selected_variants$ID <- as.character(variants$ID)
    block_intervals <- data.frame(CHR=vc[starts], start=pos[starts], end=pos[ends],
                                  first=starts, last=ends, stringsAsFactors=FALSE)
    bed_intervals <- data.frame(CHR=bc, start=start, end=end, original_row=ord,
                                stringsAsFactors=FALSE)
    list(LD=result, blocks=blocks, interval_index=ord[assignment],
         variants=selected_variants, block_intervals=block_intervals,
         bed_intervals=bed_intervals, ancestry=ancestry, build=build,
         interval_convention='BRIER: first stop strictly above BIM POS; final block beyond last stop')
}


# Read and map universal boundary intervals to ordered variants.
read_universal_ld_partition=function(bed,variants) {
    if(is.character(bed) && length(bed)==1L) {
        if(!file.exists(bed))stop('Universal LD BED file not found: ',bed)
        bed=read.table(bed,header=FALSE,colClasses='character',quote='',comment.char='',stringsAsFactors=FALSE)
    }
    if(!is.data.frame(bed)||ncol(bed)<3L||!nrow(bed))stop('Universal LD map must have chromosome, start, end columns')
    chr=sub('^chr','',as.character(bed[[1]]),ignore.case=TRUE)
    start=suppressWarnings(as.numeric(as.character(bed[[2]])))
    end=suppressWarnings(as.numeric(as.character(bed[[3]])))
    if(anyNA(chr)||any(!nzchar(chr))||any(!is.finite(start)|!is.finite(end)|start<0|end<=start|start!=floor(start)|end!=floor(end)))
        stop('Invalid universal LD BED intervals')
    vchr=sub('^chr','',as.character(variants$CHR),ignore.case=TRUE)
    pos=suppressWarnings(as.numeric(as.character(variants$POS)))
    if(anyNA(vchr)||any(!nzchar(vchr))||any(!is.finite(pos)|pos<1|pos!=floor(pos))||anyDuplicated(rle(vchr)$values))
        stop('Invalid or noncontiguous variant chromosome and positions')
    block=integer(nrow(variants));offset=0L
    for(ch in unique(vchr)) {
        vi=which(vchr==ch);rows=which(chr==ch)
        if(!length(rows))stop('Universal LD map lacks chromosome ',ch)
        if(is.unsorted(pos[vi]))stop('Variants are not sorted on chromosome ',ch)
        rows=rows[order(start[rows],end[rows])];st=start[rows];en=end[rows]
        if(length(rows)>1L && any(st[-1L]!=head(en,-1L)))stop('Universal LD map has gaps or overlapping intervals on chromosome ',ch)
        hit=findInterval(pos[vi]-1,st)
        if(any(hit<1L)||any(pos[vi]>en[pmax(hit,1L)]))stop('Universal LD map does not cover all variants on chromosome ',ch)
        # Blocks without selected variants disappear, but distinct blocks are never merged.
        runs=cumsum(c(TRUE,diff(hit)!=0L))
        block[vi]=offset+runs;offset=tail(block[vi],1L)
    }
    ends=as.integer(c(which(diff(block)!=0L),length(block)))
    ld_blocks_from_ends.ld(length(block),ends)
}


#' Calculate population-specific GWAS summary statistics and LD
#'
#' Computes marginal regressions and LD from individual-level genotypes. The
#' same SNPs are retained in every population. For blockwise LD, published
#' Berisa--Pickrell blocks can be intersected with a supplied universal BED map
#' before correlations are computed, avoiding a genome-wide dense matrix.
#'
#' @param X A numeric genotype matrix, or a named list of matrices, with the
#'   same SNP columns in the same order and samples in rows.
#' @param y A numeric phenotype vector, or a named list matching `X`.
#' @param variants For blockwise LD, a data frame with `CHR`, `POS` (1-based),
#'   and `ID`, ordered as the genotype columns. IDs must be unique.
#' @param block_diagonal Whether to use population-specific block boundaries.
#' @param ld_type Output LD representation: `dense`, `sparse`, or `native`.
#'   Full LD is calculated densely even if another representation is requested.
#' @param drop_invalid Remove SNPs that are nonfinite or invariant in any
#'   population, rather than stopping.
#' @param ancestry Population ancestry names passed to BRIER, in the order of
#'   `X`; defaults to its names. Not required when `beds` supplies every map.
#' @param beds Optional list of population BED files or boundary data frames.
#'   If named, the names must match `X`.
#' @param universal_bed Optional headerless BED file or three-column data frame
#'   with the shared 0-based half-open intervals. Variants must be covered.
#' @param build Genome build for BRIER: `hg38` or `hg19`.
#' @return A list containing `Bhat`, `Shat`, `YY`, `n`, `LD`, `ld_results`,
#'   `prepared_LD`, retained and dropped SNP indices, and SNP IDs. Blockwise
#'   `prepared_LD` uses the shared universal map if supplied, or joint blocks.
#' @md
#' @export
getGWASLD <- function(X,y,variants=NULL,block_diagonal=FALSE,
                      ld_type=c('dense','sparse','native'),drop_invalid=FALSE,
                      ancestry=NULL,beds=NULL,universal_bed=NULL,build='hg38') {
    ld_type=match.arg(ld_type)
    if(!is.logical(block_diagonal)||length(block_diagonal)!=1L||is.na(block_diagonal))stop('block_diagonal must be TRUE or FALSE')
    if(!is.logical(drop_invalid)||length(drop_invalid)!=1L||is.na(drop_invalid))stop('drop_invalid must be TRUE or FALSE')
    if(!block_diagonal && !is.null(universal_bed))stop('universal_bed requires block_diagonal=TRUE')
    if(!is.list(X)||is.data.frame(X))X=list(X)
    if(!is.list(y))y=list(y)
    R=length(X);if(!R||length(y)!=R)stop('X and y must have one entry per population')
    pops=names(X);if(is.null(pops))pops=names(y);if(is.null(pops))pops=paste0('pop',seq_len(R))
    if(anyNA(pops)||any(!nzchar(pops))||anyDuplicated(pops))stop('Population names must be unique and nonempty')
    if(!is.null(names(X))&&!is.null(names(y))) {
        if(anyDuplicated(names(y))||!setequal(names(y),pops))stop('Population names in X and y must match')
        y=y[pops]
    }
    names(X)=names(y)=pops
    X=lapply(X,as.matrix);p0=ncol(X[[1]])
    if(is.null(p0)||p0<1L||any(!vapply(X,function(a)is.numeric(a)&&!is.complex(a)&&ncol(a)==p0,logical(1))))stop('X must contain numeric matrices with the same SNP columns')
    n=vapply(X,nrow,integer(1));names(n)=pops
    if(any(n<4L))stop('Each population needs at least four observations')
    for(r in seq_len(R))if(!is.numeric(y[[r]])||length(y[[r]])!=n[r]||any(!is.finite(y[[r]])))stop('Invalid phenotype for ',pops[r])
    ids=lapply(X,colnames)
    if(any(vapply(ids,is.null,logical(1))) && !all(vapply(ids,is.null,logical(1))))stop('SNP names must be provided for every population or none')
    if(!all(vapply(ids,is.null,logical(1)))&&!all(vapply(ids,identical,logical(1),ids[[1]])))stop('SNP names/order differ across populations')
    if(is.null(ids[[1]]))ids[[1]]=paste0('SNP_',seq_len(p0))
    ids=as.character(ids[[1]])
    if(anyNA(ids)||any(!nzchar(ids))||anyDuplicated(ids))stop('SNP IDs must be unique and nonempty')
    if(block_diagonal && (is.null(variants)||!is.data.frame(variants)||
        !all(c('CHR','POS','ID')%in%names(variants))))stop('Blockwise variants require CHR, POS, and ID')
    if(!is.null(variants)) {
        if(!is.data.frame(variants)||nrow(variants)!=p0)stop('variants must have one row per genotype column')
        if('ID'%in%names(variants) && !identical(as.character(variants$ID),ids))stop('Variant IDs/order differ from genotype columns')
        if(!'ID'%in%names(variants))variants$ID=ids
    }
    keep=Reduce('&',lapply(X,function(a) {
        ok=colSums(!is.finite(a))==0L;a[!is.finite(a)]=0
        ok & colSums(sweep(a,2,colMeans(a),'-')^2)>1e-10
    }))
    if(!all(keep)&&!drop_invalid)stop(sum(!keep),' SNPs are nonfinite or invariant in at least one population; use drop_invalid=TRUE')
    kept=which(keep);if(!length(kept))stop('No usable SNPs remain')
    ids=ids[keep];p=length(ids)
    if(!is.null(variants)) {variants=variants[keep,,drop=FALSE];rownames(variants)=NULL}
    if(is.null(variants))variants=data.frame(ID=ids)
    if(block_diagonal && is.null(ancestry))ancestry=pops
    if(block_diagonal && (length(ancestry)!=R || anyNA(ancestry)))stop('ancestry must have one entry per population')
    if(!is.null(beds)) {
        if(!is.list(beds)||length(beds)!=R)stop('beds must contain one boundary map per population')
        if(!is.null(names(beds))) {
            if(anyDuplicated(names(beds))||!setequal(names(beds),pops))stop('beds names must match X')
            beds=beds[pops]
        }
    }
    partition=if(is.null(universal_bed))NULL else read_universal_ld_partition(universal_bed,variants)
    Bhat=Shat=matrix(0,p,R,dimnames=list(ids,pops));YY=y_center=setNames(numeric(R),pops)
    x_center=matrix(0,p,R,dimnames=list(ids,pops));LD=ld_results=ld_blocks=setNames(vector('list',R),pops)
    identity=if(block_diagonal)Matrix::Diagonal(p) else NULL
    for(r in seq_len(R)) {
        a=X[[r]][,keep,drop=FALSE];x_center[,r]=colMeans(a);a=sweep(a,2,x_center[,r],'-')
        y_center[r]=mean(y[[r]]);yr=y[[r]]-y_center[r];YY[r]=sum(yr^2)
        if(!is.finite(YY[r])||YY[r]<=0)stop('Invalid phenotype variance for ',pops[r])
        dx=colSums(a*a);xy=drop(crossprod(a,yr));rss=YY[r]-xy^2/dx
        if(any(!is.finite(rss)|rss<=0))stop('Degenerate marginal regression for ',pops[r])
        Bhat[,r]=xy/dx;Shat[,r]=sqrt(rss/((n[r]-2)*dx))
        if(!block_diagonal) {
            corr=crossprod(a)/outer(sqrt(dx),sqrt(dx));diag(corr)=1;dimnames(corr)=list(ids,ids)
            LD[[r]]=switch(ld_type,dense=corr,sparse=methods::as(Matrix::Matrix(corr,sparse=TRUE),'generalMatrix'),native=compress_ld(corr,variants=variants))
            ld_blocks[[r]]=list(seq_len(p));next
        }
        bed=if(is.null(beds))NULL else beds[[r]]
        mapping=berisa_pickrell_block_ld(identity,variants,bed=bed,output='sparse',ancestry=ancestry[r],build=build,check_ids=FALSE)
        mapping$LD=NULL;ld_blocks[[r]]=mapping$blocks
        work_blocks=mapping$blocks
        if(!is.null(partition)) {
            ends=sort(unique(c(vapply(work_blocks,tail,integer(1),n=1L),as.integer(partition$ranges[,'end']))))
            work_blocks=Map(seq.int,c(1L,head(ends,-1L)+1L),ends)
        }
        pieces=vector('list',length(work_blocks))
        for(k in seq_along(work_blocks)) {
            ii=work_blocks[[k]];corr=crossprod(a[,ii,drop=FALSE])/outer(sqrt(dx[ii]),sqrt(dx[ii]));diag(corr)=1
            pieces[[k]]=if(ld_type=='native')compress_ld(corr,variants=variants[ii,,drop=FALSE]) else Matrix::Matrix(corr,sparse=TRUE)
        }
        if(ld_type=='native') {
            blocks=list();block_id=local_index=integer(p);nb=0L
            for(k in seq_along(pieces))for(z in pieces[[k]]$blocks) {
                z$global_start=as.integer(z$global_start+work_blocks[[k]][1L]-1L);nb=nb+1L;blocks[[nb]]=z
                idx=seq.int(z$global_start+1L,length.out=z$size);block_id[idx]=nb;local_index[idx]=seq_len(z$size)
            }
            LD[[r]]=annotate_ld.native(structure(list(p=p,blocks=blocks,block_id=block_id,local_index=local_index),class='native_ld'),variants=variants)
        } else {
            z=methods::as(Matrix::bdiag(pieces),'generalMatrix');dimnames(z)=list(ids,ids)
            LD[[r]]=if(ld_type=='dense')as.matrix(z) else z
        }
        mapping$LD=list(LD[[r]]);ld_results[[r]]=mapping
    }
    if(!block_diagonal) {
        partition=ld_blocks_from_ends.ld(p,p)
        prepared=.rssx_make_prepared(LD,partition,variants,'none')
    } else if(!is.null(partition)) {
        prepared=.rssx_make_prepared(LD,partition,variants,'universal',interval_source=universal_bed,
                                     ld_source='population blocks intersected with universal BED')
    } else prepared=prepare_ld_blocks(ld_results,variants,method='joint',output=ld_type)
    list(Bhat=Bhat,Shat=Shat,YY=YY,n=n,LD=LD,ld_results=if(block_diagonal)ld_results else NULL,
         prepared_LD=prepared,ld_blocks=ld_blocks,kept_snps=kept,dropped_snps=which(!keep),
         snp_ids=ids,x_center=x_center,y_center=y_center,ld_type=ld_type)
}


# GWAS sufficient statistics.

#' Reconstruct population-specific sufficient statistics
#'
#' @param Bhat,Shat Matrices of marginal estimates and standard errors.
#' @param LD A prepared LD object with one population per column of `Bhat`.
#' @param YY Centered phenotype sums of squares, one per population.
#' @param n Sample sizes, one per population.
#' @param lambda Scalar or population-specific LD shrinkage in [0, 1).
#' @return A list with LD, its working view, `scale`, `XY`, and the partition.
#'   The corresponding Gram matrix is `diag(scale) %*% LD %*% diag(scale)`.
#' @md
#' @export
getSSx.ld=function(Bhat,Shat,LD,YY,n,lambda=0) {
    p=nrow(Bhat)
    R=ncol(Bhat)

    stopifnot(all(dim(Shat)==c(p,R)),
              length(YY)==R,
              length(n)==R)

    prepared=LD
    partition=.rssx_prepared_partition(prepared,p=p,variant_ids=rownames(Bhat),
        population_names=colnames(Bhat))
    if (length(prepared$LD)!=R) stop('Prepared LD must contain one population per Bhat column')
    LD=prepared$LD

    if(!is.null(rownames(Bhat)) && !is.null(rownames(Shat)) &&
        !identical(rownames(Bhat),rownames(Shat))) stop("Bhat and Shat variant orders differ")
    if(!is.null(colnames(Bhat)) && !is.null(colnames(Shat)) &&
        !identical(colnames(Bhat),colnames(Shat))) stop("Bhat and Shat population orders differ")
    scale=matrix(0,nrow=p,ncol=R)
    XY=matrix(0,nrow=p,ncol=R)
    lambda=.native_ld_lambda(lambda,R,if(!is.null(colnames(Bhat))) colnames(Bhat) else names(LD))
    ld_inputs=vector("list",R)

    for (r in seq_len(R)) {
        if (is.matrix(LD[[r]]) || inherits(LD[[r]],"dgCMatrix") || inherits(LD[[r]],"dsCMatrix")) {
            if (!all(dim(LD[[r]])==c(p,p))) {
                stop("LD[[",r,"]] has wrong dimension")
            }
            x=LD[[r]]
            vals=if(inherits(x,"sparseMatrix")) x@x else as.vector(x)
            if(any(!is.finite(vals)) || any(abs(vals)>1+1e-12)) stop("LD contains invalid correlations")
            if(any(abs((if(inherits(x,"sparseMatrix")) Matrix::diag(x) else diag(x))-1)>1e-12)) stop("LD diagonal must equal 1")
            if(!isTRUE(if(inherits(x,"sparseMatrix")) Matrix::isSymmetric(x,tol=1e-12) else isSymmetric(x,tol=1e-12))) stop("LD must be symmetric")
            dn=dimnames(x)
            if(!is.null(rownames(Bhat)) && ((!is.null(dn[[1]]) && !identical(dn[[1]],rownames(Bhat))) || (!is.null(dn[[2]]) && !identical(dn[[2]],rownames(Bhat))))) stop("LD and Bhat SNP order differs")
            ld_inputs[[r]]=x
        } else if (inherits(LD[[r]],"native_ld")) {
            tryCatch(validate_ld.native(LD[[r]],p=p),error=function(e) {
                stop("LD[[",r,"]]: ",conditionMessage(e),call.=FALSE)
            })
            ld_inputs[[r]]=LD[[r]]
        } else {
            stop("LD[[",r,"]] must be a dense matrix, supported sparse matrix, or native_ld object")
        }

        if(!is.null(attr(ld_inputs[[r]],"rssx_working_lambda",exact=TRUE)))
            stop("Supply raw LD and pass lambda separately")
        if(inherits(ld_inputs[[r]],"native_ld") && !is.null(ld_inputs[[r]]$variants) && !is.null(rownames(Bhat)) &&
            !anyNA(ld_inputs[[r]]$variants$ID) &&
            !identical(rownames(Bhat),ld_inputs[[r]]$variants$ID))
            stop("Bhat variant order differs from LD metadata in population ",r)

        vY=YY[r]/(n[r]-1)
        zhat=Bhat[,r]/Shat[,r]
        a=(n[r]-1)/(n[r]-2+zhat^2)
        dx=vY*a/(Shat[,r]^2)

        scale[,r]=sqrt(dx)
        XY[,r]=a*zhat*vY/Shat[,r]
    }

    list(LD=ld_inputs,
         working_LD=Map(working_ld.ld,ld_inputs,lambda),
         lambda=lambda,
         partition=partition,ld_method=prepared$method,
         scale=scale,
         XY=XY,
         YY=YY,
         n=n)
}
