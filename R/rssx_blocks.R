# Shared LD partitions for mr.mash.rssx.
# All methods accept population LD matrices/native objects or block-result wrappers.
# Universal preparation needs ordered SNP positions.
# Input block transitions are represented by adjacent-SNP gap midpoints.

# Find consensus boundary intervals across populations.
.rssx_consensus_cuts <- function(boundaries, max_cut_width) {
    # Each population supplies its internal SNP-gap midpoint coordinates.
    if(!is.list(boundaries) || !length(boundaries) || !all(vapply(boundaries,
        function(x)is.numeric(x) && all(is.finite(x)) && all(diff(x)>=0),TRUE)))
        stop('Expected ordered population SNP-gap boundary vectors')
    boundaries=lapply(boundaries,unique)
    endpoints <- sort(unique(unlist(boundaries,use.names=FALSE)))
    candidates <- lapply(endpoints, function(p) {
        right=vapply(boundaries,function(x) {
            k=findInterval(p,x,left.open=TRUE)+1L
            if(k>length(x)) Inf else x[k]
        },0.0)
        e=max(right)
        if(!is.finite(e) || e-p>max_cut_width)return(NULL)
        c(start=p,end=e)
    })
    candidates <- Filter(Negate(is.null), candidates)
    if (!length(candidates)) return(data.frame(start=numeric(), end=numeric(), width=numeric()))
    cuts <- unique(as.data.frame(do.call(rbind,candidates)))
    cuts <- cuts[order(cuts$start,cuts$end),,drop=FALSE]
    k <- nrow(cuts); count <- integer(k+1L); widths <- numeric(k+1L)
    take <- logical(k); following <- integer(k)
    for (i in rev(seq_len(k))) {
        after <- which(cuts$start > cuts$end[i])
        j <- if (length(after)) after[1L] else k+1L
        following[i] <- j
        n <- 1L+count[j]; w <- cuts$end[i]-cuts$start[i]+widths[j]
        if (n>count[i+1L] || (n==count[i+1L] && w<widths[i+1L])) {
            take[i] <- TRUE; count[i] <- n; widths[i] <- w
        } else { count[i] <- count[i+1L]; widths[i] <- widths[i+1L] }
    }
    chosen <- integer(); i <- 1L
    while (i<=k) {
        if (take[i]) { chosen <- c(chosen,i); i <- following[i] } else i <- i+1L
    }
    cuts <- cuts[chosen,,drop=FALSE]; cuts$width <- cuts$end-cuts$start
    rownames(cuts) <- NULL; cuts
}

# Read and normalize variant chromosome and position records.
.rssx_bim <- function(bim) {
    if (is.character(bim) && length(bim)==1L) {
        a <- read.table(bim,header=FALSE,colClasses='character',comment.char='',quote='')
        if (ncol(a)!=6L) stop('BIM must have six columns')
        bim <- data.frame(CHR=a[[1]], ID=a[[2]], POS=a[[4]])
    }
    if (!is.data.frame(bim) || !all(c('CHR','ID','POS') %in% names(bim)))
        stop('bim must be a BIM path or data frame with CHR, ID, POS')
    bim <- data.frame(CHR=sub('^chr','',as.character(bim$CHR),ignore.case=TRUE),
                      ID=as.character(bim$ID), POS=suppressWarnings(as.numeric(as.character(bim$POS))))
    if (anyNA(bim$CHR) || any(!nzchar(bim$CHR)) || anyNA(bim$ID) || any(!nzchar(bim$ID)) ||
        anyDuplicated(bim$ID) || any(!is.finite(bim$POS) | bim$POS<1 | bim$POS!=floor(bim$POS)))
        stop('BIM must have unique IDs and valid chromosome and integer positions')
    bim
}

# Validate an LD block object against its variant records.
.rssx_check_block_ld <- function(x, variants, build='') {
    p <- nrow(variants)
    if (inherits(x,'native_ld')) {
        if (!exists('validate_ld.native',mode='function')) stop('Source native LD IO')
        validate_ld.native(x,p=p)
        v <- x$variants
        if (!is.null(v)) {
            known <- !is.na(v$ID) & !is.na(variants$ID)
            if (any(as.character(v$ID[known])!=variants$ID[known]))
                stop('Native LD variant IDs or order do not match BIM')
            known <- !is.na(v$CHR) & !is.na(variants$CHR)
            chr <- sub('^chr','',as.character(v$CHR),ignore.case=TRUE)
            if (any(chr[known]!=variants$CHR[known]))
                stop('Native LD chromosomes do not match BIM')
            known <- !is.na(v$POS) & !is.na(variants$POS)
            base <- x$metadata$variants$position_base
            pos <- v$POS + (1L-base)
            if (any(pos[known]!=variants$POS[known]))
                stop('Native LD positions do not match BIM')
            native_build <- x$metadata$variants$genome_build
            if (!is.na(build) && nzchar(build) && !is.na(native_build) && native_build!=build)
                stop('Native LD genome build differs from population blocks')
        }
    } else {
        if (length(dim(x))!=2L || any(dim(x)!=c(p,p)))
            stop('LD dimensions do not match selected SNPs')
        dn <- dimnames(x)
        known <- !is.na(variants$ID)
        if ((!is.null(dn[[1]]) && any(as.character(dn[[1]])[known]!=variants$ID[known])) ||
            (!is.null(dn[[2]]) && any(as.character(dn[[2]])[known]!=variants$ID[known])))
            stop('LD names do not match BIM')
    }
    invisible(TRUE)
}

# Find block ends in a matrix LD representation.
matrix_block_ends.ld=function(x) {
    p=nrow(x); reach=seq_len(p)
    if(inherits(x,"sparseMatrix")) {
        upper=inherits(x,"dsCMatrix") && x@uplo=="U"
        for(j in seq_len(p)) {
            a=x@p[j]+1L; z=x@p[j+1L]
            if(a>z) next
            ii=seq.int(a,z); ii=ii[x@x[ii]!=0]
            if(!length(ii)) next
            rows=x@i[ii]+1L
            if(upper) {
                rows=rows[rows<j]
                if(length(rows)) reach[rows]=pmax(reach[rows],j)
            } else {
                rows=rows[rows>j]
                if(length(rows)) reach[j]=max(reach[j],rows)
            }
        }
    } else if(p>1L) {
        for(j in seq_len(p-1L)) {
            rows=seq.int(j+1L,p); nonzero=which(x[rows,j]!=0)
            if(length(nonzero)) reach[j]=rows[tail(nonzero,1L)]
        }
    }
    running=cummax(reach)
    if(p==1L) return(1L)
    as.integer(c(which(running[-p]==seq_len(p-1L)),p))
}
# Extract block ends from native LD storage.
native_block_ends.ld=function(x) {
    ends=integer()
    for(block in x$blocks) {
        q=block$size;reach=seq_len(q)
        for(j in seq_len(q)) {
            first=block$indptr[j]+1L; last=block$indptr[j+1L]
            while(last>=first && block$data[last]==0) last=last-1L
            if(last>=first) {
                row=if(block$layout=="interval_triangular") j+last-block$indptr[j] else block$row_index[last]+1L
                reach[j]=max(reach[j],row)
            }
        }
        e=which(cummax(reach)==seq_len(q))
        ends=c(ends,as.integer(block$global_start+e))
    }
    ends
}
# Construct SNP index blocks from block end positions.
ld_blocks_from_ends.ld=function(p,ends) {
    starts=c(1L,head(ends,-1L)+1L); sizes=ends-starts+1L
    blocks=lapply(seq_along(ends),function(i)seq.int(starts[i],ends[i]))
    list(p=p,blocks=blocks,block_id=rep.int(seq_along(blocks),sizes),
         ranges=cbind(start=starts,end=ends))
}

# Find independent joint blocks across population LD matrices.
joint_blocks.ld=function(LD) {
    if (!is.list(LD) | length(LD)==0L | inherits(LD,"native_ld")) {
        stop("LD must be a non-empty list of population-specific LD objects")
    }

    valid_integer=function(x,minimum) {
        is.numeric(x) && length(x)==1L && is.finite(x) &&
            x>=minimum && x<=.Machine$integer.max && x==floor(x)
    }

    p=NULL
    joint_ends=NULL

    for (r in seq_along(LD)) {
        population=LD[[r]]

        if (is.matrix(population) || inherits(population,"sparseMatrix")) {
            matrix_ends=matrix_block_ends.ld(population)
            matrix_starts=c(0L,head(matrix_ends,-1L))
            population=list(p=nrow(population),blocks=lapply(seq_along(matrix_ends),function(i)
                list(size=matrix_ends[i]-matrix_starts[i],global_start=matrix_starts[i])))
        } else if(inherits(population,"native_ld")) {
            native_ends=native_block_ends.ld(population)
            native_starts=c(0L,head(native_ends,-1L))
            population=list(p=population$p,blocks=lapply(seq_along(native_ends),function(i)
                list(size=native_ends[i]-native_starts[i],global_start=native_starts[i])))
        }
        if (!is.list(population) || !valid_integer(population$p,1)) {
            stop("LD[[",r,"]] must have a positive integer p")
        }

        if (is.null(p)) {
            p=as.integer(population$p)
        } else if (population$p!=p) {
            stop("All populations must have the same p and SNP order")
        }

        if (!is.list(population$blocks) || length(population$blocks)==0L) {
            stop("LD[[",r,"]] must contain a non-empty blocks list")
        }

        sizes=numeric(length(population$blocks))
        starts=numeric(length(population$blocks))

        for (b in seq_along(population$blocks)) {
            block=population$blocks[[b]]

            if (!is.list(block) || !valid_integer(block$size,1) ||
                !valid_integer(block$global_start,0)) {
                stop("LD[[",r,"]]$blocks[[",b,
                     "]] must have integer size>0 and global_start>=0")
            }

            sizes[b]=block$size
            starts[b]=block$global_start
        }

        ends=cumsum(sizes)
        expected_starts=c(0,head(ends,-1L))

        if (sum(sizes)!=p || any(starts!=expected_starts)) {
            stop("LD[[",r,
                 "]] blocks must form an ordered contiguous partition of 1:p")
        }

        ends=as.integer(ends)

        if (r==1L) {
            joint_ends=ends
        } else {
            joint_ends=intersect(joint_ends,ends)
        }
    }

    ld_blocks_from_ends.ld(p,sort(joint_ends))
}


# Validate and extract the partition from prepared LD.
.rssx_prepared_partition <- function(x,p=NULL,variant_ids=NULL,population_names=NULL) {
    if (!inherits(x,'prepared_ld') || !is.list(x$LD) || !length(x$LD))
        stop("LD must be returned by prepare_ld_blocks(); use method='none' for one full LD block")
    if (!is.character(x$method) || length(x$method)!=1L || is.na(x$method) ||
        !x$method %in% c('none','joint','universal')) stop('Invalid prepared LD method')
    z <- x$partition
    if (!is.list(z) || length(z$p)!=1L || !is.numeric(z$p) || !is.finite(z$p) ||
        z$p<1 || z$p!=floor(z$p) || (!is.null(p) && z$p!=p)) stop('Prepared LD dimensions differ')
    q <- as.integer(z$p);ranges <- z$ranges
    if (!is.matrix(ranges) || ncol(ranges)!=2L || !nrow(ranges) || !is.numeric(ranges) ||
        any(!is.finite(ranges)) || any(ranges!=floor(ranges)) ||
        !identical(colnames(ranges),c('start','end'))) stop('Invalid prepared block ranges')
    ends <- as.integer(ranges[,'end']);starts <- c(1L,head(ends,-1L)+1L)
    indices <- unlist(z$blocks,use.names=FALSE)
    if (!is.numeric(indices) || any(!is.finite(indices)) || any(indices!=floor(indices)) ||
        !is.numeric(z$block_id) || any(!is.finite(z$block_id)) || any(z$block_id!=floor(z$block_id)))
        stop('Prepared block indices must be finite integers')
    if (any(ranges[,'start']!=starts) || any(ends<starts) || tail(ends,1L)!=q ||
        length(z$blocks)!=length(ends) || !is.list(z$blocks) ||
        !identical(as.integer(unlist(z$blocks,use.names=FALSE)),seq_len(q)) ||
        !identical(as.integer(lengths(z$blocks)),ends-starts+1L) ||
        !identical(as.integer(z$block_id),rep.int(seq_along(ends),ends-starts+1L)))
        stop('Prepared blocks must cover 1:p exactly once in order')
    if (x$method=='none' && length(ends)!=1L) stop("method='none' requires one prepared block")
    if (!is.data.frame(x$variants) || nrow(x$variants)!=q || !'ID' %in% names(x$variants))
        stop('Invalid prepared variant records')
    known <- !is.na(x$variants$ID)
    if (any(!nzchar(trimws(x$variants$ID[known]))) || anyDuplicated(x$variants$ID[known]))
        stop('Prepared variant IDs must be unique and nonempty when known')
    if (!is.null(variant_ids) && any(as.character(variant_ids[known])!=x$variants$ID[known]))
        stop('Bhat SNP order differs from prepared LD')
    if (!is.null(population_names) && !is.null(names(x$LD)) &&
        !identical(as.character(population_names),names(x$LD)))
        stop('Bhat population order differs from prepared LD')
    z
}

# Convert LD to the requested storage representation.
.rssx_convert_ld <- function(x,output='preserve') {
    if (output=='native' && inherits(x,'native_ld')) return(x)
    if (output=='preserve' && inherits(x,'native_ld')) return(x)
    if (output=='dense')return(if(inherits(x,'native_ld'))materialize_ld(x) else as.matrix(x))
    if (inherits(x,'native_ld')) {
        # Convert directly to symmetric CSC, without a full dense allocation.
        cols <- lapply(seq_len(x$p),function(j) {
            a <- ld_column(x,j);keep <- which(a$value!=0)
            list(row=a$row[keep],value=a$value[keep])
        })
        rows <- unlist(lapply(cols,`[[`,'row'),use.names=FALSE)
        values <- unlist(lapply(cols,`[[`,'value'),use.names=FALSE)
        j <- rep.int(seq_len(x$p),vapply(cols,function(a)length(a$row),integer(1)))
        z <- Matrix::sparseMatrix(i=c(seq_len(x$p),rows),j=c(seq_len(x$p),j),
              x=c(rep(1,x$p),values),dims=c(x$p,x$p))
        x <- Matrix::forceSymmetric(z,uplo='L')
    }
    if (output=='native')return(compress_ld(if(inherits(x,'Matrix')).rssx_convert_ld(x,'sparse') else x))
    if (output=='sparse') {
        if (!inherits(x,'Matrix'))x <- Matrix::Matrix(x,sparse=TRUE)
        if (!inherits(x,'dgCMatrix') && !inherits(x,'dsCMatrix'))
            x <- methods::as(methods::as(methods::as(x,'dMatrix'),'generalMatrix'),'CsparseMatrix')
        return(x)
    }
    if (inherits(x,'Matrix') && !inherits(x,'sparseMatrix'))x <- as.matrix(x)
    if (inherits(x,'sparseMatrix') && !inherits(x,'dgCMatrix') && !inherits(x,'dsCMatrix'))
        x <- methods::as(methods::as(methods::as(x,'dMatrix'),'generalMatrix'),'CsparseMatrix')
    x
}

# Construct a prepared LD object and its partition metadata.
.rssx_make_prepared <- function(LD,partition,variants,method,...) {
    ans <- structure(c(list(LD=LD,partition=partition,variants=variants,method=method),list(...)),class='prepared_ld')
    .rssx_prepared_partition(ans)
    ans
}

# Check variant records across populations.
.rssx_check_population_records <- function(LD,p) {
    common <- list(ID=rep(NA_character_,p),CHR=rep(NA_character_,p),POS=rep(NA_real_,p),
                   A1=rep(NA_character_,p),A0=rep(NA_character_,p))
    build <- NA_character_
    for(x in LD)if(inherits(x,'native_ld')&&!is.null(x$variants)) {
        v <- x$variants
        v$CHR <- sub('^chr','',as.character(v$CHR),ignore.case=TRUE)
        v$POS <- v$POS+1L-x$metadata$variants$position_base
        for(key in names(common)) {
            known <- !is.na(v[[key]])
            both <- known & !is.na(common[[key]])
            if(any(v[[key]][both]!=common[[key]][both]))
                stop('Native population variant records differ: ',key)
            common[[key]][known] <- v[[key]][known]
        }
        b <- x$metadata$variants$genome_build
        if(!is.na(b)&&nzchar(b)) {
            if(!is.na(build)&&b!=build)stop('Native population genome builds differ')
            build <- b
        }
    }
    pair <- !is.na(common$A1)&!is.na(common$A0)
    if(any(common$A1[pair]==common$A0[pair]))stop('Native population dosage/other alleles are inconsistent')
    invisible(TRUE)
}

#' Prepare population-specific LD for mr.mash.rssx
#'
#' @param ld_results Population LD matrices, native LD objects, or block-result
#'   wrappers returned by `berisa_pickrell_block_ld()`.
#' @param bim Optional BIM path or data frame with `CHR`, `POS`, and `ID`.
#' @param method Use joint blocks, universal consensus blocks, or one full block.
#' @param max_cut_width Maximum universal consensus window width in base pairs.
#' @param raw_LD Optional raw LD matrices used for universal projection.
#' @param output Optional `dense`, `sparse`, or `native` output representation.
#' @return A `prepared_ld` object containing LD and the fitting partition.
#' @md
#' @export
prepare_ld_blocks <- function(ld_results,bim=NULL,method=c('joint','universal','none'),
                              max_cut_width=2000,raw_LD=NULL,output=NULL) {
    method <- match.arg(method)
    output <- if(is.null(output)) {if(method=='universal')'dense' else 'preserve'} else
        match.arg(output,c('dense','sparse','native'))
    if (inherits(ld_results,'prepared_ld')) stop('LD is already prepared; supply the original LD to prepare again')
    is_ld <- function(x)is.matrix(x)||inherits(x,'Matrix')||inherits(x,'native_ld')
    if(is_ld(ld_results))ld_results <- list(ld_results)
    if(!is.list(ld_results)||!length(ld_results))
        stop('ld_results must contain one LD matrix or block-result wrapper per population')
    if(!is.null(names(ld_results)) && (anyNA(names(ld_results)) ||
        any(!nzchar(trimws(names(ld_results)))) || anyDuplicated(names(ld_results))))
        stop('Population names must be unique and nonempty')
    if(length(max_cut_width)!=1L||!is.numeric(max_cut_width)||!is.finite(max_cut_width)||max_cut_width<0)
        stop('Invalid max_cut_width')
    has_results <- all(vapply(ld_results,function(x)is.list(x)&&!inherits(x,'native_ld')&&
        is.list(x$LD)&&length(x$LD)==1L,TRUE))
    if(!has_results&&!all(vapply(ld_results,is_ld,TRUE)))stop('Do not mix raw LD matrices with population result wrappers')
    old <- if(has_results)lapply(ld_results,function(x)x$LD[[1L]]) else ld_results
    names(old) <- names(ld_results);R <- length(old)
    dimensions <- vapply(old,function(x)if(inherits(x,'native_ld'))x$p else nrow(x),numeric(1))
    if(any(!is.finite(dimensions))||any(dimensions<1)||length(unique(dimensions))!=1L)
        stop('All populations must have the same positive LD dimension')
    p <- as.integer(dimensions[1L])
    if(has_results) {
        ref <- ld_results[[1]]$variants
        if(!is.data.frame(ref)||nrow(ref)!=p||!all(c('CHR','POS','ID')%in%names(ref)))
            stop('Population block results need ordered CHR, POS and ID variant records')
        ids <- as.character(ref$ID)
        if(anyNA(ids)||any(!nzchar(trimws(ids)))||anyDuplicated(ids))stop('Selected variant IDs must be unique and nonempty')
        for(x in ld_results) {
            if(!identical(x$variants,ref))stop('Population variant IDs, order or coordinates differ')
            if(!is.list(x$blocks)||any(lengths(x$blocks)==0L)||
                !identical(unlist(x$blocks,use.names=FALSE),seq_len(p)))
                stop('Each population needs a contiguous block partition covering 1:p')
        }
        variants <- .rssx_bim(ref)
        builds <- vapply(ld_results,function(x)if(is.null(x$build))'' else as.character(x$build),character(1))
        if(length(unique(builds))!=1L)stop('Genome builds differ across populations')
    } else {
        ids <- rep(NA_character_,p)
        for(x in old) {
            v <- if(inherits(x,'native_ld'))x$variants$ID else if(!is.null(rownames(x)))rownames(x) else colnames(x)
            if(is.null(v))next
            if(length(v)!=p)stop('LD variant record dimensions differ')
            v <- as.character(v);known <- !is.na(v)
            if(any(known & !is.na(ids) & v!=ids))stop('Population SNP identities or order differ')
            ids[known] <- v[known]
        }
        known <- !is.na(ids)
        if(any(!nzchar(trimws(ids[known])))||anyDuplicated(ids[known]))stop('Selected variant IDs must be unique and nonempty')
        variants <- data.frame(CHR=rep(NA_character_,p),ID=ids,POS=rep(NA_real_,p))
        if(method=='universal' && is.null(bim))for(x in old)if(inherits(x,'native_ld') && !is.null(x$variants)) {
            v=x$variants;chr=sub('^chr','',as.character(v$CHR),ignore.case=TRUE)
            base=x$metadata$variants$position_base;if(is.null(base))base=1L
            pos=v$POS+(1L-base)
            known=!is.na(chr);conflict=known & !is.na(variants$CHR) & chr!=variants$CHR
            if(any(conflict))stop('Population SNP chromosomes differ')
            variants$CHR[known]=chr[known]
            known=!is.na(pos);conflict=known & !is.na(variants$POS) & pos!=variants$POS
            if(any(conflict))stop('Population SNP positions differ')
            variants$POS[known]=pos[known]
        }
        builds <- rep('',R)
    }
    if(!is.null(bim)) {
        b <- .rssx_bim(bim)
        if(anyNA(ids)) {
            if(nrow(b)!=p)stop('Anonymous LD requires a BIM already subset and ordered to its SNPs')
            known <- !is.na(ids)
            if(any(ids[known]!=b$ID[known]))stop('LD variant order differs from BIM')
            selected <- b
        } else {
            idx <- match(ids,b$ID)
            if(anyNA(idx))stop('Selected variant IDs are missing from BIM')
            selected <- b[idx,,drop=FALSE];rownames(selected) <- NULL
        }
        if(has_results && (!identical(selected$CHR,variants$CHR)||!identical(selected$POS,variants$POS)))
            stop('BIM coordinates differ from LD')
        variants <- selected
    }
    if(method=='universal') {
        if(anyNA(variants$CHR) || anyNA(variants$POS))
            stop('Universal preparation requires CHR and POS for every SNP; supply ordered SNP records in bim')
        variants=.rssx_bim(variants)
    }
    if(has_results || method=='universal') {
        if(anyDuplicated(rle(variants$CHR)$values))stop('Chromosomes must be contiguous')
        for(ch in unique(variants$CHR))if(is.unsorted(variants$POS[variants$CHR==ch]))
            stop('Positions must be sorted within chromosomes')
    }
    if(method!='universal'&&!is.null(raw_LD))stop('raw_LD is only used for universal blocks')
    if(!is.null(raw_LD)&&(!is.list(raw_LD)||length(raw_LD)!=R))stop('raw_LD must have one matrix per population')
    if(!is.null(raw_LD)&&!is.null(names(raw_LD))&&!is.null(names(old))&&!identical(names(raw_LD),names(old)))
        stop('raw_LD population names or order differ')
    source_LD <- if(is.null(raw_LD))old else raw_LD
    for(r in seq_len(R)) {
        .rssx_check_block_ld(source_LD[[r]],variants,builds[1L])
        if(!is.null(attr(source_LD[[r]],'rssx_working_lambda',exact=TRUE)))
            stop('Prepare raw LD, and pass lambda to the model separately')
    }
    .rssx_check_population_records(source_LD,p)
    if(method!='universal') {
        result <- lapply(source_LD,.rssx_convert_ld,output=output)
        partition <- if(method=='joint')joint_blocks.ld(result) else ld_blocks_from_ends.ld(p,p)
        return(.rssx_make_prepared(result,partition,variants,method))
    }
    population_ends=if(has_results)lapply(ld_results,function(x)
        vapply(x$blocks,function(ii)tail(ii,1L),integer(1))) else
        lapply(old,function(x)as.integer(joint_blocks.ld(list(.rssx_convert_ld(x,'preserve')))$ranges[,'end']))
    if(has_results)for(x in ld_results)for(ii in x$blocks)
        if(length(unique(variants$CHR[ii]))!=1L)stop('Population block crosses chromosomes')
    cuts_all <- list();blocks <- list()
    for(ch in unique(variants$CHR)) {
        vi <- which(variants$CHR==ch);positions=variants$POS[vi]
        gaps=if(length(vi)>1L)(head(positions,-1L)+tail(positions,-1L))/2 else numeric()
        local_population_ends=lapply(population_ends,function(en) {
            en=en[en>=vi[1L] & en<tail(vi,1L)]
            en-vi[1L]+1L
        })
        boundaries=lapply(local_population_ends,function(en)gaps[en])
        common_ends=Reduce(intersect,local_population_ends)
        input_ends=sort(unique(unlist(local_population_ends,use.names=FALSE)))
        cuts <- .rssx_consensus_cuts(boundaries,max_cut_width)
        if(nrow(cuts)) {
            cuts$CHR <- ch;cuts$midpoint <- (cuts$start+cuts$end)/2
            local_end=vapply(seq_len(nrow(cuts)),function(i) {
                eligible=which(gaps>=cuts$start[i] & gaps<=cuts$end[i])
                distance=abs(gaps[eligible]-cuts$midpoint[i])
                nearest=eligible[distance==min(distance)]
                shared=intersect(nearest,common_ends)
                supplied=intersect(nearest,input_ends)
                if(length(shared))min(shared) else if(length(supplied))min(supplied) else min(nearest)
            },integer(1))
            cuts$boundary=gaps[local_end];cuts$after_snp=vi[local_end]
            cuts$snps_in_cut <- vapply(seq_len(nrow(cuts)),function(i)
                sum(positions>=cuts$start[i]&positions<=cuts$end[i]),integer(1))
            cuts_all[[length(cuts_all)+1L]] <- cuts
        }
        local_ends=c(if(nrow(cuts))cuts$after_snp else integer(),tail(vi,1L))
        starts=c(vi[1L],head(local_ends,-1L)+1L)
        blocks=c(blocks,Map(seq.int,as.integer(starts),as.integer(local_ends)))
    }
    cuts <- if(length(cuts_all))do.call(rbind,cuts_all) else
        data.frame(start=numeric(),end=numeric(),width=numeric(),CHR=character(),midpoint=numeric(),boundary=numeric(),after_snp=integer(),snps_in_cut=integer())
    rownames(cuts) <- NULL
    if(any(cuts$snps_in_cut>0L))warning('Selected SNPs lie in consensus windows; all SNPs are retained and cuts are placed between adjacent SNPs.',call.=FALSE)
    result <- lapply(source_LD,function(x) {
        if(inherits(x,'native_ld'))x <- if(output=='dense')materialize_ld(x) else .rssx_convert_ld(x,'sparse')
        if(output=='dense') {
            z <- matrix(0,p,p)
            for(bb in blocks)z[bb,bb] <- as.matrix(x[bb,bb,drop=FALSE])
        } else z <- Matrix::bdiag(lapply(blocks,function(bb)Matrix::Matrix(x[bb,bb,drop=FALSE],sparse=TRUE)))
        dimnames(z) <- list(variants$ID,variants$ID)
        .rssx_convert_ld(z,output)
    })
    names(result) <- names(old)
    ends <- vapply(blocks,function(z)tail(z,1L),integer(1))
    .rssx_make_prepared(result,ld_blocks_from_ends.ld(p,ends),variants,method,
        cuts=cuts,max_cut_width=max_cut_width,
        interval_source='SNP-gap midpoints between input population LD blocks',
        boundary_mapping='nearest gap inside consensus window; ties prefer shared, input, then leftmost boundaries',
        ld_source=if(!is.null(raw_LD))'raw LD' else if(has_results)'population-blocked LD' else 'input LD',
        note='Final universal blocks are used directly. Cross-block LD is zero; retained internal zeros do not trigger further refinement.')
}
