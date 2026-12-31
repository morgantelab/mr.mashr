# Native LD representation, conversion, and metadata.

# Validate and normalize population-specific LD shrinkage.
.native_ld_lambda = function(lambda, R=1L, population_names=NULL) {
    if (!is.numeric(lambda) || is.complex(lambda) || !is.null(dim(lambda)) ||
        !(length(lambda) %in% c(1L,R)) || any(!is.finite(lambda)) ||
        any(lambda<0 | lambda>=1)) stop('lambda must be numeric in [0,1), scalar or one per population')
    if (length(lambda)>1L && !is.null(names(lambda))) {
        if (is.null(population_names) || anyDuplicated(names(lambda)) ||
            !setequal(names(lambda),population_names)) stop('Named lambda must match population names')
        lambda=lambda[population_names]
    }
    rep_len(as.double(lambda),R)
}

# Identify missing or blank metadata.
.native_ld_blank = function(x) {
    is.null(x) || !length(x) || anyNA(x) || (is.character(x) && any(!nzchar(trimws(x))))
}

# Normalize variant records for native LD.
.native_ld_variant_records = function(variants,p,ids=NULL) {
    if (is.null(variants)) variants=data.frame(ID=if(is.null(ids)) rep(NA_character_,p) else ids)
    if (!is.data.frame(variants) || nrow(variants)!=p) stop('variants must be a data.frame with one ordered row per SNP')
    aliases=c(contig='CHR',position='POS',id='ID',dosage_allele='A1',other_allele='A0')
    for (a in names(aliases)) if (a %in% names(variants) && !aliases[[a]] %in% names(variants))
        names(variants)[names(variants)==a]=aliases[[a]]
    for (key in c('CHR','POS','ID','A1','A0')) if (!key %in% names(variants))
        variants[[key]]=if(key=='POS') rep(NA_real_,p) else rep(NA_character_,p)
    for (key in c('CHR','ID','A1','A0','REF','ALT')) if(key %in% names(variants))
        variants[[key]]=as.character(variants[[key]])
    if ('global_index' %in% names(variants) &&
        !identical(as.double(variants$global_index),as.double(seq_len(p)-1L)))
        stop('variants$global_index must be ordered zero-based indices')
    if (!is.numeric(variants$POS) || any(!is.na(variants$POS) &
        (!is.finite(variants$POS) | variants$POS<0 | variants$POS!=floor(variants$POS))))
        stop('Variant positions must be nonnegative integers or NA')
    known=which(!is.na(variants$ID))
    if (any(!nzchar(trimws(variants$ID[known]))) || anyDuplicated(variants$ID[known]))
        stop('Known variant IDs must be nonempty and unique')
    if (!is.null(ids) && !.native_ld_blank(variants$ID) && !identical(variants$ID,ids))
        stop('Variant ID order differs from LD dimnames')
    known=which(!is.na(variants$A1) & !is.na(variants$A0))
    if(any(variants$A1[known]==variants$A0[known])) stop('Dosage and other alleles must differ')
    if ('AF' %in% names(variants) && (!is.numeric(variants$AF) ||
        any(!is.na(variants$AF) & (!is.finite(variants$AF) | variants$AF<0 | variants$AF>1))))
        stop('AF must contain frequencies in [0,1] or NA')
    rownames(variants)=NULL
    variants
}

# Remove redundant fields from a native LD object.
.native_ld_drop_redundant = function(LD,drop_value_names=TRUE) {
    LD[c('format_version','format_name','cross_block_ld')]=NULL
    LD$variant_count=NULL
    LD$cross_block_assumption=NULL
    LD$parents=NULL
    LD$block_table=NULL
    LD$metadata$storage=NULL
    LD$metadata$representation[c('byte_order','missing_value_policy','external_arrays')]=NULL
    LD$metadata$provenance[c('creating_software','creating_software_version')]=NULL
    LD$variants$global_index=NULL
    names(LD$blocks)=NULL
    for(b in seq_along(LD$blocks)) {
        LD$blocks[[b]]$name=NULL
        LD$blocks[[b]]$parent=NULL
        LD$blocks[[b]]$storage=NULL
        if(drop_value_names) names(LD$blocks[[b]]$data)=NULL
    }
    LD
}

# Assemble metadata for a native LD object.
.native_ld_metadata = function(LD,variants,metadata,input_class,normalization,require_metadata) {
    if (!is.list(metadata) || (length(metadata) && (is.null(names(metadata)) ||
        anyDuplicated(names(metadata)) || any(!nzchar(names(metadata)))))) stop('metadata must be a named list')
    LD$variants=variants
    representation=list(matrix_kind='correlation',index_base=0L,
        stored_triangle='lower_strict',diagonal='implicit_unit',value_type='float64',
        index_type='int32',offset_type=if(all(vapply(LD$blocks,function(b)is.integer(b$indptr),TRUE))) 'int32' else 'float64_exact_integer')
    variant_meta=list(genome_build=NA_character_,position_base=1L,contig_naming=NA_character_,
        biallelic_only=TRUE,dosage_allele_column='A1',other_allele_column='A0')
    provenance=list(reference_panel=NA_character_,reference_panel_version=NA_character_,
        ancestry=NA_character_,sample_size=NA_integer_,ld_estimator=NA_character_,
        genotype_coding=NA_character_,genotype_standardization=NA_character_,filters=NA_character_,
        sparsification='none',block_construction='exact_contiguous_zero_boundaries',
        symmetry_repair=normalization$symmetry_repair,
        diagonal_normalization=normalization$diagonal_normalization,
        positive_semidefinite_repair=NA_character_,input_class=input_class)
    # Discard retired descriptive fields supplied by an older saved record.
    metadata$representation[c('byte_order','missing_value_policy','external_arrays')]=NULL
    metadata$provenance[c('creating_software','creating_software_version')]=NULL
    if (!is.null(metadata$representation)) {
        for(k in names(metadata$representation)) if(!identical(metadata$representation[[k]],representation[[k]]))
            stop('Representation metadata is derived and cannot be overridden: ',k)
    }
    for (k in c('variants','provenance')) if(!is.null(metadata[[k]]) && !is.list(metadata[[k]]))
        stop('metadata$',k,' must be a list')
    if(!is.null(metadata$variants)) variant_meta=utils::modifyList(variant_meta,metadata$variants,keep.null=TRUE)
    if(!is.null(metadata$provenance)) provenance=utils::modifyList(provenance,metadata$provenance,keep.null=TRUE)
    provenance$input_class=input_class
    provenance$block_construction='exact_contiguous_zero_boundaries'
    provenance$symmetry_repair=normalization$symmetry_repair
    provenance$diagonal_normalization=normalization$diagonal_normalization
    LD$metadata=metadata
    LD$metadata$representation=representation
    LD$metadata$variants=variant_meta
    LD$metadata$provenance=provenance
    LD$metadata$normalization=normalization
    LD=.native_ld_drop_redundant(LD,drop_value_names=FALSE)
    LD$metadata_complete=.native_ld_complete(LD)
    validate_ld.native(LD,require_metadata=require_metadata)
    LD
}

# Check whether native LD metadata are complete.
.native_ld_complete = function(LD) {
    v=LD$variants; m=LD$metadata
    if(is.null(v) || is.null(m)) return(FALSE)
    all(vapply(v[c('CHR','POS','ID','A1','A0')],function(z)!.native_ld_blank(z),TRUE)) &&
        all(vapply(m$variants[c('genome_build','position_base','contig_naming','biallelic_only')],
                   function(z)!.native_ld_blank(z),TRUE)) &&
        all(vapply(m$provenance[c('reference_panel','reference_panel_version','ancestry','sample_size',
            'ld_estimator','genotype_coding','genotype_standardization','filters','sparsification',
            'block_construction','symmetry_repair','positive_semidefinite_repair')],function(z)!.native_ld_blank(z),TRUE))
}

#' Convert an LD correlation matrix to native storage
#'
#' @param LD A dense or sparse symmetric correlation matrix.
#' @param keep_names Retain names on stored values.
#' @param variants Optional ordered SNP metadata data frame.
#' @param metadata Optional named metadata list.
#' @param require_metadata Require complete metadata.
#' @param symmetry_tol,diagonal_tol,correlation_tol Validation tolerances.
#' @return A `native_ld` object.
#' @md
#' @export
compress_ld = function(LD,keep_names=FALSE,variants=NULL,metadata=list(),
                            require_metadata=FALSE,symmetry_tol=0,diagonal_tol=0,
                            correlation_tol=1e-12) {
    flag=function(x)is.logical(x)&&length(x)==1L&&!is.na(x)
    if(!flag(keep_names)||!flag(require_metadata)) stop('keep_names and require_metadata must be TRUE or FALSE')
    for(tol in list(symmetry_tol,diagonal_tol,correlation_tol)) if(!is.numeric(tol)||length(tol)!=1L||
        !is.finite(tol)||tol<0) stop('Tolerances must be finite nonnegative scalars')
    sparse=inherits(LD,'dgCMatrix') || inherits(LD,'dsCMatrix')
    if(!sparse && (!is.matrix(LD)||!is.numeric(LD)||is.complex(LD)))
        stop('LD must be a real dense matrix, dgCMatrix or dsCMatrix')
    if(nrow(LD)<1L||ncol(LD)!=nrow(LD)) stop('LD must be nonempty and square')
    p=nrow(LD); input_class=class(LD)[1L]
    rn=rownames(LD); cn=colnames(LD)
    if(!is.null(rn)&&!is.null(cn)&&!identical(rn,cn)) stop('LD row and column variant names must agree')
    variants=.native_ld_variant_records(variants,p,if(is.null(rn)) cn else rn)
    symmetry_repair='none'; diagonal_normalization='none'
    if(sparse) {
        if(!requireNamespace('Matrix',quietly=TRUE)) stop('Install Matrix for sparse compression')
        methods::validObject(LD)
        # A symmetric sparse matrix may store either triangle; conversion expands
        # only sparse entries, never a dense matrix.
        if(inherits(LD,'dsCMatrix')) LD=methods::as(LD,'generalMatrix')
        LD=Matrix::drop0(LD)
        if(any(!is.finite(LD@x))) stop('LD contains non-finite values')
        outside=which(abs(LD@x)>1+correlation_tol)
        if(length(outside) && any(LD@i[outside]+1L!=findInterval(outside-1L,LD@p)))
            stop('LD correlations must be within [-1,1]')
        diagonal=Matrix::diag(LD)
        if(any(abs(diagonal-1)>diagonal_tol)) stop('LD diagonal must be 1 within diagonal_tol')
        tr=Matrix::t(LD)
        same=identical(LD@p,tr@p)&&identical(LD@i,tr@i)&&identical(LD@x,tr@x)
        if(!same) {
            delta=LD-tr
            if(any(abs(delta@x)>symmetry_tol)) stop('LD is not symmetric within symmetry_tol')
            LD=(LD+tr)*0.5
            symmetry_repair='arithmetic_mean_of_triangles'
        }
        if(any(diagonal!=1)) {Matrix::diag(LD)=1;diagonal_normalization='accepted_diagonal_set_to_one'}
        LD=Matrix::drop0(LD)
        read_column=function(j) {
            a=LD@p[j]+1L; z=LD@p[j+1L]
            if(a>z) return(list(row=integer(0),value=numeric(0)))
            ix=seq.int(a,z); ix=ix[LD@i[ix]>=j & LD@x[ix]!=0]
            list(row=LD@i[ix]+1L,value=LD@x[ix])
        }
    } else {
        diagonal=diag(LD)
        if(any(!is.finite(diagonal))) stop('LD contains non-finite values')
        if(any(abs(diagonal-1)>diagonal_tol)) stop('LD diagonal must be 1 within diagonal_tol')
        if(any(diagonal!=1)) diagonal_normalization='accepted_diagonal_set_to_one'
        # Validate before allocation. Accepted asymmetry is normalized in each
        # column reader, avoiding a full transpose or repaired dense copy.
        if(p>1L) for(j in seq_len(p-1L)) {
            rows=seq.int(j+1L,p); lo=LD[rows,j]; up=LD[j,rows]
            if(any(!is.finite(lo))||any(!is.finite(up))) stop('LD contains non-finite values')
            if(any(abs(lo)>1+correlation_tol)||any(abs(up)>1+correlation_tol)) stop('LD correlations must be within [-1,1]')
            if(any(abs(lo-up)>symmetry_tol)) stop('LD is not symmetric within symmetry_tol')
            if(any(lo!=up)) symmetry_repair='arithmetic_mean_of_triangles'
        }
        read_column=function(j) {
            if(j==p) return(list(row=integer(0),value=numeric(0)))
            rows=seq.int(j+1L,p); value=LD[rows,j]
            if(symmetry_repair!='none') value=value*0.5+LD[j,rows]*0.5
            nz=which(value!=0)
            list(row=rows[nz],value=unname(value[nz]))
        }
    }
    last_row=seq_len(p); nnz=integer(p)
    for(j in seq_len(p)) {
        col=read_column(j);nnz[j]=length(col$row)
        if(nnz[j]) last_row[j]=tail(col$row,1L)
    }
    ends=integer(p);n_blocks=0L;furthest=0L
    for(j in seq_len(p)) {
        furthest=max(furthest,last_row[j])
        if(furthest<=j) {n_blocks=n_blocks+1L;ends[n_blocks]=j}
    }
    ends=ends[seq_len(n_blocks)];starts=c(1L,head(ends,-1L)+1L)
    blocks=vector('list',n_blocks);block_id=local_index=integer(p)
    for(b in seq_len(n_blocks)) {
        first=starts[b];last=ends[b];idx=seq.int(first,last);q=length(idx)
        interval_counts=last_row[idx]-idx;m_nz=sum(nnz[idx]);m_interval=sum(interval_counts)
        use_interval=m_nz==0||m_interval<=1.5*m_nz
        counts=if(use_interval) interval_counts else nnz[idx]
        offsets=c(0,cumsum(as.double(counts)));total=tail(offsets,1L)
        data=numeric(total);row_index=if(use_interval) integer(0) else integer(total)
        data_names=NULL
        for(jl in seq_len(q)) {
            if(counts[jl]==0) next
            j=idx[jl];col=read_column(j)
            rows=if(use_interval) seq.int(j+1L,last_row[j]) else col$row
            dest=seq.int(offsets[jl]+1,offsets[jl+1L])
            if(use_interval) data[dest[col$row-j]]=col$value else {
                data[dest]=col$value;row_index[dest]=col$row-first
            }
            if(keep_names) {
                # Match ordinary matrix subsetting's names, including scalar cases.
                nm=if(length(rows)>1L) rn else if(!is.null(rn)&&is.null(cn)) rn else if(is.null(rn)) cn[j] else NULL
                if(!is.null(nm)) {
                    if(is.null(data_names)) data_names=character(total)
                    data_names[dest]=if(length(nm)==p) nm[rows] else nm
                }
            }
        }
        if(!is.null(data_names)) names(data)=data_names
        blocks[[b]]=list(size=q,layout=if(use_interval)'interval_triangular' else 'indexed_triangular',
            data=data,indptr=if(total<=.Machine$integer.max)as.integer(offsets) else offsets,
            row_index=row_index,global_start=first-1L)
        block_id[idx]=b;local_index[idx]=seq_len(q)
    }
    ans=structure(list(p=p,blocks=blocks,block_id=block_id,local_index=local_index),class='native_ld')
    normalization=list(symmetry_tol=symmetry_tol,diagonal_tol=diagonal_tol,correlation_tol=correlation_tol,
        symmetry_repair=symmetry_repair,diagonal_normalization=diagonal_normalization)
    .native_ld_metadata(ans,variants,metadata,input_class,normalization,require_metadata)
}

# Attach variant and provenance metadata to native LD.
annotate_ld.native = function(LD,variants=NULL,metadata=list(),require_metadata=FALSE) {
    validate_ld_storage.native(LD)
    variants=.native_ld_variant_records(variants,LD$p)
    normalization=list(symmetry_tol=0,diagonal_tol=0,correlation_tol=1e-12,
        symmetry_repair='unknown_legacy',diagonal_normalization='unknown_legacy')
    .native_ld_metadata(LD,variants,metadata,'legacy_native_ld',normalization,require_metadata)
}

# Validate a native LD object and optional metadata.
validate_ld.native = function(LD,p=NULL,require_metadata=FALSE) {
    if(!is.logical(require_metadata)||length(require_metadata)!=1L||is.na(require_metadata))
        stop('require_metadata must be TRUE or FALSE')
    validate_ld_storage.native(LD,p)
    lam=attr(LD,'rssx_working_lambda',exact=TRUE)
    if(!is.null(lam)) .native_ld_lambda(lam)
    has_metadata=!is.null(LD$variants)||!is.null(LD$metadata)||!is.null(LD$metadata_complete)
    if(!has_metadata) {
        if(require_metadata) stop('LD has no portable metadata; use annotate_ld.native')
        return(invisible(TRUE))
    }
    required=c('CHR','POS','ID','A1','A0')
    if(!is.data.frame(LD$variants)||!all(required %in% names(LD$variants))) stop('Missing ordered variant records')
    v=.native_ld_variant_records(LD$variants,LD$p)
    m=LD$metadata; rep=m$representation
    expected=list(matrix_kind='correlation',index_base=0L,stored_triangle='lower_strict',
        diagonal='implicit_unit',value_type='float64',index_type='int32')
    if(any(!vapply(names(expected),function(k)identical(rep[[k]],expected[[k]]),TRUE))) stop('Invalid representation metadata')
    offset_type=if(all(vapply(LD$blocks,function(b)is.integer(b$indptr),TRUE)))'int32' else 'float64_exact_integer'
    if(!identical(rep$offset_type,offset_type)) stop('Offset type metadata disagrees with arrays')
    vm=m$variants
    if(!all(c('genome_build','position_base','contig_naming','biallelic_only',
        'dosage_allele_column','other_allele_column') %in% names(vm))) stop('Missing variant metadata fields')
    required_provenance=c('reference_panel','reference_panel_version','ancestry','sample_size','ld_estimator',
        'genotype_coding','genotype_standardization','filters','sparsification','block_construction',
        'symmetry_repair','diagonal_normalization','positive_semidefinite_repair',
        'input_class')
    if(!all(required_provenance %in% names(m$provenance))) stop('Missing provenance fields')
    for(k in setdiff(required_provenance,'sample_size')) {
        z=m$provenance[[k]]
        if(!is.character(z)||length(z)!=1L) stop('Provenance ',k,' must be a character scalar or NA')
    }
    for(k in c('genome_build','contig_naming')) if(!is.character(vm[[k]])||length(vm[[k]])!=1L)
        stop('Variant policy ',k,' must be a character scalar or NA')
    if(!identical(vm$dosage_allele_column,'A1')||!identical(vm$other_allele_column,'A0')||
        !vm$position_base %in% c(0L,1L)||!identical(vm$biallelic_only,TRUE)) stop('Invalid variant metadata policy')
    if(any(v$POS<vm$position_base,na.rm=TRUE)) stop('Variant position violates declared position_base')
    if(!is.null(m$provenance$sample_size) && !all(is.na(m$provenance$sample_size))) {
        n=m$provenance$sample_size
        if(!is.numeric(n)||length(n)!=1L||!is.finite(n)||n<1||n!=floor(n)) stop('Invalid reference sample size')
    }
    tol=m$normalization$correlation_tol
    if(!is.numeric(tol)||length(tol)!=1L||!is.finite(tol)||tol<0) stop('Invalid correlation tolerance')
    for(b in seq_along(LD$blocks)) {
        z=LD$blocks[[b]]
        if(!is.double(z$data)||!is.integer(z$row_index)||any(abs(z$data)>1+tol)) stop('Invalid correlation array type/range')
        if(z$layout=='indexed_triangular'&&any(z$data==0)) stop('Indexed storage must omit zeros')
    }
    complete=.native_ld_complete(LD)
    if(!identical(LD$metadata_complete,complete)) stop('metadata_complete disagrees with metadata')
    if(require_metadata&&!complete) stop('Complete variant identity, alleles, genome build and provenance metadata are required')
    invisible(TRUE)
}

# Check the consistency of native LD storage arrays.
validate_ld_storage.native=function(LD,p=NULL) {
    real_vector=function(x) {
        is.numeric(x) && !is.complex(x) && is.null(dim(x))
    }
    integer_vector=function(x,lower,upper) {
        real_vector(x) && all(is.finite(x)) &&
            all(x>=lower & x<=upper) && all(x==floor(x))
    }
    integer_scalar=function(x,lower,upper) {
        length(x)==1L && integer_vector(x,lower,upper)
    }

    if (!is.list(LD) || !inherits(LD,"native_ld")) {
        stop("Expected a native_ld object")
    }
    if (!integer_scalar(LD$p,1,.Machine$integer.max)) {
        stop("native LD p must be a positive integer")
    }
    if (!is.null(p)) {
        if (!integer_scalar(p,1,.Machine$integer.max) || LD$p!=p) {
            stop("native LD p does not match the number of SNPs")
        }
    }
    p=LD$p
    if (!is.list(LD$blocks) || length(LD$blocks)==0L) {
        stop("native LD must contain a non-empty blocks list")
    }
    n_blocks=length(LD$blocks)
    if (length(LD$block_id)!=p ||
        !integer_vector(LD$block_id,1,n_blocks)) {
        stop("native LD block_id must contain one valid block ID per SNP")
    }
    if (length(LD$local_index)!=p ||
        !integer_vector(LD$local_index,1,p)) {
        stop("native LD local_index must contain one valid local index per SNP")
    }

    expected_start=0
    for (b in seq_along(LD$blocks)) {
        block=LD$blocks[[b]]
        fail=function(message) stop("native LD block ",b,": ",message,call.=FALSE)
        if (!is.list(block) || !integer_scalar(block$size,1,p) ||
            !integer_scalar(block$global_start,0,p-1)) {
            fail("size and global_start must be valid integers")
        }
        q=block$size
        if (block$global_start!=expected_start || expected_start+q>p) {
            fail("blocks must form an ordered contiguous partition of 1:p")
        }
        if (!is.character(block$layout) || length(block$layout)!=1L ||
            is.na(block$layout) ||
            !(block$layout %in% c("interval_triangular","indexed_triangular"))) {
            fail("unknown layout")
        }
        if (!real_vector(block$data) || any(!is.finite(block$data))) {
            fail("data must be a finite real numeric vector")
        }
        n_values=length(block$data)
        if (length(block$indptr)!=q+1 ||
            !integer_vector(block$indptr,0,n_values) ||
            block$indptr[1]!=0 || block$indptr[q+1]!=n_values ||
            any(diff(block$indptr)<0)) {
            fail("indptr must be nondecreasing zero-based offsets spanning data")
        }
        counts=diff(block$indptr)
        if (any(counts>q-seq_len(q))) {
            fail("stored columns exceed the strict lower triangle")
        }

        if (block$layout=="interval_triangular") {
            if (!is.null(block$row_index) &&
                (!integer_vector(block$row_index,0,q-1) || length(block$row_index)!=0L)) {
                fail("interval storage requires row_index to be absent or empty")
            }
        } else {
            if (length(block$row_index)!=n_values ||
                !integer_vector(block$row_index,0,q-1)) {
                fail("indexed storage requires one zero-based row_index per data value")
            }
            for (j in seq_len(q)) {
                if (counts[j]==0) {next}
                pos=seq.int(block$indptr[j]+1,block$indptr[j+1])
                rows=block$row_index[pos]
                if (any(rows<j) || any(diff(rows)<=0)) {
                    fail("row_index must be strictly increasing within each column and below the diagonal")
                }
            }
        }

        idx=seq.int(expected_start+1,expected_start+q)
        if (any(LD$block_id[idx]!=b) ||
            any(LD$local_index[idx]!=seq_len(q))) {
            fail("block_id or local_index is inconsistent with block boundaries")
        }
        expected_start=expected_start+q
    }
    if (expected_start!=p) {
        stop("native LD blocks do not cover all SNPs")
    }

    invisible(TRUE)
}

#' Materialize a native LD correlation matrix
#'
#' @param LD A native LD object.
#' @param lambda Optional LD shrinkage factor.
#' @return A dense correlation matrix.
#' @md
#' @export
materialize_ld = function(LD,lambda=NULL) {
    LD=working_ld.ld(LD,lambda)
    p=LD$p
    out=diag(1,p)
    for (j in seq_len(p)) {
        tmp=ld_column(LD,j)
        if (length(tmp$row)>0) {
            out[tmp$row,j]=tmp$value
            out[j,tmp$row]=tmp$value
        }
    }
    out
}
