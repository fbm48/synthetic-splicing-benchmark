#!/usr/bin/env Rscript
# Continuous position-level mean usage GAMs with construct-level bootstrap.
# Each Sample identifies one biological construct/variant. All zero-usage rows remain.
# Run in the directory containing the two input TSVs. See --help.

args <- commandArgs(trailingOnly = TRUE)
opt <- list(input_dir = getwd(), out = '', nboot = 50L, cores = 1L,
            seed = 20261030L, predictors = 'all', k = 10L, library = '',
            donor = '', acceptor = '', mode = 'fit', reuse_dir = '')
if ('--help' %in% args) {
  cat('Rscript fit_mean_usage_bootstrap.R --library GFP3125|DoE|ORFeome',
      '--donor FILE --acceptor FILE --out DIR\n',
      '[--mode preflight|fit] [--predictors pilot|all] [--nboot 50]',
      '[--cores 1] [--seed 20261030] [--k 10]\n')
  quit(status = 0)
}
if (length(args) %% 2L) stop('Arguments must be --name value pairs.')
if (length(args)) for (i in seq(1L, length(args), by = 2L)) {
  nm <- sub('^--', '', args[i]); if (!nm %in% names(opt)) stop('Unknown option: ', nm)
  opt[[nm]] <- args[i + 1L]
}
for (nm in c('nboot','cores','seed','k')) opt[[nm]] <- as.integer(opt[[nm]])
stopifnot(opt$nboot >= 10L, opt$cores >= 1L, opt$k >= 3L, !is.na(opt$seed))
stopifnot(opt$library %in% c('GFP3125','DoE','ORFeome'),
          opt$mode %in% c('preflight','fit'),
          opt$predictors %in% c('all','pilot'),
          all(nzchar(c(opt$donor,opt$acceptor,opt$out))))
for (pkg in c('data.table', if (opt$mode == 'fit') 'mgcv')) {
  if (!requireNamespace(pkg, quietly = TRUE)) stop('Missing R package: ', pkg)
}
suppressPackageStartupMessages(library(data.table))
if (opt$mode == 'fit') suppressPackageStartupMessages(library(mgcv))
setDTthreads(1L)
if (.Platform$OS.type == 'windows' && opt$cores > 1L) stop('Parallel mode requires Linux/macOS.')
if (file.exists(opt$out)) stop('Output already exists: ', opt$out)
if (!dir.create(opt$out, recursive = TRUE)) stop('Cannot create: ', opt$out)
writeLines(capture.output(sessionInfo()), file.path(opt$out, 'sessionInfo.txt'))
saveRDS(opt, file.path(opt$out, 'run_options.rds'))
files <- c(Donor=opt$donor, Acceptor=opt$acceptor)
labels <- c(Splicetransformer='SpliceTransformer',
 'Alphagenome-RAW'='AlphaGenome (Raw)', 'Alphagenome-USAGE'='AlphaGenome (Usage)',
 SpliceAI='SpliceAI', 'Pangolin-RAW'='Pangolin (Raw)', 'Pangolin-USAGE'='Pangolin (Usage)',
 OpenspliceAI='OpenSpliceAI', GeneSplicer='GeneSplicer', NNSplice='NNSplice',
 PSSM='PSSM', Splicefinder='SpliceFinder', Spliceator='Spliceator', MaxEntScan='MaxEntScan')
all_status <- list()
input_audit <- list()
preflight <- list()
populations <- list()
tables <- list()

# Validate both inputs before fitting and record the exact population.
for (site in names(files)) {
  path <- if (grepl('^/', files[[site]])) files[[site]] else file.path(opt$input_dir, files[[site]])
  path <- normalizePath(path, mustWork=TRUE)
  motif <- paste0(site, if(site=='Donor') '_GT' else '_AG')
  raw <- fread(path, na.strings=c('NA','NaN',''), colClasses=list(character=c('Sample',motif)))
  cols <- paste0(site,'_',names(labels))
  required <- c('Sample','Position','Splicing',motif,cols)
  if (anyDuplicated(names(raw)) || !all(required %in% names(raw)))
    stop('Invalid header in ',path, '. Missing: ',paste(setdiff(required,names(raw)),collapse=', '))
  if (anyNA(raw$Sample) || any(!nzchar(raw$Sample)) || !is.numeric(raw$Position) ||
      any(!is.finite(raw$Position) | raw$Position < 1 | raw$Position != floor(raw$Position)))
    stop('Invalid Sample/Position identifiers: ',path)
  if (anyDuplicated(raw[, .(Sample,Position)])) stop('Duplicate Sample/Position rows in ',site)
  if (!is.numeric(raw$Splicing) ||
      any(!is.finite(raw$Splicing) | raw$Splicing < 0 | raw$Splicing > 1))
    stop('Splicing must be numeric and finite in [0,1]: ',path)
  if (anyNA(raw[[motif]]) || any(raw[[motif]] != 'YES'))
    stop('Input must contain only motif-compatible YES rows: ',path)
  rows_input <- nrow(raw)
  ids_input <- uniqueN(raw$Sample)
  excluded <- if (opt$library == 'DoE') sum(raw$Sample == 'GFP02.47') else 0L
  if (excluded > 0L) raw <- raw[Sample != 'GFP02.47']
  if (!nrow(raw)) stop('No eligible rows in ',path)
  ids <- sort(unique(raw$Sample))
  if (opt$library != 'ORFeome') {
    limits <- if (site=='Donor') c(21L,977L) else c(71L,1027L)
    if (any(raw$Position < limits[1L] | raw$Position > limits[2L]))
      stop('Unexpected GFP positions in ',path)
  }
  if (opt$library == 'GFP3125' &&
      (length(ids) != 3125L || nrow(raw) != c(Donor=147014L,Acceptor=229387L)[[site]]))
    stop('Unexpected GFP3125 dimensions in ',path)
  if (opt$library == 'ORFeome' &&
      (length(ids) != 612L || nrow(raw) != c(Donor=28336L,Acceptor=47240L)[[site]]))
    stop('Unexpected ORFeome dimensions in ',path)
  populations[[site]] <- ids
  tables[[site]] <- raw
  input_audit[[site]] <- data.table(Library=opt$library,Site=site,Input=path,
    MD5=unname(tools::md5sum(path)),Rows_input=rows_input,Constructs_input=ids_input,
    Rows_GFP02_47_excluded=excluded,Rows_used=nrow(raw),Constructs_used=length(ids),
    Zero_usage_rows=sum(raw$Splicing==0))
  fwrite(data.table(Sample=ids), file.path(opt$out,paste0(site,'_bootstrap_population.tsv')),sep='\t')
  message(opt$library,' / ',site,': ',length(ids),' constructs; ',nrow(raw),
          ' positions; excluded GFP02.47 rows: ',excluded)
  for (column in cols) {
    score <- raw[[column]]
    if (!is.numeric(score) && !all(is.na(score))) stop('Non-numeric score column: ',column)
    keep <- is.finite(score)
    n <- sum(keep)
    n_unique <- uniqueN(score[keep])
    preflight[[column]] <- data.table(Library=opt$library,Site=site,Predictor=column,
      N_positions=n,N_missing_score=sum(!keep),N_constructs=uniqueN(raw$Sample[keep]),
      N_unique_scores=n_unique,N_zero_usage=sum(raw$Splicing[keep]==0),
      N_positive_usage=sum(raw$Splicing[keep]>0),
      Score_min=if(n) min(score[keep]) else NA_real_,Score_max=if(n) max(score[keep]) else NA_real_,
      Eligible_for_fit=n>=20L && n_unique>=10L && uniqueN(raw$Splicing[keep])>=2L)
  }
}
fwrite(rbindlist(input_audit),file.path(opt$out,'input_manifest.tsv'),sep='\t')
fwrite(rbindlist(preflight),file.path(opt$out,'preflight_predictors.tsv'),sep='\t')
message('Donor and acceptor share the same construct IDs: ',
        identical(populations$Donor,populations$Acceptor))
if (opt$mode == 'preflight') quit(status=0)

saved_status <- NULL
if (nzchar(opt$reuse_dir)) {
  opt$reuse_dir <- normalizePath(opt$reuse_dir, mustWork=TRUE)
  previous <- readRDS(file.path(opt$reuse_dir,'run_options.rds'))
  keys <- c('library','mode','predictors','nboot','seed','k')
  if (!identical(previous[keys],opt[keys]))
    stop('Saved run has different fit options: ', opt$reuse_dir)
  old_input <- fread(file.path(opt$reuse_dir,'input_manifest.tsv'))
  new_input <- rbindlist(input_audit)
  if (!identical(old_input$MD5[match(new_input$Site,old_input$Site)],new_input$MD5))
    stop('Saved run used different inputs: ', opt$reuse_dir)
  status_path <- file.path(opt$reuse_dir,'analysis_status.tsv')
  if (file.exists(status_path)) saved_status <- fread(status_path)
}

make_summary <- function(d, N, site, label, result, status, fit_warnings) {
  data.table(Library=opt$library,Site=site,Predictor=label,N_population_constructs=N,
    N_scored_constructs=length(unique(d$cluster)),N_positions=nrow(d),N_active_positions=sum(d$y>0),
    N_boot_ok=sum(status$Status=='OK'),N_boot_requested=opt$nboot,
    N_boot_with_warnings=sum(!is.na(status$Warnings) & nzchar(status$Warnings)),
    N_grid_points=nrow(result),N_grid_with_interval=sum(is.finite(result$Lower95)),
    Full_fit_warnings=fit_warnings)
}

read_saved_fit <- function(tag, site, label) {
  if (is.null(saved_status)) return(NULL)
  recorded <- saved_status[saved_status$Site==site & saved_status$Predictor==label]
  if (nrow(recorded)!=1L) return(NULL)
  if (startsWith(recorded$Status,'SKIPPED:') || startsWith(recorded$Status,'FAILED:'))
    return(list(recorded=recorded))
  suffixes <- c('_model.rds','_fit_summary.txt','_bootstrap_status.tsv','_curve.tsv',
                '_reference_scores.tsv','_bootstrap_predictions.rds','_score_support.tsv')
  paths <- file.path(opt$reuse_dir,paste0(tag,suffixes))
  if (any(!file.exists(paths)) || any(file.size(paths)<=0)) return(NULL)
  curve <- fread(paths[4L])
  status <- fread(paths[3L])
  if (nrow(status)!=opt$nboot || anyNA(status$Replicate) ||
      !all(status$Replicate==seq_len(opt$nboot)) ||
      !nrow(curve) || anyNA(curve$N_boot_requested) ||
      !all(curve$N_boot_requested==opt$nboot) ||
      !all(curve$Library==opt$library & curve$Site==site & curve$Predictor==label) ||
      any(!is.finite(curve$Mean_usage)) || anyDuplicated(curve$Score))
    return(NULL)
  notes <- readLines(paths[2L],warn=FALSE)
  fit_warnings <- sub('^Full-fit warnings: *','',notes[startsWith(notes,'Full-fit warnings:')])
  if (length(fit_warnings)!=1L) return(NULL)
  linked <- file.symlink(paths,file.path(opt$out,basename(paths)))
  if (!all(linked)) stop('Could not link saved outputs for ',tag)
  list(recorded=recorded,curve=curve,status=status,fit_warnings=fit_warnings)
}

for (site in names(files)) {
  raw <- tables[[site]]
  ids <- populations[[site]]
  N <- length(ids)
  methods <- if (opt$predictors == 'pilot') {
    c(Donor='Splicetransformer',Acceptor='SpliceAI')[[site]]
  } else names(labels)
  cols <- paste0(site,'_',methods)
  curves <- list(); summaries <- list()
  for (column in cols) {
    method <- sub(paste0('^',site,'_'),'',column)
    label <- unname(labels[method]); tag <- paste(site,method,sep='_')
    score <- as.numeric(raw[[column]])
    keep <- is.finite(score)
    d <- data.frame(y=raw$Splicing[keep], score=score[keep],
                    cluster=match(raw$Sample[keep],ids))
    previous_fit <- read_saved_fit(tag,site,label)
    if (!is.null(previous_fit)) {
      message('Reusing saved result: ',tag,' (',previous_fit$recorded$Status,')')
      all_status[[tag]] <- previous_fit$recorded
      if (!is.null(previous_fit$curve)) {
        curves[[tag]] <- previous_fit$curve
        summaries[[tag]] <- make_summary(d,N,site,label,previous_fit$curve,
                                         previous_fit$status,previous_fit$fit_warnings)
      }
      fwrite(rbindlist(all_status,fill=TRUE),file.path(opt$out,'analysis_status.tsv'),sep='\t')
      next
    }
    message('Fitting ',tag)
    nu <- length(unique(d$score))
    if (nrow(d) < 20L || nu < 10L || length(unique(d$y)) < 2L) {
      all_status[[tag]] <- data.table(Library=opt$library,Site=site,Predictor=label,Status='SKIPPED: insufficient rows, distinct scores (<10), or response variation')
      next
    }
    # Fixed score transformation across full fit and all bootstrap replicates.
    log_score <- min(d$score) >= 0
    tx <- function(x) if(log_score) log10(x+0.001) else x
    invtx <- function(x) if(log_score) pmax(0,10^x-0.001) else x
    center <- mean(tx(d$score)); scale <- sd(tx(d$score))
    d$x <- (tx(d$score)-center)/scale
    kfit <- min(opt$k,nu)
    reference <- if(log_score) c(0,0.001,0.005,0.01,0.02,0.05,0.1,0.15,0.2,0.3,0.5,0.75,0.9,1) else numeric()
    reference <- reference[reference >= min(d$score) & reference <= max(d$score)]
    grid_score <- sort(unique(c(invtx(seq(min(tx(d$score)),max(tx(d$score)),length.out=400)),reference,min(d$score),max(d$score))))
    grid_score <- sort(unique(pmin(max(d$score),pmax(min(d$score),grid_score))))
    grid <- data.frame(x=(tx(grid_score)-center)/scale)
    # bam uses a discretized approximation for practical cluster-bootstrap runtime.
    fit_once <- function(dd) {
      warnings <- character()
      model <- withCallingHandlers(
        bam(y ~ s(x,k=kfit,bs='tp'), data=dd, weights=w,
            family=quasibinomial(link='logit'), method='fREML',
            discrete=TRUE, nthreads=1L, control=gam.control(maxit=200)),
        warning=function(w) {warnings <<- c(warnings,conditionMessage(w)); invokeRestart('muffleWarning')})
      if (!is.null(model$converged) && !isTRUE(model$converged)) stop('Model did not converge.')
      list(model=model,warnings=paste(unique(warnings),collapse=' | '))
    }
    d$w <- 1
    full <- tryCatch(fit_once(d),error=function(e)e)
    if (inherits(full,'error')) {
      all_status[[tag]] <- data.table(Library=opt$library,Site=site,Predictor=label,Status=paste('FAILED:',conditionMessage(full)))
      next
    }
    mean_fit <- tryCatch(as.numeric(predict(full$model,newdata=grid,type='response')),
                         error=function(e) rep(NA_real_,nrow(grid)))
    if (length(mean_fit) != nrow(grid) || any(!is.finite(mean_fit) | mean_fit<0 | mean_fit>1)) {
      all_status[[tag]] <- data.table(Library=opt$library,Site=site,Predictor=label,
                                     Status='FAILED: invalid full-data predictions')
      next
    }
    saveRDS(list(model=full$model,transformation=list(log_score=log_score,offset=0.001,center=center,scale=scale),
                 n_constructs=N,n_positions=nrow(d),warnings=full$warnings),file.path(opt$out,paste0(tag,'_model.rds')))
    writeLines(c(capture.output(summary(full$model)),'',paste('Full-fit warnings:',full$warnings)),file.path(opt$out,paste0(tag,'_fit_summary.txt')))
    boot_one <- function(b) {
      # Identical construct draws across predictors and site types when populations match.
      set.seed(opt$seed+b)
      counts <- tabulate(sample.int(N,N,replace=TRUE),nbins=N)
      # Duplicate complete position blocks to preserve frequency-resampling semantics.
      index <- rep(seq_len(nrow(d)), times=counts[d$cluster])
      dd <- d[index,,drop=FALSE]
      dd$w <- 1
      ans <- tryCatch({
        if(length(unique(dd$y)) < 2L || length(unique(dd$x)) < kfit) stop('Insufficient bootstrap variation.')
        f <- fit_once(dd)
        pred <- as.numeric(predict(f$model,newdata=grid,type='response'))
        if(any(!is.finite(pred))) stop('Non-finite predictions.')
        # Do not extrapolate beyond the score support of this replicate.
        pred[grid$x < min(dd$x)-1e-10 | grid$x > max(dd$x)+1e-10] <- NA_real_
        if(any(!is.finite(pred) & !is.na(pred))) stop('Non-finite predictions.')
        list(pred=pred,status='OK',warnings=f$warnings)
      },error=function(e) list(pred=rep(NA_real_,nrow(grid)),status=conditionMessage(e),warnings=''))
      ans
    }
    batches <- split(seq_len(opt$nboot),ceiling(seq_len(opt$nboot)/max(25L,opt$cores)))
    boots <- list()
    for (batch in batches) {
      res <- if(opt$cores>1L) parallel::mclapply(batch,boot_one,mc.cores=opt$cores,mc.set.seed=FALSE) else lapply(batch,boot_one)
      if(any(vapply(res,function(z) is.null(z) || inherits(z,'try-error'),logical(1)))) stop('Parallel worker failed; reduce cores/memory demand.')
      boots <- c(boots,res)
      message(tag, ': completed ',length(boots),' / ',opt$nboot,' replicates')
    }
    mat <- vapply(boots,function(z) z$pred,numeric(nrow(grid)))
    status <- data.table(Replicate=seq_len(opt$nboot),Status=vapply(boots,function(z)z$status,character(1)),Warnings=vapply(boots,function(z)z$warnings,character(1)))
    fwrite(status,file.path(opt$out,paste0(tag,'_bootstrap_status.tsv')),sep='\t')
    nvalid <- rowSums(is.finite(mat))
    bounds <- t(apply(mat,1L,function(v) if(sum(is.finite(v))>=max(10L,ceiling(0.9*opt$nboot))) quantile(v,c(.025,.975),na.rm=TRUE,names=FALSE) else c(NA_real_,NA_real_)))
    result <- data.table(Library=opt$library,Site=site,Predictor=label,Score=grid_score,Mean_usage=mean_fit,
                         Lower95=bounds[,1L],Upper95=bounds[,2L],N_boot_valid=nvalid,N_boot_requested=opt$nboot)
    fwrite(result,file.path(opt$out,paste0(tag,'_curve.tsv')),sep='\t')
    fwrite(result[Score %in% reference],file.path(opt$out,paste0(tag,'_reference_scores.tsv')),sep='\t')
    saveRDS(list(Score=grid_score,bootstrap_predictions=mat),file.path(opt$out,paste0(tag,'_bootstrap_predictions.rds')),compress=TRUE)
    # Counts by fixed transformed-score bin help identify sparsely supported regions.
    breaks <- seq(min(d$x),max(d$x),length.out=31L)
    support <- as.data.table(d)[, Bin:=cut(x,breaks,include.lowest=TRUE,labels=FALSE)][,
      .(N_positions=.N,N_constructs=uniqueN(cluster),N_active_positions=sum(y>0),Observed_mean_usage=mean(y),
        Score_min=min(score),Score_max=max(score)),by=Bin]
    fwrite(support,file.path(opt$out,paste0(tag,'_score_support.tsv')),sep='\t')
    summaries[[tag]] <- make_summary(d,N,site,label,result,status,full$warnings)
    curves[[tag]] <- result
    all_status[[tag]] <- data.table(Library=opt$library,Site=site,Predictor=label,Status=if(sum(status$Status=='OK')>=0.9*opt$nboot) 'COMPLETED' else 'WARNING: <90% bootstrap fits succeeded')
    fwrite(rbindlist(all_status,fill=TRUE),file.path(opt$out,'analysis_status.tsv'),sep='\t')
    rm(boots,mat,full); gc()
  }
  if(length(curves)) {
    combined <- rbindlist(curves)
    combined[, Predictor:=factor(Predictor,levels=unname(labels))]
    fwrite(combined,file.path(opt$out,paste0(site,'_all_curves.tsv')),sep='\t')
    fwrite(rbindlist(summaries),file.path(opt$out,paste0(site,'_data_summary.tsv')),sep='\t')
  }
  rm(raw); gc()
}
fwrite(rbindlist(all_status,fill=TRUE),file.path(opt$out,'analysis_status.tsv'),sep='\t')
message('Finished. Inspect analysis_status.tsv, data summaries, bootstrap status and score support before interpretation.')
