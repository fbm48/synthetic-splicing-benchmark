#!/usr/bin/env Rscript
# Reuse the existing full-row multinomial engine for corrected DoE189 inputs.
args<-commandArgs(trailingOnly=TRUE)
preflight<-'--preflight'%in%args
positional<-args[args!='--preflight']
if (length(positional) != 3L) {
 stop("Usage: Rscript refit_DoE189_ordinary.R NEW_OUTPUT_ROOT DONOR_TSV ACCEPTOR_TSV [--preflight]")
}
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
code_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[1]), mustWork = TRUE))
engine <- file.path(code_dir, "run_multinomial_fullrow_standardized_GFP_DoE.R")
out <- positional[1]
paths <- c(Donor = positional[2], Acceptor = positional[3])
for(p in c(engine,paths))if(!file.exists(p))stop('Missing file: ',p)
required_packages<-c('mgcv','readr','dplyr','tidyr','tibble','ggplot2','patchwork','cowplot')
missing<-required_packages[!vapply(required_packages,requireNamespace,logical(1),quietly=TRUE)]
if(length(missing))stop('Original engine dependencies missing: ',paste(missing,collapse=', '),
 '. Use the recorded original R/package environment; no package installation is performed by this wrapper.')
# Validate the actual corrected population before any fit is launched.
tables<-lapply(paths,function(path)read.delim(path,check.names=FALSE,colClasses='character',na.strings=c('NA','NaN','')))
methods<-c('Splicetransformer','SpliceAI','Alphagenome-RAW','Alphagenome-USAGE','OpenspliceAI',
           'MaxEntScan','NNSplice','PSSM','Spliceator','Splicefinder','GeneSplicer','Pangolin-RAW','Pangolin-USAGE')
manifest<-list()
for(site in names(paths)) {
 d<-tables[[site]]
 flag<-paste0(site,if(site=='Donor')'_GT' else '_AG')
 required<-c('Sample','Position','Splicing',flag,paste0(site,'_',methods))
 if(!all(required%in%names(d)))stop('Missing corrected-table columns: ',site)
 if(anyNA(d$Sample)||any(!nzchar(d$Sample))||anyDuplicated(d[c('Sample','Position')]))stop('Missing/duplicate keys: ',site)
 if(any(d$Sample=='GFP02.47'))stop('Excluded variant still present: ',site)
 if(length(unique(d$Sample))!=189L)stop('Expected exactly 189 constructs: ',site)
 expected_n<-if(site=='Donor')8413L else 12671L
 if(nrow(d)!=expected_n)stop('Unexpected corrected row count: ',site,' / ',nrow(d))
 usage<-suppressWarnings(as.numeric(d$Splicing));position<-suppressWarnings(as.numeric(d$Position))
 bounds<-if(site=='Donor')c(21,977) else c(71,1027)
 if(anyNA(d[[flag]])||any(d[[flag]]!='YES')||any(!is.finite(usage)|usage<0|usage>1)||
    any(!is.finite(position)|position!=floor(position)|position<bounds[1]|position>bounds[2]))stop('Invalid motif, usage or coordinate: ',site)
 manifest[[site]]<-data.frame(Dataset='DoE',Site=site,Input=normalizePath(paths[[site]]),
   MD5=unname(tools::md5sum(paths[[site]])),Rows_input=nrow(d),Constructs=length(unique(d$Sample)))
 message('PASS: ',site,'; ',nrow(d),' positions; 189 constructs; no GFP02.47.')
}
if(!setequal(tables$Donor$Sample,tables$Acceptor$Sample))stop('Donor/acceptor construct sets differ')
rm(tables)
# Preserve all High-GC files and the old DoE190 directories. No old model is overwritten.
if(!preflight) {
 if(file.exists(out))stop('Output root already exists; choose a NEW root: ',out)
 if(!dir.create(out,recursive=TRUE))stop('Cannot create output root')
 dir.create(file.path(out,'code'))
 frozen_engine<-file.path(out,'code',basename(engine))
 if(!file.copy(engine,frozen_engine,overwrite=FALSE))stop('Could not freeze original engine')
 write.table(do.call(rbind,manifest),file.path(out,'DoE189_input_manifest.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
 write.table(data.frame(Source=normalizePath(engine),MD5=unname(tools::md5sum(engine))),
  file.path(out,'original_engine_manifest.tsv'),sep='\t',row.names=FALSE,quote=FALSE)
 source(frozen_engine)
} else source(engine)
if(!exists('run_fullrow_standardized',mode='function'))stop('Original engine function not found')
for(site in names(paths))run_fullrow_standardized('DoE',site,paths[[site]],file.path(out,paste0('full_DoE_',site)),preflight=TRUE)
if(preflight) {
 message('PREFLIGHT COMPLETE: no model fitting or output writing.')
 quit(save='no',status=0L)
}
# The exact existing function is used: same categories, transforms, k=10 and REML.
# Acceptor AlphaGenome Usage is deliberately reserved for a reviewed rescue fit.
for(site in names(paths)) {
 selection<-if(site=='Donor')methods else setdiff(methods,'Alphagenome-USAGE')
 folder<-file.path(out,paste0('full_DoE_',site))
 run_fullrow_standardized('DoE',site,paths[[site]],folder,selection=selection,preflight=FALSE)
 a<-read.delim(file.path(folder,paste0(site,'_fullrow_standardized_audit.tsv')),check.names=FALSE)
 if(nrow(a)!=length(selection))stop('Unexpected ordinary-fit audit count: ',site)
 if(any(a$Status!='CANDIDATE_OK')) {
  print(a[a$Status!='CANDIDATE_OK',],row.names=FALSE)
  stop('Some ordinary DoE189 fits need numerical review. Results retained at: ',out)
 }
}
writeLines(capture.output(sessionInfo()),file.path(out,'wrapper_sessionInfo.txt'))
writeLines(c('DoE189 ordinary multinomial refit; exact GFP02.47 exclusion.',
 'Donor: 8413 rows. Acceptor: 12671 rows. Both: same 189 constructs.',
 'Existing full-row engine reused unchanged and frozen in code/.',
 '13 donor and 12 acceptor ordinary fits; inspect audits before figure regeneration.',
 'Acceptor AlphaGenome Usage remains pending a NEW DoE189 rescue and decision.',
 'No prior DoE190 or High-GC model, rescue selection or assembled figure is overwritten.',
 'Do not substitute the old DoE190 AlphaGenome Usage probabilities in this run.',
 'The old rescue winner is not imposed; new rescue results must be assessed before selecting a candidate.'),
 file.path(out,'README_STATUS.txt'))
message('ORDINARY FITS COMPLETE: ',normalizePath(out))
message('Next: inspect audits, then refit/review DoE189 acceptor AlphaGenome Usage and regenerate Figures S10-S11.')
