#!/usr/bin/env Rscript
# Execute supplied original four-start rescue and collector on corrected DoE189.
suppressPackageStartupMessages({library(readr)})
args<-commandArgs(trailingOnly=TRUE)
if(length(args)<1L||length(args)>2L)stop('Usage: Rscript run_DoE189_AGU_rescue.R NEW_DOE189_RUN [all|1|2|3|4|collect]')
root<-normalizePath(args[1],mustWork=TRUE)
mode<-if(length(args)==2L)args[2] else 'all'
if(!mode%in%c('all',as.character(1:4),'collect'))stop('Unknown mode')
script_arg<-grep('^--file=',commandArgs(),value=TRUE)
code_dir<-dirname(normalizePath(sub('^--file=','',script_arg[1])))
manifest_path<-file.path(root,'DoE189_input_manifest.tsv')
if(!file.exists(manifest_path))stop('Missing manifest from the ordinary DoE189 wrapper: ',manifest_path)
m<-read_tsv(manifest_path,show_col_types=FALSE,progress=FALSE)
if(!all(c('Dataset','Site','Input','MD5','Rows_input','Constructs')%in%names(m)))stop('Invalid DoE189 manifest')
m<-m[m$Dataset=='DoE'&m$Site=='Acceptor',]
if(nrow(m)!=1L||m$Rows_input!=12671L||m$Constructs!=189L)stop('Expected corrected acceptor population')
input<-normalizePath(m$Input,mustWork=TRUE)
if(unname(tools::md5sum(input))!=m$MD5)stop('Corrected input MD5 changed since ordinary fitting')
d<-read.delim(input,check.names=FALSE,colClasses='character')
if(nrow(d)!=12671L||length(unique(d$Sample))!=189L||any(d$Sample=='GFP02.47'))stop('Invalid DoE189 acceptor input')
if(anyDuplicated(d[c('Sample','Position')]))stop('Duplicate input position keys')
rm(d)
# Freeze supplied original code without changing models, starts, optimizer or rules.
dir.create(file.path(root,'code'),showWarnings=FALSE)
freeze<-function(name) {
 source<-file.path(code_dir,name);target<-file.path(root,'code',name)
 if(!file.exists(source))stop('Keep companion original script beside this wrapper: ',source)
 if(file.exists(target)) {
  if(unname(tools::md5sum(source))!=unname(tools::md5sum(target)))stop('Frozen rescue code differs; use a separate run')
 } else if(!file.copy(source,target,overwrite=FALSE))stop('Cannot freeze original rescue code')
 normalizePath(target)
}
fit_code<-freeze('fit_AGU_crossstart.original.R')
collect_code<-freeze('collect_final_crossstart.original.R')
rescue<-file.path(root,'rescue_DoE_Acceptor_AGU')
dir.create(rescue,showWarnings=FALSE)
dir.create(file.path(rescue,'logs'),showWarnings=FALSE)
variants<-c('newton_from_newton','bfgs_from_newton','newton_from_bfgs','bfgs_from_bfgs')
execute<-function(code,arguments,log) {
 message('Running ',basename(code),' ',paste(arguments,collapse=' '))
 status<-system2(file.path(R.home('bin'),'Rscript'),args=shQuote(c(code,arguments)),stdout=log,stderr=log)
 if(status!=0L)stop('Subprocess failed; inspect ',log)
}
ids<-if(mode=='all')1:4 else if(mode%in%as.character(1:4))as.integer(mode) else integer()
for(id in ids) {
 folder<-file.path(rescue,variants[id])
 if(dir.exists(folder)) {
  meta<-file.path(folder,'metadata.tsv');audit<-file.path(folder,'audit.tsv')
  if(!file.exists(meta)||!file.exists(audit))stop('An incomplete variant directory exists: ',folder,'. Inspect it before restarting; it is not overwritten.')
  z<-read_tsv(meta,show_col_types=FALSE,progress=FALSE)
  a<-read_tsv(audit,show_col_types=FALSE,progress=FALSE)
  if(nrow(z)!=1L||z$Dataset!='DoE'||z$Variant!=variants[id]||z$MD5!=m$MD5||z$N_full_rows!=12671L||
     nrow(a)!=1L||a$Variant!=variants[id])stop('Existing rescue variant does not match corrected input')
  message('Retaining completed variant ',variants[id],'; status: ',a$Status)
 } else execute(fit_code,c('DoE',input,rescue,as.character(id)),file.path(rescue,'logs',paste0(variants[id],'.log')))
}
if(mode%in%c('all','collect')) {
 # Check all four metadata sources before calling the original collector.
 for(variant in variants) {
  f<-file.path(rescue,variant,'metadata.tsv')
  if(!file.exists(f))stop('Not all variants have finished. Missing: ',f)
  z<-read_tsv(f,show_col_types=FALSE,progress=FALSE)
  if(nrow(z)!=1L||z$Dataset!='DoE'||z$MD5!=m$MD5||z$N_full_rows!=12671L)stop('Mismatched rescue metadata: ',f)
 }
 # Keep a record of collector logs/decisions on repeated collection.
 stamp<-format(Sys.time(),'%Y%m%d_%H%M%S')
 log<-file.path(rescue,'logs',paste0('collection_',stamp,'.log'))
 execute(collect_code,rescue,log)
 decision<-readLines(file.path(rescue,'DECISION.txt'),warn=FALSE)
 cat(paste(decision,collapse='\n'),'\n')
 message('Review: ',file.path(rescue,'combined_audit.tsv'))
 message('Review: ',file.path(rescue,'pairwise_comparison.tsv'))
 if(!length(decision)||!grepl('^SELECT: ',decision[1]))
  stop('The collector did not make a standard selection. Results are preserved; numerical review is required before assembling DoE189 figures.')
}
write_tsv(data.frame(Source=c(fit_code,collect_code),MD5=unname(tools::md5sum(c(fit_code,collect_code)))),
          file.path(rescue,'rescue_code_manifest.tsv'))
message('COMPLETE: ',rescue)
