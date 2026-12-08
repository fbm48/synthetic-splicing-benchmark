#!/usr/bin/env Rscript
# Plot observed position means in shared score bins with saved GAM fits.
# Run from the Eddie analysis root. Use a new --out path for each run.
# Rscript plot_mean_usage_binned.R --out mean_usage_bins_focus --predictors focus
# Rscript plot_mean_usage_binned.R --out mean_usage_bins_full --predictors all
suppressPackageStartupMessages({library(data.table); library(ggplot2)})
opt <- list('gfp-dir'='full_B1000_resumed/GFP3125',
            'doe-dir'='full_B1000_resumed/DoE',
            'orf-dir'='full_B1000_resumed/ORFeome',
            out='', predictors='all', bins='12')
a <- commandArgs(trailingOnly=TRUE)
if (length(a) %% 2L) stop('Arguments must be --name value pairs.')
if (length(a)) for (i in seq.int(1,length(a),by=2L)) {
 key <- sub('^--','',a[i]); if (!key %in% names(opt)) stop('Unknown option: ',a[i])
 opt[[key]] <- a[i+1L]
}
if (!all(nzchar(unlist(opt))) || !opt$predictors %in% c('all','focus') ||
    !grepl('^[1-9][0-9]*$', opt$bins))
 stop('Use --out NEW_DIRECTORY [--predictors focus|all] [--bins N].')
n_bins <- suppressWarnings(as.integer(opt$bins))
if (is.na(n_bins) || n_bins < 2L) stop('--bins must be an integer of at least 2.')
if (file.exists(opt$out)) stop('Output already exists: ',opt$out)
labels <- c(Splicetransformer='SpliceTransformer',
 'Alphagenome-RAW'='AlphaGenome (Raw)', 'Alphagenome-USAGE'='AlphaGenome (Usage)',
 SpliceAI='SpliceAI', 'Pangolin-RAW'='Pangolin (Raw)', 'Pangolin-USAGE'='Pangolin (Usage)',
 OpenspliceAI='OpenSpliceAI', GeneSplicer='GeneSplicer', NNSplice='NNSplice',
 PSSM='PSSM', Splicefinder='SpliceFinder', Spliceator='Spliceator', MaxEntScan='MaxEntScan')
if (opt$predictors == 'focus')
 labels <- labels[c('SpliceAI','Alphagenome-USAGE','OpenspliceAI')]
predictors <- unname(labels)
sites <- c('Donor','Acceptor')
libs <- c('GFP3125','DoE','ORFeome')
folders <- setNames(c(opt[['gfp-dir']],opt[['doe-dir']],opt[['orf-dir']]),libs)
colours <- c(GFP3125='#265CA5',DoE='#BB4D17',ORFeome='#067C68')
legend_labels <- c(GFP3125='High-GC GFP',DoE='DoE GFP',ORFeome='ORFeome')
same_at_exported_score <- function(x, tolerance=1e-10) {
 if (all(is.na(x))) return(TRUE)
 all(is.finite(x)) && (max(x)-min(x)) <= tolerance
}
frames <- list();manifest <- list()
duplicate_audit <- list()
for (lib in libs) for (site in sites) {
 folder <- folders[[lib]]
 path <- file.path(folder,paste0(site,'_all_curves.tsv'))
 if (!file.exists(path)) stop('Input file not found: ',path)
 d <- fread(path)
 required <- c('Site','Predictor','Score','Mean_usage','Lower95','Upper95',
  'N_boot_valid','N_boot_requested')
 if (!all(required %in% names(d))) stop('Missing required columns: ',path)
 if (!nrow(d) || !all(d$Site==site) || !'Library' %in% names(d) || !all(d$Library==lib))
  stop('Unexpected library or site labels: ',path)
 d <- d[Predictor %in% predictors]
 expected_B <- 1000L
 if (any(!is.finite(d$N_boot_requested) | d$N_boot_requested != expected_B |
         !is.finite(d$N_boot_valid) | d$N_boot_valid < 0 | d$N_boot_valid > expected_B))
  stop('Invalid bootstrap counts or unexpected run size: ',path)
 if (any(!is.finite(d$Score)) || any(!is.finite(d$Mean_usage)) ||
     any(d$Mean_usage<0 | d$Mean_usage>1)) stop('Invalid fitted values: ',path)
 valid <- is.finite(d$Lower95)&is.finite(d$Upper95)
 if (any(xor(is.finite(d$Lower95),is.finite(d$Upper95))) ||
     any(d$Lower95[valid]<0 | d$Upper95[valid]>1 | d$Lower95[valid]>d$Upper95[valid]) ||
     any(d$N_boot_valid[valid]<ceiling(.9*d$N_boot_requested[valid])))
  stop('Invalid confidence intervals: ',path)
 # Text export can round adjacent grid points to the same Score.
 keys <- c('Predictor','Score')
 repeated <- duplicated(d,by=keys)
 if (any(repeated)) {
  duplicate_rows <- d[repeated | duplicated(d,by=keys,fromLast=TRUE)]
  checked <- duplicate_rows[, .(
    Rows_removed=.N-1L,
    Equivalent=same_at_exported_score(Mean_usage) &&
      same_at_exported_score(Lower95) && same_at_exported_score(Upper95) &&
      uniqueN(N_boot_valid)==1L && uniqueN(N_boot_requested)==1L
  ),by=.(Predictor,Score)]
  if (any(!checked$Equivalent)) {
   first <- checked[Equivalent==FALSE][1L]
   stop('Conflicting predictions at duplicate score in ',path,': ',
        first$Predictor,' / ',format(first$Score,digits=17))
  }
  checked[,c('Library','Site'):=list(lib,site)]
  duplicate_audit[[paste(lib,site)]] <- checked
  d <- d[!repeated]
  message('Collapsed ',sum(repeated),' equivalent score row(s) in ',path)
 }
 d[,Library:=lib]
 frames[[paste(lib,site)]] <- unique(d[,c('Library',required),with=FALSE])
 manifest[[paste(lib,site)]] <- data.table(Library=lib,Site=site,
  Input=normalizePath(path),MD5=unname(tools::md5sum(path)))
 message('Read ',lib,' / ',site,': ',nrow(d),' saved predictions.')
}
# Read the raw-position manifests from the fit folders, not the curve-export manifest.
read_positions <- function(lib, site, columns, raw_manifest) {
 entry <- raw_manifest[Library == lib & Site == site]
 if (nrow(entry) != 1L) stop('Expected one manifest entry for ',lib,' / ',site)
 path <- entry$Input[[1L]]
 if (!file.exists(path) || !identical(unname(tools::md5sum(path)), entry$MD5[[1L]]))
  stop('Missing input or MD5 mismatch: ',path)
 raw <- fread(path,select=c('Sample','Position','Splicing',columns),
              na.strings=c('NA','NaN',''),colClasses=list(character='Sample'))
 if (lib == 'DoE') raw <- raw[Sample != 'GFP02.47' | is.na(Sample)]
 if (!all(c('Sample','Position','Splicing',columns) %in% names(raw)) ||
     anyNA(raw$Sample) || any(!nzchar(raw$Sample)) ||
     !is.numeric(raw$Position) ||
     any(!is.finite(raw$Position) | raw$Position < 1 | raw$Position != floor(raw$Position)) ||
     anyDuplicated(raw[,.(Sample,Position)]) ||
     !is.numeric(raw$Splicing) ||
     any(!is.finite(raw$Splicing) | raw$Splicing < 0 | raw$Splicing > 1) ||
     nrow(raw) != entry$Rows_used[[1L]] ||
     uniqueN(raw$Sample) != entry$Constructs_used[[1L]])
  stop('Input population or columns disagree with the fit manifest: ',path)
 raw
}

raw_manifest <- rbindlist(lapply(folders,function(folder) {
 path <- file.path(folder,'input_manifest.tsv')
 m <- fread(path)
 required <- c('Library','Site','Input','MD5','Rows_used','Constructs_used')
 if (!all(required %in% names(m)) || anyNA(m[,..required]))
  stop('Expected raw-position manifest columns in ',path)
 m[,..required]
}))
bin_tables <- list()
for (site in sites) {
 columns <- paste0(site,'_',names(labels))
 positions <- setNames(lapply(libs,read_positions,site=site,columns=columns,
                              raw_manifest=raw_manifest),libs)
 for (i in seq_along(columns)) {
  column <- columns[[i]]
  values <- rbindlist(lapply(libs,function(lib) {
   raw <- positions[[lib]]
   score <- raw[[column]]
   if (all(is.na(score))) return(NULL)
   if (!is.numeric(score)) stop('Expected numeric scores: ',lib,' / ',column)
   keep <- is.finite(score)
   data.table(Library=lib, Sample=raw$Sample[keep],
              Score=score[keep], Usage=raw$Splicing[keep])
  }))
  if (!nrow(values)) next
  score_range <- range(values$Score)
  log_score <- score_range[[1L]] >= 0
  transform <- if (log_score) function(x) log10(x+0.001) else identity
  inverse <- if (log_score) function(x) 10^x-0.001 else identity
  if (diff(score_range) == 0) {
   breaks <- rep(score_range[[1L]],2L)
   values[,Bin:=1L]
  } else {
   transformed <- transform(score_range)
   breaks <- unique(c(score_range[[1L]],
      inverse(seq(transformed[[1L]],transformed[[2L]],length.out=n_bins+1L)[2:n_bins]),
      score_range[[2L]]))
   values[,Bin:=findInterval(Score,breaks,rightmost.closed=TRUE)]
  }
  observed <- values[,.(N_positions=.N,N_constructs=uniqueN(Sample),
                        N_active_positions=sum(Usage>0),Median_score=median(Score),
                        Observed_mean_usage=mean(Usage)),by=.(Library,Bin)]
  # Retain empty bins in the TSV as zero counts and missing means.
  bins <- CJ(Library=libs,Bin=seq_len(length(breaks)-1L))
  bins <- observed[bins,on=.(Library,Bin)]
  count_columns <- c('N_positions','N_constructs','N_active_positions')
  setnafill(bins,fill=0,cols=count_columns)
  bins[,`:=`(Site=site,Predictor=predictors[[i]],
             Bin_lower=breaks[Bin],Bin_upper=breaks[Bin+1L],
             Score_spacing=if (log_score) 'log10(score + 0.001)' else 'linear')]
  bin_tables[[paste(site,column)]] <- bins
 }
}
if (!length(bin_tables)) stop('No finite scores in the original tables.')
bins <- rbindlist(bin_tables)
setcolorder(bins,c('Site','Predictor','Library','Bin','Bin_lower','Bin_upper',
                   'Score_spacing','N_positions','N_constructs','N_active_positions',
                   'Median_score','Observed_mean_usage'))

d <- rbindlist(frames,use.names=TRUE)
if (!nrow(d)) stop('No saved GAM curves for the selected predictors.')
if (!dir.create(opt$out,recursive=TRUE)) stop('Cannot create: ',opt$out)
available <- unique(d[,.(Library,Site,Predictor)])
expected <- CJ(Library=libs,Site=sites,Predictor=predictors)
fwrite(merge(expected,available[,Available:=TRUE],all.x=TRUE,
             by=c('Library','Site','Predictor'))[,Available:=!is.na(Available)],
       file.path(opt$out,'curve_availability.tsv'),sep='\t')
B <- unique(d$N_boot_requested)
for (table in list(d,bins)) {
 table[,Library:=factor(Library,levels=libs)]
 table[,Site:=factor(Site,levels=sites)]
 table[,Predictor:=factor(Predictor,levels=predictors)]
}
setorder(d,Site,Predictor,Library,Score)
d[,Valid_interval:=is.finite(Lower95)&is.finite(Upper95)]
d[,Ribbon_run:=rleid(Valid_interval),by=.(Site,Predictor,Library)]
# Each run shares its boundary point with the next run so that lines meet.
# Draw a whole dashed run as a path so the dash pattern spans multiple predictions.
lines <- d[,{
 edge_valid <- head(Valid_interval,-1L) & tail(Valid_interval,-1L)
 edge_runs <- rleid(edge_valid)
 if (length(edge_runs)) {
  runs <- split(seq_along(edge_valid),edge_runs)
  rbindlist(lapply(runs,function(edges) {
   rows <- c(edges,tail(edges,1L)+1L)
   list(Score=Score[rows],Mean_usage=Mean_usage[rows],Run=edge_runs[edges[[1L]]],
        Interval=if (edge_valid[edges[[1L]]]) 'Available' else 'Unavailable')
  }))
 }
},by=.(Site,Predictor,Library)]
fwrite(d,file.path(opt$out,'GFP3125_DoE_ORFeome_combined_curves.tsv'),sep='\t')
fwrite(bins,file.path(opt$out,'observed_score_bins.tsv'),sep='\t',na='NA')
fwrite(rbindlist(manifest),file.path(opt$out,'input_manifest.tsv'),sep='\t')
fwrite(raw_manifest,file.path(opt$out,'raw_input_manifest.tsv'),sep='\t')
if (length(duplicate_audit))
 fwrite(rbindlist(duplicate_audit),file.path(opt$out,'duplicate_score_audit.tsv'),sep='\t')

points <- bins[N_positions>0]
points[,Support:=ifelse(N_positions>=10L & N_constructs>=5L,'Higher','Low')]
ncol <- if (opt$predictors == 'focus') 3L else 4L
note <- paste0('Points: observed means including zeros, at the median score within each bin. ',
 'Bin edges are shared across libraries.',
 '\nOpen symbols: fewer than 10 positions or 5 constructs in the bin.',
 '\nShading: pointwise 95% construct-bootstrap intervals (B = ',B,
 '). Dashed GAM segments lack interval support.')
make_plot <- function(site) {
 ggplot() +
  geom_ribbon(data=d[Site==site & Valid_interval],
   aes(x=Score,ymin=Lower95,ymax=Upper95,fill=Library,
       group=interaction(Library,Predictor,Ribbon_run)),alpha=.07,colour=NA) +
  geom_line(data=lines[Site==site],
   aes(x=Score,y=Mean_usage,colour=Library,linetype=Interval,
       group=interaction(Library,Predictor,Run)),linewidth=.38,alpha=.7,show.legend=FALSE) +
  geom_point(data=points[Site==site],
   aes(x=Median_score,y=Observed_mean_usage,colour=Library,shape=Library,
       fill=ifelse(Support=='Low','Open',as.character(Library))),
   size=2.05,stroke=.55) +
  scale_linetype_manual(values=c(Available='solid',Unavailable='dashed')) +
  scale_colour_manual(values=colours,labels=legend_labels,drop=FALSE) +
  scale_shape_manual(values=c(GFP3125=21,DoE=22,ORFeome=24),
                     labels=legend_labels,drop=FALSE) +
  scale_fill_manual(values=c(colours,Open='white'),drop=FALSE,guide='none') +
  scale_y_continuous(breaks=seq(0,1,.25),
   labels=function(x) paste0(round(100*x),'%')) +
  coord_cartesian(ylim=c(0,1)) +
  labs(title=paste(site,'sites'),x='Predictor score',y='Mean splice-site usage',
       colour=NULL,shape=NULL,caption=note) +
  guides(colour=guide_legend(override.aes=list(fill=unname(colours),size=2.6))) +
  facet_wrap(~Predictor,ncol=ncol,scales='free_x',drop=FALSE) +
  theme_bw(base_size=11) +
 theme(strip.text=element_text(face='bold',size=10),
   strip.background=element_rect(fill='#F4F6F8',colour='#D4DAE2'),
   panel.border=element_rect(colour='#D4DAE2'),
   legend.position='bottom',panel.grid.minor=element_blank(),
   panel.spacing=grid::unit(1,'lines'),plot.caption=element_text(size=8,hjust=0))
}
plots <- setNames(lapply(sites,make_plot),sites)
width <- if (opt$predictors == 'focus') 11 else 15
height <- if (opt$predictors == 'focus') 4.5 else 11
save_plot <- function(stem,plot,height) {
 path <- file.path(opt$out,paste0(stem,'_GFP3125_DoE_ORFeome_mean_usage_binned'))
 ggsave(paste0(path,'.png'),plot,width=width,height=height,dpi=300,bg='white',limitsize=FALSE)
 ggsave(paste0(path,'.pdf'),plot,width=width,height=height,bg='white',limitsize=FALSE)
 message('Saved: ',path,'.png and .pdf')
}
for (site in sites) save_plot(site,plots[[site]],height)
top <- ggplotGrob(plots$Donor+labs(x=NULL,caption=NULL)+theme(legend.position='none'))
bottom <- ggplotGrob(plots$Acceptor)
if (length(top$widths) == length(bottom$widths)) {
 widths <- grid::unit.pmax(top$widths,bottom$widths)
 top$widths <- bottom$widths <- widths
}
combined <- grid::grobTree(
 grid::grobTree(top,vp=grid::viewport(y=.53,height=.47,just=c('centre','bottom'))),
 grid::grobTree(bottom,vp=grid::viewport(y=0,height=.53,just=c('centre','bottom')))
)
save_plot('Combined',combined,2*height-0.5)
capture.output(sessionInfo(),file=file.path(opt$out,'plot_sessionInfo.txt'))
writeLines(c('Observed points use the original position tables and include zero usage.',
 sprintf('Requested bins per site/predictor: %d. One set of edges covers all three libraries.',n_bins),
 'Bins include their lower edge. The last bin also includes its upper edge.',
 'Empty library/bin combinations have zero counts and no plotted point.',
 'Open symbols indicate fewer than 10 positions or 5 constructs; every non-empty bin is plotted.',
 'GAM predictions and intervals were reused without refitting.',
 'Ribbon overlap is visual and is not a formal test of differences between libraries.'),
 file.path(opt$out,'README.txt'))
