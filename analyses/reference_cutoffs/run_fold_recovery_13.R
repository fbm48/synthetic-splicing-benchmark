################################################################################
# FIVE-FOLD GROUPED CROSS-VALIDATION OF REFERENCE SCORE THRESHOLDS
#
# Repeats the GFP6138 held-out recovery analysis using the harmonized scores.
# Derives each cutoff from 80% training constructs and applies it unchanged
# to the held-out 20% of GFP constructs.
#
# Important details preserved from the original analysis:
#   * outcome: Splicing > splice_cut (strictly greater than)
#   * capture targets: 75%, 80%, 85%, 90%, 95%, and 97.5%
#   * all score ties at the selected cutoff are retained
#   * denominators are positions with a finite score for that predictor
#   * GeneSplicer is included; missing scores remain missing and zeros stay eligible
################################################################################

suppressPackageStartupMessages({
    library(dplyr)
    library(tidyr)
    library(purrr)
    library(stringr)
    library(ggplot2)
    library(readr)
})

# ==============================================================================
# CONFIGURATION
# ==============================================================================

cli <- commandArgs(trailingOnly=TRUE)
preflight_only <- "--preflight" %in% cli
positional <- cli[cli!="--preflight"]
if(length(positional)>1L)stop("Usage: Rscript run_fold_recovery_13.R [NEW_OUTPUT_DIRECTORY] [--preflight]")
script_arg <- grep("^--file=",commandArgs(),value=TRUE)
script_dir <- if(length(script_arg))dirname(normalizePath(sub("^--file=","",script_arg[1]))) else getwd()
FOLD_FILE <- file.path(script_dir,"CV_fold_assignments.tsv")
OUTDIR <- if(length(positional))positional[1] else file.path("results",paste0("fold_recovery_13_",format(Sys.time(),"%Y%m%d_%H%M%S")))
ROOT <- Sys.getenv("DATA_ROOT")
if (!nzchar(ROOT) || !dir.exists(ROOT)) {
    stop("Set DATA_ROOT to the directory containing the harmonised donor and acceptor tables.")
}

fold_ids <- 1:5
expected_constructs <- 3125L

capture_targets <- c(0.75, 0.80, 0.85, 0.90, 0.95, 0.975)
splice_thresholds <- c(0.02, 0.05, 0.10, 0.20, 0.30, 0.50, 0.75)

input_specs <- list(
    DONOR = list(
        file = file.path(ROOT,"POSITION_DON_ACC_ACTIVITY_CORR/DONOR/Donor_merged_splicing_with_donor_GT.BESTBC_ONLYGT_pos21-977_reads50_GTshift.tsv"),
        position_range = c(21L, 977L),
        motif_column = "Donor_GT",
        predictors = c(
            "Donor_Splicetransformer",
            "Donor_SpliceAI",
            "Donor_Alphagenome-RAW",
            "Donor_Alphagenome-USAGE",
            "Donor_OpenspliceAI",
            "Donor_MaxEntScan",
            "Donor_NNSplice",
            "Donor_PSSM",
            "Donor_Spliceator",
            "Donor_Splicefinder",
            "Donor_Pangolin-RAW",
            "Donor_Pangolin-USAGE",
            "Donor_GeneSplicer"
        )
    ),
    ACCEPTOR = list(
        file = file.path(ROOT,"POSITION_DON_ACC_ACTIVITY_CORR/ACCEPTOR/Acceptor_merged_splicing_with_acceptor_AG.BESTBC_ONLYAG_pos71-1027_reads50_AGshift.tsv"),
        position_range = c(71L, 1027L),
        motif_column = "Acceptor_AG",
        predictors = c(
            "Acceptor_Splicetransformer",
            "Acceptor_SpliceAI",
            "Acceptor_Alphagenome-RAW",
            "Acceptor_Alphagenome-USAGE",
            "Acceptor_OpenspliceAI",
            "Acceptor_MaxEntScan",
            "Acceptor_NNSplice",
            "Acceptor_PSSM",
            "Acceptor_Spliceator",
            "Acceptor_Splicefinder",
            "Acceptor_Pangolin-RAW",
            "Acceptor_Pangolin-USAGE",
            "Acceptor_GeneSplicer"
        )
    )
)

pretty_name <- function(x) {
    x %>%
        str_remove("^(Donor|Acceptor)_") %>%
        str_replace("Splicetransformer", "SpliceTransformer") %>%
        str_replace("OpenspliceAI", "OpenSpliceAI") %>%
        str_replace("Alphagenome-RAW", "AlphaGenome (Raw)") %>%
        str_replace("Alphagenome-USAGE", "AlphaGenome (Usage)") %>%
        str_replace("Splicefinder", "SpliceFinder") %>%
        str_replace("Pangolin-RAW", "Pangolin (Raw)") %>%
        str_replace("Pangolin-USAGE", "Pangolin (Usage)")
}

# ==============================================================================
# INPUT AND FOLD VALIDATION
# ==============================================================================

if(!file.exists(FOLD_FILE))stop("Missing original fold file beside the script: ",FOLD_FILE)
if(unname(tools::md5sum(FOLD_FILE))!="f8526c5ff7a811ec0288b8e193d43d35")
 stop("Fold file differs from the supplied frozen original. Do not regenerate folds; check the source file.")
fold_map <- read_tsv(
    FOLD_FILE,
    col_types = cols(Sample = col_character(), fold = col_integer(),
                     .default = col_skip()),
    name_repair = "check_unique"
)
stop_for_problems(fold_map)
fold_map <- select(fold_map, Sample, fold)

if (nrow(fold_map) != expected_constructs || anyNA(fold_map$Sample) ||
    any(!nzchar(fold_map$Sample)) || anyDuplicated(fold_map$Sample)) {
    stop("Expected 3,125 unique, non-empty construct IDs in ", FOLD_FILE)
}
if (anyNA(fold_map$fold) || !setequal(fold_map$fold, fold_ids)) {
    stop("Expected fold identifiers 1 through 5.")
}
print(count(fold_map, fold, name = "constructs"))

read_site_data <- function(site_type, spec) {
    message("Reading ", site_type, ": ", spec$file)
    required <- c(
        "Sample", "Position", "Splicing", spec$motif_column, spec$predictors
    )
    raw <- read_tsv(
        spec$file,
        col_types = cols(Sample = col_character(), Position = col_integer(),
                         Splicing = col_double(), .default = col_character()),
        name_repair = "check_unique",
        progress = FALSE
    )
    stop_for_problems(raw)
    missing <- setdiff(required, names(raw))
    if (length(missing)) {
        stop(site_type, " input missing columns: ", paste(missing, collapse = ", "))
    }
    if (anyNA(raw$Sample) || any(!nzchar(raw$Sample)) ||
        anyNA(raw$Position) || anyDuplicated(raw[c("Sample", "Position")])) {
        stop(site_type, ": missing or duplicate Sample/Position keys.")
    }
    if (any(raw$Position < spec$position_range[1] |
            raw$Position > spec$position_range[2])) {
        stop(site_type, ": positions outside the expected range.")
    }
    if (anyNA(raw[[spec$motif_column]]) || any(raw[[spec$motif_column]] != "YES") ||
        any(!is.finite(raw$Splicing) | raw$Splicing < 0 | raw$Splicing > 1)) {
        stop(site_type, ": expected canonical motifs and finite Splicing in [0,1].")
    }

    input_ids <- unique(raw$Sample)
    missing_folds <- setdiff(input_ids, fold_map$Sample)
    absent_samples <- setdiff(fold_map$Sample, input_ids)
    if (length(missing_folds) || length(absent_samples)) {
        stop(
            site_type, ": construct IDs differ from the frozen folds.",
            " IDs without folds: ", length(missing_folds),
            " (", paste(head(missing_folds, 5), collapse = ", "), ").",
            " Fold IDs absent from input: ", length(absent_samples),
            " (", paste(head(absent_samples, 5), collapse = ", "), ")."
        )
    }

    for (predictor in spec$predictors) {
        value <- raw[[predictor]]
        score <- suppressWarnings(as.numeric(value))
        if (any(!is.na(value) & is.na(score) & value != "NaN")) {
            stop(site_type, ": malformed score in ", predictor)
        }
        raw[[predictor]] <- score
    }
    d <- select(raw, all_of(required)) %>% inner_join(fold_map, by = "Sample")
    message(site_type, ": ", nrow(d), " rows; ", length(input_ids), " constructs matched.")
    d
}

site_data <- imap(input_specs, function(spec, site_type) read_site_data(site_type, spec))
# Coverage denominator is the full eligible site table, before predictor-specific score exclusions.
coverage <- imap_dfr(input_specs,function(spec,site_type) {
 d<-site_data[[site_type]]
 map_dfr(spec$predictors,function(predictor) {
  map_dfr(c(0L,fold_ids),function(f) {
   z<-if(f==0L)d else filter(d,fold==f)
   finite<-is.finite(z[[predictor]])
   map_dfr(splice_thresholds,function(cut) {
    positive<-z$Splicing>cut
    tibble(site_type=site_type,predictor=predictor,predictor_name=pretty_name(predictor),
     fold=f,splice_cut=cut,n_all_positions=nrow(z),n_scored_positions=sum(finite),
     fraction_positions_scored=mean(finite),n_unique_finite_scores=n_distinct(z[[predictor]][finite]),
     n_all_positive=sum(positive),n_scored_positive=sum(positive&finite),
     fraction_positive_scored=if(sum(positive)>0)sum(positive&finite)/sum(positive) else NA_real_)
   })
  })
 })
})
print(filter(coverage,fold==0,splice_cut==.02),n=Inf,width=Inf)
if (preflight_only) {
    message("PASS: both GFP tables match the frozen folds. No results written.")
    quit(save = "no", status = 0L)
}

if (dir.exists(OUTDIR) && length(list.files(OUTDIR, all.files = TRUE, no.. = TRUE))) {
    stop("Output directory already exists and is not empty: ", OUTDIR)
}
dir.create(OUTDIR, recursive = TRUE, showWarnings = FALSE)
if (!dir.exists(OUTDIR)) stop("Cannot create output directory: ", OUTDIR)

file.copy(FOLD_FILE,file.path(OUTDIR,"CV_fold_assignments.tsv"),overwrite=FALSE)
write_tsv(coverage,file.path(OUTDIR,"predictor_score_coverage_by_fold_and_usage.tsv"))
manifest<-imap_dfr(input_specs,function(spec,site_type)tibble(Source_type=site_type,Input=normalizePath(spec$file),MD5=unname(tools::md5sum(spec$file))))
manifest<-bind_rows(manifest,tibble(Source_type="FROZEN_FOLDS",Input=normalizePath(FOLD_FILE),MD5=unname(tools::md5sum(FOLD_FILE))))
write_tsv(manifest,file.path(OUTDIR,"source_manifest.tsv"))
iwalk(site_data, function(d, site_type) {
    tibble(
        site_type = site_type,
        input_rows = nrow(d),
        compatible_valid_rows = nrow(d),
        samples_in_analysis = n_distinct(d$Sample),
        samples_without_fold_assignment = 0L,
        fold_samples_absent_from_input = 0L
    ) %>%
        write_tsv(file.path(OUTDIR, paste0(site_type, "_input_audit.tsv")))
})

# ==============================================================================
# THRESHOLD DERIVATION AND LOCKED HELD-OUT EVALUATION
# ==============================================================================

derive_training_cutoff <- function(train, splice_cut, capture_target) {
    # Only positive scores determine the cutoff; this is identical to scanning
    # the full descending score list and avoids repeatedly sorting all negatives.
    positive_scores <- sort(train$score[train$Splicing > splice_cut],decreasing=TRUE)
    total_true <- length(positive_scores)
    if(total_true==0L)return(list(score_threshold=NA_real_,total_true=0L,status="no_training_positives"))
    crossing_index <- which(seq_len(total_true)/total_true >= capture_target)[1L]
    list(score_threshold=positive_scores[crossing_index],total_true=total_true,status="ok")
}

evaluate_locked_cutoff <- function(d, score_threshold, splice_cut) {
    total_true <- sum(d$Splicing > splice_cut)
    selected <- if (is.finite(score_threshold)) {
        d$score >= score_threshold
    } else {
        rep(NA, nrow(d))
    }
    selected_true <- sum(selected & d$Splicing > splice_cut)

    tibble(
        n_positions = nrow(d),
        n_true = total_true,
        n_selected = sum(selected),
        n_selected_true = selected_true,
        achieved_capture = if (total_true > 0L) selected_true / total_true else NA_real_,
        positions_required = if (nrow(d) > 0L) mean(selected) else NA_real_
    )
}

evaluate_cell <- function(
    train,
    test,
    site_type,
    predictor,
    held_out_fold,
    splice_cut,
    capture_target
) {
    cutoff <- derive_training_cutoff(train, splice_cut, capture_target)
    train_eval <- evaluate_locked_cutoff(train, cutoff$score_threshold, splice_cut)
    test_eval <- evaluate_locked_cutoff(test, cutoff$score_threshold, splice_cut)

    tibble(
        site_type = site_type,
        predictor = predictor,
        predictor_name = pretty_name(predictor),
        held_out_fold = held_out_fold,
        splice_cut = splice_cut,
        capture_target = capture_target,
        score_threshold_training = cutoff$score_threshold,
        status = case_when(
            cutoff$status != "ok" ~ cutoff$status,
            test_eval$n_true == 0L ~ "no_test_positives",
            TRUE ~ "ok"
        ),
        n_training_positions = train_eval$n_positions,
        n_training_true = train_eval$n_true,
        n_training_selected = train_eval$n_selected,
        n_training_selected_true = train_eval$n_selected_true,
        training_achieved_capture = train_eval$achieved_capture,
        training_positions_required = train_eval$positions_required,
        n_test_positions = test_eval$n_positions,
        n_test_true = test_eval$n_true,
        n_test_selected = test_eval$n_selected,
        n_test_selected_true = test_eval$n_selected_true,
        test_achieved_capture = test_eval$achieved_capture,
        test_positions_required = test_eval$positions_required,
        test_capture_minus_target = test_eval$achieved_capture - capture_target,
        absolute_test_capture_error = abs(test_eval$achieved_capture - capture_target)
    )
}

validate_predictor <- function(d, site_type, predictor) {
    message("  Validating reference thresholds: ", predictor)
    scored <- d %>%
        transmute(
            Sample,
            Position,
            Splicing,
            fold,
            score = .data[[predictor]]
        ) %>%
        filter(!is.na(score), is.finite(score))

    map_dfr(fold_ids, function(held_out_fold) {
        train <- scored %>% filter(fold != held_out_fold)
        test <- scored %>% filter(fold == held_out_fold)

        expand_grid(
            splice_cut = splice_thresholds,
            capture_target = capture_targets
        ) %>%
            pmap_dfr(
                ~ evaluate_cell(
                    train = train,
                    test = test,
                    site_type = site_type,
                    predictor = predictor,
                    held_out_fold = held_out_fold,
                    splice_cut = ..1,
                    capture_target = ..2
                )
            )
    })
}

all_fold_results <- imap_dfr(input_specs, function(spec, site_type) {
    map_dfr(
        spec$predictors,
        ~ validate_predictor(site_data[[site_type]], site_type, .x)
    )
})

# Whole-eligible-set recovery is secondary; the primary recovery remains conditional
# on a finite predictor score, preserving the original analysis.
all_fold_results <- all_fold_results %>% mutate(
 n_training_all_positions=NA_integer_,n_training_all_true=NA_integer_,
 n_test_all_positions=NA_integer_,n_test_all_true=NA_integer_,
 test_recovery_all_eligible_positives=NA_real_)
for(site in names(site_data))for(f in fold_ids)for(cut in splice_thresholds) {
 d<-site_data[[site]];tr<-d$fold!=f;te<-d$fold==f
 ix<-which(all_fold_results$site_type==site & all_fold_results$held_out_fold==f & all_fold_results$splice_cut==cut)
 all_fold_results$n_training_all_positions[ix]<-sum(tr)
 all_fold_results$n_training_all_true[ix]<-sum(d$Splicing[tr]>cut)
 all_fold_results$n_test_all_positions[ix]<-sum(te)
 npos<-sum(d$Splicing[te]>cut)
 all_fold_results$n_test_all_true[ix]<-npos
 all_fold_results$test_recovery_all_eligible_positives[ix]<-if(npos>0)all_fold_results$n_test_selected_true[ix]/npos else NA_real_
}

expected_rows <- sum(lengths(map(input_specs, "predictors"))) * length(fold_ids) *
    length(splice_thresholds) * length(capture_targets)
if (nrow(all_fold_results) != expected_rows) {
    stop("Unexpected CV result row count: ", nrow(all_fold_results),
         "; expected ", expected_rows)
}

write_tsv(
    all_fold_results,
    file.path(OUTDIR, "reference_score_threshold_CV_by_fold.tsv")
)

# Compare shared outputs with the supplied completed 12-output run. Differences
# are reported, never used to alter or replace the current canonical-table results.
baseline_file<-file.path(script_dir,"baseline_12outputs_by_fold.tsv.gz")
if(file.exists(baseline_file)) {
 old<-read_tsv(baseline_file,show_col_types=FALSE,progress=FALSE)
 keys<-c("site_type","predictor","held_out_fold","splice_cut","capture_target")
 keyfun<-function(z)do.call(paste,c(lapply(z[keys],as.character),sep="|"))
 if(anyDuplicated(old[keys]))stop("Duplicate baseline evaluation keys")
 idx<-match(keyfun(old),keyfun(all_fold_results))
 if(anyNA(idx))stop("The current run does not cover the supplied baseline grid")
 paired<-all_fold_results[idx,]
 changes<-list()
 for(column in setdiff(intersect(names(old),names(paired)),keys)) {
  a<-old[[column]];b<-paired[[column]]
  both_missing<-is.na(a)&is.na(b)
  same<-both_missing
  ok<-!is.na(a)&!is.na(b)
  same[ok]<-if(is.numeric(a)&&is.numeric(b))abs(a[ok]-b[ok])<=1e-10 else as.character(a[ok])==as.character(b[ok])
  bad<-which(!same)
  if(length(bad))changes[[length(changes)+1L]]<-bind_cols(old[bad,keys],
    tibble(Field=column,Previous=as.character(a[bad]),Current=as.character(b[bad])))
 }
 baseline_status<-if(length(changes))"DIFFERENCES_REVIEW_REQUIRED" else "MATCH_12_OUTPUTS"
 write_tsv(tibble(Baseline=normalizePath(baseline_file),MD5=unname(tools::md5sum(baseline_file)),
   Baseline_rows=nrow(old),Compared_rows=nrow(paired),Status=baseline_status,
   N_changed_values=if(length(changes))sum(vapply(changes,nrow,integer(1))) else 0L),
   file.path(OUTDIR,"previous_12outputs_comparison_audit.tsv"))
 if(length(changes)) {
  write_tsv(bind_rows(changes),file.path(OUTDIR,"previous_12outputs_differences.tsv"))
  warning("Some shared-output results differ from the previous run; inspect previous_12outputs_differences.tsv")
 }
 message("Previous 12-output comparison: ",baseline_status)
}

# ==============================================================================
# SUMMARIES
# ==============================================================================

summary_results <- all_fold_results %>%
    group_by(
        site_type,
        predictor,
        predictor_name,
        splice_cut,
        capture_target
    ) %>%
    summarise(
        valid_folds = sum(status == "ok"),
        mean_training_score_threshold = mean(score_threshold_training, na.rm = TRUE),
        sd_training_score_threshold = sd(score_threshold_training, na.rm = TRUE),
        min_training_score_threshold = if (all(is.na(score_threshold_training))) NA_real_ else min(score_threshold_training, na.rm = TRUE),
        max_training_score_threshold = if (all(is.na(score_threshold_training))) NA_real_ else max(score_threshold_training, na.rm = TRUE),
        mean_training_achieved_capture = mean(training_achieved_capture, na.rm = TRUE),
        mean_test_achieved_capture = mean(test_achieved_capture, na.rm = TRUE),
        sd_test_achieved_capture = sd(test_achieved_capture, na.rm = TRUE),
        min_test_achieved_capture = if (all(is.na(test_achieved_capture))) NA_real_ else min(test_achieved_capture, na.rm = TRUE),
        max_test_achieved_capture = if (all(is.na(test_achieved_capture))) NA_real_ else max(test_achieved_capture, na.rm = TRUE),
        mean_test_capture_minus_target = mean(test_capture_minus_target, na.rm = TRUE),
        mean_absolute_test_capture_error = mean(absolute_test_capture_error, na.rm = TRUE),
        folds_meeting_or_exceeding_target = sum(
            test_achieved_capture >= capture_target,
            na.rm = TRUE
        ),
        mean_training_positions_required = mean(
            training_positions_required,
            na.rm = TRUE
        ),
        mean_test_positions_required = mean(test_positions_required, na.rm = TRUE),
        .groups = "drop"
    )

write_tsv(
    summary_results,
    file.path(OUTDIR, "reference_score_threshold_CV_summary.tsv")
)

predictor_summary <- summary_results %>%
    group_by(site_type, predictor, predictor_name) %>%
    summarise(
        evaluated_cells = n(),
        mean_capture_bias = mean(mean_test_capture_minus_target, na.rm = TRUE),
        mean_absolute_capture_error = mean(
            mean_absolute_test_capture_error,
            na.rm = TRUE
        ),
        median_absolute_capture_error = median(
            mean_absolute_test_capture_error,
            na.rm = TRUE
        ),
        maximum_mean_absolute_capture_error = max(
            mean_absolute_test_capture_error,
            na.rm = TRUE
        ),
        mean_fraction_folds_meeting_target = mean(
            if_else(valid_folds > 0L, folds_meeting_or_exceeding_target / valid_folds, NA_real_),
            na.rm = TRUE
        ),
        .groups = "drop"
    )

write_tsv(
    predictor_summary,
    file.path(OUTDIR, "reference_score_threshold_CV_predictor_summary.tsv")
)


# Six displayed usage thresholds; the additional >75% threshold remains in full TSVs.
figure_thresholds <- c(.02,.05,.10,.20,.30,.50)
figure_results <- filter(all_fold_results,splice_cut %in% figure_thresholds)
figure_summary <- filter(summary_results,splice_cut %in% figure_thresholds)
figure_predictors <- figure_results %>% group_by(site_type,predictor,predictor_name) %>% summarise(
 n_evaluations=n(),n_valid=sum(status=="ok"),
 mean_absolute_capture_error=mean(absolute_test_capture_error[status=="ok"],na.rm=TRUE),
 mean_capture_bias=mean(test_capture_minus_target[status=="ok"],na.rm=TRUE),
 mean_test_positions_required=mean(test_positions_required[status=="ok"],na.rm=TRUE),.groups="drop")
write_tsv(figure_results,file.path(OUTDIR,"FigS18_by_fold_six_thresholds.tsv"))
write_tsv(figure_summary,file.path(OUTDIR,"FigS18_summary_six_thresholds.tsv"))
write_tsv(figure_predictors,file.path(OUTDIR,"FigS18_predictor_summary_six_thresholds.tsv"))
if(nrow(all_fold_results)!=5460L||nrow(figure_results)!=4680L||nrow(figure_summary)!=936L)
 stop("Unexpected 13-output analysis/figure dimensions")
# Preserve the old 12-panel order; append GeneSplicer without reordering the others.
levels_predictor<-c("SpliceTransformer","AlphaGenome (Raw)","AlphaGenome (Usage)","SpliceAI",
 "Pangolin (Raw)","Pangolin (Usage)","OpenSpliceAI","NNSplice","PSSM","SpliceFinder","Spliceator","MaxEntScan","GeneSplicer")
colours<-c("2%"="#56B4E9","5%"="#009E73","10%"="#E69F00","20%"="#D55E00","30%"="#CC0000","50%"="#7B3294")
target_labels<-c("75%","80%","85%","90%","95%","97.5%")
ideal<-tibble(Target=factor(seq_along(capture_targets),levels=seq_along(capture_targets),labels=target_labels),Recovery=capture_targets)
plots<-list()
for(site in c("DONOR","ACCEPTOR")) {
 plot_data<-filter(figure_summary,site_type==site) %>% mutate(
  predictor_name=factor(predictor_name,levels=levels_predictor),
  Usage=factor(paste0(round(splice_cut*100),"%"),levels=names(colours)),
  Target=factor(match(capture_target,capture_targets),levels=seq_along(capture_targets),labels=target_labels))
 p<-ggplot(plot_data,aes(Target,mean_test_achieved_capture,colour=Usage,group=Usage))+
  geom_line(data=ideal,aes(Target,Recovery,group=1),inherit.aes=FALSE,colour="grey55",linetype="dashed",linewidth=.45)+
  geom_errorbar(aes(ymin=pmax(0,mean_test_achieved_capture-sd_test_achieved_capture),
                     ymax=pmin(1,mean_test_achieved_capture+sd_test_achieved_capture)),width=.12,linewidth=.3,alpha=.7)+
  geom_line(linewidth=.6)+geom_point(size=1.6)+facet_wrap(~predictor_name,ncol=4,drop=FALSE)+
  scale_colour_manual(values=colours,drop=FALSE,name="Experimental splice-site usage threshold")+
  scale_y_continuous(limits=c(0,1.02),breaks=c(0,.25,.5,.75,1),labels=function(v)paste0(round(100*v),"%"))+
  labs(title=paste(if(site=="DONOR")"Donor" else "Acceptor","reference score thresholds: held-out recovery"),
   subtitle="Five frozen construct-level folds; cutoffs learned in four folds and applied unchanged to the fifth",
   x="Target site recovery in training folds",y="Mean recovery in held-out folds",
   caption="Error bars: +/-1 sample SD across valid folds, clipped to 0-100%. All ties retained. Recovery is conditional on finite predictor scores; inspect coverage audit.")+
  theme_bw(base_size=10)+theme(strip.text=element_text(face="bold",size=9),plot.title=element_text(face="bold",hjust=.5),
   legend.position="bottom",panel.grid.minor=element_blank(),axis.text.x=element_text(size=7.5),plot.caption=element_text(hjust=0,size=8))
 plots[[site]]<-p
 for(ext in c("png","tiff","pdf")) {
  opt<-list(filename=file.path(OUTDIR,paste0(site,"_reference_threshold_CV_13outputs.",ext)),plot=p,
            width=15.5,height=13,units="in",dpi=600,bg="white")
  if(ext=="tiff")opt$compression<-"lzw"
  do.call(ggsave,opt)
 }
}
writeLines(capture.output(sessionInfo()),file.path(OUTDIR,"R_sessionInfo.txt"))
writeLines(c("FIVE-FOLD REFERENCE CUTOFF RECOVERY: 13 OUTPUTS",
 "Same frozen 3125 constructs and folds; no new fold randomization or balancing.",
 "13 outputs x 2 site types x 7 usage thresholds x 6 targets x 5 folds = 5460 planned evaluations.",
 "Figure: six thresholds >2%, >5%, >10%, >20%, >30%, >50% = 4680 evaluations and 936 summary cells.",
 "Extra >75% threshold is retained in the full analysis tables but excluded from figure-level predictor summaries.",
 "Primary denominators: positions/positives with finite scores for the corresponding predictor.",
 "Numeric zero retained, missing scores not imputed, all cutoff ties retained.",
 "Coverage audit and secondary whole-eligible-positive recovery distinguish coverage from conditional recovery.",
 paste0("Actual full rows: ",nrow(all_fold_results)),paste0("Non-OK full rows: ",sum(all_fold_results$status!="ok")),
 paste0("Non-OK displayed rows: ",sum(figure_results$status!="ok"))),file.path(OUTDIR,"RUN_SUMMARY.txt"))
print(figure_predictors,n=Inf,width=Inf)
message("COMPLETE: ",normalizePath(OUTDIR))
